#!/usr/bin/env python3
# AlphaGenome TF ChIP-seq predictions (astrocyte CTCF and EZH2 tracks) for each variant:
# REF vs ALT signal (ALT aligned to REF), bedGraph tracks, peaks near the variant and a summary CSV.
# Called by 07_run_alphagenome.sh; helpers in ag_common.py (ALPHAGENOME_COMMON_DIR).
import argparse, os, sys, csv, math
import numpy as np
from typing import Optional, Tuple

from alphagenome.models import dna_client
from alphagenome.data import genome

# Common helpers (you said these are already implemented in ag_common.py)
from ag_common import (
    snap_len, read_variants, alt_aligned_to_ref, delta_from_aligned,
    write_bedgraph, variant_class, compute_gap_mass, localize_delta_stats,
    prominence_and_bg
)

TF1={"label":"ENCODE_Astrocyte_CTCF","curie":"CL:0000127","assay_title":"TF ChIP-seq","tf":"CTCF"}
TF2={"label":"ENCODE_Astrocyte_EZH2","curie":"CL:0000127","assay_title":"TF ChIP-seq","tf":"EZH2"}

# --------- utilities ---------

def log(msg:str):
    print(f"[chip_tf] {msg}", file=sys.stderr, flush=True)

def pick_idx(meta_df, curie, assay_title, tf=None) -> int:
    if meta_df is None or meta_df.empty:
        return 0
    m=(meta_df.get("ontology_curie","")==curie)&(meta_df.get("Assay title","")==assay_title)
    if tf and "target" in meta_df.columns:
        m = m & (meta_df["target"].astype(str).str.upper()==tf.upper())
    idxs=list(meta_df.index[m]) if "ontology_curie" in meta_df.columns else list(meta_df.index)
    return int(idxs[0]) if idxs else 0

def smooth(x,w=51):
    if w<3 or w%2==0: return x
    k=np.ones(w,float)/w
    return np.convolve(x,k,mode="same")

def find_peaks(ref_vals, start0, min_prom=0.05, min_sep_bp=150, bg_q=0.2):
    x=smooth(ref_vals,51); n=len(x); peaks=[]
    finite=np.isfinite(x); bg=np.quantile(x[finite], bg_q) if finite.any() else 0.0
    for i in range(1,n-1):
        if not (x[i]>x[i-1] and x[i]>x[i+1]): continue
        prom = x[i]-bg
        if prom < min_prom: continue
        l = i
        while l > 0 and x[l - 1] > bg:
            l -= 1

        r = i
        while r < n - 1 and x[r + 1] > bg:
            r += 1
        if (r-l+1)<min_sep_bp: continue
        ref_auc=float(np.trapezoid(x[l:r+1]))
        peaks.append({"start":start0+l,"end":start0+r+1,"summit_bp":start0+i,
                      "ref_summit":float(ref_vals[i]),"ref_auc":ref_auc,
                      "prominence":float(prom),"bg":float(bg)})
    # greedy non-overlap by summit height
    peaks.sort(key=lambda p:p["ref_summit"], reverse=True)
    kept=[]
    for p in peaks:
        if all(p["end"]<=q["start"] or p["start"]>=q["end"] for q in kept):
            kept.append(p)
    return sorted(kept, key=lambda p:p["summit_bp"])

def peak_metrics(p, ref_vals, alt_aln, start0, eps=1e-3, kappa=None):
    s=max(0,min(len(ref_vals)-1,p["summit_bp"]-start0))
    ref_s=float(ref_vals[s]); alt_s=float(alt_aln[s]) if np.isfinite(alt_aln[s]) else 0.0
    L=max(0,p["start"]-start0); R=max(L+1,min(len(ref_vals),p["end"]-start0))
    ref_auc=float(np.trapezoid(ref_vals[L:R]))
    alt_auc=float(np.trapezoid(np.nan_to_num(alt_aln[L:R], nan=0.0)))
    d_auc=alt_auc-ref_auc; d_s=alt_s-ref_s
    if kappa is None:
        pad=1000; sL=max(0,L-pad); sR=min(len(ref_vals),R+pad)
        flank=np.r_[ref_vals[sL:L], ref_vals[R:sR]]; kappa=float(np.median(flank)) if flank.size else 0.0
    rel=float(d_auc/(ref_auc+kappa+eps)); lfc_auc=float(np.log2((alt_auc+kappa+eps)/(ref_auc+kappa+eps)))
    lfc_s =float(np.log2((alt_s +kappa+eps)/(ref_s +kappa+eps)))
    w=250; L2=max(0,s-w); R2=min(len(alt_aln),s+w+1)
    alt_local=alt_aln[L2:R2]; shift=int((L2+int(np.nanargmax(alt_local)))-s) if alt_local.size else 0
    return {"ref_summit":ref_s,"alt_summit":alt_s,"delta_summit":d_s,"lfc_summit":lfc_s,
            "ref_auc":ref_auc,"alt_auc":alt_auc,"delta_auc":d_auc,"rel_delta_auc":rel,"lfc_auc":lfc_auc,
            "summit_shift_bp":shift,"bg_kappa":float(kappa)}

# ------- optional PWM scanning (best-effort) -------

def _load_pwm(pwm_path:str):
    """
    Expect a simple CSV/TSV with header A,C,G,T and columns per position, values as log-odds or weights.
    Returns np.ndarray shape (4, L) in A,C,G,T order. Raises on parse errors.
    """
    try:
        import pandas as pd
        df=pd.read_csv(pwm_path, sep=None, engine="python")
        cols=[c for c in df.columns]
        mapping={}
        for k in cols:
            kk=str(k).strip().upper()
            if kk in ("A","C","G","T"): mapping[kk]=k
        mat=np.vstack([df[mapping[b]].to_numpy(float) for b in ("A","C","G","T")]).astype(float)
        return mat
    except Exception as e:
        raise RuntimeError(f"PWM parse failed for {pwm_path}: {e}")

def _revcomp_seq(seq:str)->str:
    tr=str.maketrans("ACGTacgtNn","TGCAtgcaNn")
    return seq.translate(tr)[::-1]

def _score_pwm(seq:str, pwm:np.ndarray)->float:
    # simple sum-of-weights; if length mismatch, return nan
    L=pwm.shape[1]
    if len(seq)<L: return float("nan")
    s=0.0
    for i,ch in enumerate(seq[:L]):
        j="ACGT".find(ch.upper())
        if j<0: return float("nan")
        s+=float(pwm[j,i])
    return float(s)

def _extract_ref_alt_seq(fa, chrom:str, center_bp:int, halfwin:int,
                         pos1:int, ref:str, alt:str)->Tuple[str,str]:
    """
    Extract REF sequence around center; then build a naive ALT by applying the variant
    in REF coordinates within the same window (best-effort for small indels).
    """
    start=center_bp-halfwin
    if start<0: start=0
    end = center_bp+halfwin+1
    ref_seq=str(fa[chrom][start:end]).upper()
    # apply variant if it intersects window
    v0=pos1-1
    if v0>=start and v0<=end:
        i=v0-start
        # replace ref segment with alt (best-effort; ignores downstream shifts)
        return ref_seq, (ref_seq[:i]+alt+ref_seq[i+len(ref):]).upper()
    return ref_seq, ref_seq

def _best_pwm_delta_around_peak(fasta_path:str, pwm_path:str, chrom:str, summit_bp:int,
                                pos1:int, ref:str, alt:str, flank:int=25) -> Tuple[Optional[int], Optional[str], Optional[float], Optional[float], Optional[float]]:
    """
    Returns: motif_center_bp, strand, pwm_ref, pwm_alt, pwm_delta
    """
    try:
        from pyfaidx import Fasta
        pwm=_load_pwm(pwm_path)
        fa=Fasta(fasta_path, as_raw=True, sequence_always_upper=True)
        # scan small window +/- flank around summit; pick best absolute delta
        best=None
        center=None
        strand=None
        best_ref=best_alt=None
        for c in range(summit_bp-flank, summit_bp+flank+1):
            ref_seq, alt_seq = _extract_ref_alt_seq(fa, chrom, c, pwm.shape[1]//2, pos1, ref, alt)
            if len(ref_seq)<pwm.shape[1] or len(alt_seq)<pwm.shape[1]:
                continue
            f_ref=_score_pwm(ref_seq, pwm); r_ref=_score_pwm(_revcomp_seq(ref_seq), pwm)
            f_alt=_score_pwm(alt_seq, pwm); r_alt=_score_pwm(_revcomp_seq(alt_seq), pwm)
            # best strand by absolute score (ref)
            if np.isnan(f_ref) or np.isnan(r_ref) or np.isnan(f_alt) or np.isnan(r_alt): 
                continue
            if abs(f_ref)>=abs(r_ref):
                s_ref, s_alt, st = f_ref, f_alt, "+"
            else:
                s_ref, s_alt, st = r_ref, r_alt, "-"
            d=abs(s_alt - s_ref)
            if (best is None) or (d>best):
                best=d; center=c; strand=st; best_ref=s_ref; best_alt=s_alt
        if best is None:
            return None, None, None, None, None
        return int(center), strand, float(best_ref), float(best_alt), float(best_alt-best_ref)
    except Exception as e:
        log(f"motif scan skipped ({e})")
        return None, None, None, None, None

# --------- processing ---------

def process_track(model, org, interval, variant, sel, out_dir,
                  S, P, write_bed, do_peaks, min_prom, min_sep_bp,
                  local_kb, peak_max_dist_kb, fasta_path, pwm_path):
    out=model.predict_variant(interval=interval, variant=variant,
                              requested_outputs=[dna_client.OutputType.CHIP_TF],
                              ontology_terms=[sel["curie"]], organism=org)
    tref,talt=out.reference.chip_tf, out.alternate.chip_tf
    idx=pick_idx(tref.metadata, sel["curie"], sel["assay_title"], sel.get("tf"))
    ref_vals=np.asarray(tref.values[:,idx],float)
    alt_raw =np.asarray(talt.values[:,idx],float)

    alt_aln =alt_aligned_to_ref(ref_vals, alt_raw, interval.start, variant.position, variant.reference_bases, variant.alternate_bases)
    D=delta_from_aligned(ref_vals, alt_aln)

    eps=1e-3
    sum_ref=float(np.nansum(ref_vals)); sum_alt=float(np.nansum(alt_aln))
    lfc=float(np.log2((sum_alt+eps)/(sum_ref+eps)))
    d_sum=float(np.nansum(D)); d_abs=float(np.nansum(np.abs(D)))
    i=max(0,min(variant.position-interval.start-1,len(D)-1)); L=local_kb*1000
    local=float(np.nansum(D[max(0,i-L):min(len(D),i+L+1)]))
    mx=float(np.nanmax(D)); mn=float(np.nanmean(D))

    # Localization (radius = --peak-max-dist-kb)
    radius_bp=peak_max_dist_kb*1000
    loc=localize_delta_stats(D, interval.start, variant.position, radius_bp, tau_mode="auto", tau_abs=0.0)

    # Variant/indel descriptors
    vclass, indel_len = variant_class(variant.reference_bases, variant.alternate_bases)
    gap = compute_gap_mass(ref_vals, interval.start, variant.position, variant.reference_bases, variant.alternate_bases)

    # Peak processing
    max_abs_lfc=0.0; sum_abs_auc=0.0; n_gain=0; n_loss=0
    top_id=""; top_summit_bp=""; top_shift=0
    top_rel_auc=0.0; top_prom=0.0; top_dist_bp=0
    motif_center=None; motif_ref=None; motif_alt=None; motif_delta=None; motif_strand=None; motif_dist=None; motif_overlap=None

    if do_peaks:
        peaks=find_peaks(ref_vals, interval.start, min_prom, min_sep_bp)
        if peaks:
            vpos=variant.position
            peaks=[p for p in peaks if abs(p["summit_bp"]-vpos)<=radius_bp]
            for p in peaks:
                m=peak_metrics(p, ref_vals, alt_aln, interval.start)
                # background/prominence at summit
                prom, bg = prominence_and_bg(ref_vals, p["summit_bp"]-interval.start)
                # gains/losses measured by crossing a minimal floor
                floor=max(1e-3, np.median(ref_vals))
                if m["ref_auc"]<floor and m["alt_auc"]>=floor: n_gain+=1
                if m["ref_auc"]>=floor and m["alt_auc"]<floor: n_loss+=1
                sum_abs_auc+=abs(m["delta_auc"])

                # track top by |lfc_auc|
                if abs(m["lfc_auc"])>max_abs_lfc:
                    max_abs_lfc=abs(m["lfc_auc"])
                    top_id=f"{sel['label']}:{p['start']}-{p['end']}"
                    top_summit_bp=f"{p['summit_bp']}"
                    top_shift=m["summit_shift_bp"]
                    top_rel_auc=float(m["delta_auc"]/(m["ref_auc"]+m["bg_kappa"]+eps))
                    top_prom=float(prom if np.isfinite(prom) else (p.get("prominence",0.0)))
                    top_dist_bp=int(p["summit_bp"]-vpos)

                # per-peak output
                kept_within = abs(p["summit_bp"]-vpos)<=radius_bp
                delta_sign = 1 if m["delta_auc"]>0 else (-1 if m["delta_auc"]<0 else 0)
                peak_center = (p["start"]+p["end"])//2
                P.writerow([
                    interval.chromosome, variant.position, variant.reference_bases, variant.alternate_bases,
                    sel["label"], sel["assay_title"], sel["curie"], sel.get("tf",""),
                    p["start"], p["end"], p["summit_bp"], peak_center,
                    m["ref_summit"], m["alt_summit"], m["delta_summit"], m["lfc_summit"],
                    m["ref_auc"], m["alt_auc"], m["delta_auc"], m["rel_delta_auc"], m["lfc_auc"],
                    m["summit_shift_bp"], float(abs(m["delta_auc"])/(m["ref_auc"]+m["bg_kappa"]+eps)),  # priority_bps (kept for compat) -> use rel magnitude
                    # new per-peak fields
                    int(p["summit_bp"]-vpos),                          # dist_to_variant_bp
                    float(prom), float(bg), int(delta_sign), bool(kept_within), int(idx),
                    "", "", "", "", "", "", False  # motif placeholders per row; top motif filled in summary only
                ])

            # Optional motif scoring around **top** summit only (keeps runtime low)
            if pwm_path and fasta_path and top_summit_bp:
                c_bp=int(top_summit_bp)
                mc, st, s_ref, s_alt, s_delta = _best_pwm_delta_around_peak(
                    fasta_path, pwm_path, interval.chromosome, c_bp,
                    variant.position, variant.reference_bases, variant.alternate_bases, flank=25
                )
                if mc is not None:
                    motif_center=mc; motif_strand=st
                    motif_ref=s_ref; motif_alt=s_alt; motif_delta=s_delta
                    motif_dist=abs(c_bp-mc); motif_overlap=(motif_dist<=25)

    # Summary row
    S.writerow([
        interval.chromosome, variant.position, variant.reference_bases, variant.alternate_bases,
        sel["label"], sel["assay_title"], sel["curie"], "",
        # window-free + legacy metrics
        sum_ref, sum_alt, lfc, d_sum, d_abs, local, mx, mn,
        # peak-based overview
        max_abs_lfc, sum_abs_auc, n_gain, n_loss, top_id, top_summit_bp, top_shift,
        # new localization/indel/radius additions
        peak_max_dist_kb, loc["max_abs_delta_bp"], loc["max_abs_delta"], loc["dist_bp_from_variant"],
        loc["com_bp"], loc["sum_abs_delta_radius"], loc["sum_delta_radius"],
        vclass, indel_len, gap, top_dist_bp, top_rel_auc, top_prom, int(idx),
        # motif summary (if any)
        motif_center if motif_center is not None else "",
        motif_ref    if motif_ref    is not None else "",
        motif_alt    if motif_alt    is not None else "",
        motif_delta  if motif_delta  is not None else "",
        motif_strand if motif_strand is not None else "",
        motif_dist   if motif_dist   is not None else "",
        motif_overlap if motif_overlap is not None else ""
    ])

    if write_bed:
        base=f"{interval.chromosome}_{variant.position}_{variant.reference_bases}_to_{variant.alternate_bases}__{sel['label']}".replace(" ","_")
        write_bedgraph(os.path.join(out_dir, base+".REF.bedGraph"),        interval.chromosome, interval.start, ref_vals)
        write_bedgraph(os.path.join(out_dir, base+".ALT_RAW.bedGraph"),    interval.chromosome, interval.start, alt_raw)
        write_bedgraph(os.path.join(out_dir, base+".ALT_ALIGNED.bedGraph"),interval.chromosome, interval.start, alt_aln)
        write_bedgraph(os.path.join(out_dir, base+".DELTA.bedGraph"),      interval.chromosome, interval.start, D)

def main():
    ap=argparse.ArgumentParser(description="ChIP-TF two-track batch (CTCF, EZH2) with ALT→REF alignment, localized summaries, and optional motif deltas.")
    ap.add_argument("--api-key-file", required=True)
    ap.add_argument("--organism", default="human", choices=["human","mouse"])
    ap.add_argument("--variants", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--csv-summary", required=True)
    ap.add_argument("--csv-peaks1", required=True)
    ap.add_argument("--csv-peaks2", required=True)

    ap.add_argument("--window-bp", type=int, default=1048576)
    ap.add_argument("--write-bedgraph", action="store_true")

    ap.add_argument("--peaks", action="store_true")
    ap.add_argument("--peak-min-prom", type=float, default=0.05)
    ap.add_argument("--peak-min-sep-bp", type=int, default=150)
    ap.add_argument("--peak-max-dist-kb", type=int, default=250)
    ap.add_argument("--local-kb", type=int, default=1)

    # optional motif args
    ap.add_argument("--motif-ctcf", default="", help="Path to CTCF PWM (CSV/TSV with A,C,GI,T columns).")
    ap.add_argument("--fasta", default="", help="Reference FASTA (pyfaidx). Required for motif scoring.")

    args=ap.parse_args()

    # client init
    try:
        api_key=open(args.api_key_file).read().strip()
        org=dna_client.Organism.HOMO_SAPIENS if args.organism=="human" else dna_client.Organism.MUS_MUSCULUS
        model=dna_client.create(api_key)
    except Exception as e:
        log(f"client init failed: {e}")
        sys.exit(2)

    # IO
    try:
        win=snap_len(args.window_bp); half=win//2
        variants=read_variants(args.variants)
        os.makedirs(args.out_dir, exist_ok=True)
    except Exception as e:
        log(f"setup error: {e}")
        sys.exit(2)

    # Summary header (extended)
    sum_new=not os.path.exists(args.csv_summary)
    S=csv.writer(open(args.csv_summary,"a",newline=""))
    if sum_new:
        S.writerow([
            "chrom","pos","ref","alt","track_label","assay_title","ontology_curie","strand",
            "sum_ref","sum_alt","lfc_log1p","delta_sum","delta_abs_sum","local_kb_delta_sum","max_delta","mean_delta",
            "max_abs_log2fc_peak","sum_abs_auc_delta","n_peaks_gained","n_peaks_lost","top_peak_id","top_peak_summit_bp","top_peak_shift_bp",
            # new:
            "effect_radius_kb","max_abs_delta_bp","max_abs_delta","dist_bp_from_variant",
            "com_bp","sum_abs_delta_radius","sum_delta_radius",
            "variant_class","indel_len_bp","gap_mass","top_peak_dist_bp","top_peak_rel_delta_auc","top_peak_prominence","selector_idx",
            # motif summary:
            "motif_center_bp","motif_pwm_ref","motif_pwm_alt","motif_pwm_delta","motif_strand","dist_summit_to_motif_bp","motif_overlaps_summit"
        ])

    # Per-peak header (extended)
    pk1_new=not os.path.exists(args.csv_peaks1); P1=csv.writer(open(args.csv_peaks1,"a",newline=""))
    if pk1_new:
        P1.writerow([
            "chrom","pos","ref","alt","track_label","assay_title","ontology_curie","tf",
            "peak_start","peak_end","peak_summit_bp","peak_center_bp",
            "ref_summit","alt_summit","delta_summit","lfc_summit",
            "ref_auc","alt_auc","delta_auc","rel_delta_auc","lfc_auc",
            "summit_shift_bp","priority_bps",
            # new per-peak:
            "dist_to_variant_bp","prominence","ref_background","delta_sign","kept_within_radius","selector_idx",
            # motif cols (per-peak kept empty; we summarize motif at top peak in summary)
            "motif_center_bp","motif_pwm_ref","motif_pwm_alt","motif_pwm_delta","motif_strand","dist_summit_to_motif_bp","motif_overlaps_summit"
        ])
    pk2_new=not os.path.exists(args.csv_peaks2); P2=csv.writer(open(args.csv_peaks2,"a",newline=""))
    if pk2_new:
        P2.writerow([
            "chrom","pos","ref","alt","track_label","assay_title","ontology_curie","tf",
            "peak_start","peak_end","peak_summit_bp","peak_center_bp",
            "ref_summit","alt_summit","delta_summit","lfc_summit",
            "ref_auc","alt_auc","delta_auc","rel_delta_auc","lfc_auc",
            "summit_shift_bp","priority_bps",
            "dist_to_variant_bp","prominence","ref_background","delta_sign","kept_within_radius","selector_idx",
            "motif_center_bp","motif_pwm_ref","motif_pwm_alt","motif_pwm_delta","motif_strand","dist_summit_to_motif_bp","motif_overlaps_summit"
        ])

    # Loop variants
    for v in variants:
        chrom,pos1,ref,alt=v["chrom"],v["pos"],v["ref"],v["alt"]
        start0=max(0,pos1-1-half); interval=genome.Interval(chromosome=chrom,start=start0,end=start0+win)
        variant=genome.Variant(chromosome=chrom,position=pos1,reference_bases=ref,alternate_bases=alt)

        # CTCF
        process_track(model, org, interval, variant, TF1, args.out_dir, S, P1,
                      args.write_bedgraph, args.peaks, args.peak_min_prom, args.peak_min_sep_bp,
                      args.local_kb, args.peak_max_dist_kb, args.fasta, args.motif_ctcf)
        # EZH2
        process_track(model, org, interval, variant, TF2, args.out_dir, S, P2,
                      args.write_bedgraph, args.peaks, args.peak_min_prom, args.peak_min_sep_bp,
                      args.local_kb, args.peak_max_dist_kb, "", "")

if __name__=="__main__":
    try:
        main()
    except Exception as e:
        print(f"[chip_tf] FATAL: {e}", file=sys.stderr); sys.exit(1)
