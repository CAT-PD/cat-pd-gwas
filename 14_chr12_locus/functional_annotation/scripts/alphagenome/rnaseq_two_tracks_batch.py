#!/usr/bin/env python3
"""
RNA two-track batch runner (GTEx caudate polyA; ENCODE astrocyte total RNA).

- ALT→REF realignment; Δ computed from aligned ALT (indel-safe).
- Adds --effect-max-dist-kb to bound localized analyses near the variant.
- Detects RNA "events" on the Δ track as local maxima on smoothed |Δ|.
- Writes incremental per-variant TSVs (existing) and optional per-event TSVs.

Exit codes:
  0 on success; nonzero with descriptive stderr on failure.
"""
import argparse, os, sys, csv, math
import numpy as np
from alphagenome.models import dna_client
from alphagenome.data import genome
from ag_common import (
    snap_len, read_variants, alt_aligned_to_ref, delta_from_aligned,
    write_bedgraph, ensure_tsv
)

# Hard-coded selections
GTEX = {
    "label": "GTEx_Caudate_polyA",
    "curie": "UBERON:0001873",
    "assay_title": "polyA plus RNA-seq",
    "strand_pref": ".",
}
ENC = {
    "label": "ENCODE_Astrocyte_total",
    "curie": "CL:0000127",
    "assay_title": "total RNA-seq",
}  # strands +/-

# ----------------------- helpers -----------------------

def log(msg: str):
    print(f"[rnaseq] {msg}", file=sys.stderr, flush=True)

def pick_idx(meta_df, curie, assay_title, strand_pref=None):
    """
    Choose metadata column by ontology + assay; respect strand when available.
    Returns (idx or None, strand_string or "").
    """
    if meta_df is None or meta_df.empty:
        return 0, ""
    m = (meta_df.get("ontology_curie", "") == curie) & (meta_df.get("Assay title", "") == assay_title)
    sub = list(meta_df.index[m]) if "ontology_curie" in meta_df.columns else list(meta_df.index)
    if not sub:
        # Fallback: first column
        return 0, str(meta_df.iloc[0].get("strand", ""))
    if strand_pref in {"+", "-", "."} and "strand" in meta_df.columns:
        for i in sub:
            if str(meta_df.loc[i, "strand"]) == strand_pref:
                return int(i), str(meta_df.loc[i, "strand"])
    i = int(sub[0])
    return i, str(meta_df.loc[i].get("strand", ""))

def smooth_1d(x: np.ndarray, w: int = 51) -> np.ndarray:
    if w < 3 or w % 2 == 0:
        return x
    k = np.ones(w, float) / w
    return np.convolve(x, k, mode="same")

def find_rna_events_from_delta(delta_vals: np.ndarray, start0: int,
                               min_prom: float = 0.02,
                               min_sep_bp: int = 150,
                               bg_q: float = 0.2):
    """
    Event caller for RNA based on smoothed |Δ| (captures up/down equally).
    Returns list of dicts with {start,end,summit_bp,sign_at_summit}.
    """
    x_raw = np.asarray(delta_vals, float)
    x_abs = np.abs(x_raw)
    x = smooth_1d(x_abs, 51)
    n = len(x)
    finite = np.isfinite(x)
    bg = np.quantile(x[finite], bg_q) if finite.any() else 0.0
    peaks = []
    for i in range(1, n - 1):
        if not (x[i] > x[i - 1] and x[i] > x[i + 1]):
            continue
        if (x[i] - bg) < min_prom:
            continue
        # expand to where smoothed |Δ| > bg
        l = i
        while l > 0 and x[l - 1] > bg:
            l -= 1
        r = i
        while r < n - 1 and x[r + 1] > bg:
            r += 1
        if (r - l + 1) < min_sep_bp:
            continue
        sign = float(np.sign(x_raw[i])) if np.isfinite(x_raw[i]) else 0.0
        peaks.append({
            "start": start0 + l,
            "end": start0 + r + 1,
            "summit_bp": start0 + i,
            "sign": sign
        })
    # greedy non-overlap keep (by height)
    peaks.sort(key=lambda p: x[p["summit_bp"] - start0], reverse=True)
    kept = []
    for p in peaks:
        if all(p["end"] <= q["start"] or p["start"] >= q["end"] for q in kept):
            kept.append(p)
    return sorted(kept, key=lambda p: p["summit_bp"])

def event_metrics(event, ref_vals, alt_aln, delta_vals, start0, eps=1e-3, kappa=None):
    """
    Summarize an event using summit and AUC in its local support.
    """
    s = max(0, min(len(ref_vals) - 1, event["summit_bp"] - start0))
    ref_s = float(ref_vals[s])
    alt_s = float(alt_aln[s]) if np.isfinite(alt_aln[s]) else 0.0
    d_s = float(alt_s - ref_s)
    # window bounds
    L = max(0, event["start"] - start0)
    R = max(L + 1, min(len(ref_vals), event["end"] - start0))
    ref_auc = float(np.trapezoid(ref_vals[L:R]))
    alt_auc = float(np.trapezoid(np.nan_to_num(alt_aln[L:R], nan=0.0)))
    d_auc = float(alt_auc - ref_auc)
    if kappa is None:
        pad = 1000
        sL = max(0, L - pad)
        sR = min(len(ref_vals), R + pad)
        flank = np.r_[ref_vals[sL:L], ref_vals[R:sR]]
        kappa = float(np.median(flank)) if flank.size else 0.0
    lfc_s = float(np.log2((alt_s + kappa + eps) / (ref_s + kappa + eps)))
    lfc_auc = float(np.log2((alt_auc + kappa + eps) / (ref_auc + kappa + eps)))
    # summit shift relative to the max of ALT in a local ±250bp window
    w = 250
    L2 = max(0, s - w)
    R2 = min(len(alt_aln), s + w + 1)
    alt_local = alt_aln[L2:R2]
    shift = int((L2 + int(np.nanargmax(alt_local))) - s) if alt_local.size else 0
    return {
        "ref_summit": ref_s, "alt_summit": alt_s, "delta_summit": d_s, "lfc_summit": lfc_s,
        "ref_auc": ref_auc, "alt_auc": alt_auc, "delta_auc": d_auc, "lfc_auc": lfc_auc,
        "summit_shift_bp": shift
    }

def localized_stats(delta_vals: np.ndarray, start0: int, vpos: int, radius_bp: int,
                    tau_mode: str = "auto", tau_abs: float = 0.0):
    """
    Compute location/scale stats for |Δ| within ±radius_bp of vpos.
    Returns dict with coordinates and scale measures.
    """
    n = len(delta_vals)
    i_center = vpos - start0
    L = max(0, i_center - radius_bp)
    R = min(n, i_center + radius_bp + 1)
    if L >= R:
        return {
            "valid_start0": start0, "valid_end0": start0 + n,
            "max_abs_delta_bp": vpos, "max_abs_delta": 0.0, "dist_bp_from_variant": 0,
            "com_bp": float(vpos), "span_bp_above_tau": 0,
            "tau_abs_delta": float(tau_abs), "tau_mode": "empty",
            "sum_abs_delta_radius": 0.0, "sum_delta_radius": 0.0
        }
    seg = delta_vals[L:R]
    pos = np.arange(L, R) + start0
    abs_seg = np.abs(seg)
    # max |Δ|
    j = int(np.nanargmax(abs_seg)) if np.isfinite(abs_seg).any() else 0
    max_abs = float(abs_seg[j]) if abs_seg.size else 0.0
    max_bp = int(pos[j]) if abs_seg.size else int(vpos)
    dist = int(max_bp - vpos)
    # COM of |Δ|
    w = np.nan_to_num(abs_seg, nan=0.0)
    denom = float(w.sum())
    com_bp = float((pos * w).sum() / denom) if denom > 0 else float(vpos)
    # tau threshold
    if tau_mode == "auto":
        finite = np.isfinite(abs_seg)
        if finite.any():
            med = float(np.median(abs_seg[finite]))
            sd = float(np.sqrt(np.nanmean((abs_seg[finite] - med) ** 2)))
            tau = med + sd
        else:
            tau = 0.0
        tmode = "auto"
    else:
        tau = float(tau_abs)
        tmode = "fixed"
    above = abs_seg >= tau
    # longest contiguous span above tau
    span = 0
    cur = 0
    for ok in above:
        if ok:
            cur += 1
            span = max(span, cur)
        else:
            cur = 0
    # sums
    sum_abs = float(np.nansum(abs_seg))
    sum_signed = float(np.nansum(seg))
    return {
        "valid_start0": start0, "valid_end0": start0 + n,
        "max_abs_delta_bp": int(max_bp), "max_abs_delta": max_abs, "dist_bp_from_variant": int(dist),
        "com_bp": float(com_bp), "span_bp_above_tau": int(span),
        "tau_abs_delta": float(tau), "tau_mode": tmode,
        "sum_abs_delta_radius": sum_abs, "sum_delta_radius": sum_signed
    }

# ----------------------- main work -----------------------

def process_track(model, org, interval, variant, sel, strand_list, out_dir,
                  sum_writer, events_writer, write_flag,
                  effect_max_dist_kb, event_min_prom, event_min_sep_bp, tau_mode, tau_abs):
    out = model.predict_variant(
        interval=interval, variant=variant,
        requested_outputs=[dna_client.OutputType.RNA_SEQ],
        ontology_terms=[sel["curie"]], organism=org
    )
    tref, talt = out.reference.rna_seq, out.alternate.rna_seq

    for sp in strand_list:
        idx, chosen_strand = pick_idx(tref.metadata, sel["curie"], sel["assay_title"], sp)
        if idx is None:
            log(f"no track for {sel['label']} strand={sp}; skipping.")
            continue
        log(f"select {sel['label']} idx={idx} strand={chosen_strand or sp}")

        ref_vals = np.asarray(tref.values[:, idx], float)
        alt_raw  = np.asarray(talt.values[:, idx], float)
        alt_aln  = alt_aligned_to_ref(ref_vals, alt_raw, interval.start, variant.position, variant.reference_bases, variant.alternate_bases)
        D        = delta_from_aligned(ref_vals, alt_aln)

        # Whole-window aggregates (back-compat)
        eps = 1e-3
        sum_ref = float(np.nansum(ref_vals))
        sum_alt = float(np.nansum(alt_aln))
        lfc     = float(np.log2((sum_alt + eps) / (sum_ref + eps)))
        delta_sum = float(np.nansum(D))
        delta_abs_sum = float(np.nansum(np.abs(D)))
        i0 = max(0, min(variant.position - interval.start - 1, len(D) - 1))
        local1kb = float(np.nansum(D[max(0, i0 - 1000):min(len(D), i0 + 1001)]))
        mx = float(np.nanmax(D))
        mn = float(np.nanmean(D))

        # Localized stats near the variant (answers where/how big)
        radius_bp = int(effect_max_dist_kb * 1000)
        loc = localized_stats(D, interval.start, variant.position, radius_bp, tau_mode=tau_mode, tau_abs=tau_abs)

        # RNA "events" on Δ
        events = find_rna_events_from_delta(D, interval.start, min_prom=event_min_prom, min_sep_bp=event_min_sep_bp)
        # Filter by distance to variant
        if events:
            lim = radius_bp
            vpos = variant.position
            events = [e for e in events if abs(e["summit_bp"] - vpos) <= lim]

        # Write per-event rows if requested
        if events_writer is not None and events:
            for e in events:
                m = event_metrics(e, ref_vals, alt_aln, D, interval.start)
                events_writer.writerow([
                    interval.chromosome, variant.position, variant.reference_bases, variant.alternate_bases,
                    sel["label"], sel["assay_title"], sel["curie"], chosen_strand or sp,
                    e["start"], e["end"], e["summit_bp"],
                    m["ref_summit"], m["alt_summit"], m["delta_summit"], m["lfc_summit"],
                    m["ref_auc"], m["alt_auc"], m["delta_auc"], m["lfc_auc"],
                    m["summit_shift_bp"], int(np.sign(m["delta_summit"]) if m["delta_summit"] != 0 else e["sign"])
                ])

        # Per-variant summary (existing + new localization fields)
        sum_writer.writerow([
            interval.chromosome, variant.position, variant.reference_bases, variant.alternate_bases,
            sel["label"], sel["assay_title"], sel["curie"], chosen_strand or sp,
            interval.start, interval.end,
            sum_ref, sum_alt, lfc, delta_sum, delta_abs_sum, local1kb, mx, mn,
            # new fields
            loc["valid_start0"], loc["valid_end0"], effect_max_dist_kb,
            loc["max_abs_delta_bp"], loc["max_abs_delta"], loc["dist_bp_from_variant"],
            loc["com_bp"], loc["span_bp_above_tau"], loc["tau_abs_delta"], loc["tau_mode"],
            loc["sum_abs_delta_radius"], loc["sum_delta_radius"],
            # event summaries
            (max((abs(event_metrics(e, ref_vals, alt_aln, D, interval.start)["lfc_auc"]) for e in events), default=0.0)),
            sum(1 for e in events if e["sign"] >= 0),
            sum(1 for e in events if e["sign"] < 0),
            idx, (chosen_strand or sp)
        ])

        if write_flag:
            base = f"{interval.chromosome}_{variant.position}_{variant.reference_bases}_to_{variant.alternate_bases}__{sel['label']}"
            base = base.replace(" ", "_").replace("/", "_")
            write_bedgraph(os.path.join(out_dir, base + ".REF.bedGraph"),         interval.chromosome, interval.start, ref_vals)
            write_bedgraph(os.path.join(out_dir, base + ".ALT_RAW.bedGraph"),     interval.chromosome, interval.start, alt_raw)
            write_bedgraph(os.path.join(out_dir, base + ".ALT_ALIGNED.bedGraph"), interval.chromosome, interval.start, alt_aln)
            write_bedgraph(os.path.join(out_dir, base + ".DELTA.bedGraph"),       interval.chromosome, interval.start, D)

def main():
    ap = argparse.ArgumentParser(
        description="GTEx/ENCODE RNA; ALT realigned; Δ from aligned ALT; localized effects near variant; optional event TSVs."
    )
    ap.add_argument("--api-key-file", required=True)
    ap.add_argument("--organism", default="human", choices=["human", "mouse"])
    ap.add_argument("--variants", required=True)
    ap.add_argument("--out-dir", required=True)

    ap.add_argument("--tsv-gtex", required=True)
    ap.add_argument("--tsv-encode", required=True)
    ap.add_argument("--encode-strand", default="+", choices=["+", "-", "both"])

    ap.add_argument("--window-bp", type=int, default=1048576)
    ap.add_argument("--write-bedgraph", action="store_true")

    # NEW: localized analysis & event detection
    ap.add_argument("--effect-max-dist-kb", type=int, default=250,
                    help="Only consider Δ events and localization stats within ±KB of the variant.")
    ap.add_argument("--event-min-prom", type=float, default=0.02,
                    help="Minimum prominence on smoothed |Δ| to keep an RNA event.")
    ap.add_argument("--event-min-sep-bp", type=int, default=150,
                    help="Minimum separation (bp) between RNA events.")
    ap.add_argument("--tsv-events-gtex", default="", help="Optional per-event TSV for GTEx track.")
    ap.add_argument("--tsv-events-encode", default="", help="Optional per-event TSV for ENCODE track.")
    ap.add_argument("--tau-mode", default="auto", choices=["auto", "fixed"],
                    help="Threshold mode for span computations in summary.")
    ap.add_argument("--tau-abs-delta", type=float, default=0.0,
                    help="Absolute |Δ| threshold when --tau-mode=fixed.")

    args = ap.parse_args()

    try:
        api_key = open(args.api_key_file).read().strip()
    except Exception as e:
        log(f"failed to read --api-key-file: {e}")
        sys.exit(2)

    try:
        org = dna_client.Organism.HOMO_SAPIENS if args.organism == "human" else dna_client.Organism.MUS_MUSCULUS
        model = dna_client.create(api_key)
    except Exception as e:
        log(f"AlphaGenome client init failed: {e}")
        sys.exit(2)

    try:
        win = snap_len(args.window_bp)
        half = win // 2
        variants = read_variants(args.variants)
        os.makedirs(args.out_dir, exist_ok=True)
    except Exception as e:
        log(f"input/setup error: {e}")
        sys.exit(2)

    # Per-variant summary (keep original header + append new columns)
    sum_header = [
        "chrom","pos","ref","alt","track_label","assay_title","ontology_curie","strand",
        "win_start0","win_end0","sum_ref","sum_alt","lfc_log1p","delta_sum","delta_abs_sum",
        "local1kb_delta_sum","max_delta","mean_delta",
        # new localization fields:
        "valid_start0","valid_end0","effect_radius_kb",
        "max_abs_delta_bp","max_abs_delta","dist_bp_from_variant",
        "com_bp","span_bp_above_tau","tau_abs_delta","tau_mode",
        "sum_abs_delta_radius","sum_delta_radius",
        "top_event_abs_lfc_auc","n_events_pos","n_events_neg",
        "track_selector_idx","strand_used"
    ]
    try:
        fg, Wg = ensure_tsv(args.tsv_gtex, sum_header)
        fe, We = ensure_tsv(args.tsv_encode, sum_header)
    except Exception as e:
        log(f"failed to open summary TSVs: {e}")
        sys.exit(2)

    # Optional per-event TSVs
    ev_header = [
        "chrom","pos","ref","alt","track_label","assay_title","ontology_curie","strand",
        "event_start","event_end","event_summit_bp",
        "ref_at_summit","alt_aligned_at_summit","delta_summit","lfc_summit",
        "event_auc_ref","event_auc_alt","delta_auc","lfc_auc",
        "summit_shift_bp","delta_sign"
    ]
    fge = Weg = fee = Wee = None
    try:
        if args.tsv_events_gtex:
            fge, Weg = ensure_tsv(args.tsv_events_gtex, ev_header)
        if args.tsv_events_encode:
            fee, Wee = ensure_tsv(args.tsv_events_encode, ev_header)
    except Exception as e:
        log(f"failed to open event TSVs: {e}")
        sys.exit(2)

    # Loop variants
    try:
        for v in variants:
            chrom, pos1, ref, alt = v["chrom"], v["pos"], v["ref"], v["alt"]
            start0 = max(0, pos1 - 1 - half)
            end0 = start0 + win
            interval = genome.Interval(chromosome=chrom, start=start0, end=end0)
            variant  = genome.Variant(chromosome=chrom, position=pos1, reference_bases=ref, alternate_bases=alt)

            # GTEx (strand '.')
            process_track(
                model, org, interval, variant, GTEX, [GTEX["strand_pref"]], args.out_dir,
                Wg, Weg, args.write_bedgraph,
                args.effect_max_dist_kb, args.event_min_prom, args.event_min_sep_bp,
                args.tau_mode, args.tau_abs_delta
            )
            fg.flush();  # safety on crash

            # ENCODE (+/- or both)
            strands = ["+", "-"] if args.encode_strand == "both" else [args.encode_strand]
            process_track(
                model, org, interval, variant, ENC, strands, args.out_dir,
                We, Wee, args.write_bedgraph,
                args.effect_max_dist_kb, args.event_min_prom, args.event_min_sep_bp,
                args.tau_mode, args.tau_abs_delta
            )
            fe.flush()

    except Exception as e:
        log(f"processing error: {e}")
        sys.exit(2)
    finally:
        try:
            fg.close(); fe.close()
            if fge: fge.close()
            if fee: fee.close()
        except Exception:
            pass

if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"[rnaseq] FATAL: {e}", file=sys.stderr)
        sys.exit(1)
