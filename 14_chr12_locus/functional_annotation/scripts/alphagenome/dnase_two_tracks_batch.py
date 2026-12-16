#!/usr/bin/env python3
"""
DNase two-track batch (ALT→REF aligned)

FEATURES
--------
• Peaks called on REF DNase signal
• Peaks also called on ALT DNase signal
• ALT-only peaks treated as de novo
• Identical metrics computed for REF and ALT-only peaks
• Local effect = ±500 bp around most affected bp in peak
• No variant-centered local delta metric

METRICS (per peak)
------------------
- ref_auc
- alt_auc
- delta_auc
- rel_delta_auc
- lfc_auc
- delta_summit

"""

import argparse, os, sys, csv
import numpy as np
from alphagenome.models import dna_client
from alphagenome.data import genome
from ag_common import (
    snap_len, read_variants,
    alt_aligned_to_ref, delta_from_aligned
)

# ---------------- constants ----------------
PEAK_LOCAL_HALF_BP = 500
ALT_REF_MATCH_BP = 250
EPS = 1e-3

DN1 = {"label":"ENCODE_Astrocyte_DNase","curie":"CL:0000127","assay_title":"DNase-seq"}
DN2 = {"label":"ENCODE_Putamen_DNase",  "curie":"UBERON:0001874","assay_title":"DNase-seq"}

# ---------------- logging ----------------
def log(msg):
    print(f"[DNASE] {msg}", file=sys.stderr, flush=True)

# ---------------- helpers ----------------
def pick_idx(meta_df, curie, assay_title):
    if meta_df is None or meta_df.empty:
        return 0
    if "ontology_curie" in meta_df.columns and "Assay title" in meta_df.columns:
        m = (meta_df["ontology_curie"] == curie) & (meta_df["Assay title"] == assay_title)
        idxs = list(meta_df.index[m])
        return int(idxs[0]) if idxs else 0
    return 0

def smooth(x, w=51):
    if w < 3 or w % 2 == 0:
        return x
    return np.convolve(x, np.ones(w) / w, mode="same")

def background_level(x, q=0.2):
    f = np.isfinite(x)
    return float(np.quantile(x[f], q)) if f.any() else 0.0

def find_peaks(signal, start0, min_prom, min_sep_bp):
    x = smooth(signal, 51)
    bg = background_level(x)
    n = len(x)

    peaks = []
    used = np.zeros(n, dtype=bool)

    i = 1
    while i < n - 1:
        if used[i]:
            i += 1
            continue

        if not (x[i] > x[i-1] and x[i] > x[i+1]):
            i += 1
            continue
        if x[i] - bg < min_prom:
            i += 1
            continue

        # expand to region
        l = i
        r = i
        while l > 0 and x[l-1] > bg:
            l -= 1
        while r < n-1 and x[r+1] > bg:
            r += 1

        if (r - l + 1) < min_sep_bp:
            i = r + 1
            continue

        # pick strongest summit in [l, r]
        k = l + int(np.nanargmax(x[l:r+1]))

        peaks.append({
            "start": start0 + l,
            "end":   start0 + r + 1,
            "summit_bp": start0 + k
        })

        used[l:r+1] = True
        i = r + 1

    return peaks


# ---------------- metrics ----------------
def peak_metrics(p, ref_vals, alt_vals, start0):
    s = p["summit_bp"] - start0
    ref_s = float(ref_vals[s])
    alt_s = float(alt_vals[s]) if np.isfinite(alt_vals[s]) else 0.0

    L = max(0, p["start"] - start0)
    R = min(len(ref_vals), p["end"] - start0)

    ref_auc = float(np.trapezoid(ref_vals[L:R]))
    alt_auc = float(np.trapezoid(np.nan_to_num(alt_vals[L:R], nan=0.0)))
    delta_auc = alt_auc - ref_auc

    rel_delta_auc = delta_auc / (ref_auc + EPS)
    lfc_auc = np.log2((alt_auc + EPS) / (ref_auc + EPS))

    return {
        "ref_auc": ref_auc,
        "alt_auc": alt_auc,
        "delta_auc": delta_auc,
        "rel_delta_auc": rel_delta_auc,
        "lfc_auc": lfc_auc,
        "delta_summit": alt_s - ref_s,
    }

def peak_local_1kb_delta(D, p, start0):
    L = max(0, p["start"] - start0)
    R = min(len(D), p["end"] - start0)
    seg = D[L:R]

    if not seg.size:
        return 0.0

    k = int(np.nanargmax(np.abs(seg)))
    center = L + k

    return float(np.nansum(
        D[max(0, center - PEAK_LOCAL_HALF_BP):
          min(len(D), center + PEAK_LOCAL_HALF_BP + 1)]
    ))

# ---------------- track processing ----------------
def process_track(model, org, interval, variant, sel,
                  summary_writer, peak_writer,
                  min_prom, min_sep_bp, peak_max_dist_kb):

    out = model.predict_variant(
        interval=interval,
        variant=variant,
        requested_outputs=[dna_client.OutputType.DNASE],
        ontology_terms=[sel["curie"]],
        organism=org
    )

    tref, talt = out.reference.dnase, out.alternate.dnase
    idx = pick_idx(tref.metadata, sel["curie"], sel["assay_title"])

    ref_vals = np.asarray(tref.values[:, idx], float)
    alt_raw  = np.asarray(talt.values[:, idx], float)

    alt_aln = alt_aligned_to_ref(
        ref_vals, alt_raw,
        interval.start, variant.position,
        variant.reference_bases, variant.alternate_bases
    )

    D = delta_from_aligned(ref_vals, alt_aln)
    vpos = variant.position
    radius_bp = peak_max_dist_kb * 1000

    # --- peak calling ---
    ref_peaks = find_peaks(ref_vals, interval.start, min_prom, min_sep_bp)
    alt_peaks = find_peaks(alt_aln, interval.start, min_prom, min_sep_bp)

    ref_summits = [p["summit_bp"] for p in ref_peaks]

    def matches_ref(p):
        return any(abs(p["summit_bp"] - s) <= ALT_REF_MATCH_BP for s in ref_summits)

    all_peaks = []
    for p in ref_peaks:
        p["origin"] = "REF"
        all_peaks.append(p)

    for p in alt_peaks:
        if not matches_ref(p):
            p["origin"] = "ALT_ONLY"
            all_peaks.append(p)

    top_local = 0.0
    top_id = ""

    for p in all_peaks:
        if abs(p["summit_bp"] - vpos) > radius_bp:
            continue

        m = peak_metrics(p, ref_vals, alt_aln, interval.start)
        local_1kb = peak_local_1kb_delta(D, p, interval.start)

        peak_writer.writerow([
            interval.chromosome, vpos,
            variant.reference_bases, variant.alternate_bases,
            sel["label"], sel["assay_title"], sel["curie"],
            p["origin"],
            p["start"], p["end"], p["summit_bp"],
            m["ref_auc"], m["alt_auc"],
            m["delta_summit"],
            m["delta_auc"], m["rel_delta_auc"], m["lfc_auc"],
            local_1kb
        ])

        if abs(local_1kb) > abs(top_local):
            top_local = local_1kb
            top_id = f"{p['origin']}:{p['start']}-{p['end']}"

    summary_writer.writerow([
        interval.chromosome, vpos,
        variant.reference_bases, variant.alternate_bases,
        sel["label"], sel["assay_title"], sel["curie"],
        top_id, top_local
    ])

# ---------------- main ----------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--api-key-file", required=True)
    ap.add_argument("--organism", default="human", choices=["human","mouse"])
    ap.add_argument("--variants", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--csv-summary", required=True)
    ap.add_argument("--csv-peaks1", required=True)
    ap.add_argument("--csv-peaks2", required=True)
    ap.add_argument("--window-bp", type=int, default=1048576)
    ap.add_argument("--peak-min-prom", type=float, default=0.05)
    ap.add_argument("--peak-min-sep-bp", type=int, default=150)
    ap.add_argument("--peak-max-dist-kb", type=int, default=400)
    args = ap.parse_args()

    model = dna_client.create(open(args.api_key_file).read().strip())
    org = (
        dna_client.Organism.HOMO_SAPIENS
        if args.organism == "human"
        else dna_client.Organism.MUS_MUSCULUS
    )

    win = snap_len(args.window_bp)
    half = win // 2
    variants = read_variants(args.variants)

    os.makedirs(args.out_dir, exist_ok=True)

    S = csv.writer(open(args.csv_summary, "w", newline=""))
    S.writerow([
        "chrom","pos","ref","alt","track_label","assay_title","ontology_curie",
        "top_peak_id","top_peak_local_1kb_delta_sum"
    ])

    P1 = csv.writer(open(args.csv_peaks1, "w", newline=""))
    P2 = csv.writer(open(args.csv_peaks2, "w", newline=""))

    peak_header = [
        "chrom","pos","ref","alt","track_label","assay_title","ontology_curie",
        "peak_origin",
        "peak_start","peak_end","peak_summit_bp",
        "ref_auc","alt_auc",
        "delta_summit",
        "delta_auc","rel_delta_auc","lfc_auc",
        "peak_local_1kb_delta_sum"
    ]
    P1.writerow(peak_header)
    P2.writerow(peak_header)

    for v in variants:
        start0 = max(0, v["pos"] - 1 - half)
        interval = genome.Interval(v["chrom"], start0, start0 + win)
        variant = genome.Variant(v["chrom"], v["pos"], v["ref"], v["alt"])

        process_track(model, org, interval, variant, DN1,
                      S, P1,
                      args.peak_min_prom, args.peak_min_sep_bp, args.peak_max_dist_kb)

        process_track(model, org, interval, variant, DN2,
                      S, P2,
                      args.peak_min_prom, args.peak_min_sep_bp, args.peak_max_dist_kb)

if __name__ == "__main__":
    main()
