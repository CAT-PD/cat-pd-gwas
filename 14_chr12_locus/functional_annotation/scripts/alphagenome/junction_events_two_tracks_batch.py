#!/usr/bin/env python3
# AlphaGenome splice-junction predictions (GTEx substantia nigra and putamen tracks) for each
# variant: REF vs ALT junction usage, annotated with GTF junctions, per-junction and summary tables.
# Called by 07_run_alphagenome.sh; helpers in ag_common.py (ALPHAGENOME_COMMON_DIR).
import argparse, os, sys, csv, math, json
import numpy as np
from alphagenome.models import dna_client
from alphagenome.data import genome

from ag_common import (
    snap_len, read_variants,
    alt_aligned_to_ref, delta_from_aligned,
    ensure_tsv, parse_gtf_junctions, shift_coord_to_ref, write_bed_arcs
)

# ----------------------------------------------------------------------
# Track selectors (still SN + Putamen, but now validated against metadata)
# ----------------------------------------------------------------------

SJ1 = {
    "label": "GTEx_SN_SJ",
    "curie": "UBERON:0002038",          # Substantia nigra
    "assay_title": "polyA plus RNA-seq"
}

SJ2 = {
    "label": "GTEx_Putamen_SJ",
    "curie": "UBERON:0001874",          # Putamen
    "assay_title": "polyA plus RNA-seq"
}

# ----------------------------------------------------------------------
# Logging
# ----------------------------------------------------------------------

def log(msg: str):
    print(f"[junctions] {msg}", file=sys.stderr, flush=True)

# ----------------------------------------------------------------------
# Track selection / geometry helpers
# ----------------------------------------------------------------------

def pick_idx(meta_df, curie: str, assay_title: str):
    """
    Pick the index of the splice_junctions track matching a given ontology_curie
    and assay_title.

    Returns:
        int index, or None if no matching track exists.
    """
    if meta_df is None:
        log("splice_junctions metadata is None; cannot match tissue")
        return None
    if getattr(meta_df, "empty", False):
        log("splice_junctions metadata is empty; cannot match tissue")
        return None

    try:
        cols = list(meta_df.columns)
        has_curie = "ontology_curie" in cols
        has_assay = "Assay title" in cols

        if not has_curie and not has_assay:
            # Nothing to filter on; fall back to index 0
            log("splice_junctions metadata has no ontology_curie / Assay title; using idx=0")
            return 0

        mask = np.ones(len(meta_df), dtype=bool)
        if has_curie:
            mask &= (meta_df["ontology_curie"].astype(str) == str(curie))
        if has_assay:
            mask &= (meta_df["Assay title"].astype(str) == str(assay_title))

        idxs = [int(i) for i in meta_df.index[mask]]
        if not idxs:
            log(
                "no splice_junctions track for "
                f"ontology_curie={curie}, assay_title={assay_title}; "
                "skipping SJ for this selector"
            )
            return None

        return idxs[0]
    except Exception as e:
        log(f"error selecting SJ track index: {e}; skipping SJ for this selector")
        return None

# --- BIN-AWARE utilities for SJ (coarse vectors) ---

def _bin_params(start0: int, end0: int, n_bins: int):
    if n_bins <= 0 or end0 <= start0:
        raise ValueError("invalid SJ vector geometry")
    bin_w = (end0 - start0) / float(n_bins)  # bp per bin (float)
    return bin_w

def _bp_to_bin(start0: int, end0: int, n_bins: int, bp: int):
    bin_w = _bin_params(start0, end0, n_bins)
    idx = int(math.floor((bp - start0) / bin_w))
    if idx < 0:
        idx = 0
    if idx >= n_bins:
        idx = n_bins - 1
    return idx, bin_w

def _sum_kernel_bins(arr: np.ndarray, idx: int, k_bins: int):
    n = len(arr)
    L = max(0, idx - k_bins)
    R = min(n - 1, idx + k_bins)
    return float(np.nansum(arr[L:R+1])), L, R

def _quantify_junction_bins(sig: np.ndarray, donor_bp: int, accept_bp: int,
                            start0: int, end0: int, kernel_bp: int):
    """
    Sum signal over ±kernel around donor and acceptor, but in BIN space.
    kernel_bp is converted to bin units using inferred bin width.
    """
    n = len(sig)
    if n == 0:
        return 0.0, (0, 0), (0, 0), 0.0
    iD, bin_w = _bp_to_bin(start0, end0, n, donor_bp)
    iA, _     = _bp_to_bin(start0, end0, n, accept_bp)
    k_bins = max(1, int(math.ceil(float(kernel_bp) / max(bin_w, 1e-9))))
    cD, DL, DR = _sum_kernel_bins(sig, iD, k_bins)
    cA, AL, AR = _sum_kernel_bins(sig, iA, k_bins)
    return float(cD + cA), (DL, DR), (AL, AR), bin_w

# ----------------------------------------------------------------------
# PSI / event classes
# ----------------------------------------------------------------------

def summarize_usage(junc_rows):
    from collections import defaultdict
    groups = defaultdict(list)
    for idx, r in enumerate(junc_rows):
        key = (r["donor"], r["strand"])
        groups[key].append(idx)
    psi_r = [0.0] * len(junc_rows)
    psi_a = [0.0] * len(junc_rows)
    dpsi  = [0.0] * len(junc_rows)
    eps = 1e-6
    for key, idxs in groups.items():
        ref_sum = sum(junc_rows[i]["ref_count"]     for i in idxs)
        alt_sum = sum(junc_rows[i]["alt_count_aln"] for i in idxs)
        for i in idxs:
            psi_r[i] = junc_rows[i]["ref_count"]     / (ref_sum + eps)
            psi_a[i] = junc_rows[i]["alt_count_aln"] / (alt_sum + eps)
            dpsi[i]  = psi_a[i] - psi_r[i]
    return psi_r, psi_a, dpsi

def event_class_from_counts_and_psi(ref_c: float, alt_c: float, psi_delta: float,
                                    expr_thresh: float, psi_switch_thresh: float) -> str:
    if ref_c < expr_thresh and alt_c >= expr_thresh:
        return "gain"
    if ref_c >= expr_thresh and alt_c < expr_thresh:
        return "loss"
    if abs(psi_delta) >= psi_switch_thresh:
        return "switch"
    return "no_change"

# ----------------------------------------------------------------------
# Helper: write a neutral summary row when SJ is unavailable
# ----------------------------------------------------------------------

def write_neutral_summary(interval, variant, selector, summary_writer, region_kb):
    """
    Write a summary row with neutral values (no effect) when SJ data
    are unavailable or unusable for this selector/interval.
    """
    summary_writer.writerow([
        interval.chromosome,
        variant.position,
        variant.reference_bases,
        variant.alternate_bases,
        selector["label"],
        selector["assay_title"],
        selector["curie"],
        0.0,        # max_abs_logfc
        0.0,        # sum_abs_delta
        0,          # n_gained
        0,          # n_lost
        "",         # top_junction_id
        "",         # top_junction_coords
        region_kb,  # effect_radius_kb
        0,          # top_junction_dist_bp
        0.0,        # top_psi_delta
        0.0,        # sum_abs_psi_delta_radius
    ])

# ----------------------------------------------------------------------
# Core per-variant processing
# ----------------------------------------------------------------------

def process_variant(model, org, interval, variant, selector, gtf_path, out_dir,
                    per_junc_writer, summary_writer, write_bed,
                    kernel_bp, expr_thresh, region_kb, psi_switch_thresh):

    # --- Query AlphaGenome for splice junctions ---
    try:
        out = model.predict_variant(
            interval=interval,
            variant=variant,
            requested_outputs=[dna_client.OutputType.SPLICE_JUNCTIONS],
            ontology_terms=[selector["curie"]],
            organism=org,
        )
    except Exception as e:
        log(f"AlphaGenome predict_variant failed for {selector['label']}: {e}")
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return

    tref, talt = out.reference.splice_junctions, out.alternate.splice_junctions

    # Sanity check: values present?
    if tref is None or getattr(tref, "values", None) is None:
        log(f"SJ track missing for REF ({selector['label']}); skipping")
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return
    if talt is None or getattr(talt, "values", None) is None:
        log(f"SJ track missing for ALT ({selector['label']}); skipping")
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return

    ref_mat = np.asarray(tref.values, float)
    alt_mat = np.asarray(talt.values, float)

    if ref_mat.ndim != 2:
        log(f"unexpected SJ REF shape {ref_mat.shape} for {selector['label']}; expected 2D (bins × tracks)")
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return
    if alt_mat.ndim != 2 or alt_mat.shape[0] != ref_mat.shape[0]:
        log(
            f"unexpected SJ ALT shape {alt_mat.shape} (REF {ref_mat.shape}) "
            f"for {selector['label']}; skipping"
        )
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return

    if ref_mat.shape[0] == 0:
        log(
            f"SJ prediction empty (0 bins) for interval=({interval.start},{interval.end}) "
            f"selector={selector['label']}; skipping"
        )
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return

    # --- Pick tissue index from metadata ---

    idx = pick_idx(tref.metadata, selector["curie"], selector["assay_title"])
    if idx is None:
        # No matching SJ track for this tissue/assay
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return

    if idx < 0 or idx >= ref_mat.shape[1]:
        log(
            f"SJ tissue index {idx} out of range for {selector['label']} "
            f"(num_tracks={ref_mat.shape[1]}); skipping"
        )
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return

    log(f"track={selector['label']} idx={idx}")

    ref_vals = np.asarray(ref_mat[:, idx], float)
    alt_vals = np.asarray(alt_mat[:, idx], float)
    n_bins = len(ref_vals)

    try:
        bin_w = _bin_params(interval.start, interval.end, n_bins)
    except Exception as e:
        log(
            f"invalid SJ geometry: n_bins={n_bins} "
            f"window=({interval.start},{interval.end}) selector={selector['label']} err={e}"
        )
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return

    log(f"sj_vector_bins={n_bins} bin_width_bp≈{bin_w:.2f}")

    # --- Align ALT SJ vector to REF coordinates (indel-aware) ---

    alt_aln = alt_aligned_to_ref(
        ref_vals,
        alt_vals,
        interval.start,
        variant.position,
        variant.reference_bases,
        variant.alternate_bases,
    )

    # --- Extract annotated junctions from GTF in a window around the variant ---

    flank = int(region_kb) * 1000
    vpos = variant.position
    jstart = max(interval.start, vpos - 1 - flank)
    jend   = min(interval.end,   vpos - 1 + flank)

    try:
        juncs = parse_gtf_junctions(
            gtf_path,
            interval.chromosome,
            jstart,
            jend,
            stranded=True,
        )
    except Exception as e:
        log(f"parse_gtf_junctions failed: {e}")
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return

    rows = []
    arcs_ref = []
    arcs_alt = []
    arcs_delta = []
    eps = 1e-3

    for entry in juncs:
        if len(entry) >= 6:
            donor, accept, strand, gene_id, tx_id, gene_sym = entry[0:6]
        else:
            donor, accept, strand, gene_id, tx_id = entry[0:5]
            gene_sym = ""

        ref_c, (dL1, dR1), (aL1, aR1), _ = _quantify_junction_bins(
            ref_vals, donor, accept, interval.start, interval.end, kernel_bp
        )

        # Map to REF coordinate space for ALT
        donor_aln  = shift_coord_to_ref(donor, vpos,
                                        variant.reference_bases,
                                        variant.alternate_bases)
        accept_aln = shift_coord_to_ref(accept, vpos,
                                        variant.reference_bases,
                                        variant.alternate_bases)
        alt_c, (dL2, dR2), (aL2, aR2), _ = _quantify_junction_bins(
            alt_aln, donor_aln, accept_aln, interval.start, interval.end, kernel_bp
        )

        if max(ref_c, alt_c) < expr_thresh:
            continue

        lfc   = float(np.log2((alt_c + eps) / (ref_c + eps)))
        delta = float(alt_c - ref_c)
        dabs  = abs(delta)
        dist_donor  = int(donor  - vpos)
        dist_accept = int(accept - vpos)
        intron_len  = int(abs(accept - donor))

        rows.append(
            {
                "donor": donor,
                "accept": accept,
                "strand": strand,
                "gene_id": gene_id,
                "transcript_id": tx_id,
                "gene_symbol": gene_sym,
                "ref_count": ref_c,
                "alt_count_aln": alt_c,
                "lfc": lfc,
                "delta": delta,
                "abs_delta": dabs,
                "dist_donor_bp": dist_donor,
                "dist_acceptor_bp": dist_accept,
                "intron_len_bp": intron_len,
            }
        )

        jid = f"{gene_id}|{tx_id}|{strand}|{donor}-{accept}"
        arcs_ref.append((donor, accept, f"{selector['label']}_REF|{jid}",   ref_c, strand))
        arcs_alt.append((donor, accept, f"{selector['label']}_ALT|{jid}",   alt_c, strand))
        arcs_delta.append((donor, accept, f"{selector['label']}_DELTA|{jid}", delta, strand))

    # --- If no junctions survived, still write neutral summary row ---

    if not rows:
        log(
            f"no annotated junctions above expr_thresh={expr_thresh} "
            f"for selector={selector['label']} at {interval.chromosome}:{vpos}"
        )
        write_neutral_summary(interval, variant, selector, summary_writer, region_kb)
        return

    # --- PSI and event classification ---

    psi_r, psi_a, dpsi = summarize_usage(rows)

    for r, pr, pa, pd in zip(rows, psi_r, psi_a, dpsi):
        eclass = event_class_from_counts_and_psi(
            r["ref_count"],
            r["alt_count_aln"],
            pd,
            expr_thresh,
            psi_switch_thresh,
        )
        ann = "annotated"
        jid = f"{r['gene_id']}|{r['transcript_id']}|{r['strand']}|{r['donor']}-{r['accept']}"
        per_junc_writer.writerow(
            [
                interval.chromosome,
                vpos,
                variant.reference_bases,
                variant.alternate_bases,
                selector["label"],
                selector["assay_title"],
                selector["curie"],
                r["strand"],
                r["donor"],
                r["accept"],
                jid,
                r["gene_id"],
                r["transcript_id"],
                f"{r['ref_count']:.6f}",
                f"{r['alt_count_aln']:.6f}",
                f"{r['lfc']:.6f}",
                f"{r['delta']:.6f}",
                f"{r['abs_delta']:.6f}",
                "", "", "",  # ref_usage / alt_usage / delta_usage (not used here)
                f"{pr:.6f}",
                f"{pa:.6f}",
                f"{pd:.6f}",
                r["dist_donor_bp"],
                r["dist_acceptor_bp"],
                r["intron_len_bp"],
                eclass,
                ann,
                r["gene_symbol"],
            ]
        )

    # --- Per-variant summary metrics ---

    top_by_lfc = max(rows, key=lambda x: abs(x["lfc"]))
    n_gained = sum(
        1 for r in rows if r["ref_count"] < expr_thresh and r["alt_count_aln"] >= expr_thresh
    )
    n_lost = sum(
        1 for r in rows if r["ref_count"] >= expr_thresh and r["alt_count_aln"] < expr_thresh
    )
    sum_abs = float(sum(r["abs_delta"] for r in rows))

    radius_bp = int(region_kb) * 1000

    def junc_dist_bp(r):
        return min(abs(r["dist_donor_bp"]), abs(r["dist_acceptor_bp"]))

    in_radius_dpsi = [pd for r, pd in zip(rows, dpsi) if junc_dist_bp(r) <= radius_bp]
    sum_abs_psi_delta_radius = (
        float(sum(abs(x) for x in in_radius_dpsi)) if in_radius_dpsi else 0.0
    )

    idx_top_psi = int(np.argmax([abs(x) for x in dpsi])) if dpsi else 0
    top_psi_delta = float(abs(dpsi[idx_top_psi])) if dpsi else 0.0
    top_r = rows[idx_top_psi] if rows else top_by_lfc
    top_junction_id = (
        f"{top_r['gene_id']}|{top_r['transcript_id']}|{top_r['strand']}|"
        f"{top_r['donor']}-{top_r['accept']}"
    )
    top_junction_coords = f"{top_r['donor']}-{top_r['accept']}"
    top_junction_dist_bp = int(
        min(abs(top_r["dist_donor_bp"]), abs(top_r["dist_acceptor_bp"]))
    )

    summary_writer.writerow(
        [
            interval.chromosome,
            vpos,
            variant.reference_bases,
            variant.alternate_bases,
            selector["label"],
            selector["assay_title"],
            selector["curie"],
            f"{top_by_lfc['lfc']:.6f}",
            f"{sum_abs:.6f}",
            n_gained,
            n_lost,
            top_junction_id,
            top_junction_coords,
            region_kb,
            top_junction_dist_bp,
            f"{top_psi_delta:.6f}",
            f"{sum_abs_psi_delta_radius:.6f}",
        ]
    )

    # --- Optional BED arcs ---

    if write_bed:
        base = (
            f"{interval.chromosome}_{vpos}_{variant.reference_bases}_to_"
            f"{variant.alternate_bases}__{selector['label']}"
        ).replace(" ", "_")
        os.makedirs(out_dir, exist_ok=True)
        write_bed_arcs(os.path.join(out_dir, base + ".REF.bed"),   interval.chromosome, arcs_ref)
        write_bed_arcs(os.path.join(out_dir, base + ".ALT.bed"),   interval.chromosome, arcs_alt)
        write_bed_arcs(os.path.join(out_dir, base + ".DELTA.bed"), interval.chromosome, arcs_delta)

# ----------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description="Annotated per-junction scoring (ALT→REF realigned; SJ bin-aware)."
    )
    ap.add_argument("--api-key-file", required=True)
    ap.add_argument("--organism", default="human", choices=["human", "mouse"])
    ap.add_argument("--variants", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--tsv-perjunc-sj1", required=True)
    ap.add_argument("--tsv-perjunc-sj2", required=True)
    ap.add_argument("--tsv-summary-sj1", required=True)
    ap.add_argument("--tsv-summary-sj2", required=True)
    ap.add_argument(
        "--window-bp",
        type=int,
        default=1048576,
        help="Window size in bp (snapped to supported lengths).",
    )
    ap.add_argument(
        "--kernel-bp",
        type=int,
        default=25,
        help="Half-width around donor/acceptor, in *bp*; auto-converted to bins.",
    )
    ap.add_argument(
        "--expr-thresh",
        type=float,
        default=0.01,
        help="Min per-junction count proxy to keep (after binning).",
    )
    ap.add_argument(
        "--region-kb",
        type=int,
        default=1000,
        help="Radius (kb) around variant for summary PSI aggregation.",
    )
    ap.add_argument(
        "--psi-switch-thresh",
        type=float,
        default=0.10,
        help="PSI delta threshold for classifying 'switch' events.",
    )
    ap.add_argument("--write-bed", action="store_true")
    args = ap.parse_args()

    # --- Init AlphaGenome client ---

    try:
        api_key = open(args.api_key_file).read().strip()
    except Exception as e:
        log(f"failed to read --api-key-file: {e}")
        sys.exit(2)

    try:
        org = (
            dna_client.Organism.HOMO_SAPIENS
            if args.organism == "human"
            else dna_client.Organism.MUS_MUSCULUS
        )
        model = dna_client.create(api_key)
    except Exception as e:
        log(f"AlphaGenome client init failed: {e}")
        sys.exit(2)

    # --- Prepare outputs ---

    try:
        os.makedirs(args.out_dir, exist_ok=True)
        per_header = [
            "chrom",
            "pos",
            "ref",
            "alt",
            "track_label",
            "assay_title",
            "ontology_curie",
            "strand",
            "junction_start",
            "junction_end",
            "junction_id",
            "gene_id",
            "transcript_id",
            "ref_count",
            "alt_aligned_count",
            "lfc_log1p",
            "delta",
            "abs_delta",
            "ref_usage",
            "alt_usage",
            "delta_usage",
            "psi_ref",
            "psi_alt",
            "psi_delta",
            "dist_donor_bp",
            "dist_acceptor_bp",
            "intron_len_bp",
            "event_class",
            "annotation_status",
            "gene_symbol",
        ]
        sum_header = [
            "chrom",
            "pos",
            "ref",
            "alt",
            "track_label",
            "assay_title",
            "ontology_curie",
            "max_abs_logfc",
            "sum_abs_delta",
            "n_gained",
            "n_lost",
            "top_junction_id",
            "top_junction_coords",
            "effect_radius_kb",
            "top_junction_dist_bp",
            "top_psi_delta",
            "sum_abs_psi_delta_radius",
        ]
        f1,  W1  = ensure_tsv(args.tsv_perjunc_sj1, per_header)
        f2,  W2  = ensure_tsv(args.tsv_perjunc_sj2, per_header)
        fs1, Ws1 = ensure_tsv(args.tsv_summary_sj1,  sum_header)
        fs2, Ws2 = ensure_tsv(args.tsv_summary_sj2,  sum_header)
    except Exception as e:
        log(f"failed to open output TSVs: {e}")
        sys.exit(2)

    # --- Load variants & determine window ---

    try:
        win = snap_len(args.window_bp)  # keep supported sizes
        half = win // 2
        vars_ = read_variants(args.variants)
        log(f"read {len(vars_)} variants from {args.variants}")
    except Exception as e:
        log(f"input/setup error: {e}")
        sys.exit(2)

    # --- Main loop over variants ---

    try:
        for v in vars_:
            chrom, pos1, ref, alt = v["chrom"], v["pos"], v["ref"], v["alt"]
            start0 = max(0, pos1 - 1 - half)
            end0   = start0 + win
            interval = genome.Interval(chromosome=chrom, start=start0, end=end0)
            variant  = genome.Variant(
                chromosome=chrom,
                position=pos1,
                reference_bases=ref,
                alternate_bases=alt,
            )

            process_variant(
                model,
                org,
                interval,
                variant,
                SJ1,
                args.gtf,
                args.out_dir,
                W1,
                Ws1,
                args.write_bed,
                args.kernel_bp,
                args.expr_thresh,
                args.region_kb,
                args.psi_switch_thresh,
            )
            f1.flush()
            fs1.flush()

            process_variant(
                model,
                org,
                interval,
                variant,
                SJ2,
                args.gtf,
                args.out_dir,
                W2,
                Ws2,
                args.write_bed,
                args.kernel_bp,
                args.expr_thresh,
                args.region_kb,
                args.psi_switch_thresh,
            )
            f2.flush()
            fs2.flush()

    except Exception as e:
        log(f"processing error: {e}")
        sys.exit(2)
    finally:
        try:
            f1.close()
            f2.close()
            fs1.close()
            fs2.close()
        except Exception:
            pass

if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"[junctions] FATAL: {e}", file=sys.stderr)
        sys.exit(1)
