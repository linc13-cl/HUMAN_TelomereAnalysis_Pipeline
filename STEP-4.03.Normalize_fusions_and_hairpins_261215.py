#!/usr/bin/env python3
"""
ORIGINAL: December 15, 2026
GOAL:
- to grab the key counts from "STEP-4_benchmark_kmer_vs_minimap2"
- Things like N_ONT_hairpins, N_Subtelomere reads, N_Subtelomere fusions, etc
- Also calculates statistical relevance of each sample's chromosome's fusion compared to control

INPUT:
1. DIR - /STEP-5.03.KMER_vs_MINIMAP2 - Directory containing *.kmer_vs_minimap2_comparison.tsv and *.fusion_and_split_candidates.tsv
2. DIR - STEP-5.02.Minimap2_Alignment - Directory containing all *bam alignment files (for using N50 as calculation)
3. BAM-suffix

OUTPUT:
1. TSV - {PREFIX}.overall_summary.tsv - Sample-wide coverage, hairpin %, rates per 1k reads & per Mb, Fisher's Exact (per-read) & Exact Poisson (per-Mb) p-values vs control
2. TSV - {PREFIX}.per_arm_rates.tsv   - Sample-arm pairs with exact 0-100kb read depth & Mb, arm hairpins, fusion rates, raw p-values, and BH FDR q-values vs control

Unified batch normalization of ONT pass-through hairpin QC metrics and biological
subtelomeric fusion rates (0-100 kb) across samples and chromosome arms.

Computes BOTH:
  1. Read-count normalized rates (per 1,000 clean 0-100 kb subtelomeric reads) + Fisher's Exact p-values & BH q-values
  2. Base/length normalized rates (per Mb of aligned 0-100 kb sequence) + Exact Poisson rate-ratio p-values & BH q-values, N50 & median

EXAMPLE SCRIPT:
python3 normalize_fusions_and_hairpins.py \
    -i /path/to/step4_results \
    -o /path/to/step4_results/fusion_rates \
    -b /path/to/Minimap2_bam \
    --bam-suffix ".minimap2.sorted.bam" \
    --control LNCAP-C \
    --min-split-mapq 20
"""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
import statistics
import sys
import pysam
from scipy.stats import binomtest, false_discovery_control, fisher_exact

ALL_BIO_GEOMS = {
    "sister_chromatid_head_to_head_fusion",
    "sister_chromatid_tail_to_tail_foldback",
    "head_to_head_fusion",
    "same_orientation_translocation",
    "tail_to_tail",
    "subtelomere_to_internal_break",
}

SUBTEL_LT100KB_GEOMS = {
    "sister_chromatid_head_to_head_fusion",
    "sister_chromatid_tail_to_tail_foldback",
    "head_to_head_fusion",
    "same_orientation_translocation",
    "tail_to_tail",
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Unified overall & per-arm normalization by read count (per 1k) and aligned bases (per Mb / N50) with dual p-values & BH FDR q-values."
    )
    parser.add_argument(
        "-i", "--indir", required=True, type=Path,
        help="Directory containing *.kmer_vs_minimap2_comparison.tsv and *.fusion_and_split_candidates.tsv"
    )
    parser.add_argument(
        "-o", "--out-prefix", required=True, type=Path,
        help="Output prefix (writes <prefix>.overall_summary.tsv and <prefix>.per_arm_rates.tsv)"
    )
    parser.add_argument(
        "-b", "--bam-dir", type=Path, default=None,
        help="Optional directory with sorted BAMs to compute 0-100 kb aligned N50, Mb, per-Mb rates, and Poisson p-values"
    )
    parser.add_argument(
        "--bam-suffix", type=str, default=".minimap2.sorted.bam",
        help="BAM filename suffix when --bam-dir is provided (default: .minimap2.sorted.bam)"
    )
    parser.add_argument(
        "--control", type=str, default=None,
        help="Control/baseline sample name (e.g., LNCAP-C or AI-C) for Fisher's Exact & Poisson rate-ratio p-values"
    )
    parser.add_argument(
        "--samples", nargs="*", default=None,
        help="Optional explicit list of sample names to include (default: all in --indir)"
    )
    parser.add_argument(
        "--min-split-mapq", type=int, default=20,
        help="Minimum MAPQ across all split segments to count a fusion read (default: 20)"
    )
    return parser.parse_args()


def passes_split_mapq(row: dict, min_mapq: int) -> bool:
    if min_mapq <= 0:
        return True
    raw = row.get("MM2_Split_MAPQs", "NA")
    if not raw or raw == "NA":
        return False
    try:
        return min(int(x) for x in raw.split("|")) >= min_mapq
    except ValueError:
        return False


def calc_n50(lengths: list[int]) -> int:
    if not lengths:
        return 0
    s = sorted(lengths, reverse=True)
    half = sum(s) / 2.0
    acc = 0
    for l in s:
        acc += l
        if acc >= half:
            return l
    return 0


def arm_sort_key(arm: str) -> tuple[int, str]:
    num_part = arm[:-1] if arm[-1] in ("p", "q") else arm
    end_part = arm[-1] if arm[-1] in ("p", "q") else "z"
    order = {"X": 23, "Y": 24, "M": 25}
    chrom_num = order.get(num_part, int(num_part) if num_part.isdigit() else 99)
    return (chrom_num, end_part)


def fmt_p(val: float | None) -> str:
    return f"{val:.3e}" if val is not None else "NA"


def fisher_p_raw(case_hits: int, case_total: int, ctrl_hits: int, ctrl_total: int) -> float | None:
    """Two-sided Fisher's exact test comparing per-read proportions."""
    if case_total <= 0 or ctrl_total <= 0:
        return None
    _, p = fisher_exact([
        [case_hits, max(0, case_total - case_hits)],
        [ctrl_hits, max(0, ctrl_total - ctrl_hits)],
    ], alternative="two-sided")
    return float(p)


def poisson_rate_p_raw(
    case_hits: int,
    case_mb: float | None,
    ctrl_hits: int,
    ctrl_mb: float | None,
) -> float | None:
    """Exact two-sided Poisson rate-ratio test (conditional binomial) comparing events per Mb."""
    if case_mb is None or ctrl_mb is None or case_mb <= 0 or ctrl_mb <= 0:
        return None
    total_hits = case_hits + ctrl_hits
    if total_hits == 0:
        return 1.0
    expected_prop = case_mb / (case_mb + ctrl_mb)
    return float(binomtest(case_hits, n=total_hits, p=expected_prop, alternative="two-sided").pvalue)


def bh_adjust(pvals: list[float | None]) -> list[float | None]:
    """Benjamini-Hochberg FDR correction ignoring None entries."""
    valid_idx = [i for i, p in enumerate(pvals) if p is not None]
    qvals: list[float | None] = [None] * len(pvals)
    if not valid_idx:
        return qvals
    raw_valid = [pvals[i] for i in valid_idx]
    adj = false_discovery_control(raw_valid, method="bh")
    for idx, q in zip(valid_idx, adj):
        qvals[idx] = float(q)
    return qvals


def analyze_sample(
    comp_file: Path,
    cand_file: Path,
    bam_path: Path | None,
    min_split_mapq: int,
) -> dict:
    n_subtel_20kb = 0
    n_subtel_20_100kb = 0
    n_hairpin = 0

    arm_subtel_reads: defaultdict[str, int] = defaultdict(int)
    arm_hairpins: defaultdict[str, int] = defaultdict(int)
    read_to_arm: dict[str, str] = {}

    with open(comp_file, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rid = r["readID"]
            arm = r.get("MM2_Arm", "NA")
            zone = r.get("MM2_Zone", "NA")
            verdict = r.get("Verdict", "NA")

            if verdict == "ONT_PASS_THROUGH_HAIRPIN":
                n_hairpin += 1
                if arm not in ("NA", "UNMAPPED") and not arm.endswith("_internal"):
                    arm_hairpins[arm] += 1
            elif zone in ("in_20kb_kmer_zone", "in_20kb_to_100kb_subtelomere"):
                if zone == "in_20kb_kmer_zone":
                    n_subtel_20kb += 1
                else:
                    n_subtel_20_100kb += 1
                if arm not in ("NA", "UNMAPPED") and not arm.endswith("_internal"):
                    arm_subtel_reads[arm] += 1
                    read_to_arm[rid] = arm
                else:
                    read_to_arm[rid] = "OTHER"

    n_subtel = n_subtel_20kb + n_subtel_20_100kb

    aln_lengths: list[int] = []
    arm_aln_bases: defaultdict[str, int] = defaultdict(int)
    has_bam = bool(bam_path and bam_path.exists())

    if has_bam:
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            for aln in bam:
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    continue
                arm = read_to_arm.get(aln.query_name)
                if arm is not None:
                    qlen = aln.query_alignment_length
                    aln_lengths.append(qlen)
                    if arm != "OTHER":
                        arm_aln_bases[arm] += qlen

    total_mb = (sum(aln_lengths) / 1e6) if has_bam else None
    n50_bp = calc_n50(aln_lengths) if has_bam else None
    med_bp = int(statistics.median(aln_lengths)) if (has_bam and aln_lengths) else None

    geom_counts: defaultdict[str, int] = defaultdict(int)
    arm_geom_counts: dict[str, defaultdict[str, int]] = defaultdict(lambda: defaultdict(int))
    resected_same_chrom_gt100k = 0
    arm_resected_gt100k: defaultdict[str, int] = defaultdict(int)

    if cand_file.exists():
        with open(cand_file, "r", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                geom = r.get("MM2_Split_Geometry", "NA")
                if geom not in ALL_BIO_GEOMS:
                    continue
                if not passes_split_mapq(r, min_split_mapq):
                    continue

                geom_counts[geom] += 1

                split_arms_raw = r.get("MM2_Split_Arms", "NA")
                involved_arms = {
                    a for a in split_arms_raw.split("+")
                    if a not in ("NA", "UNMAPPED") and not a.endswith("_internal")
                } if (split_arms_raw and split_arms_raw != "NA") else set()

                for a in involved_arms:
                    arm_geom_counts[a][geom] += 1

                if geom == "subtelomere_to_internal_break":
                    arms = split_arms_raw.split("+")
                    strands = r.get("MM2_Split_Strands", "").split("|")
                    chroms = [a.replace("_internal", "").rstrip("pq") for a in arms if a]
                    if len(chroms) == 2 and chroms[0] == chroms[1] and len(set(strands)) == 2:
                        resected_same_chrom_gt100k += 1
                        for a in involved_arms:
                            arm_resected_gt100k[a] += 1

    n_subtel_lt100k = sum(geom_counts[g] for g in SUBTEL_LT100KB_GEOMS)
    n_all_bio = sum(geom_counts[g] for g in ALL_BIO_GEOMS)
    n_total_sis_incl_gt100k = geom_counts["sister_chromatid_head_to_head_fusion"] + resected_same_chrom_gt100k

    return {
        "n_subtel_20kb": n_subtel_20kb,
        "n_subtel_20_100kb": n_subtel_20_100kb,
        "n_subtel": n_subtel,
        "has_bam": has_bam,
        "total_mb": total_mb,
        "n50_bp": n50_bp,
        "med_bp": med_bp,
        "n_hairpin": n_hairpin,
        "hairpin_pct": (n_hairpin / (n_subtel + n_hairpin) * 100.0) if (n_subtel + n_hairpin) else 0.0,
        "geom_counts": geom_counts,
        "resected_gt100k": resected_same_chrom_gt100k,
        "n_total_sis_incl_gt100k": n_total_sis_incl_gt100k,
        "n_subtel_lt100k": n_subtel_lt100k,
        "n_all_bio": n_all_bio,
        "arm_subtel_reads": arm_subtel_reads,
        "arm_aln_bases": arm_aln_bases,
        "arm_hairpins": arm_hairpins,
        "arm_geom_counts": arm_geom_counts,
        "arm_resected_gt100k": arm_resected_gt100k,
    }


def main():
    args = parse_args()
    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)

    comp_files = sorted(args.indir.glob("*.kmer_vs_minimap2_comparison.tsv"))
    if not comp_files:
        print(f"ERROR: No *.kmer_vs_minimap2_comparison.tsv files found in {args.indir}", file=sys.stderr)
        sys.exit(1)

    stats: dict[str, dict] = {}
    all_arms: set[str] = set()

    for comp_file in comp_files:
        sample = comp_file.name.replace(".kmer_vs_minimap2_comparison.tsv", "")
        if args.samples and sample not in args.samples:
            continue
        cand_file = args.indir / f"{sample}.fusion_and_split_candidates.tsv"
        bam_path = (args.bam_dir / f"{sample}{args.bam_suffix}") if args.bam_dir else None
        if args.bam_dir and not bam_path.exists():
            print(f"WARNING: BAM not found for {sample} at {bam_path}; Mb/N50/Poisson columns will be NA.", file=sys.stderr)

        res = analyze_sample(comp_file, cand_file, bam_path, args.min_split_mapq)
        stats[sample] = res
        all_arms.update(res["arm_subtel_reads"].keys())
        all_arms.update(res["arm_geom_counts"].keys())

    if not stats:
        print("ERROR: No matching samples found.", file=sys.stderr)
        sys.exit(1)

    ctrl = stats.get(args.control) if args.control else None
    if args.control and not ctrl:
        print(f"WARNING: Control sample '{args.control}' not found in {list(stats.keys())}", file=sys.stderr)

    # ---------------------------------------------------------
    # 1. Overall Sample Summary
    # ---------------------------------------------------------
    out_overall = Path(f"{args.out_prefix}.overall_summary.tsv")
    overall_header = [
        "Sample",
        "Subtel_0_20kb_Reads", "Subtel_20_100kb_Reads", "N_Subtel_Clean_0_100kb",
        "Subtel_Aligned_Mb_0_100kb", "Subtel_Aligned_N50_bp", "Subtel_Aligned_Median_bp",
        "N_Hairpins", "Hairpin_Pct",
        "N_Sister_H2H_lt100kb", "Sister_H2H_lt100kb_per_1k_Reads", "Sister_H2H_lt100kb_per_Mb",
        "p_fisher_Sister_H2H_lt100kb_vs_Ctrl", "p_poisson_Sister_H2H_lt100kb_vs_Ctrl",
        "N_Sister_T2T_Foldback_lt100kb", "Sister_T2T_lt100kb_per_1k_Reads", "Sister_T2T_lt100kb_per_Mb",
        "p_fisher_Sister_T2T_lt100kb_vs_Ctrl", "p_poisson_Sister_T2T_lt100kb_vs_Ctrl",
        "N_Resected_Sister_gt100kb", "Resected_Sister_gt100kb_per_1k_Reads", "Resected_Sister_gt100kb_per_Mb",
        "N_Total_Sister_H2H_Incl_gt100kb", "Total_Sister_H2H_Incl_gt100kb_per_1k_Reads", "Total_Sister_H2H_Incl_gt100kb_per_Mb",
        "p_fisher_Total_Sister_H2H_vs_Ctrl", "p_poisson_Total_Sister_H2H_vs_Ctrl",
        "N_InterArm_H2H_lt100kb", "N_SameOrient_Transloc_lt100kb", "N_Tail_to_Tail_lt100kb",
        "N_Subtel_lt100kb_Bio_Fusions", "Subtel_lt100kb_Bio_per_1k_Reads", "Subtel_lt100kb_Bio_per_Mb",
        "p_fisher_Subtel_lt100kb_Bio_vs_Ctrl", "p_poisson_Subtel_lt100kb_Bio_vs_Ctrl",
        "N_Subtel_to_Internal_gt100kb",
        "N_All_Bio_SVs", "All_Bio_SVs_per_1k_Reads", "All_Bio_SVs_per_Mb",
        "p_fisher_All_Bio_SVs_vs_Ctrl", "p_poisson_All_Bio_SVs_vs_Ctrl",
    ]

    with open(out_overall, "w", newline="") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(overall_header)

        print(
            f"\n{'Sample':<13} {'Subtel_Reads':>12} {'Subtel_Mb':>10} {'N50(bp)':>9} {'HP%':>6} "
            f"{'SisH2H<100k(/1k|/Mb)':>22} {'TotSis(/1k|/Mb)':>19} {'Subtel<100kBio(/1k|/Mb)':>25} {'p(Sub<100k:Rd|Mb)':>22}"
        )
        print("-" * 146)

        for sample, s in stats.items():
            gc = s["geom_counts"]
            nsub = s["n_subtel"]
            mb = s["total_mb"]

            r_1k = lambda n: (n / nsub * 1000.0) if nsub else 0.0
            r_mb = lambda n: round(n / mb, 4) if (mb and mb > 0) else "NA"
            fmt_mb = lambda n: f"{(n / mb):5.2f}" if (mb and mb > 0) else "   NA"

            is_ctrl = bool(ctrl and sample == args.control)

            def get_dual_p(case_n: int, ctrl_n: int) -> tuple[str, str]:
                if is_ctrl:
                    return ("REF", "REF")
                if not ctrl:
                    return ("NA", "NA")
                pf = fmt_p(fisher_p_raw(case_n, nsub, ctrl_n, ctrl["n_subtel"]))
                pp = fmt_p(poisson_rate_p_raw(case_n, mb, ctrl_n, ctrl["total_mb"]))
                return (pf, pp)

            n_h2h = gc["sister_chromatid_head_to_head_fusion"]
            n_t2t = gc["sister_chromatid_tail_to_tail_foldback"]
            n_tsis = s["n_total_sis_incl_gt100k"]
            n_subf = s["n_subtel_lt100k"]
            n_all = s["n_all_bio"]

            pf_h2h, pp_h2h = get_dual_p(n_h2h, ctrl["geom_counts"]["sister_chromatid_head_to_head_fusion"] if ctrl else 0)
            pf_t2t, pp_t2t = get_dual_p(n_t2t, ctrl["geom_counts"]["sister_chromatid_tail_to_tail_foldback"] if ctrl else 0)
            pf_tsis, pp_tsis = get_dual_p(n_tsis, ctrl["n_total_sis_incl_gt100k"] if ctrl else 0)
            pf_sub, pp_sub = get_dual_p(n_subf, ctrl["n_subtel_lt100k"] if ctrl else 0)
            pf_all, pp_all = get_dual_p(n_all, ctrl["n_all_bio"] if ctrl else 0)

            mb_str = f"{mb:10.2f}" if mb is not None else f"{'NA':>10}"
            n50_str = f"{s['n50_bp']:9,}" if s["n50_bp"] is not None else f"{'NA':>9}"
            p_sub_disp = "REF" if is_ctrl else f"{pf_sub}|{pp_sub}"

            print(
                f"{sample:<13} {nsub:>12,} {mb_str} {n50_str} {s['hairpin_pct']:>5.1f}% "
                f"{n_h2h:>4,}({r_1k(n_h2h):5.2f}|{fmt_mb(n_h2h)}) "
                f"{n_tsis:>4,}({r_1k(n_tsis):5.2f}|{fmt_mb(n_tsis)}) "
                f"{n_subf:>5,}({r_1k(n_subf):5.2f}|{fmt_mb(n_subf)}) {p_sub_disp:>22}"
            )

            writer.writerow([
                sample,
                s["n_subtel_20kb"], s["n_subtel_20_100kb"], nsub,
                round(mb, 3) if mb is not None else "NA",
                s["n50_bp"] if s["n50_bp"] is not None else "NA",
                s["med_bp"] if s["med_bp"] is not None else "NA",
                s["n_hairpin"], round(s["hairpin_pct"], 3),
                n_h2h, round(r_1k(n_h2h), 4), r_mb(n_h2h), pf_h2h, pp_h2h,
                n_t2t, round(r_1k(n_t2t), 4), r_mb(n_t2t), pf_t2t, pp_t2t,
                s["resected_gt100k"], round(r_1k(s["resected_gt100k"]), 4), r_mb(s["resected_gt100k"]),
                n_tsis, round(r_1k(n_tsis), 4), r_mb(n_tsis), pf_tsis, pp_tsis,
                gc["head_to_head_fusion"], gc["same_orientation_translocation"], gc["tail_to_tail"],
                n_subf, round(r_1k(n_subf), 4), r_mb(n_subf), pf_sub, pp_sub,
                gc["subtelomere_to_internal_break"],
                n_all, round(r_1k(n_all), 4), r_mb(n_all), pf_all, pp_all,
            ])

    # ---------------------------------------------------------
    # 2. Per-Chromosome-Arm Normalized Rates + BH FDR q-values
    # ---------------------------------------------------------
    out_arms = Path(f"{args.out_prefix}.per_arm_rates.tsv")
    arm_header = [
        "Sample", "Arm",
        "Arm_Subtel_Clean_Reads", "Arm_Subtel_Aligned_Mb",
        "Arm_Hairpins", "Arm_Hairpin_Pct",
        "Arm_Sister_H2H_lt100kb", "Arm_Sister_H2H_lt100kb_per_1k_Reads", "Arm_Sister_H2H_lt100kb_per_Mb",
        "Arm_Sister_T2T_Foldback_lt100kb", "Arm_Sister_T2T_lt100kb_per_1k_Reads", "Arm_Sister_T2T_lt100kb_per_Mb",
        "Arm_Resected_Sister_gt100kb",
        "Arm_InterArm_H2H_lt100kb", "Arm_SameOrient_Transloc_lt100kb", "Arm_Tail_to_Tail_lt100kb",
        "Arm_Subtel_lt100kb_Bio_Fusions", "Arm_Subtel_lt100kb_Bio_per_1k_Reads", "Arm_Subtel_lt100kb_Bio_per_Mb",
        "p_fisher_Arm_Subtel_lt100kb_Bio_vs_Ctrl", "q_fisher_Arm_Subtel_lt100kb_Bio_vs_Ctrl",
        "p_poisson_Arm_Subtel_lt100kb_Bio_vs_Ctrl", "q_poisson_Arm_Subtel_lt100kb_Bio_vs_Ctrl",
        "Arm_Subtel_to_Internal_gt100kb", "Arm_All_Bio_SVs", "Arm_All_Bio_SVs_per_1k_Reads", "Arm_All_Bio_SVs_per_Mb",
    ]

    sorted_arms = sorted(all_arms, key=arm_sort_key)
    enriched_arm_hits: list[dict] = []

    with open(out_arms, "w", newline="") as farm:
        awriter = csv.writer(farm, delimiter="\t")
        awriter.writerow(arm_header)

        for sample, s in stats.items():
            is_ctrl = bool(ctrl and sample == args.control)

            # First pass per sample: compute raw metrics and raw p-values across all arms
            sample_arm_records = []
            for arm in sorted_arms:
                arm_cov = s["arm_subtel_reads"][arm]
                arm_mb = (s["arm_aln_bases"][arm] / 1e6) if s["has_bam"] else None
                arm_hp = s["arm_hairpins"][arm]
                agc = s["arm_geom_counts"][arm]

                arm_subf = sum(agc[g] for g in SUBTEL_LT100KB_GEOMS)
                arm_all = sum(agc[g] for g in ALL_BIO_GEOMS)

                pf_raw: float | None = None
                pp_raw: float | None = None
                ctrl_subf = 0
                ctrl_mb: float | None = None

                if ctrl and not is_ctrl:
                    ctrl_cov = ctrl["arm_subtel_reads"][arm]
                    ctrl_mb = (ctrl["arm_aln_bases"][arm] / 1e6) if ctrl["has_bam"] else None
                    ctrl_subf = sum(ctrl["arm_geom_counts"][arm][g] for g in SUBTEL_LT100KB_GEOMS)
                    pf_raw = fisher_p_raw(arm_subf, arm_cov, ctrl_subf, ctrl_cov)
                    pp_raw = poisson_rate_p_raw(arm_subf, arm_mb, ctrl_subf, ctrl_mb)

                sample_arm_records.append({
                    "arm": arm,
                    "arm_cov": arm_cov,
                    "arm_mb": arm_mb,
                    "arm_hp": arm_hp,
                    "agc": agc,
                    "arm_subf": arm_subf,
                    "arm_all": arm_all,
                    "pf_raw": pf_raw,
                    "pp_raw": pp_raw,
                    "ctrl_subf": ctrl_subf,
                    "ctrl_mb": ctrl_mb,
                })

            # Apply Benjamini-Hochberg FDR adjustment across all tested arms in this sample
            qf_list = bh_adjust([rec["pf_raw"] for rec in sample_arm_records])
            qp_list = bh_adjust([rec["pp_raw"] for rec in sample_arm_records])

            for rec, qf_raw, qp_raw in zip(sample_arm_records, qf_list, qp_list):
                arm = rec["arm"]
                arm_cov = rec["arm_cov"]
                arm_mb = rec["arm_mb"]
                arm_hp = rec["arm_hp"]
                agc = rec["agc"]
                arm_subf = rec["arm_subf"]
                arm_all = rec["arm_all"]

                ar_1k = lambda n: round(n / arm_cov * 1000.0, 4) if arm_cov else 0.0
                ar_mb = lambda n: round(n / arm_mb, 4) if (arm_mb and arm_mb > 0) else "NA"
                arm_hp_pct = (arm_hp / (arm_cov + arm_hp) * 100.0) if (arm_cov + arm_hp) else 0.0

                if is_ctrl:
                    pf_str, qf_str, pp_str, qp_str = "REF", "REF", "REF", "REF"
                else:
                    pf_str = fmt_p(rec["pf_raw"])
                    qf_str = fmt_p(qf_raw)
                    pp_str = fmt_p(rec["pp_raw"])
                    qp_str = fmt_p(qp_raw)

                # Collect Mb-enriched hits (p_poisson < 0.05 and rate > control rate) for stdout
                if (
                    not is_ctrl
                    and rec["pp_raw"] is not None
                    and rec["pp_raw"] < 0.05
                    and arm_mb
                    and arm_mb > 0
                    and rec["ctrl_mb"]
                    and rec["ctrl_mb"] > 0
                ):
                    case_rate_mb = arm_subf / arm_mb
                    ctrl_rate_mb = rec["ctrl_subf"] / rec["ctrl_mb"]
                    if case_rate_mb > ctrl_rate_mb:
                        enriched_arm_hits.append({
                            "sample": sample,
                            "arm": arm,
                            "case_hits": arm_subf,
                            "case_mb": arm_mb,
                            "case_rate": case_rate_mb,
                            "ctrl_hits": rec["ctrl_subf"],
                            "ctrl_mb": rec["ctrl_mb"],
                            "ctrl_rate": ctrl_rate_mb,
                            "p_poisson": rec["pp_raw"],
                            "q_poisson": qp_raw,
                            "p_fisher": rec["pf_raw"],
                        })

                n_ah2h = agc["sister_chromatid_head_to_head_fusion"]
                n_at2t = agc["sister_chromatid_tail_to_tail_foldback"]

                awriter.writerow([
                    sample, arm,
                    arm_cov, round(arm_mb, 4) if arm_mb is not None else "NA",
                    arm_hp, round(arm_hp_pct, 3),
                    n_ah2h, ar_1k(n_ah2h), ar_mb(n_ah2h),
                    n_at2t, ar_1k(n_at2t), ar_mb(n_at2t),
                    s["arm_resected_gt100k"][arm],
                    agc["head_to_head_fusion"], agc["same_orientation_translocation"], agc["tail_to_tail"],
                    arm_subf, ar_1k(arm_subf), ar_mb(arm_subf),
                    pf_str, qf_str, pp_str, qp_str,
                    agc["subtelomere_to_internal_break"], arm_all, ar_1k(arm_all), ar_mb(arm_all),
                ])

    # ---------------------------------------------------------
    # 3. Print Top Mb-Enriched Chromosome Arms to stdout
    # ---------------------------------------------------------
    if ctrl:
        print(f"\nTOP Mb-ENRICHED CHROMOSOME ARMS vs {args.control} (Subtel<100k Bio, p_poisson < 0.05):")
        print("-" * 108)
        if enriched_arm_hits:
            enriched_arm_hits.sort(key=lambda x: (x["sample"], x["p_poisson"]))
            print(
                f"{'Sample':<13} {'Arm':<6} {'Case(n|Mb|/Mb)':>20} {'Ctrl(n|Mb|/Mb)':>20} "
                f"{'p_poisson':>12} {'q_FDR(BH)':>12} {'p_fisher':>12}"
            )
            print("-" * 108)
            for h in enriched_arm_hits:
                case_str = f"{h['case_hits']:>3}({h['case_mb']:4.2f}|{h['case_rate']:5.2f})"
                ctrl_str = f"{h['ctrl_hits']:>3}({h['ctrl_mb']:4.2f}|{h['ctrl_rate']:5.2f})"
                print(
                    f"{h['sample']:<13} {h['arm']:<6} {case_str:>20} {ctrl_str:>20} "
                    f"{fmt_p(h['p_poisson']):>12} {fmt_p(h['q_poisson']):>12} {fmt_p(h['p_fisher']):>12}"
                )
        else:
            print("No individual chromosome arms reached p_poisson < 0.05 enrichment over control.")

    print(f"\nWrote overall summary : {out_overall}")
    print(f"Wrote per-arm summary : {out_arms}\n")


if __name__ == "__main__":
    main()