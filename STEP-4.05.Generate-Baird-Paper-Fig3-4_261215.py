#!/usr/bin/env python3
"""
ORIGINAL: December 15, 2026

Reproduce Capper et al. (2007, Genes & Dev, PMC1993879) Figure 3 (annotated junction sequences
with microhomology/insertions/deletion depths) and Figure 4 (fusion structural classes
with raw read counts and percentages) from ONT STEP-4 fusion candidates.
"""

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import re
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import pysam

TEL_MOTIFS = re.compile(r"(TTAGGG|CCCTAA|TGAGGG|CCCTCA|TCAGGG|CCCTGA|TTGGGG|CCCCAA)")


def parse_args():
    p = argparse.ArgumentParser(description="Generate Capper et al. Fig 3 & Fig 4 from ONT fusion calls.")
    p.add_argument("-i", "--step4-dir", required=True, type=Path, help="Directory with *.fusion_and_split_candidates.tsv")
    p.add_argument("-s", "--subset-dir", required=True, type=Path, help="Directory with *.subtel_0_100kb.bam and .fa")
    p.add_argument("-r", "--ref-fasta", required=True, type=Path, help="T2T-CHM13v2.0 reference FASTA (indexed .fai)")
    p.add_argument("-o", "--outdir", required=True, type=Path, help="Output directory for Fig 3 & Fig 4")
    p.add_argument("--min-mapq", type=int, default=20, help="Minimum MAPQ across split segments (default: 20)")
    p.add_argument("--samples", nargs="*", default=None, help="Optional sample order (e.g. LNCAP-C LNCAP-ENZA AI-C AI-ENZA TXR-C TXR-ENZA)")
    return p.parse_args()


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def get_primary_and_supp(bam: pysam.AlignmentFile, read_id: str):
    """Return sorted query-ordered alignment blocks [(q_start, q_end, chrom, ref_start, ref_end, strand, mapq, seq), ...]."""
    blocks = []
    full_seq = None
    for aln in bam.fetch(until_eof=True):
        if aln.query_name != read_id or aln.is_unmapped or aln.is_secondary:
            continue
        if not aln.is_supplementary and aln.query_sequence:
            full_seq = aln.query_sequence if not aln.is_reverse else revcomp(aln.query_sequence)

        # Compute query start/end in forward-read coordinates
        cig = aln.cigartuples or []
        lead_clip = cig[0][1] if cig and cig[0][0] in (4, 5) else 0
        trail_clip = cig[-1][1] if cig and cig[-1][0] in (4, 5) else 0
        q_len_total = lead_clip + aln.query_alignment_length + trail_clip

        if not aln.is_reverse:
            qs = lead_clip
            qe = lead_clip + aln.query_alignment_length
            strand = "+"
        else:
            qs = trail_clip
            qe = trail_clip + aln.query_alignment_length
            strand = "-"

        blocks.append({
            "q_start": qs,
            "q_end": qe,
            "q_total": q_len_total,
            "chrom": aln.reference_name,
            "ref_start": aln.reference_start,
            "ref_end": aln.reference_end,
            "strand": strand,
            "mapq": aln.mapping_quality,
        })
    blocks.sort(key=lambda b: b["q_start"])
    return blocks, full_seq


def parse_dist_from_tel(row: dict) -> tuple[int | None, int | None]:
    """Parse distance (bp) from telomere repeat start for left and right segments if present in STEP-4 TSV."""
    for col in ("MM2_Split_Tel_Dists", "MM2_Tel_Dists", "Split_Dist_From_Tel"):
        if col in row and row[col] not in ("", "NA"):
            parts = row[col].split("|")
            if len(parts) >= 2:
                try:
                    return int(float(parts[0])), int(float(parts[1]))
                except ValueError:
                    pass
    return None, None


def classify_capper_fig4(geom: str, d1: int | None, d2: int | None, ins_bp: int, tel_bp: int) -> str:
    """
    Map each fusion read into Capper et al. (2007) Figure 4 structural categories:
      1. Telomere-containing fusion (TTAGGG/TVR at junction, >0 bp)
      2. Single-end subtelomeric deletion (one end <=2 kb, other deleted 2-100 kb)
      3. Both-ends subtelomeric deletion (both ends deleted 2-100 kb, 0 bp telomere)
      4. Complex fusion with non-templated / templated insertion (>=10 bp insertion at junction)
      5. Deeply resected sister/internal fusion (>100 kb deletion into chromosome arm)
    """
    if ins_bp >= 10:
        return "Complex + Insertion (≥10 bp)"
    if geom == "subtelomere_to_internal_break":
        return "Deep Resection (>100 kb)"
    if tel_bp >= 12:
        return "Telomere-Retaining (≥2 repeats)"
    if d1 is not None and d2 is not None and (d1 <= 2000 or d2 <= 2000):
        return "Proximal Subtelomere Del (≤2 kb)"
    return "Subtelomere-Subtelomere Del (2–100 kb)"


def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    ref = pysam.FastaFile(str(args.ref_fasta))

    cand_files = sorted(args.step4_dir.glob("*.fusion_and_split_candidates.tsv"))
    if args.samples:
        cand_files = [args.step4_dir / f"{s}.fusion_and_split_candidates.tsv" for s in args.samples if (args.step4_dir / f"{s}.fusion_and_split_candidates.tsv").exists()]

    fig3_records = []
    sample_class_counts: dict[str, Counter] = defaultdict(Counter)
    sample_geom_counts: dict[str, Counter] = defaultdict(Counter)

    for cand_path in cand_files:
        sample = cand_path.name.replace(".fusion_and_split_candidates.tsv", "")
        bam_path = args.subset_dir / f"{sample}.subtel_0_100kb.bam"
        if not bam_path.exists():
            print(f"WARNING: Missing {bam_path}, skipping {sample}")
            continue

        # Load candidate rows passing MAPQ & excluding hairpins
        candidates = []
        with open(cand_path, "r", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                geom = r.get("MM2_Split_Geometry", "NA")
                if geom in ("NA", "ont_pass_through_hairpin"):
                    continue
                raw_mq = r.get("MM2_Split_MAPQs", "NA")
                if raw_mq == "NA":
                    continue
                if min(int(x) for x in raw_mq.split("|")) < args.min_mapq:
                    continue
                candidates.append(r)

        target_rids = {r["readID"] for r in candidates}
        bam_records: dict[str, list] = defaultdict(list)
        read_seqs: dict[str, str] = {}

        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            for aln in bam:
                if aln.is_unmapped or aln.is_secondary or aln.query_name not in target_rids:
                    continue
                if not aln.is_supplementary and aln.query_sequence:
                    read_seqs[aln.query_name] = aln.query_sequence if not aln.is_reverse else revcomp(aln.query_sequence)

                cig = aln.cigartuples or []
                lead_clip = cig[0][1] if cig and cig[0][0] in (4, 5) else 0
                trail_clip = cig[-1][1] if cig and cig[-1][0] in (4, 5) else 0
                if not aln.is_reverse:
                    qs, qe, strand = lead_clip, lead_clip + aln.query_alignment_length, "+"
                else:
                    qs, qe, strand = trail_clip, trail_clip + aln.query_alignment_length, "-"
                bam_records[aln.query_name].append({
                    "q_start": qs, "q_end": qe,
                    "chrom": aln.reference_name, "ref_start": aln.reference_start,
                    "ref_end": aln.reference_end, "strand": strand, "mapq": aln.mapping_quality
                })

        for r in candidates:
            rid = r["readID"]
            geom = r["MM2_Split_Geometry"]
            arms = r.get("MM2_Split_Arms", "NA")
            blocks = sorted(bam_records.get(rid, []), key=lambda b: b["q_start"])
            seq = read_seqs.get(rid, "")
            if len(blocks) < 2 or not seq:
                continue

            b1, b2 = blocks[0], blocks[1]
            q_gap = b2["q_start"] - b1["q_end"]
            mh_bp = max(0, -q_gap)
            ins_bp = max(0, q_gap)

            # Extract 40 bp flanking sequence on each side + junction bases from the read
            junc_center = (b1["q_end"] + b2["q_start"]) // 2
            left_seq = seq[max(0, b1["q_end"] - 40):b1["q_end"]]
            mid_seq = seq[b1["q_end"]:b2["q_start"]] if ins_bp > 0 else seq[b2["q_start"]:b1["q_end"]]
            right_seq = seq[b2["q_start"]:min(len(seq), b2["q_start"] + 40)]

            # Count canonical/variant telomere repeats within ±40 bp of junction
            junc_window = seq[max(0, junc_center - 40):min(len(seq), junc_center + 40)]
            tel_hits = TEL_MOTIFS.findall(junc_window)
            tel_bp = len(tel_hits) * 6

            d1, d2 = parse_dist_from_tel(r)
            if d1 is None:
                # Fallback distance from chromosome start/end
                c1_len = ref.get_reference_length(b1["chrom"])
                c2_len = ref.get_reference_length(b2["chrom"])
                d1 = min(b1["ref_start"], c1_len - b1["ref_end"])
                d2 = min(b2["ref_start"], c2_len - b2["ref_end"])

            fig4_cat = classify_capper_fig4(geom, d1, d2, ins_bp, tel_bp)
            sample_class_counts[sample][fig4_cat] += 1
            sample_geom_counts[sample][geom] += 1

            fig3_records.append({
                "Sample": sample,
                "readID": rid,
                "Geometry": geom,
                "Arms": arms,
                "Strands": f"{b1['strand']}|{b2['strand']}",
                "MAPQs": f"{b1['mapq']}|{b2['mapq']}",
                "Del_Arm1_bp": d1,
                "Del_Arm2_bp": d2,
                "Microhomology_bp": mh_bp,
                "Insertion_bp": ins_bp,
                "Telomere_Motif_bp": tel_bp,
                "Capper_Fig4_Class": fig4_cat,
                "Left_40bp": left_seq,
                "Junction_MH_or_Ins": mid_seq if mid_seq else "-",
                "Right_40bp": right_seq,
            })

    # ---------------------------------------------------------
    # Write Figure 3 Table & Annotated Sequence Trace File
    # ---------------------------------------------------------
    fig3_tsv = args.outdir / "Capper_Fig3_Junction_Details.tsv"
    if fig3_records:
        with open(fig3_tsv, "w", newline="") as fout:
            writer = csv.DictWriter(fout, fieldnames=list(fig3_records[0].keys()), delimiter="\t")
            writer.writeheader()
            writer.writerows(fig3_records)

    fig3_txt = args.outdir / "Capper_Fig3_Annotated_Sequences.txt"
    with open(fig3_txt, "w") as ftxt:
        ftxt.write("CAPPER ET AL. (2007) FIGURE 3 EQUIVALENT: SINGLE-MOLECULE FUSION JUNCTION TRACES\n")
        ftxt.write("Format: [Left Arm 40bp] -- [MICROHOMOLOGY] or <INSERTION> -- [Right Arm 40bp]\n")
        ftxt.write("=" * 95 + "\n\n")
        for rec in fig3_records:
            if rec["Geometry"] == "subtelomere_to_internal_break":
                continue  # Focus Fig 3 traces on <100 kb subtelomeric fusions
            junc_str = f"[{rec['Junction_MH_or_Ins']}] (MH={rec['Microhomology_bp']}bp)" if rec["Microhomology_bp"] > 0 else (
                f"<{rec['Junction_MH_or_Ins']}> (INS={rec['Insertion_bp']}bp)" if rec["Insertion_bp"] > 0 else "| (0bp blunt)"
            )
            ftxt.write(f"Sample: {rec['Sample']} | Read: {rec['readID']} | {rec['Arms']} ({rec['Strands']}) | {rec['Geometry']}\n")
            ftxt.write(f"  Deletion depths: Δ1 = {rec['Del_Arm1_bp']:,} bp | Δ2 = {rec['Del_Arm2_bp']:,} bp | Telomere repeats near fp: {rec['Telomere_Motif_bp']} bp\n")
            ftxt.write(f"  Trace: 5'-{rec['Left_40bp']} {junc_str} {rec['Right_40bp']}-3'\n\n")

    # ---------------------------------------------------------
    # Plot Figure 4 Equivalent (Raw Counts & Percentages by Class)
    # ---------------------------------------------------------
    samples_ordered = list(sample_class_counts.keys())
    categories = [
        "Telomere-Retaining (≥2 repeats)",
        "Proximal Subtelomere Del (≤2 kb)",
        "Subtelomere-Subtelomere Del (2–100 kb)",
        "Complex + Insertion (≥10 bp)",
        "Deep Resection (>100 kb)",
    ]
    colors = ["#2b5c8f", "#4a90e2", "#7fb3d5", "#e67e22", "#95a5a6"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw={"width_ratios": [1.3, 1]})

    # Panel A: Stacked Raw Read Counts (No Statistical Modeling — Exact Raw Counts)
    bottoms = [0] * len(samples_ordered)
    for cat, col in zip(categories, colors):
        vals = [sample_class_counts[s][cat] for s in samples_ordered]
        bars = ax1.bar(samples_ordered, vals, bottom=bottoms, label=cat, color=col, edgecolor="white", linewidth=0.8)
        for idx, v in enumerate(vals):
            if v >= 3:
                ax1.text(idx, bottoms[idx] + v / 2, str(v), ha="center", va="center", color="white", fontweight="bold", fontsize=9)
        bottoms = [b + v for b, v in zip(bottoms, vals)]

    for idx, tot in enumerate(bottoms):
        ax1.text(idx, tot + 2, f"n={tot}", ha="center", va="bottom", fontweight="bold", fontsize=10)

    ax1.set_title("A. Raw Fusion Read Counts by Capper et al. Structural Class\n(MAPQ ≥ 20, ONT Hairpins Removed)", fontsize=11, fontweight="bold")
    ax1.set_ylabel("Raw Fusion Read Count", fontsize=10, fontweight="bold")
    ax1.tick_params(axis="x", rotation=25)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: 100% Proportions (Directly Comparable to Capper et al. Fig. 4 Right Column)
    bottoms_pct = [0.0] * len(samples_ordered)
    for cat, col in zip(categories, colors):
        pcts = []
        for s in samples_ordered:
            tot = sum(sample_class_counts[s].values())
            pcts.append((sample_class_counts[s][cat] / tot * 100.0) if tot > 0 else 0.0)
        ax2.bar(samples_ordered, pcts, bottom=bottoms_pct, label=cat, color=col, edgecolor="white", linewidth=0.8)
        for idx, p in enumerate(pcts):
            if p >= 7.0:
                ax2.text(idx, bottoms_pct[idx] + p / 2, f"{p:.0f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=8.5)
        bottoms_pct = [b + p for b, p in zip(bottoms_pct, pcts)]

    ax2.set_title("B. Relative Class Distribution (% of All Bio Fusions)\n(Compare with Capper et al. 2007 Fig. 4)", fontsize=11, fontweight="bold")
    ax2.set_ylabel("Percentage of Fusion Events (%)", fontsize=10, fontweight="bold")
    ax2.set_ylim(0, 105)
    ax2.tick_params(axis="x", rotation=25)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, fontsize=9)

    plt.tight_layout()
    fig4_png = args.outdir / "Capper_Fig4_Fusion_Classes.png"
    fig4_pdf = args.outdir / "Capper_Fig4_Fusion_Classes.pdf"
    plt.savefig(fig4_png, dpi=300, bbox_inches="tight")
    plt.savefig(fig4_pdf, bbox_inches="tight")
    plt.close()

    print(f"Generated Fig 3 table     : {fig3_tsv}")
    print(f"Generated Fig 3 sequences : {fig3_txt}")
    print(f"Generated Fig 4 plots     : {fig4_png} and {fig4_pdf}")


if __name__ == "__main__":
    main()