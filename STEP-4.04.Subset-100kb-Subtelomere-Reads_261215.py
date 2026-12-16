#!/usr/bin/env python3
"""
Create indexed subtelomeric (<100 kb + candidate fusion) BAM and FASTA subsets
for each sample so IGV browsing and blastn sequence lookups run in milliseconds.

EXAMPLE:
python3 build_subtel_subsets.py \
    -i /path/to/step4_results \
    -b /path/to/bams \
    -o /path/to/subtel_subsets \
    --exclude-hairpins
"""

import argparse
import csv
from pathlib import Path
import sys
import pysam


def parse_args():
    p = argparse.ArgumentParser(description="Subset 0-100 kb subtelomeric and candidate fusion reads into indexed BAM & FASTA.")
    p.add_argument("-i", "--step4-dir", required=True, type=Path, help="Directory with STEP-4 TSV files")
    p.add_argument("-b", "--bam-dir", required=True, type=Path, help="Directory with full *.minimap2.sorted.bam files")
    p.add_argument("--bam-suffix", default=".minimap2.sorted.bam", help="Full BAM suffix (default: .minimap2.sorted.bam)")
    p.add_argument("-o", "--outdir", required=True, type=Path, help="Output directory for subset BAMs and FASTAs")
    p.add_argument("--exclude-hairpins", action="store_true", help="Exclude ONT_PASS_THROUGH_HAIRPIN reads from subsets")
    return p.parse_args()


def collect_target_read_ids(comp_path: Path, cand_path: Path, exclude_hairpins: bool) -> set[str]:
    target_ids: set[str] = set()

    with open(comp_path, "r", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if exclude_hairpins and r.get("Verdict") == "ONT_PASS_THROUGH_HAIRPIN":
                continue
            if r.get("MM2_Zone") in ("in_20kb_kmer_zone", "in_20kb_to_100kb_subtelomere"):
                target_ids.add(r["readID"])

    if cand_path.exists():
        with open(cand_path, "r", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if exclude_hairpins and r.get("MM2_Split_Geometry") == "ont_pass_through_hairpin":
                    continue
                target_ids.add(r["readID"])

    return target_ids


def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    comp_files = sorted(args.step4_dir.glob("*.kmer_vs_minimap2_comparison.tsv"))
    if not comp_files:
        print(f"ERROR: No *.kmer_vs_minimap2_comparison.tsv files in {args.step4_dir}", file=sys.stderr)
        sys.exit(1)

    for comp_path in comp_files:
        sample = comp_path.name.replace(".kmer_vs_minimap2_comparison.tsv", "")
        bam_path = args.bam_dir / f"{sample}{args.bam_suffix}"
        cand_path = args.step4_dir / f"{sample}.fusion_and_split_candidates.tsv"

        if not bam_path.exists():
            print(f"WARNING: Missing {bam_path}, skipping {sample}", file=sys.stderr)
            continue

        target_ids = collect_target_read_ids(comp_path, cand_path, args.exclude_hairpins)

        out_bam = args.outdir / f"{sample}.subtel_0_100kb.bam"
        out_fa = args.outdir / f"{sample}.subtel_0_100kb.fa"

        seen_fasta: set[str] = set()
        n_records = 0

        with pysam.AlignmentFile(str(bam_path), "rb") as in_bam, \
             pysam.AlignmentFile(str(out_bam), "wb", template=in_bam) as sub_bam, \
             open(out_fa, "w") as fa_out:

            for aln in in_bam:
                if aln.is_unmapped:
                    continue
                qname = aln.query_name
                if qname not in target_ids:
                    continue

                # Write ALL alignments (primary + supplementary) so IGV shows full split-read structure
                sub_bam.write(aln)
                n_records += 1

                # Write full unclipped sequence once per read from its primary alignment
                if not aln.is_secondary and not aln.is_supplementary and qname not in seen_fasta:
                    seq = aln.query_sequence
                    if seq:
                        fa_out.write(f">{qname}\n{seq}\n")
                        seen_fasta.add(qname)

        # Index both the subset BAM (for IGV) and subset FASTA (for instant samtools faidx / blastn)
        pysam.index(str(out_bam))
        pysam.faidx(str(out_fa))

        print(f"{sample:<13} | Unique reads: {len(seen_fasta):>6,} | BAM records (incl. SA): {n_records:>6,} -> {out_bam.name} & {out_fa.name}")


if __name__ == "__main__":
    main()