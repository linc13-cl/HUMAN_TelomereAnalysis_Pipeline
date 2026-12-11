#!/usr/bin/env python3

"""
ORIGINAL: DECEMBER 11, 2026
GOAL: Extract Chromosome arm specific reads from WGS data using arm-specifc 21-kmers

PIPELINE (DEFAULT PARAMETERS):
1. Reads in and stored the unique arm-specific kmers
2. Scans each read in WGS FASTA/FASTQ using sliding 21-bp window looking for match to unique kmer
3. If unique arm-specific kmer found, it saves the read position, arm of kmer, distance to telomere (based on ref arm-kmer distance to telomere), and strand orientation of the hit kmer
4. Group marker:
    1. if one arm dominates (>= min_hits and >= min_purity) then it is assigned a "single_arm"
    2. if > 1 arm has hits (>= 2 each), then it checks where on read the hits came from
        1. putative_fusion = convergent head-to-head facing arm-kmers on either end of read (A1 -> A2 -> A3 ....B3 <- B2 <- B1) # = kmer rank from telomere in ref
        2. putative_fusion_rearranged = head-to-head but at least one arm kmer order is not same as ref
        3. chimera_or_fusion_candidate = (+/+, -/-, or tail-to-tail) same direction clusters of arm-kmers but do not overlap (A1 > A2 > A3 ....B1 > B2 > B3)
        4. ambiguous_polymorphic = hits from multiple arms are in overlapping positions (A1 > B1 > A2 > A3 > B2)
        5. low_support/ambiguous = < min_hits, or mix-arm that are < min_hits
INPUT:
1. FASTQ/FASTA/(.gz)    - *fastq   - WGS data original reads. can be Fasta/Fastq and can be gz
2. . TSV    - *subtelomere_arm_markers.k{kmer-size}.tsv    - list of non-overlapping single-copy kmers for each chromosome arm closest to telomere junction (rank = 1 is closeset to telomere)

OUTPUT:
1. TSV    - *arm_calls.tsv    - One Row per Read (each read's arm assignment)
    1. readID   =   read ID
    2. Read_Len =   Total Length of read
    3. Classification   =   single_arm, putative_fusion (two arm head-to-head), putative_fusion_rearranged (not in ref kmer order), chimera_or_fusion_candidate, ambiguous_polymorphic, low_support (<min_hit), or ambiguous (mix arm < min_hits)
    4. Assigned_Arm =   winning arm or multi-arm
    5. Primary_Hits =   marker count of primary arm
    6. Secondary_Arm =  second more frequent arm 
    7. Secondary_Hits = marker hit of secondary
    8. Purity   =   fraction of hits belonging to assigned arm
    9. Dominant_Strand  =   + (subtelomere -> telomere), - (telomere -> subtelomere), mixed (+/-) for multi-arm reads
    10. Order_Collinearity  =   fraction of adjacent marker pairs progressing in reference order (1 = 100%, NA for single-hit or multi for multi-arm)
    11. Order_Status    =   collinear (>= 0.80), rearranged (< 0.80), mixed_strand, single_hit, or ArmA_status/ArmB_status
    12. Min_Dist_To_Telomere = distance to telomere junction definded by the telomere distance of the arm-kmer (use the one with the smallest rank)
    13. Max_Dist_To_Telomere = farthest reference distance into subtelomere (distance of telomere of largest rank kmer)
    14. Note    =    extra info

2.  TSV     - *.multi_arm_traces.tsv    - per marker info for each read that hit >= 2 arms
    1. readID   =   read ID
    2. Read_Len =   Total Length of read
    3. Classification   =   single_arm, putative_fusion (two arm head-to-head), putative_fusion_rearranged (not in ref kmer order), chimera_or_fusion_candidate, ambiguous_polymorphic, low_support (<min_hit), or ambiguous (mix arm < min_hits)
    4. Arm      =   Chromosome arm of this specific Kmer found
    5. Read_Pos =   0-based start coordinate of kmer on the read
    6. Dist_From_Telomere = reference distance of kmer to telomere
    7. Strand_Match =   + if it matches kmer_g_orient, and - if match reverse_complement
"""

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import sys
import pysam

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def load_markers(markers_tsv: Path) -> tuple[dict[str, tuple[str, int, str]], int]:
    """Loads canonical_kmer -> (arm, dist_from_telomere, kmer_g_orient)."""
    marker_idx: dict[str, tuple[str, int, str]] = {}
    k = 0
    with open(markers_tsv, "r", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ck = row["canonical_kmer"].strip().upper()
            g_seq = row["kmer_g_orient"].strip().upper()
            arm = row["arm"].strip()
            dist = int(row["dist_from_telomere"])
            if not k:
                k = len(ck)
            marker_idx[ck] = (arm, dist, g_seq)
    return marker_idx, k


def evaluate_arm_order(hits: list[tuple[int, int, str]]) -> tuple[str, str, str]:
    """
    Evaluates dominant strand and spatial collinearity for a single arm's hits.
    hits: list of (read_pos, dist_from_telomere, strand '+' or '-')
    Returns (dominant_strand, collinearity_str, order_status).
    """
    ordered = sorted(hits, key=lambda h: h[0])
    strands = Counter(h[2] for h in ordered)
    dom_strand, dom_count = strands.most_common(1)[0]
    strand_purity = dom_count / len(ordered)

    if len(ordered) < 2:
        return dom_strand, "NA", "single_hit"

    if strand_purity < 0.80:
        return "mixed", "0.00", "mixed_strand"

    concordant = 0
    total_pairs = len(ordered) - 1
    for i in range(total_pairs):
        d1 = ordered[i][1]
        d2 = ordered[i + 1][1]
        if dom_strand == "+" and d2 < d1:      # Moving toward telomere: dist decreases
            concordant += 1
        elif dom_strand == "-" and d2 > d1:    # Moving away from telomere: dist increases
            concordant += 1

    frac = concordant / total_pairs
    status = "collinear" if frac >= 0.80 else "rearranged"
    return dom_strand, f"{frac:.2f}", status


def analyze_multi_arm_geometry(
    arm_hits: dict[str, list[tuple[int, int, str]]],
    min_arm_hits: int = 2,
) -> tuple[str, str, str, str]:
    """
    Evaluates spatial separation, strand orientation, and internal order when >=2 arms have >= min_arm_hits.
    Returns (event_class, detail_note, combined_strand, combined_order_status).
    """
    strong_arms = {a: hits for a, hits in arm_hits.items() if len(hits) >= min_arm_hits}
    if len(strong_arms) < 2:
        return "ambiguous_low_secondary", "secondary_arm_below_min_hits", "NA", "NA"

    arm_spans = []
    for arm, hits in strong_arms.items():
        positions = sorted(h[0] for h in hits)
        dom_strand, coll_str, ord_status = evaluate_arm_order(hits)
        arm_spans.append((positions[0], positions[-1], arm, len(hits), dom_strand, coll_str, ord_status))

    arm_spans.sort(key=lambda x: (x[0], x[1]))
    l_start, l_end, l_arm, l_n, l_strand, l_coll, l_ord = arm_spans[0]
    r_start, r_end, r_arm, r_n, r_strand, r_coll, r_ord = arm_spans[1]

    combined_strand = f"{l_strand}/{r_strand}"
    combined_order = f"{l_ord}/{r_ord}"
    overlap = min(l_end, r_end) - max(l_start, r_start)

    if overlap <= 100:
        both_collinear = (l_ord == "collinear" and r_ord == "collinear")
        if l_strand == "+" and r_strand == "-":
            if both_collinear:
                return (
                    "putative_fusion",
                    f"convergent_collinear:{l_arm}(+,n={l_n})->{r_arm}(-,n={r_n});gap={-overlap}bp;order=({l_coll},{r_coll})",
                    combined_strand,
                    combined_order,
                )
            return (
                "putative_fusion_rearranged",
                f"convergent_noncollinear:{l_arm}(+,n={l_n})->{r_arm}(-,n={r_n});gap={-overlap}bp;order=({l_coll},{r_coll})",
                combined_strand,
                combined_order,
            )

        return (
            "chimera_or_fusion_candidate",
            f"segregated:{l_arm}({l_strand},n={l_n})|{r_arm}({r_strand},n={r_n});gap={-overlap}bp;order=({l_coll},{r_coll})",
            combined_strand,
            combined_order,
        )

    return (
        "ambiguous_polymorphic",
        f"interspersed_overlap:{l_arm}(n={l_n})&{r_arm}(n={r_n});overlap={overlap}bp;order=({l_coll},{r_coll})",
        combined_strand,
        combined_order,
    )


def parse_args():
    parser = argparse.ArgumentParser(
        description="Scan WGS reads for subtelomere arm markers with collinearity and fusion detection."
    )
    parser.add_argument("-m", "--markers", required=True, type=Path, help="subtelomere_arm_markers.k21.tsv")
    parser.add_argument("-i", "--reads", required=True, type=Path, help="WGS FASTQ or FASTA (can be .gz)")
    parser.add_argument("-o", "--outdir", required=True, type=Path, help="Output directory")
    parser.add_argument("--prefix", default="wgs_subtelomere", help="Output filename prefix")
    parser.add_argument("--min-hits", type=int, default=3, help="Min hits for single-arm assignment (default: 3)")
    parser.add_argument("--min-purity", type=float, default=0.85, help="Min primary arm fraction (default: 0.85)")
    parser.add_argument("--export-fasta", action="store_true", help="Write FASTA of all matched reads")
    return parser.parse_args()


def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    marker_idx, k = load_markers(args.markers)
    print(f"Loaded {len(marker_idx):,} unique {k}-mer markers.", file=sys.stderr)

    fast_lookup: dict[str, tuple[str, int, str]] = {}
    for ck, (arm, dist, g_seq) in marker_idx.items():
        fast_lookup[g_seq] = (arm, dist, "+")
        fast_lookup[revcomp(g_seq)] = (arm, dist, "-")

    out_calls = args.outdir / f"{args.prefix}.arm_calls.tsv"
    out_multi = args.outdir / f"{args.prefix}.multi_arm_traces.tsv"
    out_fa = args.outdir / f"{args.prefix}.matched_reads.fa" if args.export_fasta else None

    f_fa = open(out_fa, "w") if out_fa else None
    summary_counter: Counter[str] = Counter()
    total_reads = 0

    with (
        pysam.FastxFile(str(args.reads)) as fin,
        open(out_calls, "w", newline="") as f_call,
        open(out_multi, "w", newline="") as f_mul,
    ):
        call_writer = csv.writer(f_call, delimiter="\t")
        multi_writer = csv.writer(f_mul, delimiter="\t")

        call_writer.writerow([
            "readID", "Read_Len", "Classification", "Assigned_Arm",
            "Primary_Hits", "Secondary_Arm", "Secondary_Hits",
            "Purity", "Dominant_Strand", "Order_Collinearity", "Order_Status",
            "Min_Dist_To_Telomere", "Max_Dist_To_Telomere", "Note"
        ])
        multi_writer.writerow([
            "readID", "Read_Len", "Classification", "Arm",
            "Read_Pos", "Dist_From_Telomere", "Strand_Match"
        ])

        for entry in fin:
            total_reads += 1
            seq_u = entry.sequence.upper()
            seq_len = len(seq_u)

            arm_hits: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
            for i in range(seq_len - k + 1):
                hit = fast_lookup.get(seq_u[i : i + k])
                if hit:
                    arm, dist, strand = hit
                    arm_hits[arm].append((i, dist, strand))

            if not arm_hits:
                continue

            ranked = sorted(arm_hits.items(), key=lambda kv: len(kv[1]), reverse=True)
            top_arm, top_list = ranked[0]
            top_n = len(top_list)
            sec_arm, sec_list = ranked[1] if len(ranked) > 1 else ("NA", [])
            sec_n = len(sec_list)
            total_hits = sum(len(v) for v in arm_hits.values())
            purity = round(top_n / total_hits, 4)

            dists = [h[1] for h in top_list]
            min_dist, max_dist = min(dists), max(dists)

            # Evaluate primary arm strand & order
            dom_strand, coll_str, ord_status = evaluate_arm_order(top_list)

            if top_n >= args.min_hits and purity >= args.min_purity:
                classification = "single_arm"
                assigned_arm = top_arm
                note = "ok" if sec_n == 0 else f"minor_noise:{sec_arm}(n={sec_n})"
            elif len(ranked) >= 2 and sec_n >= 2:
                classification, note, dom_strand, ord_status = analyze_multi_arm_geometry(arm_hits, min_arm_hits=2)
                assigned_arm = f"{top_arm}+{sec_arm}"
                coll_str = "multi"
            elif top_n < args.min_hits:
                classification = "low_support"
                assigned_arm = top_arm
                note = f"only_{top_n}_hits"
            else:
                classification = "ambiguous"
                assigned_arm = f"{top_arm}/{sec_arm}"
                note = "mixed_hits"

            summary_counter[classification] += 1
            call_writer.writerow([
                entry.name, seq_len, classification, assigned_arm,
                top_n, sec_arm, sec_n, purity, dom_strand, coll_str, ord_status,
                min_dist, max_dist, note
            ])

            if len(ranked) >= 2:
                for arm, hits in ranked:
                    for rpos, dist, strand in hits:
                        multi_writer.writerow([
                            entry.name, seq_len, classification, arm, rpos, dist, strand
                        ])

            if f_fa:
                f_fa.write(f">{entry.name} class={classification} arm={assigned_arm} hits={top_n} order={ord_status}\n{entry.sequence}\n")

    if f_fa:
        f_fa.close()

    print(f"Scanned {total_reads:,} WGS reads:", file=sys.stderr)
    for k_cls, cnt in summary_counter.most_common():
        print(f"  {k_cls:28s}: {cnt:,}", file=sys.stderr)


if __name__ == "__main__":
    main()