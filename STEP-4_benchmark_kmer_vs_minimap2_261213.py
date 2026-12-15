#!/usr/bin/env python3

"""
ORIGINAL: DECEMBER 11, 2026
GOAL: 
- Compares arm assignment and classification from Subtelomere kmers to minimap2 WGS alignment results
- Outputs how they compare, if there is support or not, and which is more accurate
- Essentially verifies chromosome arm assignment using two methods: full read alignment to reference and through unique kmers

PIPELINE (DEFAULT PARAMETERS):
1. Loads the "arm_calls.tsv" to save readID, kmer, classification, arm assignment, etc
2. Parses Minimap2 alignment BAM
    1. Assigns each read to an arm (p or q) and into one of three zones
        A. in_20kb_kmer_zone (<= 20 kb): Expected to be covered by your 21-mer marker table.
        B. in_20kb_to_100kb_subtelomere (20-100 kb): Outside your 20 kb k-mer table, but inside the proximal subtelomere (captures resected fusions and explains why k-mers didn't fire).
        C. internal_gt_100kb (> 100 kb): Filtered out unless matched by k-mers or joined to a subtelomere (<= 100 kb) via an SA:Z: split alignment.
    2. Saves a read when a single_arm kmer call disagrees with minimap2 or maps outside of 20kb (shouldn't since kmer was unique to within 20kb subtelomere)
3. Checks union of all reads across both kmer and minimap2 methods writing verdict to "kmer_vs_minimap2_comparison.tsv" and any reads with multi-arm-kmer or multi-arm minmap2 subtelomeric split alignment (<= 100 kb) into fusion_and_split_candidates.tsv
4. Checks the discordant marker kmers and ranks each original arm-specific subtlomere-kmer from ref whether it caused a false call or out-of-window call (so we know if this kmer is part of variable region, so not good for arm-assignment) "discordant_kmer_marker_audit.tsv"

INPUT:
1. BAM - *minimap2.sorted.bam - alignment to WGS ref using minimap2 
2. TSV - *wgs_subtelomere.arm_calls.tsv - read arm assignment via kmer method
3. TSV - *subtelomere_arm_markers.k21.tsv - original kmers used to assign arms
4. BED - T2T-CHM13v2.0.20kb-subtelomere-telomere.bed - subtelomere-telomere boundary bed file used to create kmer
OUTPUT:
1. TSV - *kmer_vs_minimap2_comparison.tsv - 19 columns, comparison betweeb kmer and minimap2
    1. ReadID
    2. Verdict:
        A. CONCORDANT: K-mer single_arm matches MM2_Arm inside the 20 kb k-mer zone with no split alignment.
        B. CONCORDANT_ARM_but_mm2_gt_20kb: Both agree on the arm, but minimap2 places the read 20-100 kb from the telomere (flags k-mers hitting deeper than expected).
        C. DISCORDANT_MM2_TRUSTED_polymorphic_kmer: K-mer single_arm disagrees with MM2_Arm inside 20 kb, and minimap2 has MAPQ >= 20 and QueryCov >= 0.70 (donor-specific TAR haplotype).
        D. DISCORDANT_MM2_TRUSTED_kmer_hit_outside_20kb: minimap2 cleanly maps the read > 20 kb from the telomere on a different arm, indicating a duplicated block deeper in the genome.
        E. DISCORDANT_MM2_LOW_CONF_kmer_likely_right: K-mer disagrees with minimap2, but minimap2 has low MAPQ (< 20) or low query coverage (< 0.70).
        F. BOTH_MULTI_ARM_AND_MM2_SPLIT: Both k-mers and minimap2 SA:Z: confirm a multi-arm/split read.
        G. KMER_MULTI_ARM_mm2_single_locus: K-mers hit >= 2 arms, but minimap2 aligns continuously to a single locus without splitting (polymorphic TAR haplotype switch).
        H. MM2_SPLIT_kmer_single_or_low: minimap2 splits the read across two arms while k-mers hit only one arm (resected break or low-marker arm).
        I. MM2_ONLY_in_20kb_marker_gap: Read mapped inside 20 kb with 0 k-mer hits (true marker gap or ONT basecall error drop-out).
        J. MM2_ONLY_20kb_to_100kb_outside_kmer_window: Read mapped 20-100 kb from the telomere (expected miss because it lies outside the 20 kb marker table).
        K. MM2_ONLY_split_<zone> / KMER_ONLY_not_in_bam_100kb: Exclusive split or unmapped/deep-internal reads.
    3. K-mer Columns (KMER_Class, KMER_Arm, KMER_Hits, KMER_Sec_Arm, KMER_Sec_Hits, KMER_Note)
    4. Minimap2 Columns (MM2_Arm, MM2_Zone, MM2_Split_Arms, MM2_Split_Zones, MM2_Split_Strands, MM2_Split_MAPQs, MM2_Split_Geometry, MM2_Primary_MAPQ, MM2_QueryCov, MM2_AS_minus_XS, MM2_Dist_Tel.)
2. TSV - *fusion_and_split_candidates.tsv - 20 columns reads with structural rearrangement (multi mapping)
    1. same 19 columns as above, but with one new column Fusion_Support_Tier
        A. BOTH_AGREE_SPLIT:<geometry>: Highest-confidence rearrangements confirmed by both k-mers and minimap2 SA:Z: splits.
        B. MM2_ONLY_SPLIT_<zone>:<geometry> / MM2_ONLY_<zone>:<geometry>: Resected fusions/translocations (20–100 kb) or low-k-mer-density arm splits caught by minimap2.
        C. KMER_ONLY_MULTI:<kmer_class>: Multi-arm k-mer calls where minimap2 did not split the alignment.
3. TSV - *discordant_kmer_marker_audit.tsv - 6 columns Marker-kmer blacklist table
    - ranks the original arm-specific subtelomere kmer by how well it had matched minimap2 results
    
"""

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import re
import sys
import pysam

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
CIGAR_OPS = re.compile(r"(\d+)([MIDNSHP=X])")

# helper to reverse complement
def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]

# loads all original ref arm-subtelomere kmers for fast loopup in the final marker audit
def load_marker_metadata(markers_tsv: Path) -> tuple[dict[str, tuple[str, int, int]], int]:
    """Maps both forward and RC 21-mers -> (arm, rank, dist_from_telomere)."""
    fast_meta: dict[str, tuple[str, int, int]] = {}
    k = 0
    with open(markers_tsv, "r", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            g_seq = row["kmer_g_orient"].strip().upper()
            arm = row["arm"].strip()
            rank = int(row["rank"])
            dist = int(row["dist_from_telomere"])
            if not k:
                k = len(g_seq)
            fast_meta[g_seq] = (arm, rank, dist)
            fast_meta[revcomp(g_seq)] = (arm, rank, dist)
    return fast_meta, k

def load_telomere_boundaries(bed_path: Path, ref_lengths: dict[str, int]) -> dict[str, tuple[int, int]]:
    """
    Loads p-arm and q-arm telomere inner boundaries from a BED file.
    Expects BED columns: chrom, start, end (and optional name/arm).
    For each chromosome, stores (p_tel_end, q_tel_start):
      - p-arm subtelomere begins at p_tel_end (default 0)
      - q-arm subtelomere ends at q_tel_start (default chrom_len)
    """
    bounds: dict[str, list[int]] = {c: [0, clen] for c, clen in ref_lengths.items()}
    with open(bed_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("track"):
                continue
            parts = line.split("\t")
            chrom = parts[0]
            if chrom not in bounds:
                continue
            start, end = int(parts[1]), int(parts[2])
            clen = ref_lengths[chrom]
            # Decide if this telomere interval belongs to p-arm (left half) or q-arm (right half)
            if (start + end) / 2 < clen / 2:
                bounds[chrom][0] = max(bounds[chrom][0], end)
            else:
                bounds[chrom][1] = min(bounds[chrom][1], start)
    return {c: (vals[0], vals[1]) for c, vals in bounds.items()}

# determines if alignment was in 20kb, between 20kb - 100kb, or > 100kb from telomere boundary
def classify_coord_zone(chrom: str, start: int, end: int, tel_bounds: dict[str, tuple[int, int]], kmer_window: int = 20000, subtel_window: int = 100000) -> tuple[str, str, int]:
    """
    Computes distance into the subtelomere starting from the actual telomere junction
    (p_tel_end for p-arm, q_tel_start for q-arm).
    If an alignment sits inside the telomere repeat tract itself, distance is clamped to 0.
    """
    clean_chr = chrom.replace("chr", "")
    p_tel_end, q_tel_start = tel_bounds[chrom]

    dist_p = max(0, start - p_tel_end)
    dist_q = max(0, q_tel_start - end)

    if dist_p <= dist_q:
        arm = f"{clean_chr}p"
        dist = dist_p
    else:
        arm = f"{clean_chr}q"
        dist = dist_q

    if dist <= kmer_window:
        return arm, "in_20kb_kmer_zone", dist
    if dist <= subtel_window:
        return arm, "in_20kb_to_100kb_subtelomere", dist
    return f"{clean_chr}_internal", "internal_gt_100kb", dist

# extracts alignment info from CIGAR string: reference span (M/D/N/=/X), query span (M/I/S/=/X), and leading clip (S/H on first op) to position SA:Z: alignments in exact 5' → 3' read order.
def cigar_ref_and_query_span(cigar_str: str) -> tuple[int, int, int]:
    """Returns (ref_aligned_len, query_aligned_len, left_clip) from a CIGAR string."""
    ref_len = 0
    qry_len = 0
    left_clip = 0
    first = True
    for length_s, op in CIGAR_OPS.findall(cigar_str):
        length = int(length_s)
        if first and op in ("S", "H"):
            left_clip = length
        first = False
        if op in ("M", "D", "N", "=", "X"):
            ref_len += length
        if op in ("M", "I", "S", "=", "X"):
            qry_len += length
    return ref_len, qry_len, left_clip

# head-to-head, tail-to-tail, or same orientation between two arm alignments
def classify_bam_split_geometry(arm1: str, strand1: str, arm2: str, strand2: str) -> str:
    """
    Evaluates biological orientation of a 2-segment split read in T2T reference coordinates:
      - If arm1 == arm2 and strand1 != strand2:
          * Head-to-head sister chromatid fusion (both ends point into the telomere):
            ('q' on '+' -> 'q' on '-') OR ('p' on '-' -> 'p' on '+')
          * Tail-to-tail foldback / inverted duplication (pointing away from telomere):
            ('q' on '-' -> 'q' on '+') OR ('p' on '+' -> 'p' on '-')
      - If arm1 != arm2:
          * Inter-arm 'head_to_head_fusion', 'tail_to_tail', or 'same_orientation_translocation'
    """
    left_toward_tel = (arm1.endswith("q") and strand1 == "+") or (arm1.endswith("p") and strand1 == "-")
    right_away_tel = (arm2.endswith("p") and strand2 == "+") or (arm2.endswith("q") and strand2 == "-")

    if arm1 == arm2:
        if left_toward_tel and right_away_tel:
            return "sister_chromatid_head_to_head_fusion"
        return "sister_chromatid_tail_to_tail_foldback"

    if left_toward_tel and right_away_tel:
        return "head_to_head_fusion"
    if (not left_toward_tel) and (not right_away_tel):
        return "tail_to_tail"
    return "same_orientation_translocation"

# converts 1-based SAM positions to 0-based coordinates, assign arm, and distance to each split alignment
def parse_sa_tag(sa_str: str, tel_bounds: dict, kmer_win: int, subtel_win: int) -> list[dict]:
    segs = []
    for entry in sa_str.rstrip(";").split(";"):
        if not entry:
            continue
        chrom, pos_s, strand, cigar, mapq_s, _ = entry.split(",")
        ref_start = int(pos_s) - 1  # 0-based
        q_start, q_end, ref_len = 0, 0, 0
        leading_clip = True
        for length_s, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
            length = int(length_s)
            if op in ("S", "H"):
                if leading_clip:
                    q_start += length
            elif op in ("M", "=", "X"):
                leading_clip = False
                q_end += length
                ref_len += length
            elif op == "I":
                leading_clip = False
                q_end += length
            elif op in ("D", "N"):
                leading_clip = False
                ref_len += length
        q_end += q_start
        ref_end = ref_start + ref_len
        arm, zone, dist_tel = classify_coord_zone(chrom, ref_start, ref_end, tel_bounds, kmer_win, subtel_win)
        segs.append({
            "chrom": chrom,
            "arm": arm,
            "zone": zone,
            "strand": strand,
            "q_start": q_start,
            "q_end": q_end,
            "ref_start": ref_start,
            "ref_end": ref_end,
            "mapq": int(mapq_s),
            "dist_tel": dist_tel,
        })
    return segs

def is_ont_hairpin(
    s1: dict,
    s2: dict,
    max_ref_offset: int = 150,
    min_query_gap: int = -1500,
    max_query_gap: int = 500,
) -> bool:
    """
    Returns True if s1 -> s2 is a technical ONT pass-through hairpin:
      - Same chromosome arm, opposite strand
      - Query transition is either an overlap across the palindromic turnaround (min_query_gap <= q_gap < 0)
        or a small unaligned adapter gap (0 <= q_gap <= max_query_gap)
      - Both alignments turn around within max_ref_offset bp of the same genomic coordinate
    """
    if s1["arm"] != s2["arm"] or s1["strand"] == s2["strand"]:
        return False

    query_gap = s2["q_start"] - s1["q_end"]
    if not (min_query_gap <= query_gap <= max_query_gap):
        return False

    # Where s1 ends on the reference vs where s2 begins on the reference:
    #   '+' strand runs ref_start -> ref_end (breakpoint is at ref_end)
    #   '-' strand runs ref_end -> ref_start in 5'->3' read order (breakpoint is at ref_start)
    bp1 = s1["ref_end"] if s1["strand"] == "+" else s1["ref_start"]
    bp2 = s2["ref_start"] if s2["strand"] == "+" else s2["ref_end"]

    return abs(bp1 - bp2) <= max_ref_offset

def parse_args():
    parser = argparse.ArgumentParser(
        description="Benchmark K-mer calls vs minimap2 BAM across 20kb k-mer zone and 100kb subtelomere zone."
    )
    parser.add_argument("-b", "--bam", required=True, type=Path, help="Sorted, indexed minimap2 BAM against CHM13")
    parser.add_argument("-c", "--calls", required=True, type=Path, help="Existing wgs_subtelomere.arm_calls.tsv")
    parser.add_argument("-m", "--markers", required=True, type=Path, help="subtelomere_arm_markers.k21.tsv")
    parser.add_argument("-t", "--telomere-bed", required=True, type=Path, help="BED file of telomere repeat coordinates on reference")
    parser.add_argument("--name", required=True, type=str, help="name for file")
    parser.add_argument("-o", "--outdir", required=True, type=Path, help="Output directory")
    parser.add_argument("--kmer-window", type=int, default=20000, help="K-mer marker window in bp (default: 20000)")
    parser.add_argument("--subtel-window", type=int, default=100000, help="Extended subtelomere window in bp (default: 100000)")
    parser.add_argument("--min-mapq", type=int, default=20, help="MAPQ threshold for high-confidence minimap2 (default: 20)")
    parser.add_argument("--min-cov", type=float, default=0.70, help="Min aligned read fraction for minimap2 (default: 0.70)")
    return parser.parse_args()


def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    kmer_calls: dict[str, dict] = {}
    with open(args.calls, "r", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            kmer_calls[row["readID"]] = row
    print(f"Loaded {len(kmer_calls):,} K-mer read calls.", file=sys.stderr)

    mm2_calls: dict[str, dict] = {}
    discordant_seqs: dict[str, str] = {}

    with pysam.AlignmentFile(str(args.bam), "rb") as bam:
        ref_lengths = dict(zip(bam.references, bam.lengths))
        tel_bounds = load_telomere_boundaries(args.telomere_bed, ref_lengths)

        for aln in bam:
            if aln.is_secondary or aln.is_supplementary:
                continue

            qname = aln.query_name
            in_kmer = qname in kmer_calls

            if aln.is_unmapped:
                if in_kmer:
                    mm2_calls[qname] = {
                        "mm2_arm": "UNMAPPED", "mm2_zone": "unmapped", "mapq": 0, "qcov": 0.0,
                        "as_diff": 0, "has_sa": False, "dist_tel": -1,
                        "split_arms": "NA", "split_zones": "NA", "split_strands": "NA",
                        "split_mapqs": "NA", "mm2_split_geom": "NA",
                        "any_subtel_split": False, "is_hairpin": False,
                    }
                continue

            chrom = aln.reference_name
            arm_label, zone_label, dist_tel = classify_coord_zone(
                chrom, aln.reference_start, aln.reference_end, tel_bounds,
                args.kmer_window, args.subtel_window
            )

            has_sa = aln.has_tag("SA")
            split_arms = "NA"
            split_zones = "NA"
            split_strands = "NA"
            split_mapqs = "NA"
            mm2_split_geom = "NA"
            any_subtel_split = False
            is_hairpin = False

            if has_sa:
                p_strand = "-" if aln.is_reverse else "+"
                all_segs = [{
                    "chrom": chrom, "arm": arm_label, "zone": zone_label, "strand": p_strand,
                    "q_start": aln.query_alignment_start, "q_end": aln.query_alignment_end,
                    "ref_start": aln.reference_start, "ref_end": aln.reference_end,
                    "mapq": aln.mapping_quality, "dist_tel": dist_tel,
                }] + parse_sa_tag(aln.get_tag("SA"), tel_bounds, args.kmer_window, args.subtel_window)

                # Ignore tiny <250 bp supplementary artifacts and order 5' -> 3' along the read
                all_segs = [s for s in all_segs if (s["q_end"] - s["q_start"]) >= 250]
                all_segs.sort(key=lambda s: s["q_start"])

                # Collapse consecutive segments only when BOTH arm and strand are identical
                distinct_blocks = []
                for s in all_segs:
                    if not distinct_blocks or (
                        distinct_blocks[-1]["arm"] != s["arm"]
                        or distinct_blocks[-1]["strand"] != s["strand"]
                    ):
                        distinct_blocks.append(s)

                if len(distinct_blocks) >= 2:
                    if any(s["zone"] != "internal_gt_100kb" for s in distinct_blocks):
                        any_subtel_split = True
                        split_arms = "+".join(s["arm"] for s in distinct_blocks)
                        split_zones = "+".join(s["zone"] for s in distinct_blocks)
                        split_strands = "|".join(s["strand"] for s in distinct_blocks)
                        split_mapqs = "|".join(str(s["mapq"]) for s in distinct_blocks)

                        if len(distinct_blocks) == 2:
                            s1, s2 = distinct_blocks[0], distinct_blocks[1]
                            if is_ont_hairpin(s1, s2):
                                is_hairpin = True
                                mm2_split_geom = "ont_pass_through_hairpin"
                            elif s1["zone"] != "internal_gt_100kb" and s2["zone"] != "internal_gt_100kb":
                                mm2_split_geom = classify_bam_split_geometry(
                                    s1["arm"], s1["strand"], s2["arm"], s2["strand"]
                                )
                            else:
                                mm2_split_geom = "subtelomere_to_internal_break"
                        else:
                            mm2_split_geom = "complex_multi_segment"

            # Skip deep internal alignments (>100 kb) unless matched by k-mers or split with a subtelomere
            if zone_label == "internal_gt_100kb" and not in_kmer and not any_subtel_split:
                continue

            qlen = aln.infer_read_length() or len(aln.query_sequence or "")
            qcov = round(aln.query_alignment_length / qlen, 4) if qlen > 0 else 0.0
            as_score = aln.get_tag("AS") if aln.has_tag("AS") else 0
            xs_score = aln.get_tag("xs") if aln.has_tag("xs") else 0

            mm2_calls[qname] = {
                "mm2_arm": arm_label,
                "mm2_zone": zone_label,
                "mapq": aln.mapping_quality,
                "qcov": qcov,
                "as_diff": as_score - xs_score,
                "has_sa": has_sa,
                "dist_tel": dist_tel,
                "split_arms": split_arms,
                "split_zones": split_zones,
                "split_strands": split_strands,
                "split_mapqs": split_mapqs,
                "mm2_split_geom": mm2_split_geom,
                "any_subtel_split": any_subtel_split,
                "is_hairpin": is_hairpin,
            }

            if in_kmer and aln.query_sequence:
                k_row = kmer_calls[qname]
                if k_row["Classification"] == "single_arm" and (
                    k_row["Assigned_Arm"] != arm_label or zone_label != "in_20kb_kmer_zone"
                ):
                    discordant_seqs[qname] = aln.query_sequence.upper()

    all_read_ids = sorted(set(kmer_calls.keys()) | set(mm2_calls.keys()))
    out_comp = args.outdir / f"{args.name}.kmer_vs_minimap2_comparison.tsv"
    out_fusions = args.outdir / f"{args.name}.fusion_and_split_candidates.tsv"
    summary_counts: Counter[str] = Counter()
    fusion_counts: Counter[str] = Counter()
    trusted_mm2_discordant: dict[str, str] = {}

    multi_classes = {
        "putative_fusion",
        "putative_fusion_rearranged",
        "chimera_or_fusion_candidate",
        "same_strand_switch",
        "tail_to_tail_rearrangement",
    }

    with (
        open(out_comp, "w", newline="") as fout,
        open(out_fusions, "w", newline="") as ffus,
    ):
        writer = csv.writer(fout, delimiter="\t")
        fwriter = csv.writer(ffus, delimiter="\t")

        header = [
            "readID", "Verdict", "KMER_Class", "KMER_Arm", "KMER_Hits", "KMER_Sec_Arm", "KMER_Sec_Hits",
            "KMER_Note", "MM2_Arm", "MM2_Zone", "MM2_Split_Arms", "MM2_Split_Zones",
            "MM2_Split_Strands", "MM2_Split_MAPQs", "MM2_Split_Geometry",
            "MM2_Primary_MAPQ", "MM2_QueryCov", "MM2_AS_minus_XS", "MM2_Dist_Tel"
        ]
        writer.writerow(header)
        fwriter.writerow(["Fusion_Support_Tier"] + header)

        for rid in all_read_ids:
            k_row = kmer_calls.get(rid)
            m_row = mm2_calls.get(rid)

            k_cls = k_row["Classification"] if k_row else "NONE"
            k_arm = k_row["Assigned_Arm"] if k_row else "NONE"
            k_hits = k_row["Primary_Hits"] if k_row else 0
            k_sec = k_row["Secondary_Arm"] if k_row else "NA"
            k_sec_hits = k_row["Secondary_Hits"] if k_row else 0
            k_note = k_row.get("Note", "NA") if k_row else "NA"

            # Case 1: Read only in k-mer calls (not in subtelomeric BAM)
            if k_row and not m_row:
                verdict = "KMER_ONLY_not_in_bam_100kb"
                row_vals = [
                    rid, verdict, k_cls, k_arm, k_hits, k_sec, k_sec_hits, k_note,
                    "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA"
                ]
                summary_counts[verdict] += 1
                writer.writerow(row_vals)
                if k_cls in multi_classes:
                    tier = f"KMER_ONLY:{k_cls}"
                    fusion_counts[tier] += 1
                    fwriter.writerow([tier] + row_vals)
                continue

            # Case 2: Read only in minimap2 BAM (0 k-mer hits)
            if m_row and not k_row:
                if m_row["is_hairpin"]:
                    verdict = "ONT_PASS_THROUGH_HAIRPIN"
                elif m_row["any_subtel_split"]:
                    verdict = f"MM2_ONLY_split_{m_row['mm2_zone']}"
                elif m_row["mm2_zone"] == "in_20kb_kmer_zone":
                    verdict = "MM2_ONLY_in_20kb_marker_gap"
                else:
                    verdict = "MM2_ONLY_20kb_to_100kb_outside_kmer_window"

                row_vals = [
                    rid, verdict, "NONE", "NONE", 0, "NA", 0, "NA",
                    m_row["mm2_arm"], m_row["mm2_zone"], m_row["split_arms"], m_row["split_zones"],
                    m_row["split_strands"], m_row["split_mapqs"], m_row["mm2_split_geom"],
                    m_row["mapq"], m_row["qcov"], m_row["as_diff"], m_row["dist_tel"]
                ]
                summary_counts[verdict] += 1
                writer.writerow(row_vals)
                if m_row["is_hairpin"]:
                    tier = f"ONT_HAIRPIN_ARTIFACT:{m_row['mm2_zone']}"
                    fusion_counts[tier] += 1
                    fwriter.writerow([tier] + row_vals)
                elif m_row["any_subtel_split"]:
                    tier = f"MM2_ONLY_{m_row['mm2_zone']}:{m_row['mm2_split_geom']}"
                    fusion_counts[tier] += 1
                    fwriter.writerow([tier] + row_vals)
                continue

            # Case 3: Read evaluated by both k-mers and minimap2
            m_arm = m_row["mm2_arm"]
            m_zone = m_row["mm2_zone"]
            mm2_trusted = (m_row["mapq"] >= args.min_mapq and m_row["qcov"] >= args.min_cov)
            is_kmer_multi = k_cls in multi_classes

            if m_row["is_hairpin"]:
                verdict = "ONT_PASS_THROUGH_HAIRPIN"
            elif k_cls == "single_arm" and k_arm == m_arm and not m_row["any_subtel_split"]:
                if m_zone == "in_20kb_kmer_zone":
                    verdict = "CONCORDANT"
                else:
                    verdict = "CONCORDANT_ARM_but_mm2_gt_20kb"
            elif k_cls == "single_arm" and k_arm != m_arm and not m_row["any_subtel_split"]:
                if mm2_trusted:
                    verdict = (
                        "DISCORDANT_MM2_TRUSTED_polymorphic_kmer"
                        if m_zone == "in_20kb_kmer_zone"
                        else "DISCORDANT_MM2_TRUSTED_kmer_hit_outside_20kb"
                    )
                    trusted_mm2_discordant[rid] = f"{m_arm}({m_zone})"
                else:
                    verdict = "DISCORDANT_MM2_LOW_CONF_kmer_likely_right"
            elif is_kmer_multi and m_row["any_subtel_split"]:
                verdict = "BOTH_MULTI_ARM_AND_MM2_SPLIT"
            elif is_kmer_multi and not m_row["any_subtel_split"]:
                verdict = "KMER_MULTI_ARM_mm2_single_locus"
            elif m_row["any_subtel_split"]:
                verdict = "MM2_SPLIT_kmer_single_or_low"
            else:
                verdict = f"OTHER_{k_cls}"

            row_vals = [
                rid, verdict, k_cls, k_arm, k_hits, k_sec, k_sec_hits, k_note,
                m_arm, m_zone, m_row["split_arms"], m_row["split_zones"],
                m_row["split_strands"], m_row["split_mapqs"], m_row["mm2_split_geom"],
                m_row["mapq"], m_row["qcov"], m_row["as_diff"], m_row["dist_tel"]
            ]
            summary_counts[verdict] += 1
            writer.writerow(row_vals)

            if m_row["is_hairpin"]:
                tier = f"ONT_HAIRPIN_ARTIFACT:{m_zone}"
                fusion_counts[tier] += 1
                fwriter.writerow([tier] + row_vals)
            elif is_kmer_multi or m_row["any_subtel_split"]:
                if is_kmer_multi and m_row["any_subtel_split"]:
                    tier = f"BOTH_AGREE_SPLIT:{m_row['mm2_split_geom']}"
                elif is_kmer_multi:
                    tier = f"KMER_ONLY_MULTI:{k_cls}"
                else:
                    tier = f"MM2_ONLY_SPLIT_{m_zone}:{m_row['mm2_split_geom']}"
                fusion_counts[tier] += 1
                fwriter.writerow([tier] + row_vals)

    # Audit specific marker k-mers triggered on MM2-trusted discordant single-arm reads
    fast_meta, k = load_marker_metadata(args.markers)
    bad_marker_hits: Counter[tuple[str, int, int, str]] = Counter()
    bad_marker_targets: dict[tuple[str, int, int, str], Counter[str]] = defaultdict(Counter)

    for rid, true_mm2_info in trusted_mm2_discordant.items():
        seq = discordant_seqs.get(rid, "")
        k_arm = kmer_calls[rid]["Assigned_Arm"]
        seen_in_read = set()
        for i in range(len(seq) - k + 1):
            hit = fast_meta.get(seq[i : i + k])
            if hit and hit[0] == k_arm:
                sub = seq[i : i + k]
                rc = revcomp(sub)
                ck = sub if sub <= rc else rc
                key = (hit[0], hit[1], hit[2], ck)
                if key not in seen_in_read:
                    seen_in_read.add(key)
                    bad_marker_hits[key] += 1
                    bad_marker_targets[key][true_mm2_info] += 1

    out_audit = args.outdir / f"{args.name}.discordant_kmer_marker_audit.tsv"
    with open(out_audit, "w", newline="") as faudit:
        awriter = csv.writer(faudit, delimiter="\t")
        awriter.writerow([
            "Marker_Arm", "Rank", "Dist_From_Telomere", "Canonical_Kmer",
            "False_Positive_Reads", "True_MM2_Arms_And_Zones"
        ])
        for key, cnt in bad_marker_hits.most_common():
            m_arm, rank, dist, ck = key
            breakdown = ",".join(f"{a}:{n}" for a, n in bad_marker_targets[key].most_common())
            awriter.writerow([m_arm, rank, dist, ck, cnt, breakdown])

    print("\n=== Reconciliation Summary ===", file=sys.stderr)
    for v, cnt in summary_counts.most_common():
        print(f"  {v:48s}: {cnt:,}", file=sys.stderr)
    print("\n=== Fusion & Split Read Summary ===", file=sys.stderr)
    for t, cnt in fusion_counts.most_common():
        print(f"  {t:48s}: {cnt:,}", file=sys.stderr)

if __name__ == "__main__":
    main()