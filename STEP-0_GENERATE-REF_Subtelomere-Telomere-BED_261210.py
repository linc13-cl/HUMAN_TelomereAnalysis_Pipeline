#!/usr/bin/env python3

"""
ORIGINAL: DECEMBER 10, 2026
GOAL: Get telomere boundaries from a reference genome (similar to STEP-2_Extract-Telomere-seq-REGEX_261209.py)

PIPELINE (DEFAULT PARAMETERS):
1. Get list of G_motifs from KNOWN_TELOMRE_BASES + generate all possible 1 nt substitutions. if Motif is > 5nt, then also generate all possible 1nt deletions
(it is faster to genreate all possibility and look through it, than to use fuzzy allow mismatch)
2. Grab 10kb from either end of chromosome and orient it all in subtelomere --> telomere G-strand
3. Run sliding window regex search
    # NOTE: read is oriented in subtelomere --> telomere G-strand when passed in here
    # 1. traverse from telommere end and move backwards towards subtelomere by window
    # 2. check if window is greater than 70% (DEFAULT) telomeric motif, if so then start telomere sequence, if not then keep looking
    # 3. if telomere seq started, then if there are two consecutive windows where telomere motif is <70%, then we are in subtelomere
    # 4. use first (closest to subtelomere) telomere motif match as subtelomere-telomere junction
    # outputs 
    # 1. subtelomere-telomere junction

INPUT:
1. FASTA    - reference_genome.fasta   - Reference genome - one sequence per chromosome

OUTPUT:
1. BED    - *20kb-subtolmere.bed    - BED file with coordinates to extract 20kb of subtelomere sequence closest to the telomere boundary from reference genome
"""

import argparse
from pathlib import Path
import re
import sys
import pysam

KNOWN_TELOMERE_BASES = {
    "canonical": ["TTAGGG"],
    "known_variant": [
        "TTCGGG", "TTAGCG", "TCAGGG", "TTGGGG",
        "TTTGGG", "CTAGGG", "TGAGGG", "TTACGG", "TTAGGGG",
    ],
}

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

PRIMARY_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}

# Reverse complements a string
def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]

# Generates all possible 1nt substitutions for every TELOMERE MOTIF
# if motif is >5nt then also generate all possible 1nt deletions
# faster to do this and have it loaded in memory than to use fuzzy regex to allow mismatch
def generate_1mm_g_motifs(motif_dict: dict) -> list[str]:
    base_motifs = {m.upper() for grp in motif_dict.values() for m in grp}
    expanded = set(base_motifs)
    bases = ("A", "C", "G", "T")

    for m in base_motifs:
        for i in range(len(m)):
            for b in bases:
                expanded.add(m[:i] + b + m[i + 1 :])
            if len(m) > 5:
                expanded.add(m[:i] + m[i + 1 :])

    return sorted(expanded, key=len, reverse=True)

# returns percent of substring that is G-motif + extended
# finds all non-overlapping matches of G-Motif + extended and sums the length
def window_telo_fraction(subseq: str, g_rx: re.Pattern) -> float:
    if not subseq:
        return 0.0
    matched_bp = sum(len(m.group(0)) for m in g_rx.finditer(subseq))
    return matched_bp / len(subseq)

# used to identify subtelomere-telomere junction
# NOTE: read is oriented in subtelomere --> telomere G-strand when passed in here
# 1. traverse from telommere end and move backwards towards subtelomere by window
# 2. check if window is greater than 70% (DEFAULT) telomeric motif, if so then start telomere sequence, if not then keep looking
# 3. if telomere seq started, then if there are two consecutive windows where telomere motif is <70%, then we are in subtelomere
# 4. use first (closest to subtelomere) telomere motif match as subtelomere-telomere junction
# outputs 
# 1. Subtelomere-Telomere junction index
# 2. Telomere end (in case of adapters or non-telomere at end are skipped)
# 3. If boundary found
# most was carry over from STEP-2 script
def scan_3prime_telomere(seq: str, g_rx: re.Pattern, win_size: int = 50, step: int = 25, min_density: float = 0.70) -> tuple[int, int, bool]:
    """
    Walks backwards from the 3' tip (`seq_len` -> `0`) on a G-strand standardized slice
    (5' subtelomere -> 3' telomere).
    Returns (std_junction_idx, std_tip_idx, found_boundary).
    """
    seq_len = len(seq)
    in_telomere = False
    low_streak = 0 # keeps track to end telomere if we see more than two windows in a row with <70% telomere motif (G + extend)
    transition_end = seq_len
    telo_3prime_tip = seq_len

    for end_pos in range(seq_len, 0, -step):
        start_pos = max(0, end_pos - win_size)
        win = seq[start_pos:end_pos]
        if len(win) < 25:
            break

        frac = window_telo_fraction(win, g_rx)

        if not in_telomere:
            if frac >= min_density:
                in_telomere = True
                matches = list(g_rx.finditer(win))
                if matches:
                    telo_3prime_tip = start_pos + matches[-1].end()
            continue

        if frac < min_density:
            if low_streak == 0:
                transition_end = end_pos
            low_streak += 1
            if low_streak >= 2:
                slice_start = start_pos
                slice_end = min(seq_len, transition_end + step)
                matches = list(g_rx.finditer(seq[slice_start:slice_end]))
                junction_idx = (slice_start + matches[0].start()) if matches else transition_end
                return junction_idx, telo_3prime_tip, True
        else:
            low_streak = 0

    return seq_len, seq_len, False


def parse_args():
    parser = argparse.ArgumentParser(
        description="Call telomere-subtelomere boundaries on T2T-CHM13 reference ends and output 20kb subtelomere BED."
    )
    parser.add_argument("-r", "--ref", required=True, type=Path, help="Reference genome FASTA (e.g., chm13v2.0.fa)")
    parser.add_argument("-o", "--out-bed", required=True, type=Path, help="Output 6-column BED file")
    parser.add_argument("--summary-tsv", type=Path, default=None, help="Optional QC TSV of detected ref telomeres")
    parser.add_argument("--scan-bp", type=int, default=10000, help="Bases at each chrom end to scan (default: 10000)")
    parser.add_argument("--anchor-len", type=int, default=20000, help="Subtelomere anchor length in bp (default: 20000)")
    parser.add_argument("-w", "--win-size", type=int, default=50, help="Sliding window size in bp (default: 50)")
    parser.add_argument("--step", type=int, default=25, help="Sliding window step in bp (default: 25)")
    parser.add_argument("-d", "--min-density", type=float, default=0.70, help="Min telomere density (default: 0.70)")
    parser.add_argument("--exact", action="store_true", help="Disable 1-nt mismatch tolerance")
    parser.add_argument("--all-contigs", action="store_true", help="Include chrM/alt contigs (default: chr1-22,X,Y only)")
    return parser.parse_args()


def main():
    args = parse_args()
    args.out_bed.parent.mkdir(parents=True, exist_ok=True)

    if args.exact:
        g_motifs = sorted(
            {m.upper() for grp in KNOWN_TELOMERE_BASES.values() for m in grp},
            key=len,
            reverse=True,
        )
    else:
        g_motifs = generate_1mm_g_motifs(KNOWN_TELOMERE_BASES)

    g_rx = re.compile("|".join(g_motifs), re.IGNORECASE)

    bed_rows = []
    qc_rows = []

    with pysam.FastaFile(str(args.ref)) as fa:
        for chrom in fa.references:
            if not args.all_contigs and chrom not in PRIMARY_CHROMS:
                continue

            chr_len = fa.get_reference_length(chrom)
            arm_prefix = chrom.replace("chr", "")
            scan_len = min(args.scan_bp, chr_len)

            # --- 1. p-arm (5' end of chromosome: C-strand in ref -> RC to G-strand) ---
            p_slice = fa.fetch(chrom, 0, scan_len)
            p_std = revcomp(p_slice)
            p_std_junc, p_std_tip, p_ok = scan_3prime_telomere(
                p_std, g_rx, win_size=args.win_size, step=args.step, min_density=args.min_density
            )

            if p_ok:
                # Map standardized index back to forward reference coordinates
                boundary_p = scan_len - p_std_junc
                telo_tip_p = scan_len - p_std_tip
                ref_telo_len_p = boundary_p - telo_tip_p
                bed_start = boundary_p
                bed_end = min(chr_len, boundary_p + args.anchor_len)

                bed_rows.append(f"{chrom}\t{bed_start}\t{bed_end}\t{arm_prefix}p\t0\t-\n")
                qc_rows.append(
                    f"{chrom}\t{arm_prefix}p\t-\t{telo_tip_p}\t{boundary_p}\t{ref_telo_len_p}\t{bed_start}\t{bed_end}\n"
                )
            else:
                print(f"[WARN] No p-arm telomere boundary found on {chrom}", file=sys.stderr)

            # --- 2. q-arm (3' end of chromosome: already G-strand in ref) ---
            q_offset = max(0, chr_len - scan_len)
            q_slice = fa.fetch(chrom, q_offset, chr_len)
            q_std_junc, q_std_tip, q_ok = scan_3prime_telomere(
                q_slice, g_rx, win_size=args.win_size, step=args.step, min_density=args.min_density
            )

            if q_ok:
                boundary_q = q_offset + q_std_junc
                telo_tip_q = q_offset + q_std_tip
                ref_telo_len_q = telo_tip_q - boundary_q
                bed_start = max(0, boundary_q - args.anchor_len)
                bed_end = boundary_q

                bed_rows.append(f"{chrom}\t{bed_start}\t{bed_end}\t{arm_prefix}q\t0\t+\n")
                qc_rows.append(
                    f"{chrom}\t{arm_prefix}q\t+\t{boundary_q}\t{telo_tip_q}\t{ref_telo_len_q}\t{bed_start}\t{bed_end}\n"
                )
            else:
                print(f"[WARN] No q-arm telomere boundary found on {chrom}", file=sys.stderr)

    with open(args.out_bed, "w") as fout:
        fout.writelines(bed_rows)

    if args.summary_tsv:
        args.summary_tsv.parent.mkdir(parents=True, exist_ok=True)
        with open(args.summary_tsv, "w") as fqc:
            fqc.write(
                "chrom\tarm\tstrand\tref_telo_start\tref_telo_end\tref_telo_len\tanchor_start\tanchor_end\n"
            )
            fqc.writelines(qc_rows)

    print(f"Wrote {len(bed_rows)} chromosome arm intervals to {args.out_bed}", file=sys.stderr)


if __name__ == "__main__":
    main()