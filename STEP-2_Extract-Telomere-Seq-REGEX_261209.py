#!/usr/bin/env python3

"""
ORIGINAL: DECEMBER 9, 2026
GOAL: To extract pure telomere sequence from the reads and output telomere length stats

PIPELINE (DEFAULT PARAMETERS):
1. Extract metadata from "STEP-1_Filter_Telomere-Containing..." *.telomere_stats.tsv
2. Get list of G_motifs from KNOWN_TELOMRE_BASES + generate all possible 1 nt substitutions. if Motif is > 5nt, then also generate all possible 1nt deletions
(it is faster to genreate all possibility and look through it, than to use fuzzy allow mismatch)
3. Orient read so all are "Subtelommere --> telomere" G strand 
4. Run sliding window regex search
    # NOTE: read is oriented in subtelomere --> telomere G-strand when passed in here
    # 1. traverse from telommere end and move backwards towards subtelomere by window
    # 2. check if window is greater than 70% (DEFAULT) telomeric motif, if so then start telomere sequence, if not then keep looking
    # 3. if telomere seq started, then if there are two consecutive windows where telomere motif is <70%, then we are in subtelomere
    # 4. use first (closest to subtelomere) telomere motif match as subtelomere-telomere junction
    # outputs 
    # 1. subtelomere-telomere junction
    # 2. telomere end (in case of adapters or non-telomere at end are skipped)
    # 3. if it is pure_telomere, subtelomere-telomere, no_telomere_array 

INPUT:
1. TSV      - *.telomere_stats.tsv          - metadata from "STEP-1_Filter_Telomere-Containing..."
2. FASTA    - *.telomere_candidates.fasta   - only reads that contain telomeric sequences from "STEP-1_Filter_Telomere-Containing..."

OUTPUT:
1. FASTA    - *.subtelo_anchored_telomeres.fasta    - telomere sequences of those that have a subtelomere anchor (subtelomere not included)
2. TSV      - *.telomere_analysis.tsv               - 
    1. readID           = all reads that were flagged as having telomere sequences
    2. Orientation_adj  = if read is in *subtelo_anchor.fasta, then this was the manipulation performed (None = original read orientation, RC = reverse_complemented)
    3. Strand           = G, C, or G/C of original read
    4. Type             = pure_telomere (includes those with <100bp subtelomere), subtelomere-telomere, no_telomere_array
    5. Telomere_Len     = length of telomere
    6. Subtelomere_Len  = lenght of subteloere
    7. Read_Len         = original read length
    8. Subtelomere_End  = position in original read orientation where subtelomere-telomere junction is
    9. Telomere_End     = position in original read orientation where telomere ended (after this would be non-telomere adapters or etc)
    10.Canonical_Frac   = % of telomere that was the original true TTAGGG motif
"""

import argparse
import csv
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

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn") # used to turn base into its complement
CANONICAL_RX = re.compile(r"TTAGGG", re.IGNORECASE)

# Reverse complements a string
def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]

# Generates all possible 1nt substitutions for every TELOMERE MOTIF
# if motif is >5nt then also generate all possible 1nt deletions
# faster to do this and have it loaded in memory than to use fuzzy regex to allow mismatch
def generate_1mm_g_motifs(motif_dict: dict) -> list[str]:
    base_motifs = {m.upper() for grp in motif_dict.values() for m in grp}
    expanded = set(base_motifs) # use set to prevent duplicates
    bases = ("A", "C", "G", "T")

    for m in base_motifs: # for every motif
        for i in range(len(m)): # for every index in motif
            for b in bases: # for every base possible
                expanded.add(m[:i] + b + m[i + 1 :]) # add the subsituted base, set will ensure no duplicates
            if len(m) > 5: # if motif is longer than 5, then also add in the motif with 1nt deletion in every position
                expanded.add(m[:i] + m[i + 1 :])
    return sorted(expanded, key=len, reverse=True) # always sort so longest is first, this removed that possiblity first if matched so you don't repeat with a smaller motif

# returns percent of substring that is G-motif + extended
# finds all non-overlapping matches of G-Motif + extended
def window_telo_fraction(subseq: str, g_rx: re.Pattern) -> float:
    if not subseq:
        return 0.0
    matched_bp = sum(len(m.group(0)) for m in g_rx.finditer(subseq)) # sums length of all motifs found (non-overlappiong)
    return matched_bp / len(subseq)

# used to identify subtelomere-telomere junction
# NOTE: read is oriented in subtelomere --> telomere G-strand when passed in here
# 1. traverse from telommere end and move backwards towards subtelomere by window
# 2. check if window is greater than 70% (DEFAULT) telomeric motif, if so then start telomere sequence, if not then keep looking
# 3. if telomere seq started, then if there are two consecutive windows where telomere motif is <70%, then we are in subtelomere
# 4. use first (closest to subtelomere) telomere motif match as subtelomere-telomere junction
# outputs 
# 1. subtelomere-telomere junction
# 2. telomere end (in case of adapters or non-telomere at end are skipped)
# 3. if it is pure_telomere, subtelomere-telomere, no_telomere_array 
def scan_3prime_telomere(seq: str, g_rx: re.Pattern, win_size: int = 50, step: int = 25, min_density: float = 0.70, min_subtelo_bp: int = 100) -> tuple[int, int, str]:
    """
    Walks backwards from the 3' tip (`seq_len` -> `0`) on a G-strand standardized read
    (5' subtelomere -> 3' telomere).
    Returns (std_junction_idx, std_tip_idx, read_type).
    """
    seq_len = len(seq)
    in_telomere = False # boolean for when we enter telomere sequence
    low_streak = 0 # keeps track to end telomere if we see more than two windows in a row with <70% telomere motif (G + extend)
    transition_end = seq_len
    telo_3prime_tip = seq_len

    for end_pos in range(seq_len, 0, -step): # loop from end of sequence (as all reads are in subtelomere --> telomere G-strand orientation)
        start_pos = max(0, end_pos - win_size) 
        win = seq[start_pos:end_pos]
        if len(win) < 25: # stop script if window is smaller than 25nt
            break

        frac = window_telo_fraction(win, g_rx) # gets percentage of telomere motif in window

        if not in_telomere: # ignores end of telomere that may be adapter, so keeps searching until we hit window with >70% or "telomere"
            if frac >= min_density: # if G-motif % is greater than min, then we are in telomere
                in_telomere = True # set boolean to ture
                matches = list(g_rx.finditer(win)) # get a list of the matches
                if matches: # technically they should all have matches as that is how frac passes min, but to be safe
                    telo_3prime_tip = start_pos + matches[-1].end() # set start of telomere as position of last match (since we are searching in sub --> telo orientation)
            continue

        if frac < min_density: # if percentage of telomere motif is smaller than min 
            if low_streak == 0: # if first time we see a low motif window
                transition_end = end_pos # save the end position as "subtelomere start"
            low_streak += 1 # increase low streak (as you can keep looking as long as we don't get two low windows)
            if low_streak >= 2: # if we have now seen two low windows (this check includes the current window), then we need to break as we are in subtelomere
                slice_start = start_pos 
                slice_end = min(seq_len, transition_end + step)
                matches = list(g_rx.finditer(seq[slice_start:slice_end])) # look from current window to the previous window that had low telomere motif for matches
                junction_idx = (slice_start + matches[0].start()) if matches else transition_end # subtelomere-telomere junction is where first telomere motif was found (as we are traversing sub --> telo in reverse)
                read_type = "subtelomere-telomere" if junction_idx >= min_subtelo_bp else "pure_telomere"
                return junction_idx, telo_3prime_tip, read_type # end search
        else: # if window is > min telomere motif, then keep low_streak at 0, this rests the low streak so only if two windows are consectively low do we call subtelomere
            low_streak = 0

    if not in_telomere: # if we reach end of read and no telomere was found, then exit with no_telomere
        return seq_len, seq_len, "no_telomere_array"

    # else if read is purely telomere (excluding any adapter or non-telomere seq at telomere ene)
    matches = list(g_rx.finditer(seq[:win_size])) # search for motifs from start of read to window size (this would be from "subtelo" end)
    junction_idx = matches[0].start() if matches else 0 # get first telomeric motif match (telomere motif cloeset to subtelo read start)
    read_type = "subtelomere-telomere" if junction_idx >= min_subtelo_bp else "pure_telomere" # only call subtelomere if remaining seq is > accepted subtelo length, if not then call as pure_telomere
    return junction_idx, telo_3prime_tip, read_type


def load_stats_tsv(tsv_path: Path) -> dict[str, dict]:
    meta = {}
    with open(tsv_path, "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            meta[row["read_id"]] = row
    return meta


def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract telomere sequences from subtelomere-containing reads and log original-read positions."
    )
    parser.add_argument("-f", "--fasta", required=True, type=Path, help="Candidate FASTA from Script 1")
    parser.add_argument("-t", "--tsv", required=True, type=Path, help="Candidate stats TSV from Script 1")
    parser.add_argument("-s", "--sample", required=True, help="Sample prefix")
    parser.add_argument("-o", "--outdir", required=True, type=Path, help="Output directory")
    parser.add_argument("-w", "--win-size", type=int, default=50, help="Sliding window size in bp (default: 50)")
    parser.add_argument("--step", type=int, default=25, help="Sliding window step in bp (default: 25)")
    parser.add_argument("-d", "--min-density", type=float, default=0.70, help="Min telomere density (default: 0.70)")
    parser.add_argument(
        "-m", "--min-subtelo", type=int, default=100,
        help="Min 5' non-telomere bases required to classify as subtelomere-telomere (default: 100)",
    )
    parser.add_argument("--exact", action="store_true", help="Disable 1-nt mismatch tolerance")
    return parser.parse_args()


def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    meta_by_id = load_stats_tsv(args.tsv)

    if args.exact:
        g_motifs = sorted(
            {m.upper() for grp in KNOWN_TELOMERE_BASES.values() for m in grp},
            key=len,
            reverse=True,
        )
    else:
        g_motifs = generate_1mm_g_motifs(KNOWN_TELOMERE_BASES)

    g_rx = re.compile("|".join(g_motifs), re.IGNORECASE)

    out_telo_fa = args.outdir / f"{args.sample}.subtelo_anchored_telomeres.fasta"
    out_summary_tsv = args.outdir / f"{args.sample}.telomere_analysis.tsv"

    counts = {"subtelomere-telomere": 0, "pure_telomere": 0, "artifact": 0}

    with pysam.FastxFile(str(args.fasta)) as fin, \
         open(out_telo_fa, "w") as fout_fa, \
         open(out_summary_tsv, "w") as fout_tsv:

        fout_tsv.write(
            "readID\tOrientation_adj\tStrand\tType\t"
            "Telomere_Len\tSubtelomere_Len\tRead_Len\t"
            "Subtelomere_End\tTelomere_End\tCanonical_Frac\n"
        )

        for entry in fin:
            info = meta_by_id.get(entry.name)
            if not info:
                continue

            orig_strand = info["strand"]
            orig_loc = info["location"]
            orig_seq = entry.sequence
            seq_len = len(orig_seq)

            if orig_strand == "G/C":
                counts["artifact"] += 1
                fout_tsv.write(
                    f"{entry.name}\tnone\t{orig_strand}\tartifact\t0\t0\t{seq_len}\tNA\tNA\t0.000\n"
                )
                continue

            if orig_strand == "C":
                std_seq = revcomp(orig_seq)
                orient_adj = "RC"
                is_canonical_orient = orig_loc in ("start", "both")
            else:
                std_seq = orig_seq
                orient_adj = "none"
                is_canonical_orient = orig_loc in ("end", "both")

            if not is_canonical_orient:
                counts["artifact"] += 1
                fout_tsv.write(
                    f"{entry.name}\t{orient_adj}\t{orig_strand}\tartifact\t0\t0\t{seq_len}\tNA\tNA\t0.000\n"
                )
                continue

            std_junction, std_tip, read_type = scan_3prime_telomere(
                std_seq,
                g_rx,
                win_size=args.win_size,
                step=args.step,
                min_density=args.min_density,
                min_subtelo_bp=args.min_subtelo,
            )

            if read_type == "no_telomere_array":
                counts["artifact"] += 1
                fout_tsv.write(
                    f"{entry.name}\t{orient_adj}\t{orig_strand}\tartifact\t0\t0\t{seq_len}\tNA\tNA\t0.000\n"
                )
                continue

            # Map biological landmarks back to original read positions
            if orient_adj == "RC":
                orig_subtelo_end = seq_len - std_junction
                orig_telo_end = seq_len - std_tip
            else:
                orig_subtelo_end = std_junction
                orig_telo_end = std_tip

            telo_seq_g = std_seq[std_junction:std_tip]
            telo_len = len(telo_seq_g)
            subtelo_len = std_junction

            canon_bp = len(CANONICAL_RX.findall(telo_seq_g)) * 6
            canon_frac = (canon_bp / telo_len) if telo_len > 0 else 0.0

            subtelo_end_str = str(orig_subtelo_end) if read_type == "subtelomere-telomere" else "NA"

            if read_type == "subtelomere-telomere":
                counts["subtelomere-telomere"] += 1
                fout_fa.write(
                    f">{entry.name} orient={orient_adj} subtelo_end={orig_subtelo_end} "
                    f"telo_end={orig_telo_end} telo_len={telo_len}\n"
                    f"{telo_seq_g}\n"
                )
            else:
                counts["pure_telomere"] += 1

            fout_tsv.write(
                f"{entry.name}\t{orient_adj}\t{orig_strand}\t{read_type}\t"
                f"{telo_len}\t{subtelo_len}\t{seq_len}\t"
                f"{subtelo_end_str}\t{orig_telo_end}\t{canon_frac:.3f}\n"
            )

    print(
        f"[{args.sample}] Complete:\n"
        f"  subtelomere-telomere (>={args.min_subtelo} bp non-telo): {counts['subtelomere-telomere']:,} -> {out_telo_fa}\n"
        f"  pure_telomere (<{args.min_subtelo} bp non-telo):         {counts['pure_telomere']:,}\n"
        f"  artifact / non-canonical:                      {counts['artifact']:,}\n"
        f"  Stats TSV:                                     {out_summary_tsv}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()