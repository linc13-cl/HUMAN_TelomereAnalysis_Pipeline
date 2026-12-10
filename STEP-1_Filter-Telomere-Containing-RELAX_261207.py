#!/usr/bin/env python3

"""
ORIGINAL: December 7, 2026
GOAL: Filter WGS dataset for all possible telomere containing reads
- super relaxed to ensure we do not miss any telomere sequences, so will need more stringent filtering later
PIPELINE (DEFAULT PARAMETERS):
1. Looks at 200nt on start and end of read
2. Uses regex to find all blocks that have 4 continous repeats (can be any variant, but must be same strand G/C), as long as 1 block found = telomere read
3. It then uses regex to get a count of either G or C motif in all the blocks found (ex. prev found 10blocks of 4 repeats = checks all 40 motifs)
4. If both head and tail got matched for "telomere" it gets labeled as "both". Whichever end has the most motifs (G/C), will determine strand (G or C). motif counts are from both ends
5. If Head or tail, then label is based on the strand identified and motif count is only for that end of the read
OUTPUT:
1. FASTA    - telomere_candidates.fasta - all reads identified as containing at least 1 consecutive block of 4 repeats within 200bp of ends
2. TSV      - telomere_stats.tsv        - read_id, strand, location, num_g_motif, num_c_motif, read_length
"""

import argparse
import gzip
from pathlib import Path
import re
import sys
import pysam

# known telomere variants, all in this list will be used to identify possible telomere sequences
KNOWN_TELOMERE_BASES = {
    "canonical": [
        "TTAGGG",
    ],
    "known_variant": [
        "TTCGGG",
        "TTAGCG",
        "TCAGGG",
        "TTGGGG",
        "TTTGGG",
        "CTAGGG",
        "TGAGGG",
        "TTACGG",
        "TTAGGGG",
    ],
}

# reverse complements the string
def revcomp(seq: str) -> str:
    COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn") # links each base with its waston-crick pair
    return seq.translate(COMPLEMENT)[::-1] # uses complement to get pair and reverses string order

# to build the regex dictionary of all the variants, reverse complement, and all possible groups of 4 repeats
# this allows the 4 consecutive repeats to be from any variant, but smae strandness
def build_strand_regexes(motif_dict: dict, min_repeats: int = 4) -> tuple[re.Pattern, re.Pattern]:
    """
    Returns separate compiled regexes for G-strand and C-strand repeats
    so the exact matched strand ('G' or 'C') can be recorded directly.
    """
    g_motifs = {motif.upper() for group in motif_dict.values() for motif in group} # saves all motifs in "KNOWN_TELOMRES" into a set (removes duplicates)
    g_sorted = sorted(g_motifs, key=len, reverse=True) # sort it so the longest motifs are first to avoid double counting short ones that are within long ones
    c_sorted = [revcomp(m) for m in g_sorted] # generate a reverse complement version for C-strand

    # generate a regex string for G and C motifs
    # {'|'.join(g_sorted)} = joins all motifs in set together with "|" so they are "or"s
    # (?:...) = turns into a non-capturing group to save memory
    # {{{min_repeats},}} = must match proceeding group at least > min_repeats
    g_unit_pat = "|".join(g_sorted)
    c_unit_pat = "|".join(c_sorted)

    # regex for searching with min repeats in a row
    g_array_regex = re.compile(f"(?:{g_unit_pat}){{{min_repeats},}}", re.IGNORECASE)
    c_array_regex = re.compile(f"(?:{c_unit_pat}){{{min_repeats},}}", re.IGNORECASE)
    # counts how many individual motifs were found
    g_unit_regex = re.compile(g_unit_pat, re.IGNORECASE)
    c_unit_regex = re.compile(c_unit_pat, re.IGNORECASE)

    return g_array_regex, c_array_regex, g_unit_regex, c_unit_regex

# identifies what strand the "telomere" read may be
def classify_end(subseq: str, g_array_regex: re.Pattern, c_array_regex: re.Pattern, g_unit_regex: re.Pattern, c_unit_regex: re.Pattern) -> tuple[str | None, int, int]:
    """
    Counts individual repeat motifs inside contiguous arrays (>= min_repeats).
    Returns (strand_label, g_repeats, c_repeats) where minimum passing count is `min_repeats` (default 4).
    """
    g_repeats = sum(
        len(g_unit_regex.findall(m.group(0))) for m in g_array_regex.finditer(subseq)
    )
    c_repeats = sum(
        len(c_unit_regex.findall(m.group(0))) for m in c_array_regex.finditer(subseq)
    )

    if g_repeats == 0 and c_repeats == 0: # no matches at all
        return None, 0, 0
    if g_repeats > c_repeats: # more G motif matches, then G-strand
        return "G", g_repeats, c_repeats
    if c_repeats > g_repeats: # more C motif matches, then C-strand
        return "C", g_repeats, c_repeats
    return "G/C", g_repeats, c_repeats # if they equal then it is unknown

def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract telomere-containing reads (using only regex and at least default 4 repeats within 200bp of ends) to plain FASTA and log strand/location stats to TSV.")
    parser.add_argument("-i", "--input", required=True, type=Path, help="Input FASTQ or FASTA (.gz or plain)")
    parser.add_argument("-s", "--sample", required=True, help="Sample name prefix")
    parser.add_argument("-o", "--outdir", required=True, type=Path, help="Output directory")
    parser.add_argument("-w", "--window", type=int, default=200, help="End search window in bp (default: 200)")
    parser.add_argument("-r", "--repeats", type=int, default=4, help="Min consecutive repeats (default: 4)")
    return parser.parse_args()

def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    out_fasta = args.outdir / f"{args.sample}.telomere_candidates.fasta"
    out_tsv = args.outdir / f"{args.sample}.telomere_stats.tsv"

    g_array_rx, c_array_rx, g_unit_rx, c_unit_rx = build_strand_regexes(KNOWN_TELOMERE_BASES, min_repeats=args.repeats)
    window = args.window

    total_reads = 0
    kept_reads = 0

    with pysam.FastxFile(str(args.input)) as fin, \
         open(out_fasta, "w") as fout_fa, \
         open(out_tsv, "w") as fout_tsv:

        fout_tsv.write("read_id\tstrand\tlocation\tnum_g_motif\tnum_c_motif\tread_length\n")

        for entry in fin:
            total_reads += 1
            seq = entry.sequence
            seq_len = len(seq)

            head = seq[:window]
            tail = seq[-window:] if seq_len > window else ""

            head_strand, head_g, head_c = classify_end(head, g_array_rx, c_array_rx, g_unit_rx, c_unit_rx)
            tail_strand, tail_g, tail_c = (
                classify_end(tail, g_array_rx, c_array_rx, g_unit_rx, c_unit_rx)
                if tail
                else (None, 0, 0)
            )

            if not head_strand and not tail_strand:
                continue

            kept_reads += 1
            head_total = head_g + head_c
            tail_total = tail_g + tail_c
            g_motif = 0
            c_motif = 0

            if head_strand and tail_strand:
                location = "both"
                g_motif = head_g + tail_g
                c_motif = head_c + tail_c
                if head_total > tail_total:
                    strand = head_strand
                elif tail_total > head_total:
                    strand = tail_strand
                else:
                    strand = head_strand if head_strand == tail_strand else "G/C"
            elif head_strand:
                location = "start"
                strand = head_strand
                g_motif = head_g
                c_motif = head_c
            else:
                location = "end"
                strand = tail_strand
                g_motif = tail_g
                c_motif = tail_c

            header = f"{entry.name} {entry.comment}".strip() if entry.comment else entry.name
            fout_fa.write(f">{header}\n{seq}\n")
            fout_tsv.write(
                f"{entry.name}\t{strand}\t{location}\t{g_motif}\t{c_motif}\t{seq_len}\n"
            )

    print(
        f"[{args.sample}] Processed {total_reads:,} reads -> Kept {kept_reads:,} reads\n"
        f"  FASTA: {out_fasta}\n"
        f"  Stats: {out_tsv}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()