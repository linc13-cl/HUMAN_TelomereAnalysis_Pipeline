#!/usr/bin/env python3

"""
ORIGINAL: DECEMBER 11, 2026
GOAL: Identify chromosome arm specific markers from the reference subtelomere fasta

PIPELINE (DEFAULT PARAMETERS):
1. Indexes every possible k-mer across all 48 arms and filters out any k-mers that appears >1 anywhere in other chromosome arms
    1. kmer cannot show up in other subtelomere arm
    2. even if kmer is unique to one arm, if it shows up in tandem it is not considered (in case of sample differences in tandem repeats)
2. Checks chromosome arm unique kmers to entire genome (ensures there k-mers are unique to arms) (checks reverse complement as well)
3. Walks backwards from telomere end and picks non-overlapping unique k-mers closest to the telomere

INPUT:
1. FASTA    - *.subtelomere_20kb.G_oriented.fa   - One subtelomere per arm fasta, only 20kb closet to the telomere boundary

OUTPUT:
1. TSV    - *subtelomere_arm_markers.k{kmer-size}.tsv    - list of non-overlapping single-copy kmers for each chromosome arm closest to telomere junction (rank = 1 is closeset to telomere)
    1. arm      =   chromosome arm
    2. ramk     =   rank of distance from telomere (1 = closest to telomere)
    3. dist_from_telomere   =   distance in bp from telomere-subtelomere junction (0 is junction)
    4. pos_in_20kb          =   0-based start index of kmer in the 20kb subtelomere-telomere oriented subtelomere FASTA
    5. kmer_g_orient        =   exact kmer sequence in (subtelomere -> telomere G-strand orientation)
    6. canonical_kmer       =   checks g_orient and the reverse complement, and saves the one that is first alphabetically (used when you need to check both orientations in the kmer search for arm assignment)
2.  TSV     - subtelomere_arm_summary.k{k}.tsv      - per arm stats (how quickly each arm diverges from another)
    1. arm      =   chromosome arm
    2. seq_len  =   length of subtelomere in fasta (should be 20kb by default)
    3. total_unique_kmers   =   total # of single-copy kmers (including overlapping) in subtelomere segment
    4. dist_1st_marker      =   distance in bo from telomere junction to the first unique marker (min subtelomere length to identify this arm)
    5. dist_5th_marker      =   "" but required to accumulate 5 NON-OVERLAPPING markers
    6. dist_10th_marker     =   "" 10 NON-OVERLAPPING markers (high confidence)
    7. status               =   classification: resolved (>= 10 non-overlapping makers), low_markers (1-9), unresolved_in_20kb (0 unique markers)
"""
import argparse
from collections import defaultdict
from pathlib import Path
import sys
import pysam

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]

# Compares kmer and rev_comp, returns the one that comes first alphabetically
# This is stored so when you later check for arm specific markers it just takes the one that comes first as both orientations will be checked anyways
def canonical_kmer(kmer: str) -> str:
    rc = revcomp(kmer)
    return kmer if kmer <= rc else rc


def parse_args():
    parser = argparse.ArgumentParser(
        description="Find arm-specific k-mer markers closest to the telomere-subtelomere junction."
    )
    parser.add_argument(
        "-s", "--subtelomeres", required=True, type=Path,
        help="20kb G-oriented subtelomere FASTA (from bedtools getfasta)"
    )
    parser.add_argument(
        "-o", "--outdir", required=True, type=Path,
        help="Output directory"
    )
    parser.add_argument(
        "-k", "--kmer-size", type=int, default=21,
        help="K-mer length (default: 21; good balance for ONT Q20+ reads)"
    )
    parser.add_argument(
        "-n", "--max-markers", type=int, default=25,
        help="Max non-overlapping closest markers to export per arm (default: 25)"
    )
    parser.add_argument(
        "--genome-fa", type=Path, default=None,
        help="Optional full T2T-CHM13 FASTA to verify markers are single-copy genome-wide"
    )
    return parser.parse_args()


def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    k = args.kmer_size

    # 1. Load all 48 subtelomere sequences (oriented 5' subtelomere -> 3' telomere junction)
    arm_seqs: dict[str, str] = {}
    with pysam.FastxFile(str(args.subtelomeres)) as fin:
        for entry in fin:
            # Clean header e.g. '1p(-)' -> '1p'
            arm = entry.name.split("(")[0].strip()
            arm_seqs[arm] = entry.sequence.upper()

    print(f"Loaded {len(arm_seqs)} chromosome arm sequences.", file=sys.stderr)

    # 2. Index every canonical k-mer across all 48 subtelomere sequences
    # kmer -> set of arms containing it
    kmer_to_arms: dict[str, set[str]] = defaultdict(set)
    # Also track intra-arm copy count so tandem repeats within one arm are excluded
    kmer_arm_counts: dict[tuple[str, str], int] = defaultdict(int)

    for arm, seq in arm_seqs.items():
        seq_len = len(seq)
        for i in range(seq_len - k + 1):
            sub = seq[i : i + k]
            if "N" in sub: # skip windows with sequences that have "N" no base
                continue
            ck = canonical_kmer(sub) # get the kmer either rev_comp or original that comes first lexographically
            kmer_to_arms[ck].add(arm) # add arm to that kmer
            kmer_arm_counts[(arm, ck)] += 1 # increase counts of that kmer in that arm

    # Filter to k-mers unique to a single arm AND single-copy within that arm
    candidate_kmers: set[str] = set()
    for ck, arms in kmer_to_arms.items():
        if len(arms) == 1: # only look at kmers that showed up in one arm
            only_arm = next(iter(arms))
            if kmer_arm_counts[(only_arm, ck)] == 1: # only saves kmer if they are only found once in the specific arm as well, so removed tandem kmers
                candidate_kmers.add(ck)

    print(f"Found {len(candidate_kmers):,} arm-unique single-copy {k}-mers across subtelomeres.", file=sys.stderr)

    # 3. Optional: Verify candidate k-mers occur ONLY ONCE in the entire reference genome
    if args.genome_fa:
        print(f"Verifying genome-wide single-copy status against {args.genome_fa}...", file=sys.stderr)
        genome_counts: dict[str, int] = defaultdict(int)
        with pysam.FastaFile(str(args.genome_fa)) as ref:
            for chrom in ref.references:
                cseq = ref.fetch(chrom).upper()
                for i in range(len(cseq) - k + 1):
                    sub = cseq[i : i + k]
                    if "N" in sub:
                        continue
                    ck = canonical_kmer(sub)
                    if ck in candidate_kmers:
                        genome_counts[ck] += 1

        candidate_kmers = {ck for ck, cnt in genome_counts.items() if cnt == 1}
        print(f"Retained {len(candidate_kmers):,} strictly single-copy genome-wide {k}-mers.", file=sys.stderr)

    # 4. Walk backwards from telomere junction (3' end) for each arm to pick closest non-overlapping markers
    out_markers = args.outdir / f"subtelomere_arm_markers.k{k}.tsv"
    out_summary = args.outdir / f"subtelomere_arm_summary.k{k}.tsv"

    with open(out_markers, "w") as f_mark, open(out_summary, "w") as f_sum:
        f_mark.write("arm\trank\tdist_from_telomere\tpos_in_20kb\tkmer_g_orient\tcanonical_kmer\n")
        f_sum.write(
            "arm\tseq_len\ttotal_unique_kmers\tdist_1st_marker\tdist_5th_marker\tdist_10th_marker\tstatus\n"
        )

        for arm in sorted(arm_seqs.keys(), key=lambda x: (int(x[:-1]) if x[:-1].isdigit() else 99, x[-1])):
            seq = arm_seqs[arm]
            seq_len = len(seq)

            selected = []
            last_selected_pos = seq_len + k  # enforce non-overlapping (>= k bp apart)
            total_unique_on_arm = 0

            # Traverse from 3' end (closest to telomere) toward 5' end
            for i in range(seq_len - k, -1, -1):
                sub = seq[i : i + k]
                if "N" in sub:
                    continue
                ck = canonical_kmer(sub)
                if ck in candidate_kmers:
                    total_unique_on_arm += 1
                    if (last_selected_pos - i) >= k and len(selected) < args.max_markers:
                        dist_from_telo = seq_len - (i + k)
                        selected.append((len(selected) + 1, dist_from_telo, i, sub, ck))
                        last_selected_pos = i

            for rank, dist, pos, raw_kmer, ck in selected:
                f_mark.write(f"{arm}\t{rank}\t{dist}\t{pos}\t{raw_kmer}\t{ck}\n")

            d1 = str(selected[0][1]) if len(selected) >= 1 else "NA"
            d5 = str(selected[4][1]) if len(selected) >= 5 else "NA"
            d10 = str(selected[9][1]) if len(selected) >= 10 else "NA"
            status = "resolved" if len(selected) >= 10 else ("low_markers" if selected else "unresolved_in_20kb")

            f_sum.write(f"{arm}\t{seq_len}\t{total_unique_on_arm}\t{d1}\t{d5}\t{d10}\t{status}\n")

    print(
        f"Done:\n  Markers table: {out_markers}\n  Arm summary:   {out_summary}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()