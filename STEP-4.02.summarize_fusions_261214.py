#!/usr/bin/env python3
"""
ORIGINAL: DECEMBER 14, 2026
GOAL: 
- Summarize and group the results from "STEP-4_benchmark_kmer_vs_minimap2_251213.py"
- Gathers results from multiple samples
- Outputs HQ key fusions MAPQ >= 20 with read coverage (coverage does not have to be high MAPQ only initial fusion detection is)

"""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
import re
import sys

try:
    import openpyxl
    from openpyxl.styles import Font
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False


def parse_min_mapq(val: str) -> int:
    if not val or val == "NA":
        return -1
    try:
        return min(int(x) for x in re.split(r"[/|]", val))
    except ValueError:
        return -1


def parse_max_mapq(val: str) -> int:
    if not val or val == "NA":
        return -1
    try:
        return max(int(x) for x in re.split(r"[/|]", val))
    except ValueError:
        return -1


def sanitize_slash(val: str) -> str:
    """Replaces '/' with '|' so Excel never auto-converts '60/1' or '1/2' into dates."""
    if not val or val == "NA":
        return val
    return val.replace("/", "|")


def canonicalize_arm_pair(split_arms: str, split_strands: str) -> tuple[str, str]:
    """
    Normalizes 2-segment split pairs so forward (18q+14q) and reverse-complement (14q+18q)
    reads of the exact same breakpoint group together cleanly using '|' separator.
    """
    arms = split_arms.split("+")
    strands = re.split(r"[/|]", split_strands)
    if len(arms) != 2 or len(strands) != 2:
        return split_arms, sanitize_slash(split_strands)

    a1, a2 = arms
    s1, s2 = strands
    if a1 <= a2:
        return f"{a1}+{a2}", f"{s1}|{s2}"
    flip = {"+": "-", "-": "+"}
    return f"{a2}+{a1}", f"{flip.get(s2, s2)}|{flip.get(s1, s1)}"


def write_excel_workbook(xlsx_path: Path, sheets: dict[str, tuple[list[str], list[list]]]) -> None:
    """Writes an .xlsx workbook with all string cells explicitly locked as '@' Text format."""
    wb = openpyxl.Workbook()
    # Remove default sheet
    wb.remove(wb.active)

    header_font = Font(bold=True)
    for sheet_name, (headers, rows) in sheets.items():
        ws = wb.create_sheet(title=sheet_name[:31])
        ws.freeze_panes = "A2"

        ws.append(headers)
        for col_idx in range(1, len(headers) + 1):
            cell = ws.cell(row=1, column=col_idx)
            cell.font = header_font
            cell.number_format = "@"

        col_widths = [len(str(h)) for h in headers]
        for r_idx, row in enumerate(rows, start=2):
            ws.append(row)
            for c_idx, val in enumerate(row, start=1):
                cell = ws.cell(row=r_idx, column=c_idx)
                if isinstance(val, str):
                    cell.number_format = "@"
                s_len = min(len(str(val)), 45)
                if s_len > col_widths[c_idx - 1]:
                    col_widths[c_idx - 1] = s_len

        for c_idx, w in enumerate(col_widths, start=1):
            col_letter = openpyxl.utils.get_column_letter(c_idx)
            ws.column_dimensions[col_letter].width = w + 3

    wb.save(xlsx_path)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Aggregate high-confidence fusions across samples in Excel-safe TSV and XLSX formats."
    )
    parser.add_argument(
        "-i", "--inputs", required=True, nargs="+", type=Path,
        help="One or more *.fusion_and_split_candidates.tsv files"
    )
    parser.add_argument("-o", "--outdir", required=True, type=Path, help="Output directory")
    parser.add_argument(
        "--min-mapq", type=int, default=20,
        help="Minimum MAPQ across all segments for a high-confidence anchor read (default: 20)"
    )
    parser.add_argument(
        "--min-hq-reads", type=int, default=1,
        help="Minimum high-confidence reads required to seed a fusion event in a sample (default: 1)"
    )
    parser.add_argument(
        "--min-total-reads", type=int, default=2,
        help="Minimum total reads (HQ + lower-MAPQ rescued) to report an event (default: 2)"
    )
    parser.add_argument(
        "--include-sister", action="store_true",
        help="Include sister-chromatid head-to-head fusions (e.g., 3p+3p)"
    )
    return parser.parse_args()


def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    target_geometries = {
        "head_to_head_fusion",
        "same_orientation_translocation",
        "tail_to_tail",
        "subtelomere_to_internal_break",
    }
    if args.include_sister:
        target_geometries.add("sister_chromatid_head_to_head_fusion")

    events: dict[str, dict[tuple[str, str], list[dict]]] = defaultdict(lambda: defaultdict(list))
    sample_order: list[str] = []

    for path in sorted(args.inputs):
        sample = path.name.replace(".fusion_and_split_candidates.tsv", "")
        if sample not in sample_order:
            sample_order.append(sample)

        with open(path, "r", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                geom = row.get("MM2_Split_Geometry", "NA")
                split_arms = row.get("MM2_Split_Arms", "NA")
                if geom not in target_geometries or not split_arms or split_arms == "NA":
                    continue

                raw_mapqs = row.get("MM2_Split_MAPQs", "NA")
                min_mq = parse_min_mapq(raw_mapqs)
                max_mq = parse_max_mapq(raw_mapqs)
                tier = row.get("Fusion_Support_Tier", "")
                is_hq = (min_mq >= args.min_mapq) or tier.startswith("BOTH_AGREE_SPLIT")

                if not is_hq and max_mq < args.min_mapq:
                    continue

                canon_arms, canon_strands = canonicalize_arm_pair(
                    split_arms, row.get("MM2_Split_Strands", "NA")
                )

                events[sample][(canon_arms, geom)].append({
                    "sample": sample,
                    "readID": row["readID"],
                    "is_hq": "YES" if is_hq else "NO",
                    "min_mq": min_mq,
                    "max_mq": max_mq,
                    "tier": tier,
                    "canon_arms": canon_arms,
                    "canon_strands": canon_strands,
                    "raw_arms": split_arms,
                    "raw_strands": sanitize_slash(row.get("MM2_Split_Strands", "NA")),
                    "mapqs": sanitize_slash(raw_mapqs),
                    "zones": row.get("MM2_Split_Zones", "NA"),
                    "geom": geom,
                    "kmer_class": row.get("KMER_Class", "NA"),
                    "kmer_arm": row.get("KMER_Arm", "NA"),
                    "kmer_sec": row.get("KMER_Sec_Arm", "NA"),
                    "qcov": float(row["MM2_QueryCov"]) if row.get("MM2_QueryCov") not in (None, "", "NA") else 0.0,
                    "dist_tel": int(row["MM2_Dist_Tel"]) if row.get("MM2_Dist_Tel") not in (None, "", "NA") else -1,
                })

    matrix_data: dict[tuple[str, str], dict[str, tuple[int, int]]] = defaultdict(dict)
    summary_rows: list[list] = []
    passing_reads: list[list] = []

    summary_headers = [
        "Priority", "Sample", "Canonical_Arms", "Geometry",
        "HQ_Reads", "Total_Reads", "Kmer_Confirmed_Reads",
        "Strands", "Zones", "HQ_ReadIDs", "All_ReadIDs"
    ]
    reads_headers = [
        "Sample", "Canonical_Arms", "Geometry", "Is_HQ_Anchor", "Min_Split_MAPQ",
        "ReadID", "Split_MAPQs", "Raw_Arms", "Raw_Strands", "Split_Zones",
        "Support_Tier", "KMER_Class", "KMER_Arm", "KMER_Sec_Arm", "MM2_QueryCov", "MM2_Dist_Tel"
    ]

    sortable_summary = []
    for sample in sample_order:
        for (canon_arms, geom), read_list in events[sample].items():
            hq_reads = [r for r in read_list if r["is_hq"] == "YES"]
            tot_reads = read_list

            if len(hq_reads) < args.min_hq_reads or len(tot_reads) < args.min_total_reads:
                continue

            tot_reads.sort(key=lambda r: (r["is_hq"] == "YES", r["min_mq"], r["max_mq"]), reverse=True)
            matrix_data[(canon_arms, geom)][sample] = (len(hq_reads), len(tot_reads))

            kmer_confirmed = sum(1 for r in tot_reads if r["tier"].startswith("BOTH_AGREE_SPLIT"))
            strands_str = ",".join(sorted({r["canon_strands"] for r in tot_reads}))
            zones_str = ",".join(sorted({r["zones"] for r in tot_reads}))
            priority = (
                1 if geom in {"head_to_head_fusion", "same_orientation_translocation", "tail_to_tail"}
                else (2 if geom == "subtelomere_to_internal_break" else 3)
            )

            sortable_summary.append((
                priority, -len(hq_reads), -len(tot_reads), sample, canon_arms,
                [
                    priority, sample, canon_arms, geom,
                    len(hq_reads), len(tot_reads), kmer_confirmed,
                    strands_str, zones_str,
                    ",".join(r["readID"] for r in hq_reads),
                    ",".join(r["readID"] for r in tot_reads),
                ]
            ))

            for r in tot_reads:
                passing_reads.append([
                    r["sample"], r["canon_arms"], r["geom"], r["is_hq"], r["min_mq"],
                    r["readID"], r["mapqs"], r["raw_arms"], r["raw_strands"], r["zones"],
                    r["tier"], r["kmer_class"], r["kmer_arm"], r["kmer_sec"], r["qcov"], r["dist_tel"]
                ])

    sortable_summary.sort(key=lambda x: (x[0], x[1], x[2], x[3], x[4]))
    summary_rows = [x[5] for x in sortable_summary]

    # Build Cross-Sample Matrix with separate numeric HQ and Total columns per sample
    matrix_headers = ["Priority", "Canonical_Arms", "Geometry", "Samples_Present"]
    for s in sample_order:
        matrix_headers.extend([f"{s}_HQ", f"{s}_Total"])

    sorted_keys = sorted(
        matrix_data.keys(),
        key=lambda k: (
            1 if k[1] in {"head_to_head_fusion", "same_orientation_translocation", "tail_to_tail"}
            else (2 if k[1] == "subtelomere_to_internal_break" else 3),
            -len(matrix_data[k]),
            -sum(v[0] for v in matrix_data[k].values()),
            k[0],
        ),
    )

    matrix_rows: list[list] = []
    for key in sorted_keys:
        canon_arms, geom = key
        priority = (
            1 if geom in {"head_to_head_fusion", "same_orientation_translocation", "tail_to_tail"}
            else (2 if geom == "subtelomere_to_internal_break" else 3)
        )
        present_cnt = len(matrix_data[key])
        row_vals: list = [priority, canon_arms, geom, present_cnt]
        for s in sample_order:
            hq_c, tot_c = matrix_data[key].get(s, (0, 0))
            row_vals.extend([hq_c, tot_c])
        matrix_rows.append(row_vals)

    out_matrix = args.outdir / "cross_sample_fusion_matrix.tsv"
    out_summary = args.outdir / "prioritized_fusion_events.tsv"
    out_reads = args.outdir / "prioritized_fusion_reads.tsv"

    for path, headers, rows in [
        (out_matrix, matrix_headers, matrix_rows),
        (out_summary, summary_headers, summary_rows),
        (out_reads, reads_headers, passing_reads),
    ]:
        with open(path, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(headers)
            w.writerows(rows)

    print(f"Wrote {len(matrix_rows)} cross-sample events to {out_matrix}", file=sys.stderr)
    print(f"Wrote {len(summary_rows)} per-sample events to {out_summary}", file=sys.stderr)
    print(f"Wrote {len(passing_reads)} supporting reads to {out_reads}", file=sys.stderr)

    if HAS_OPENPYXL:
        out_xlsx = args.outdir / "fusion_overview.xlsx"
        write_excel_workbook(
            out_xlsx,
            {
                "Cross_Sample_Matrix": (matrix_headers, matrix_rows),
                "Prioritized_Events": (summary_headers, summary_rows),
                "Supporting_Reads": (reads_headers, passing_reads),
            },
        )
        print(f"Wrote Excel workbook (with text-locked columns) to {out_xlsx}", file=sys.stderr)
    else:
        print("Note: install 'openpyxl' (pip install openpyxl) to also emit fusion_overview.xlsx directly.", file=sys.stderr)


if __name__ == "__main__":
    main()