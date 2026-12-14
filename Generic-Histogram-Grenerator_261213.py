#!/usr/bin/env python3

"""
ORIGINAL: DECEMBER 13, 2026
GOAL: 
- Plot simple histogram, input column for data can be variable

INPUT:
1. TSV/CSV - any input that has one column with the lengths or values to be plotted on histogram
# NOTE: MUST HAVE HEADER and use header to specify column of interest to plot

OUTPUT:
1. PNG - histogram of data from column specified

EXAMPLE COMMANDS:
1. Standard no scaling:
    python plot_hist.py -i telomeres.tsv -c "length" -t "Telomere Lengths"
2. Log X: in case there is a wide range of lengths or data (still see outliers)
    python plot_hist.py -i coverage.csv -c "depth" -t "Coverage Distribution" -x "Depth (X)" --log-x
3. Log Y: to still see rare outliers (only have 1-2 read support if rest have alot)
    python plot_hist.py -i telomeres.tsv -c "length" -t "Telomere Lengths (Outlier Check)" --log-y
"""
import argparse
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def plot_length_histogram(
    input_file,
    column,
    output_file="histogram.png",
    title="Length Distribution",
    xlabel="telomere lengths (bp)",
    bins=50,
    log_x=False,
    log_y=False
):
    # 1. Read CSV or TSV automatically
    try:
        df = pd.read_csv(input_file, sep=None, engine="python")
    except Exception as e:
        raise ValueError(f"Failed to read {input_file}. Error: {e}")

    # 2. Identify the target column (supports column name or 0-based index)
    if column in df.columns:
        target_series = df[column]
    else:
        try:
            col_idx = int(column)
            target_series = df.iloc[:, col_idx]
        except (ValueError, IndexError):
            raise ValueError(
                f"Column '{column}' not found. Available columns: {list(df.columns)}"
            )

    # 3. Clean data: coerce non-numeric strings to NaN, drop NAs, and exclude <= 0
    values = pd.to_numeric(target_series, errors="coerce").dropna()
    values = values[values > 0]

    if values.empty:
        raise ValueError("No valid, positive numeric values found in the specified column.")

    # 4. Configure bins (use log-spaced bins if log_x is enabled)
    if log_x:
        bin_edges = np.logspace(np.log10(values.min()), np.log10(values.max()), bins + 1)
    else:
        bin_edges = bins

    # 5. Generate the histogram
    plt.figure(figsize=(10, 6))
    plt.hist(
        values,
        bins=bin_edges,
        color="#2b5c8f",
        edgecolor="black",
        alpha=0.85,
        log=log_y
    )

    if log_x:
        plt.xscale("log")

    plt.title(title, fontsize=14, fontweight="bold", pad=12)
    plt.xlabel(xlabel, fontsize=12)
    plt.ylabel("# reads", fontsize=12)
    plt.grid(axis="y", linestyle="--", alpha=0.5)

    # Summary stats box
    stats_text = (
        f"Total Reads: {len(values):,}\n"
        f"Mean: {values.mean():,.1f}\n"
        f"Median: {values.median():,.1f}"
    )
    plt.gca().text(
        0.95, 0.95, stats_text,
        transform=plt.gca().transAxes,
        fontsize=10,
        verticalalignment="top",
        horizontalalignment="right",
        bbox=dict(boxstyle="round", facecolor="white", alpha=0.8, edgecolor="gray")
    )

    # Ensure output directory exists before saving
    output_dir = os.path.dirname(os.path.abspath(output_file))
    os.makedirs(output_dir, exist_ok=True)

    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()
    print(f"Success! Saved histogram ({len(values):,} reads) to {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate a histogram from a CSV or TSV column.")
    parser.add_argument("-i", "--input", required=True, help="Path to input CSV or TSV file.")
    parser.add_argument("-c", "--column", required=True, help="Column name OR 0-based column index.")
    parser.add_argument("-o", "--output", default="histogram.png", help="Output file path and name (default: histogram.png).")
    parser.add_argument("-t", "--title", default="Length Distribution", help="Title for the histogram.")
    parser.add_argument("-x", "--xlabel", default="telomere lengths (bp)", help="Label for the x-axis (default: 'telomere lengths (bp)').")
    parser.add_argument("-b", "--bins", type=int, default=50, help="Number of histogram bins (default: 50).")
    parser.add_argument("--log-x", action="store_true", help="Use log-spaced bins and log scale on the x-axis.")
    parser.add_argument("--log-y", action="store_true", help="Use log scale on the y-axis (# reads).")

    args = parser.parse_args()

    plot_length_histogram(
        input_file=args.input,
        column=args.column,
        output_file=args.output,
        title=args.title,
        xlabel=args.xlabel,
        bins=args.bins,
        log_x=args.log_x,
        log_y=args.log_y
    )