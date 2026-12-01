#!/usr/bin/env python3
"""
Sliding-window conservation scan across a whole-genome nucleotide alignment.

Measures how variable each region of the genome is across ALL sequences in the
alignment, using per-column Shannon entropy.

Defaults are tuned for a ~15 kb viral genome (200 nt window, 25 nt step
-> roughly 590 windows across the genome).

Usage:
    python sliding_through_genome.py --alignment genome_aln.fasta \
        --window 200 --step 25 --output_prefix conservation
"""

import argparse
import sys

import matplotlib
matplotlib.use("Agg")  # no display needed; write straight to file

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from Bio import AlignIO

# ---------------------------------------------------------------------------
# STEP 1: command line arguments + loading the alignment
# ---------------------------------------------------------------------------

BASES = np.array([b"A", b"C", b"G", b"T"])  # everything else is "not counted"


def parse_args():
    p = argparse.ArgumentParser(
        description="Sliding-window conservation across a nucleotide alignment"
    )
    p.add_argument("--alignment", required=True,
                   help="Aligned sequences in FASTA format (all same length)")
    p.add_argument("--window", type=int, default=200,
                   help="Window size in nucleotides (default: 200)")
    p.add_argument("--step", type=int, default=25,
                   help="Step size in nucleotides (default: 25)")
    p.add_argument("--output_prefix", default="conservation",
                   help="Prefix for output .csv and .png (default: conservation)")
    p.add_argument("--min_coverage", type=float, default=0.5,
                   help="Columns where fewer than this fraction of sequences have "
                        "an unambiguous base are marked low-coverage (default: 0.5)")
    p.add_argument("--conserved_pct", type=float, default=10.0,
                   help="Top X%% most-conserved windows are flagged 'conserved' "
                        "(default: 10)")
    p.add_argument("--divergent_pct", type=float, default=90.0,
                   help="Windows below this percentile of conservation are "
                        "flagged 'divergent' (default: 90, i.e. bottom 10%%)")
    return p.parse_args()


def load_alignment(path):
    """Load a FASTA alignment into a 2-D numpy byte matrix.

    Returns
    -------
    ids  : list of str, length n_seqs
    mat  : numpy array of dtype 'S1', shape (n_seqs, n_columns)

    AlignIO.read() (rather than SeqIO.parse) is used deliberately: it refuses
    to load records of unequal length, which is exactly the check we want.
    A single short or long sequence would otherwise throw every downstream
    column out of register and silently corrupt the whole analysis.

    Converting to a matrix is what makes the rest of the script fast: every
    statistic becomes a column-wise numpy operation instead of a Python loop
    over pairs of sequences.
    """
    try:
        aln = AlignIO.read(path, "fasta")
    except ValueError as e:
        raise ValueError(
            f"Could not read '{path}' as an alignment: {e}\n"
            f"  All sequences must be the same length -- align them first "
            f"(e.g. MAFFT) and pass the aligned FASTA."
        ) from e

    if len(aln) < 2:
        raise ValueError(f"Need at least 2 sequences, found {len(aln)}")

    ids = [rec.id for rec in aln]
    seqs = "".join(str(rec.seq).upper() for rec in aln)
    mat = np.frombuffer(seqs.encode(), dtype="S1").reshape(len(aln), -1)
    return ids, mat


# ---------------------------------------------------------------------------
# STEP 2: per-column statistics (Shannon entropy)
# ---------------------------------------------------------------------------

MAX_ENTROPY = 2.0  # log2(4): a column with all four bases at 25% each


def column_stats(mat):
    """Compute per-alignment-column statistics.

    Returns a dict of 1-D arrays, each of length n_columns:
      entropy   : Shannon entropy in bits, 0 (all identical) .. 2 (all four
                  bases equally frequent). Computed over A/C/G/T only.
      coverage  : fraction of sequences with an unambiguous base (not -, N, R...)
      gap_frac  : fraction of sequences with a gap character
      n_alleles : how many distinct bases are actually observed (1 = invariant)
      major_freq: frequency of the most common base among unambiguous calls

    Why entropy rather than pairwise identity: entropy is a property of the
    column's base *composition*, so it costs one pass over the matrix instead
    of comparing every pair of sequences. It also weights variation sensibly
    -- a column where one sequence in 500 carries a SNP scores near zero,
    while a genuine 50/50 polymorphism scores high.
    """
    n_seqs, n_cols = mat.shape

    # counts[b, j] = number of sequences with base b at column j
    counts = np.vstack([(mat == b).sum(axis=0) for b in BASES]).astype(float)

    total = counts.sum(axis=0)               # unambiguous calls per column
    gap_frac = (mat == b"-").sum(axis=0) / n_seqs
    coverage = total / n_seqs

    # Frequencies. Columns with zero unambiguous bases would divide by zero,
    # so substitute 1 in the denominator there and fix the result afterwards.
    safe_total = np.where(total > 0, total, 1.0)
    freqs = counts / safe_total

    # Shannon entropy. 0 * log2(0) is defined as 0, so mask the zero terms
    # rather than letting numpy emit -inf warnings.
    with np.errstate(divide="ignore", invalid="ignore"):
        logs = np.where(freqs > 0, np.log2(freqs), 0.0)
    entropy = -(freqs * logs).sum(axis=0)

    # An all-gap / all-N column carries no information about conservation.
    # Mark it NaN so it is excluded from window averages rather than being
    # counted as perfectly conserved (entropy 0), which would be misleading.
    entropy[total == 0] = np.nan

    return {
        "entropy": entropy,
        "coverage": coverage,
        "gap_frac": gap_frac,
        "n_alleles": (counts > 0).sum(axis=0),
        "major_freq": np.where(total > 0, counts.max(axis=0) / safe_total, np.nan),
    }


# ---------------------------------------------------------------------------
# STEP 3: slide a window across the columns
# ---------------------------------------------------------------------------


def sliding_windows(cols, window, step, n_cols, min_coverage=0.5,
                    conserved_pct=10.0, divergent_pct=90.0):
    """Aggregate per-column stats into overlapping windows.

    Each window is summarised by the MEAN entropy of its columns, which is
    then rescaled into a conservation score on 0..1:

        conservation = 1 - (mean_entropy / 2)

    so 1.0 = every column identical across all sequences, 0.0 = maximum
    possible variability. Averaging entropy is legitimate because entropy is
    additive over independent sites -- the mean is just the total information
    content of the window divided by its length.

    Windows are then ranked and the most/least conserved are flagged by
    percentile. Percentiles are used rather than fixed thresholds because
    what counts as "conserved" is relative to the diversity of your dataset:
    an alignment of near-identical outbreak isolates and one of divergent
    genotypes need very different absolute cut-offs.
    """
    if window > n_cols:
        raise ValueError(
            f"Window ({window} nt) is longer than the alignment ({n_cols} nt)"
        )
    if step < 1 or window < 1:
        raise ValueError("--window and --step must be >= 1")

    entropy = cols["entropy"]
    coverage = cols["coverage"]
    gap_frac = cols["gap_frac"]
    n_alleles = cols["n_alleles"]

    starts = np.arange(0, n_cols - window + 1, step)
    rows = []
    for s in starts:
        e = s + window
        win_entropy = entropy[s:e]
        # nanmean ignores all-gap columns; if the whole window is gaps the
        # result is NaN and the window is reported but excluded from ranking.
        with np.errstate(invalid="ignore"):
            mean_entropy = np.nanmean(win_entropy) if np.any(~np.isnan(win_entropy)) else np.nan

        scored = int(np.sum(~np.isnan(win_entropy)))
        rows.append({
            "start": int(s),                      # 0-based, inclusive
            "end": int(e),                        # 0-based, exclusive
            "midpoint": int(s + window // 2),
            "mean_entropy": mean_entropy,
            "conservation": 1.0 - (mean_entropy / MAX_ENTROPY),
            "mean_coverage": float(coverage[s:e].mean()),
            "mean_gap_frac": float(gap_frac[s:e].mean()),
            "frac_invariant": float(np.mean(n_alleles[s:e] <= 1)),
            "n_scored_columns": scored,
            "low_coverage": bool(coverage[s:e].mean() < min_coverage),
        })

    cons = np.array([r["conservation"] for r in rows], dtype=float)
    # Windows that are mostly gap tell you about missing data, not about
    # selection, so keep them out of the percentile calculation entirely.
    usable = np.array([not r["low_coverage"] for r in rows]) & ~np.isnan(cons)

    if usable.sum() == 0:
        raise ValueError(
            "No windows passed the coverage filter -- try lowering --min_coverage"
        )

    hi = np.percentile(cons[usable], 100 - conserved_pct)  # most conserved
    lo = np.percentile(cons[usable], 100 - divergent_pct)  # most divergent

    for r, c, ok in zip(rows, cons, usable):
        r["category"] = (
            "low_coverage" if not ok
            else "conserved" if c >= hi
            else "divergent" if c <= lo
            else "intermediate"
        )

    return rows, {"conserved_cutoff": float(hi), "divergent_cutoff": float(lo)}


def merge_regions(rows, category):
    """Collapse consecutive/overlapping windows of one category into regions.

    Overlapping windows mean a single conserved region shows up as many rows;
    merging gives you the actual coordinate intervals to quote in a paper or
    hand to a primer design tool.
    """
    hits = [r for r in rows if r["category"] == category]
    if not hits:
        return []
    merged = [[hits[0]["start"], hits[0]["end"], [hits[0]["conservation"]]]]
    for r in hits[1:]:
        if r["start"] <= merged[-1][1]:          # overlaps or abuts
            merged[-1][1] = max(merged[-1][1], r["end"])
            merged[-1][2].append(r["conservation"])
        else:
            merged.append([r["start"], r["end"], [r["conservation"]]])
    return [
        {"start": a, "end": b, "length": b - a, "mean_conservation": float(np.mean(c))}
        for a, b, c in merged
    ]


# ---------------------------------------------------------------------------
# STEP 4: outputs -- CSV table and figure
# ---------------------------------------------------------------------------

CONSERVED_COLOR = "#1D9E75"   # teal
DIVERGENT_COLOR = "#D85A30"   # coral


def write_csv(rows, path):
    """Per-window table, one row per window, for downstream analysis."""
    df = pd.DataFrame(rows)
    df = df[["start", "end", "midpoint", "mean_entropy", "conservation",
             "frac_invariant", "mean_coverage", "mean_gap_frac",
             "n_scored_columns", "low_coverage", "category"]]
    df.to_csv(path, index=False, float_format="%.6f")
    return df


def plot_results(rows, cutoffs, window, step, n_seqs, n_cols, min_coverage,
                 conserved_pct, divergent_pct, path):
    """Two stacked panels sharing an x-axis of genome coordinates.

    Top    : conservation score, with conserved/divergent windows shaded.
    Bottom : mean coverage per window.

    The coverage panel is not decoration. Entropy is biased downward where
    few sequences have data, so a conservation peak sitting over a coverage
    trough is an artefact of missing data rather than a real signal. Keeping
    the two panels on a shared x-axis makes that immediately visible.
    """
    x = np.array([r["midpoint"] for r in rows])
    cons = np.array([r["conservation"] for r in rows], dtype=float)
    cov = np.array([r["mean_coverage"] for r in rows], dtype=float)

    fig, (ax, axc) = plt.subplots(
        2, 1, figsize=(14, 7), sharex=True,
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.08},
    )

    # --- shade the flagged regions first so the line draws on top ---
    for label, color in (("conserved", CONSERVED_COLOR),
                         ("divergent", DIVERGENT_COLOR)):
        for reg in merge_regions(rows, label):
            ax.axvspan(reg["start"], reg["end"], color=color, alpha=0.18, lw=0)

    for reg in merge_regions(rows, "low_coverage"):
        ax.axvspan(reg["start"], reg["end"], color="0.6", alpha=0.25, lw=0,
                   hatch="///")

    ax.plot(x, cons, color="#333333", lw=1.4, zorder=3)
    ax.axhline(cutoffs["conserved_cutoff"], color=CONSERVED_COLOR,
               ls="--", lw=1, alpha=0.9)
    ax.axhline(cutoffs["divergent_cutoff"], color=DIVERGENT_COLOR,
               ls="--", lw=1, alpha=0.9)

    ax.set_ylabel("Conservation\n(1 - mean entropy / 2)", fontsize=11)
    ax.set_title(
        f"Sliding-window conservation across the genome alignment  "
        f"({n_seqs} sequences, {n_cols} nt, {window} nt window / {step} nt step)",
        fontsize=13,
    )
    ax.set_ylim(-0.02, 1.02)
    ax.grid(True, alpha=0.25, lw=0.5)
    ax.margins(x=0.005)

    # A secondary axis on the right restates the y-axis in raw entropy units,
    # so the plot can be read either way without recomputing anything.
    ax2 = ax.twinx()
    ax2.set_ylim(ax.get_ylim())
    ticks = np.linspace(0, 1, 6)
    ax2.set_yticks(ticks)
    ax2.set_yticklabels([f"{(1 - t) * MAX_ENTROPY:.1f}" for t in ticks])
    ax2.set_ylabel("Mean Shannon entropy (bits)", fontsize=11)

    handles = [
        Line2D([], [], color="#333333", lw=1.4, label="Conservation"),
        Patch(facecolor=CONSERVED_COLOR, alpha=0.18,
              label=f"Conserved (top {conserved_pct:g}%)"),
        Patch(facecolor=DIVERGENT_COLOR, alpha=0.18,
              label=f"Divergent (bottom {100 - divergent_pct:g}%)"),
        Patch(facecolor="0.6", alpha=0.25, hatch="///", label="Low coverage"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=9, framealpha=0.9)

    # --- coverage panel ---
    axc.fill_between(x, 0, cov, color="#378ADD", alpha=0.35, lw=0)
    axc.plot(x, cov, color="#185FA5", lw=1)
    axc.axhline(min_coverage, color="0.4", ls=":", lw=1)
    axc.set_ylim(0, 1.02)
    axc.set_ylabel("Coverage", fontsize=11)
    axc.set_xlabel("Alignment position (nt)", fontsize=11)
    axc.grid(True, alpha=0.25, lw=0.5)
    axc.margins(x=0.005)

    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    args = parse_args()
    try:
        ids, mat = load_alignment(args.alignment)
    except (OSError, ValueError) as e:
        sys.exit(f"ERROR: {e}")

    n_seqs, n_cols = mat.shape
    print(f"Loaded {n_seqs} sequences x {n_cols} alignment columns")
    print(f"Window {args.window} nt, step {args.step} nt")

    cols = column_stats(mat)
    invariant = np.nansum(cols["n_alleles"] <= 1)
    print(f"Invariant columns: {invariant} / {n_cols} "
          f"({100 * invariant / n_cols:.1f}%)")
    print(f"Mean column entropy: {np.nanmean(cols['entropy']):.4f} bits")
    print(f"Columns below {args.min_coverage:.0%} coverage: "
          f"{int((cols['coverage'] < args.min_coverage).sum())}")

    try:
        rows, cutoffs = sliding_windows(
            cols, args.window, args.step, n_cols,
            min_coverage=args.min_coverage,
            conserved_pct=args.conserved_pct,
            divergent_pct=args.divergent_pct,
        )
    except ValueError as e:
        sys.exit(f"ERROR: {e}")

    print(f"\nAnalysed {len(rows)} windows")
    print(f"  conservation cutoffs: conserved >= {cutoffs['conserved_cutoff']:.4f}, "
          f"divergent <= {cutoffs['divergent_cutoff']:.4f}")

    for label in ("conserved", "divergent"):
        regions = merge_regions(rows, label)
        total = sum(r["length"] for r in regions)
        print(f"\n  {len(regions)} {label} regions ({total} nt):")
        for r in sorted(regions, key=lambda x: -x["length"])[:10]:
            print(f"    {r['start']:>6}-{r['end']:<6} ({r['length']:>5} nt)  "
                  f"conservation = {r['mean_conservation']:.4f}")

    csv_path = f"{args.output_prefix}_windows.csv"
    png_path = f"{args.output_prefix}_plot.png"

    write_csv(rows, csv_path)
    plot_results(rows, cutoffs, args.window, args.step, n_seqs, n_cols,
                 args.min_coverage, args.conserved_pct, args.divergent_pct,
                 png_path)

    print(f"\nWrote {csv_path}")
    print(f"Wrote {png_path}")
