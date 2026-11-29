#!/usr/bin/env python3
"""Meta-analysis QC plots: I² heterogeneity distribution and N_CONTRIBUTIONS breakdown,
plus 99% credible set size distribution violin plot."""

import matplotlib
matplotlib.use("Agg")

import argparse
import os
import numpy as np
import pandas as pd
import plotnine as p9
from plotnine import (
    ggplot, aes, geom_col, geom_violin, geom_jitter, geom_vline,
    scale_x_continuous, scale_x_discrete, scale_y_continuous,
    scale_y_log10, theme, element_text,
)

from plot_style import (
    BLUE, BLUE_LIGHT, MUTED, count_labels, pop_sort_key, save_plot, theme_report,
)


MIN_VIOLIN = 10  # fewest credible sets needed to draw a violin


def parse_args():
    p = argparse.ArgumentParser(description="Meta-analysis QC plots")
    p.add_argument("--input",  help="Collected meta sumstats (.txt.gz)")
    p.add_argument("--output", required=True, help="Output prefix")
    p.add_argument("--credsets", nargs="+",
                   help="Credset .txt files (all populations) for CS size violin plot")
    p.add_argument("--phenotype", help="Phenotype name (used to parse population from credset filenames)")
    return p.parse_args()


def load_meta(path):
    want = {"I2", "N_CONTRIBUTIONS"}
    header = pd.read_csv(path, sep="\t", compression="gzip", nrows=0).columns.tolist()
    usecols = [c for c in header if c in want]
    if not usecols:
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t", compression="gzip", usecols=usecols, low_memory=False)


def heterogeneity_plot(df):
    """Histogram of I² for variants in at least two cohorts.

    meta_analysis.R writes I² as a fraction (0-1). It isn't defined for
    variants in one cohort, so those are left out. Returns None if no
    variants are left.
    """
    sub = df[["I2"]].apply(pd.to_numeric, errors="coerce")
    if "N_CONTRIBUTIONS" in df.columns:
        sub = sub[pd.to_numeric(df["N_CONTRIBUTIONS"], errors="coerce") >= 2]
    sub = sub.dropna() * 100
    if sub.empty:
        return None
    high = (sub["I2"] >= 50).mean() * 100
    # Count the bins here: axis limits can silently drop the first and last bars
    counts, edges = np.histogram(sub["I2"], bins=np.arange(0, 101, 5))
    bins = pd.DataFrame({"mid": (edges[:-1] + edges[1:]) / 2, "n": counts})
    return (
        ggplot(bins, aes(x="mid", y="n"))
        + geom_col(fill=BLUE, width=4.5)
        + geom_vline(xintercept=[25, 50, 75], linetype="dashed", color=MUTED, size=0.5)
        + scale_x_continuous(name="I² (%)", breaks=[0, 25, 50, 75, 100])
        + scale_y_continuous(name="Variants", labels=count_labels)
        + p9.labs(title=f"{len(sub):,} variants in 2 or more cohorts; {high:.1f}% have I² of at least 50%")
        + theme_report()
        + theme(plot_title=element_text(size=12, color=MUTED))
    )


def n_contributions_plot(df):
    """Bar chart of variants by number of contributing cohorts."""
    sub = df[["N_CONTRIBUTIONS"]].copy()
    sub["N_CONTRIBUTIONS"] = pd.to_numeric(sub["N_CONTRIBUTIONS"], errors="coerce")
    sub = sub.dropna()
    counts = sub["N_CONTRIBUTIONS"].astype(int).value_counts().reset_index()
    counts.columns = ["n_cohorts", "n_variants"]
    counts = counts.sort_values("n_cohorts")
    counts["n_cohorts_f"] = pd.Categorical(
        counts["n_cohorts"].astype(str),
        categories=[str(c) for c in sorted(counts["n_cohorts"].unique())],
        ordered=True,
    )
    return (
        ggplot(counts, aes(x="n_cohorts_f", y="n_variants"))
        + geom_col(fill=BLUE, width=0.6)
        + scale_x_discrete(name="Number of contributing cohorts")
        + scale_y_continuous(name="Variants", labels=count_labels)
        + theme_report()
    )


def load_credsets(paths, phenotype):
    """Load credset files and return a DataFrame with per-locus CS sizes and population labels."""
    frames = []
    for f in paths:
        basename = os.path.basename(f)
        pop = basename.replace(f"{phenotype}-", "").replace(".credset.txt", "")
        df = pd.read_csv(f, sep="\t", usecols=["LOCUS"])
        if df.empty:
            continue
        sizes = df.groupby("LOCUS").size().reset_index(name="cs_size")
        sizes["population"] = pop.upper()
        frames.append(sizes)
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


def credset_violin_plot(df):
    """Violin plot of 99% credible set sizes per population (log y-axis)."""
    ordered = sorted(
        df["population"].unique(),
        key=pop_sort_key,
    )
    df = df.copy()
    df["population"] = pd.Categorical(df["population"], categories=ordered, ordered=True)

    # A violin drawn from a few points shows a shape that isn't in the data
    n_per_pop = df.groupby("population", observed=True)["cs_size"].transform("size")
    violins = df[n_per_pop >= MIN_VIOLIN]

    plot = ggplot(df, aes(x="population", y="cs_size"))
    if not violins.empty:
        plot = plot + geom_violin(data=violins, fill=BLUE_LIGHT, color="none", alpha=0.45, scale="width")
    return (
        plot
        + geom_jitter(width=0.14, height=0, size=2.6, alpha=0.75, color=BLUE, stroke=0, random_state=42)
        + scale_y_log10(
            name="99% credible set size (variants)",
            breaks=[1, 2, 5, 10, 25, 50, 100, 250, 500, 1000, 2500],
        )
        + scale_x_discrete(name="Population", limits=ordered)
        + theme_report()
    )


def main():
    args = parse_args()

    if args.credsets:
        if not args.phenotype:
            raise ValueError("--phenotype is required when --credsets is provided")
        cs_df = load_credsets(args.credsets, args.phenotype)
        if not cs_df.empty:
            save_plot(credset_violin_plot(cs_df), args.output, "credset-sizes")
        return

    df = load_meta(args.input)
    if df.empty:
        return

    if "I2" in df.columns:
        het = heterogeneity_plot(df)
        if het is not None:
            save_plot(het, args.output, "heterogeneity")

    if "N_CONTRIBUTIONS" in df.columns:
        save_plot(n_contributions_plot(df), args.output, "n-contributions")


if __name__ == "__main__":
    main()
