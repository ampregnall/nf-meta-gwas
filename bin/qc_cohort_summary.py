#!/usr/bin/env python3
"""Cross-cohort QC summary plots: filter cascade, LDSC summary, effect size comparison."""

import matplotlib
matplotlib.use("Agg")

import argparse
import pandas as pd
import plotnine as p9
from plotnine import (
    ggplot, aes, geom_col, geom_crossbar, geom_linerange, geom_hline,
    geom_point, geom_blank, facet_wrap, scale_fill_manual, scale_x_discrete,
    scale_y_continuous, theme, element_text,
)

from plot_style import (
    BLUE, BLUE_STEPS, MUTED, count_labels, save_plot, theme_report,
)

WIDE, TALL = 11, 7


def parse_args():
    p = argparse.ArgumentParser(description="Cross-cohort QC summary plots")
    p.add_argument("--filter_stats",  required=True, help="Combined filter_stats.txt (per phenotype)")
    p.add_argument("--ldsc_h2",       required=True, help="Combined ldsc_h2.txt (per phenotype)")
    p.add_argument("--qc_summaries",  required=True, nargs="+", help="Per-cohort qc-summary.tsv files")
    p.add_argument("--output",        required=True, help="Output prefix")
    return p.parse_args()


def _cohort_label(row):
    return f"{row['cohort']} {str(row['population']).upper()}"


def filter_cascade_plot(path):
    df = pd.read_csv(path, sep="\t")
    df["label"] = df.apply(_cohort_label, axis=1)
    # The main steps only; the report's table has them all
    steps = [
        ("After basic check",   "n_after_basic_check"),
        ("After palindromic",   "n_after_palindromic"),
        ("After reference check", "n_after_reference"),
        ("After MAC filter",    "n_after_mac_filter"),
    ]
    available = [(label, col) for label, col in steps if col in df.columns]
    if not available:
        return None
    long = []
    for step_label, col in available:
        tmp = df[["label", col]].copy()
        tmp.columns = ["label", "n"]
        tmp["step"] = step_label
        long.append(tmp)
    plot_df = pd.concat(long, ignore_index=True)
    step_order = [s for s, _ in available]
    plot_df["step"] = pd.Categorical(plot_df["step"], categories=step_order, ordered=True)
    color_map = dict(zip(step_order, BLUE_STEPS))
    return (
        ggplot(plot_df, aes(x="label", y="n", fill="step"))
        + geom_col(position=p9.position_dodge(width=0.8), width=0.72)
        + scale_fill_manual(values=color_map, name=" ")
        + scale_x_discrete(name="")
        + scale_y_continuous(name="Variants", labels=count_labels)
        + theme_report(WIDE)
        + theme(axis_text_x=element_text(size=11, angle=35, ha="right"))
    )


def ldsc_summary_plot(path):
    df = pd.read_csv(path, sep="\t")
    df["label"] = df.apply(_cohort_label, axis=1)
    panels_spec = [
        ("Lambda_GC",  "Lambda GC",     1.0,  None),
        ("Intercept",  "LDSC Intercept", 1.0, "Intercept_se"),
        ("h2",         "SNP h²",         None, "h2_se"),
        ("Mean_Chi2",  "Mean Chi²",      1.0,  None),
    ]
    long = []
    for col, panel_label, ref, se_col in panels_spec:
        if col not in df.columns:
            continue
        tmp = df[["label", col]].copy()
        tmp.columns = ["label", "value"]
        tmp["se"] = df[se_col].fillna(0.0) if se_col and se_col in df.columns else 0.0
        tmp["ref"] = ref
        tmp["panel"] = panel_label
        long.append(tmp)
    if not long:
        return None
    plot_df = pd.concat(long, ignore_index=True)
    panel_order = [l for c, l, _, _ in panels_spec if c in df.columns]
    plot_df["panel"] = pd.Categorical(plot_df["panel"], categories=panel_order, ordered=True)
    ref_lines = plot_df[plot_df["ref"].notna()][["panel", "ref"]].drop_duplicates()
    return (
        ggplot(plot_df, aes(x="label", y="value"))
        + geom_linerange(aes(ymin="value - se", ymax="value + se"), color=BLUE, size=1)
        + geom_point(color=BLUE, size=3.2, stroke=0)
        + (geom_hline(
               data=ref_lines, mapping=aes(yintercept="ref"),
               linetype="dashed", color=MUTED, size=0.6
           ) if not ref_lines.empty else geom_blank())
        + facet_wrap("panel", scales="free_y", ncol=2)
        + scale_x_discrete(name="")
        + scale_y_continuous(name="Estimate ± SE")
        + theme_report(WIDE, TALL)
        + theme(axis_text_x=element_text(size=10, angle=35, ha="right"))
    )


def effect_size_comparison_plot(qc_paths):
    dfs = [pd.read_csv(f, sep="\t") for f in qc_paths]
    df = pd.concat(dfs, ignore_index=True).sort_values(["phenotype", "cohort", "population"])
    df["label"] = df.apply(_cohort_label, axis=1)
    return (
        ggplot(df, aes(x="label"))
        + geom_linerange(
            aes(ymin="whisker_lo", ymax="whisker_hi"),
            color=BLUE, size=0.9
        )
        + geom_crossbar(
            aes(y="median_beta", ymin="q1_beta", ymax="q3_beta"),
            fill="#cce3fd", color=BLUE, width=0.5
        )
        + geom_hline(yintercept=0, linetype="dashed", color=MUTED, size=0.6)
        + scale_x_discrete(name="")
        + scale_y_continuous(name="Effect size (BETA)")
        + theme_report(WIDE)
        + theme(axis_text_x=element_text(size=11, angle=35, ha="right"))
    )


def main():
    args = parse_args()

    cascade = filter_cascade_plot(args.filter_stats)
    if cascade:
        save_plot(cascade, args.output, "filter-cascade", WIDE)

    ldsc = ldsc_summary_plot(args.ldsc_h2)
    if ldsc:
        save_plot(ldsc, args.output, "ldsc-summary", WIDE, TALL)

    save_plot(effect_size_comparison_plot(args.qc_summaries), args.output, "effect-size-comparison",
              WIDE)


if __name__ == "__main__":
    main()
