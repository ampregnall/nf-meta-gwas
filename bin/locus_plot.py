#!/usr/bin/env python

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator

import gwaslab as gl
import argparse
import json
import os
import numpy as np
import pandas as pd
import re
import sys

# PNGs are embedded in the HTML report (one per locus), so keep them small.
# The PDFs are vector files for publication.
PNG_DPI = 110
POP_ORDER = ["all", "eur", "afr", "amr", "eas", "csa", "mid"]

GWASLAB_KEEP = {
    "SNPID", "rsID", "CHR", "POS", "EA", "NEA", "EAF",
    "BETA", "SE", "Z", "P", "MLOG10P",
    "N", "N_CASE", "N_CONTROL", "I2", "N_CONTRIBUTIONS", "MAF",
}


def load_sumstats(path):
    df = pd.read_csv(
        path, sep="\t", compression="gzip",
        usecols=lambda c: c in GWASLAB_KEEP,
        low_memory=False,
    )
    df["CHR"] = pd.to_numeric(df["CHR"], errors="coerce")
    df = df.dropna(subset=["CHR", "POS", "BETA", "SE"])
    df["CHR"] = df["CHR"].astype(int)
    df["POS"] = df["POS"].astype(int)
    return df


def use_local_gtf(gtf_path):
    """
    Make gwaslab use a local GTF. plot_stacked_mqq always uses its default GTF,
    which it downloads if it isn't registered, and compute nodes are offline.
    The config goes in the work directory because gwaslab's own config is in
    its install directory, which is read-only under Apptainer.
    """
    config_path = os.path.abspath("gwaslab_config.json")
    with open(config_path, "w") as f:
        json.dump({"downloaded": {"ensembl_hg38_gtf": {"local_path": os.path.abspath(gtf_path)}}}, f)
    gl.options.paths["config"] = config_path


def tidy_axes(fig, start):
    """Remove the unused recombination label and show positions (Mb) on the x-axis."""
    for text in list(fig.texts):
        if text.get_text().startswith("Recombination"):
            text.remove()
    # gwaslab leaves the shared x-axis labels blank. The gene track is the
    # last panel, and the axis starts at the region start.
    panels = [ax for ax in fig.axes if ax.get_xlabel().startswith("Chromosome")]
    if panels:
        ax = panels[-1]
        x0 = ax.get_xlim()[0]
        ax.xaxis.set_major_locator(MaxNLocator(8))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{(x - x0 + start) / 1e6:.2f}"))
        ax.tick_params(axis="x", labelbottom=True, labelsize=9)
        ax.set_xlabel(ax.get_xlabel().replace("(MB)", "(Mb)"))


def main():
    parser = argparse.ArgumentParser(description="Create gwaslab locus plots for GWS loci")
    parser.add_argument("--locus_summary", required=True)
    parser.add_argument("--sumstats", nargs="+", required=True)
    parser.add_argument("--phenotype", required=True)
    parser.add_argument("--population_vcf_map", required=True,
                        help="JSON mapping population → VCF path")
    parser.add_argument("--gtf", required=True, help="Local Ensembl GRCh38 GTF")
    args = parser.parse_args()

    if not os.path.exists(args.gtf):
        sys.exit(f"ERROR: GTF not found: {args.gtf}")
    use_local_gtf(args.gtf)

    locus_df = pd.read_csv(args.locus_summary, sep="\t")
    if locus_df.empty:
        print("No loci to plot.")
        return

    vcf_map = json.loads(args.population_vcf_map)
    eur_vcf = vcf_map.get("eur")

    sumstats_map = {}
    for f in args.sumstats:
        basename = os.path.basename(f)
        pop = basename.replace(f"{args.phenotype}-", "").replace(".txt.gz", "")
        sumstats_map[pop] = f

    print(f"Loading {len(sumstats_map)} population sumstats...")
    all_data = {pop: load_sumstats(path) for pop, path in sumstats_map.items()}

    ordered_pops = sorted(
        sumstats_map.keys(),
        key=lambda x: POP_ORDER.index(x.lower()) if x.lower() in POP_ORDER else len(POP_ORDER),
    )

    n_saved, failures = 0, []
    for _, locus in locus_df.iterrows():
        chrom = int(locus["CHR"])
        start = int(locus["LOCUS_START"])
        end = int(locus["LOCUS_END"])

        gene_name = locus["GENE"] if pd.notna(locus.get("GENE")) else "NA"
        gene_clean = re.sub(r"[^A-Za-z0-9_]", "_", str(gene_name))
        out_prefix = f"{chrom}-{start}-{end}-{gene_clean}"

        panels, vcfs, titles = [], [], []

        for pop in ordered_pops:
            region_df = all_data[pop]
            region_df = region_df[
                (region_df["CHR"] == chrom)
                & (region_df["POS"] >= start)
                & (region_df["POS"] <= end)
            ].copy()

            if region_df.empty:
                print(f"  No data in {chrom}:{start}-{end} for {pop}, skipping panel.")
                continue

            # Fallback to EUR VCF for any population without a dedicated entry
            vcf_path = vcf_map.get(pop.lower(), eur_vcf)

            panels.append(region_df)
            vcfs.append(vcf_path)
            titles.append(pop.upper())

        if not panels:
            print(f"No data for locus {chrom}:{start}-{end}, skipping.")
            continue

        print(f"Plotting {out_prefix} ({len(panels)} populations)...")
        try:
            fig, _ = gl.plot_stacked_mqq(
                panels,
                vcfs=vcfs,
                mode="r",
                region=(chrom, start, end),
                titles=titles,
                build="38",
                save=None,
                verbose=False,
                region_recombination=False,  # needs a download
                fig_kwargs={"figsize": (11, 2.6 * (len(panels) + 1))},
            )
            tidy_axes(fig, start)
            fig.savefig(f"{out_prefix}.locus.png", dpi=PNG_DPI, bbox_inches="tight")
            fig.savefig(f"{out_prefix}.locus.pdf", bbox_inches="tight")
            n_saved += 1
            print(f"  Saved {out_prefix}.locus.png/pdf")
        except Exception as e:
            failures.append(out_prefix)
            print(f"  WARNING: Failed to plot {out_prefix}: {e}", file=sys.stderr)
        finally:
            plt.close("all")

    print(f"Saved {n_saved} locus plots; {len(failures)} failed.")
    if failures and n_saved == 0:
        sys.exit("ERROR: every locus plot failed; see the warnings above.")


if __name__ == "__main__":
    main()
