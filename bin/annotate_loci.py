#!/usr/bin/env python3
"""Annotate locus summary with NEAREST_GENE (from credsets) and optionally
FLAMES gene prioritization.  Produces locus_annotated.txt with five new columns:
  NEAREST_GENE         – modal nearest gene across credset variants at the locus
  PRIORITIZED_GENE     – FLAMES top gene when available, else NEAREST_GENE
  PRIORITIZATION_METHOD – "FLAMES" or "NEAREST_GENE"
  FLAMES_SCORE          – FLAMES_scaled for the FLAMES gene
  FLAMES_POPULATION     – meta-analysis the FLAMES gene came from
"""

import argparse
import logging
import os

import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
log = logging.getLogger(__name__)


def parse_args():
    p = argparse.ArgumentParser(description="Annotate locus summary")
    p.add_argument("--locus_summary", required=True)
    p.add_argument("--credsets", nargs="*", default=[])
    p.add_argument("--flames", nargs="*", default=[], metavar="POP=DIR",
                   help="FLAMES score directories, one per population")
    p.add_argument("--output", required=True)
    return p.parse_args()


def add_nearest_gene(locus_summary, credset_paths):
    """Range-join credset variants onto locus_summary to get NEAREST_GENE.

    credset LOCUS format: "CHR:LEAD_POS" (e.g. "1:12345678").
    locus_summary LOCUS: integer cluster ID from collect_lead_variants.py.
    Join key: credset LEAD_POS must fall within locus_summary [LOCUS_START, LOCUS_END]
    on the same chromosome.
    """
    frames = []
    for f in credset_paths:
        try:
            df = pd.read_csv(f, sep="\t", usecols=["LOCUS", "NEAREST_GENE"])
            frames.append(df)
        except Exception as e:
            log.warning(f"Could not read credset {f}: {e}")

    if not frames:
        locus_summary = locus_summary.copy()
        locus_summary["NEAREST_GENE"] = pd.NA
        return locus_summary

    credset_loci = (
        pd.concat(frames, ignore_index=True)
        .drop_duplicates(subset=["LOCUS", "NEAREST_GENE"])
    )

    # Parse "CHR:POS" into integer columns
    split = credset_loci["LOCUS"].str.split(":", expand=True)
    credset_loci = credset_loci.copy()
    credset_loci["LOCUS_CHR"] = split[0].astype(int)
    credset_loci["LOCUS_POS"] = split[1].astype(int)

    loci = locus_summary[["LOCUS", "CHR", "LOCUS_START", "LOCUS_END"]].copy()
    loci["CHR"] = loci["CHR"].astype(int)
    loci["LOCUS_START"] = loci["LOCUS_START"].astype(int)
    loci["LOCUS_END"] = loci["LOCUS_END"].astype(int)

    # Cross-join on CHR, then filter by position window
    merged = credset_loci.merge(loci, left_on="LOCUS_CHR", right_on="CHR", suffixes=("_cred", "_locus"))
    merged = merged[
        (merged["LOCUS_POS"] >= merged["LOCUS_START"]) &
        (merged["LOCUS_POS"] <= merged["LOCUS_END"])
    ]

    nearest = (
        merged.groupby("LOCUS_locus")["NEAREST_GENE"]
        .agg(lambda x: x.mode().iloc[0] if len(x) > 0 else pd.NA)
        .rename("NEAREST_GENE")
        .reset_index()
        .rename(columns={"LOCUS_locus": "LOCUS"})
    )

    return locus_summary.merge(nearest, on="LOCUS", how="left")


def load_flames_top_genes(flames_dirs, locus_summary):
    """Return one row per locus: LOCUS, FLAMES_GENE, FLAMES_SCORE, FLAMES_POPULATION.

    FLAMES writes its confident predictions to FLAMES_scores.pred. The "locus"
    column there is only the order FLAMES read the files in, and it restarts for
    each population, so it can't be used as a locus ID. The annotation filename,
    FLAMES_annotated_{CHR}:{LEAD_POS}.txt, identifies the locus instead.

    The cross-population ("all") prediction is used when there is one; otherwise
    the highest FLAMES_scaled score across populations is used.
    """
    frames = []
    for population, directory in flames_dirs:
        path = os.path.join(directory, "FLAMES_scores.pred")
        if not os.path.exists(path):
            log.warning(f"FLAMES predictions not found: {path}")
            continue
        df = pd.read_csv(path, sep="\t")
        missing = {"filename", "symbol", "FLAMES_scaled"} - set(df.columns)
        if missing:
            raise ValueError(f"{path} is missing columns: {sorted(missing)}")
        df["FLAMES_POPULATION"] = population
        log.info(f"FLAMES: {len(df)} predictions for {population}")
        frames.append(df)

    frames = [f for f in frames if not f.empty]
    if not frames:
        return pd.DataFrame()
    flames = pd.concat(frames, ignore_index=True)

    lead = flames["filename"].str.extract(r"FLAMES_annotated_(\d+):(\d+)\.txt$")
    if lead.isna().any(axis=None):
        bad = flames.loc[lead.isna().any(axis=1), "filename"].iloc[0]
        raise ValueError(f"Cannot read the locus from FLAMES filename: {bad}")
    flames["LEAD_CHR"] = lead[0].astype(int)
    flames["LEAD_POS"] = lead[1].astype(int)

    loci = locus_summary[["LOCUS", "CHR", "LOCUS_START", "LOCUS_END"]].astype(int)
    merged = flames.drop(columns="locus", errors="ignore").merge(
        loci, left_on="LEAD_CHR", right_on="CHR"
    )
    merged = merged[merged["LEAD_POS"].between(merged["LOCUS_START"], merged["LOCUS_END"])].copy()
    merged["is_all"] = merged["FLAMES_POPULATION"] == "all"
    top = (
        merged.sort_values(["is_all", "FLAMES_scaled"], ascending=False)
        .drop_duplicates(subset="LOCUS")
        .rename(columns={"symbol": "FLAMES_GENE", "FLAMES_scaled": "FLAMES_SCORE"})
    )
    return top[["LOCUS", "FLAMES_GENE", "FLAMES_SCORE", "FLAMES_POPULATION"]]


def main():
    args = parse_args()

    locus_summary = pd.read_csv(args.locus_summary, sep="\t")
    locus_summary = add_nearest_gene(locus_summary, args.credsets)
    if "GENE" in locus_summary.columns:
        # No credible set at this locus: use the lead variant's gene
        locus_summary["NEAREST_GENE"] = locus_summary["NEAREST_GENE"].fillna(locus_summary["GENE"])
    locus_summary["PRIORITIZED_GENE"] = locus_summary["NEAREST_GENE"]
    locus_summary["PRIORITIZATION_METHOD"] = "NEAREST_GENE"
    locus_summary["FLAMES_SCORE"] = float("nan")
    locus_summary["FLAMES_POPULATION"] = pd.Series(pd.NA, index=locus_summary.index, dtype="object")

    if args.flames and not locus_summary.empty:
        flames_dirs = [item.split("=", 1) for item in args.flames]
        top = load_flames_top_genes(flames_dirs, locus_summary)
        if not top.empty:
            top = top.set_index("LOCUS")
            mask = locus_summary["LOCUS"].isin(top.index)
            ids = locus_summary.loc[mask, "LOCUS"]
            locus_summary.loc[mask, "PRIORITIZED_GENE"] = ids.map(top["FLAMES_GENE"])
            locus_summary.loc[mask, "FLAMES_SCORE"] = ids.map(top["FLAMES_SCORE"])
            locus_summary.loc[mask, "FLAMES_POPULATION"] = ids.map(top["FLAMES_POPULATION"])
            locus_summary.loc[mask, "PRIORITIZATION_METHOD"] = "FLAMES"
        n = int((locus_summary["PRIORITIZATION_METHOD"] == "FLAMES").sum())
        log.info(f"FLAMES prioritised {n} of {len(locus_summary)} loci")

    locus_summary.to_csv(args.output, sep="\t", index=False)
    log.info(f"Written: {args.output}")


if __name__ == "__main__":
    main()
