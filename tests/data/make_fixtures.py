#!/usr/bin/env python3
"""Make the test files in this folder, except text/, which is written by hand.
All of the data is made up.

    python tests/data/make_fixtures.py

Needs numpy, pandas, pyarrow, and scipy. The planted values are fixed, so the
expected results in tests/modules/ can be worked out by hand.
"""

import gzip
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

OUT = Path(__file__).resolve().parent
# Not a multiple of 1,000,000. R writes those positions as 2e+07, so the LOCUS
# from ABF_FINEMAPPING and the variant IDs from PREPARE_FLAMES_INPUTS are wrong.
# Once that's fixed in bin/, change this and text/ to 20,000,000 to test the fix.
LEAD = 20_000_500


def write_gz(name, text):
    path = OUT / name
    path.parent.mkdir(exist_ok=True)
    # mtime=0 so that remaking a file doesn't change it
    path.write_bytes(gzip.compress(text.encode(), mtime=0))


def write_table(name, df):
    write_gz(name, df.to_csv(sep="\t", index=False, na_rep="NA", float_format="%.10g"))


# ---- Cohorts, as written by LDSC_CORRECTION

# Beta and SE of the planted variant, 22:20000500:A:G
PLANTED = {
    ("C1", "eur"): (0.30, 0.02),
    ("C2", "eur"): (0.20, 0.02),
    ("C1", "afr"): (0.10, 0.05),
    ("C2", "afr"): (0.20, 0.05),
}


def write_cohort(name, population):
    rng = np.random.default_rng([ord(c) for c in name + population])
    rows = [(22, LEAD, *PLANTED[name, population])]
    rows += [(22, 19_000_007 + i * 10_000, b, 0.05) for i, b in enumerate(rng.normal(0, 0.05, 200))]
    rows += [(2, 1_000_000 + i * 10_000, b, 0.05) for i, b in enumerate(rng.normal(0, 0.05, 10))]
    df = pd.DataFrame(rows, columns=["CHR", "POS", "BETA", "SE"]).sort_values(
        ["CHR", "POS"], ignore_index=True
    )
    z = df["BETA"] / df["SE"]
    out = pd.DataFrame({
        "SNPID": [f"{c}:{p}:A:G" for c, p in zip(df["CHR"], df["POS"])],
        "rsID": [f"rs{c}{p}" for c, p in zip(df["CHR"], df["POS"])],
        "CHR": df["CHR"].astype("Int64"),
        "POS": df["POS"].astype("Int64"),
        # gwaslab stores alleles as categories, which meta_analysis.R has to convert
        "EA": pd.Categorical(["G"] * len(df)),
        "NEA": pd.Categorical(["A"] * len(df)),
        "STATUS": 3860099,
        "EAF": 0.3,
        "BETA": df["BETA"],
        "SE": df["SE"],
        "Z": z,
        "P": 2 * norm.sf(z.abs()),
        "N": 1000,
        "N_CASE": 250,
        "N_CONTROL": 750,
    })
    path = OUT / f"cohorts/{name}-T1-{population}.sumstats.parquet"
    path.parent.mkdir(exist_ok=True)
    out.to_parquet(path)


# ---- Meta-analysis results, as written by COLLECT_META_RESULTS

def meta(variants):
    """Each variant is (chromosome, position, Z, number of cohorts, Q)."""
    rows = []
    for chrom, pos, z, k, q in variants:
        q_df = k - 1
        rows.append({
            "SNPID": f"{chrom}:{pos}:A:G", "CHR": chrom, "POS": pos, "rsID": f"rs{chrom}{pos}",
            "EA": "G", "NEA": "A", "BETA": z * 0.01, "SE": 0.01, "P": 2 * norm.sf(abs(z)), "Z": z,
            "EAF": 0.3, "N_CONTRIBUTIONS": k, "N_CASE": 1000, "N_CONTROL": 4000, "N": 5000,
            "Q": q, "Q_DF": q_df, "Q_PVAL": chi2.sf(q, q_df) if q_df else 1,
            "I2": max((q - q_df) / q, 0) if q_df else 0,
            "MLOG10P": -(math.log(2) + norm.logsf(abs(z))) / math.log(10), "MAF": 0.3,
        })
    return pd.DataFrame(rows)


def peak(chrom, z):
    """The lead variant, three close neighbors that all have to be in the
    credible set, and one that's too weak to be in it."""
    return [(chrom, LEAD + d, z - drop, 2, 1.5) for d, drop in
            [(-20_000, 0.2), (-10_000, 0.1), (0, 0), (10_000, 0.3), (20_000, 3)]]


def background(chrom, cohorts=(1, 2)):
    rng = np.random.default_rng(chrom)
    return [
        (chrom, 30_000_000 + i * 50_000, z, k, 1.5 if k > 1 else 0)
        for i, z in enumerate(rng.uniform(-2.5, 2.5, 60))
        for k in [cohorts[i % len(cohorts)]]
    ]


def main():
    for name, population in PLANTED:
        write_cohort(name, population)

    # Two loci, on chromosomes that sort differently as text ("10" before "2")
    hits = meta(peak(2, 12) + background(2) + peak(10, 8) + background(10))
    write_table("meta/T1-eur.txt.gz", hits)
    write_table("meta/T2-eur.txt.gz", meta(background(2) + background(10)))  # no hits
    write_table("meta/T3-eur.txt.gz", meta(background(2, cohorts=(1,))))     # one cohort

    # One cohort, as written by MUNGE_SUMSTATS. The second file leaves out the
    # columns that some plots need.
    munged = hits[["SNPID", "rsID", "CHR", "POS", "EA", "NEA", "EAF", "BETA", "SE", "Z", "P",
                   "N", "N_CASE", "N_CONTROL"]]
    write_table("munged/all-columns.txt.gz", munged)
    write_table("munged/few-columns.txt.gz",
                munged.drop(columns=["EAF", "Z", "N", "N_CASE", "N_CONTROL"]))

    write_gz("genes.gtf.gz", "".join(
        f"{chrom}\tensembl\tgene\t{LEAD - 9000}\t{LEAD + 9000}\t.\t+\t.\t"
        f'gene_id "ENSG{chrom}"; gene_name "GENE{chrom}"; gene_biotype "protein_coding";\n'
        for chrom in (2, 10)
    ))

    # Not real eQTLs: GENE_SHARED has the same signal as T1 at the chromosome 2
    # locus, and GENE_OTHER has a signal at a different variant.
    eqtl = []
    for gene, best in [("GENE_SHARED", LEAD), ("GENE_OTHER", LEAD + 20_000)]:
        for d in (-20_000, -10_000, 0, 10_000, 20_000):
            pos = LEAD + d
            eqtl.append((gene, "2", pos, f"rs2{pos}", 0.5 if pos == best else 0.02, 0.04))
    pd.DataFrame(
        eqtl, columns=["molecular_trait_id", "chromosome", "position", "rsid", "beta", "se"]
    ).to_parquet(OUT / "study1.parquet")


if __name__ == "__main__":
    main()
