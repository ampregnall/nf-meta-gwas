#!/usr/bin/env python

import argparse
import gwaslab as gl
import numpy as np
from scipy.stats import norm


def correct_for_intercept(data, intercept):
    """Multiply SE by sqrt(intercept) if the LDSC intercept is above 1, then
    recalculate Z and P, plus MLOG10P if it's there. Changes data in place."""
    intercept = np.float64(intercept)
    if intercept > 1:
        data["SE"] = data["SE"] * np.sqrt(intercept)
        data["Z"] = data["BETA"] / data["SE"]
        data["P"] = 2 * norm.sf(abs(data["Z"]))
        if "MLOG10P" in data.columns:
            # Use the log scale so this works when P rounds down to 0
            data["MLOG10P"] = -(np.log(2) + norm.logsf(abs(data["Z"]))) / np.log(10)


def main():
    parser = argparse.ArgumentParser(description="Test gwaslab installation")
    parser.add_argument("--input", type=str, required=True, help="Path to input file")
    parser.add_argument("--output", type=str, required=True, help="Output filenmame")
    parser.add_argument(
        "--ldsc", type=str, required=True, help="Path to Pan-UKBB LD reference panels"
    )
    parser.add_argument("--phenotype", type=str, required=True, help="Phenotype name")
    parser.add_argument("--cohort", type=str, required=True, help="Cohort name")
    parser.add_argument("--population", type=str, required=True, help="Population label")
    parser.add_argument("--gtf", type=str, required=True, help="GTF file")
    args = parser.parse_args()

    sumstats = gl.Sumstats(args.input, fmt="gwaslab", build="38")

    # Perform LDSC correction
    sumstats_hapmap3 = sumstats.filter_hapmap3(inplace=False)
    sumstats_hapmap3.estimate_h2_by_ldsc(ref_ld=args.ldsc, w_ld=args.ldsc)

    correct_for_intercept(sumstats.data, sumstats_hapmap3.ldsc_h2["Intercept"][0])

    # Save LDSC h2 results
    ldsc_df = sumstats_hapmap3.ldsc_h2.copy()
    ldsc_df.insert(0, "population", args.population)
    ldsc_df.insert(0, "cohort", args.cohort)
    ldsc_df.insert(0, "phenotype", args.phenotype)
    ldsc_out = f"{args.output}.ldsc_h2.txt"
    ldsc_df.to_csv(ldsc_out, index=False, sep="\t")

    # Save sumstats results
    sumstats_out = f"{args.output}.sumstats.processed.txt.gz"
    parquet_out = f"{args.output}.sumstats.parquet"
    sumstats.data.to_csv(sumstats_out, index=False, compression="gzip", sep="\t")
    sumstats.data.to_parquet(parquet_out)


if __name__ == "__main__":
    main()
