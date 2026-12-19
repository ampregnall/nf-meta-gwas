#!/usr/bin/env python

import argparse
import gwaslab as gl
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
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


def write_by_chromosome(data, prefix):
    """Write <prefix>.chr1.parquet to <prefix>.chr22.parquet, so each META_ANALYZE
    task only reads its own chromosome. A chromosome without variants still gets
    a file, because the meta-analysis expects one from every cohort."""
    # Convert the whole table once, so every file has the same column types. A
    # column with only missing values on one chromosome would lose its type.
    table = pa.Table.from_pandas(data, preserve_index=False)
    # Every file would include the alleles of the whole genome if they stayed as categories
    table = table.cast(pa.schema([
        pa.field(f.name, f.type.value_type if pa.types.is_dictionary(f.type) else f.type)
        for f in table.schema
    ]))
    for chrom in range(1, 23):
        pq.write_table(table.filter(pc.equal(table["CHR"], chrom)), f"{prefix}.chr{chrom}.parquet")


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
    sumstats.data.to_csv(sumstats_out, index=False, compression="gzip", sep="\t")
    write_by_chromosome(sumstats.data, args.output)


if __name__ == "__main__":
    main()
