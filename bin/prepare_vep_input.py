#!/usr/bin/env python3
"""Convert a credible set file to a VCF for VEP, with NEA as the reference allele."""

import argparse
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description="Format credible set for VEP input")
    p.add_argument("--credset", required=True, help="Credible set TSV from ABF fine-mapping")
    p.add_argument("--output",  required=True, help="Output VCF path")
    return p.parse_args()


def main():
    args = parse_args()
    vcf = pd.read_csv(args.credset, sep="\t", usecols=["SNPID", "CHR", "POS", "EA", "NEA"],
                      dtype={"EA": str, "NEA": str}, keep_default_na=False)
    vcf = vcf.drop_duplicates("SNPID").sort_values(["CHR", "POS", "SNPID"])
    vcf = vcf[["CHR", "POS", "SNPID", "NEA", "EA"]].assign(QUAL=".", FILTER=".", INFO=".")
    with open(args.output, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        vcf.to_csv(fh, sep="\t", index=False, header=False)


if __name__ == "__main__":
    main()
