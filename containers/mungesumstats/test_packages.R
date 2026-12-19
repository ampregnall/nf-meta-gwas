#!/usr/bin/env Rscript
# Check that the packages load, and that the reference data works

packages <- c("argparse", "data.table", "R.utils", "testthat", "rtracklayer", "MungeSumstats",
              "BSgenome.Hsapiens.NCBI.GRCh38", "SNPlocs.Hsapiens.dbSNP155.GRCh38")
for (package in packages) {
  suppressPackageStartupMessages(library(package, character.only = TRUE))
  cat("[PASS]", package, as.character(packageVersion(package)), "\n")
}

# rs429358, one of the two APOE e4 SNPs, is at 19:44908684 (T>C) in GRCh38
site <- GenomicRanges::GRanges("19", IRanges::IRanges(44908684, width = 1))
stopifnot(as.character(BSgenome::getSeq(BSgenome.Hsapiens.NCBI.GRCh38, site)) == "T")
stopifnot("rs429358" %in% BSgenome::snpsByOverlaps(SNPlocs.Hsapiens.dbSNP155.GRCh38, site)$RefSNP_id)
cat("[PASS] GRCh38 and dbSNP 155 lookups\n")
