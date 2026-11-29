#!/usr/bin/env Rscript

box::use(
  vroom[vroom, vroom_write],
  dplyr[select, rename],
  glue[glue],
  argparse[ArgumentParser]
)

box::use(. / utilities[calc_credset, locus_extract])

parser <- ArgumentParser(
  description = "Perform Approximate Bayes Factor fine-mapping"
)
parser$add_argument(
  "--input",
  type = "character",
  required = TRUE,
  help = "Path to meta-analysis summary statistics (gz)"
)
parser$add_argument(
  "--lead",
  type = "character",
  required = TRUE,
  help = "Path to lead variants file"
)
parser$add_argument(
  "--output",
  type = "character",
  required = TRUE,
  help = "Output prefix"
)
parser$add_argument(
  "--phenotype",
  type = "character",
  required = TRUE,
  help = "Phenotype name"
)
parser$add_argument(
  "--population",
  type = "character",
  required = TRUE,
  help = "Population label"
)
args <- parser$parse_args()

sumstats <- vroom(args$input)
lead <- vroom(args$lead)

# Extract all variants within 500 kb of each lead locus
sumstats_loci <- locus_extract(
  sumstats,
  sumstats_chr_col = CHR,
  sumstats_pos_col = POS,
  locus_df = lead,
  locus_chr_col = CHR,
  locus_pos_col = POS,
  locus_gene_col = GENE,
  locus_size = 1e6
)

credset <- calc_credset(
  sumstats_loci,
  locus_marker_col = locus_marker,
  effect_col = BETA,
  se_col = SE,
  samplesize_col = N,
  cred_interval = 0.99
)

# Every credible set must reach the requested coverage
coverage <- credset |>
  dplyr::group_by(locus_marker) |>
  dplyr::summarise(total = sum(posterior_prob), .groups = "drop")
below <- dplyr::filter(coverage, is.na(total) | total < 0.99 - 1e-8)
if (nrow(below) > 0) {
  stop(glue("{nrow(below)} credible set(s) cover less than 99%, e.g. {below$locus_marker[1]}"))
}

credset <- credset |>
  dplyr::select(
    SNPID,
    rsID,
    LOCUS = locus_marker,
    CHR = chromosome,
    POS = position,
    EA,
    NEA,
    BETA,
    SE,
    NEAREST_GENE = gene,
    BF = bf,
    BF_PIP = posterior_prob
  )

vroom_write(credset, glue("{args$output}.credset.txt"), delim = "\t")
