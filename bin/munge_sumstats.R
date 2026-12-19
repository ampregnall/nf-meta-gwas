#!/usr/bin/env Rscript
# Convert one cohort's summary statistics to GRCh38 with the reference allele as
# NEA, using MungeSumstats and dbSNP 155.

suppressPackageStartupMessages({
  library(argparse)
  library(data.table)
})

REQUIRED_KEYS <- c("chrom", "pos", "ea", "nea", "beta", "se", "eaf")
# Keys for col_overrides, and the column each one fills. NA keys are accepted,
# so that older samplesheets still work, but the pipeline doesn't use them.
COLUMNS <- c(
  chrom = "CHR", pos = "POS", ea = "EA", nea = "NEA", beta = "BETA", se = "SE", eaf = "EAF",
  rsid = "rsID", p = "P", n = "N", n_case = "N_CASE", n_con = "N_CONTROL", info = "INFO",
  snpid = NA, or = NA, z = NA, i2 = NA, phet = NA
)
BASES <- c("A", "C", "G", "T")
# The share of SNPs with an allele that matches the genome. It's about 1 for the
# right build, 0.5 for the wrong one, and 0 for the reverse strand.
MIN_MATCH <- 0.9

parse_col_overrides <- function(text) {
  if (is.null(text) || !nzchar(trimws(text))) return(NULL)
  pairs <- trimws(strsplit(text, ",", fixed = TRUE)[[1]])
  bad <- pairs[!grepl("=", pairs, fixed = TRUE)]
  if (length(bad)) stop("Invalid col_overrides entry (missing '='): '", bad[1], "'")
  keys <- tolower(trimws(sub("=.*", "", pairs)))
  unknown <- setdiff(keys, names(COLUMNS))
  if (length(unknown)) {
    stop("Unknown override key '", unknown[1], "'. Allowed keys: ", toString(sort(names(COLUMNS))))
  }
  missing <- setdiff(REQUIRED_KEYS, keys)
  if (length(missing)) stop("col_overrides is missing required keys: ", toString(sort(missing)))
  setNames(trimws(sub("^[^=]*=", "", pairs)), keys)
}

read_input <- function(path, overrides, trait_type) {
  header <- names(fread(path, sep = "\t", nrows = 0))
  if (is.null(overrides)) {
    wanted <- COLUMNS[!is.na(COLUMNS)]
    found <- match(toupper(wanted), toupper(header))
    columns <- setNames(header[found[!is.na(found)]], wanted[!is.na(found)])
  } else {
    absent <- setdiff(overrides, header)
    if (length(absent)) stop("The file has no column named '", absent[1], "', which is in col_overrides")
    overrides <- overrides[!is.na(COLUMNS[names(overrides)])]
    columns <- setNames(overrides, COLUMNS[names(overrides)])
  }
  missing <- setdiff(COLUMNS[REQUIRED_KEYS], names(columns))
  if (length(missing)) stop("The file has no ", toString(missing), " column. Set col_overrides if it has other names")

  # Check this before the slow steps. The MAC filter needs these columns.
  needed <- if (trait_type == "binary") "N_CASE" else "N"
  if (!needed %in% names(columns)) {
    stop("A ", trait_type, " trait needs a ", needed, " column. If you use col_overrides, include ",
         tolower(needed), "=<column name>")
  }
  if (trait_type == "binary" && !any(c("N", "N_CONTROL") %in% names(columns))) {
    stop("A binary trait needs an N_CONTROL or N column. If you use col_overrides, include n_con or n")
  }

  data <- fread(path, sep = "\t", select = unname(columns), na.strings = c("NA", "", "NaN", "nan", "."))
  # One input column can fill two, so don't rename in place
  data <- as.data.table(lapply(columns, function(name) data[[name]]))
  if (!"rsID" %in% names(data)) data[, rsID := NA_character_]
  data
}

basic_check <- function(data, trait_type) {
  numeric <- intersect(c("POS", "BETA", "SE", "EAF", "P", "N", "N_CASE", "N_CONTROL", "INFO"), names(data))
  data[, (numeric) := lapply(.SD, function(x) suppressWarnings(as.numeric(x))), .SDcols = numeric]
  data[, `:=`(
    CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR), ignore.case = TRUE))),
    POS = as.integer(round(POS)), EA = toupper(EA), NEA = toupper(NEA), rsID = as.character(rsID)
  )]
  if (trait_type == "binary") {
    if (!"N" %in% names(data)) data[, N := N_CASE + N_CONTROL]
    if (!"N_CONTROL" %in% names(data)) data[, N_CONTROL := N - N_CASE]
  } else {
    data <- data[, setdiff(names(data), c("N_CASE", "N_CONTROL")), with = FALSE]
  }
  if (!"P" %in% names(data)) data[, P := NA_real_]
  data[is.na(P) | P < 0 | P > 1, P := 2 * pnorm(-abs(BETA / SE))]
  data[CHR %in% 1:22 & !is.na(POS) & POS > 0 & is.finite(BETA) & is.finite(SE) & SE > 0 &
         !is.na(EAF) & EAF >= 0 & EAF <= 1 & EA != NEA &
         grepl("^[ACGT]+$", EA) & grepl("^[ACGT]+$", NEA)]
}

is_indel <- function(data) nchar(data$EA) > 1 | nchar(data$NEA) > 1
is_palindromic <- function(data) paste0(data$EA, data$NEA) %in% c("AT", "TA", "CG", "GC")

# The share of SNPs where EA or NEA is the base in the genome. Palindromic SNPs
# match on both strands, so they're left out.
genome_match <- function(data, genome, n = 50000) {
  snps <- data[!is_indel(data) & !is_palindromic(data)]
  if (nrow(snps) == 0) return(NA_real_)
  snps <- snps[unique(round(seq(1, nrow(snps), length.out = min(n, nrow(snps)))))]
  inside <- snps$POS <= GenomeInfoDb::seqlengths(genome)[as.character(snps$CHR)]
  snps <- snps[inside]
  base <- as.character(BSgenome::getSeq(
    genome, GenomicRanges::GRanges(as.character(snps$CHR), IRanges::IRanges(snps$POS, width = 1))
  ))
  sum(base == snps$EA | base == snps$NEA) / length(inside)
}

# Keep variants that map to one place, on the same chromosome and strand.
lift_to_38 <- function(data, chain_path) {
  path <- chain_path
  if (grepl("\\.gz$", path)) {
    path <- tempfile(fileext = ".chain")
    R.utils::gunzip(chain_path, path, remove = FALSE)
  }
  chain <- rtracklayer::import.chain(path)
  rbindlist(lapply(split(data, by = "CHR"), function(part) {
    name <- paste0("chr", part$CHR[1])
    lifted <- rtracklayer::liftOver(
      GenomicRanges::GRanges(name, IRanges::IRanges(part$POS, width = 1), strand = "+"), chain
    )
    one <- lengths(lifted) == 1
    to <- unlist(lifted[one])
    part <- part[one]
    part[, POS := BiocGenerics::start(to)]
    part[as.character(GenomeInfoDb::seqnames(to)) == name & as.character(BiocGenerics::strand(to)) == "+"]
  }))
}

# Check SNPs against GRCh38 and dbSNP 155. SNPs that aren't in dbSNP, or that
# don't have the reference allele, are removed. If EA is the reference allele,
# EA and NEA are swapped, along with BETA and EAF.
munge_snps <- function(snps, threads) {
  if (nrow(snps) == 0) return(snps)
  snps[, ROW_KEY := .I]
  munged <- MungeSumstats::format_sumstats(
    # Leave out the rsIDs, so they're looked up by position. Cohorts then use the
    # same IDs, and SNPs with an old ID aren't removed.
    snps[, .(ROW_KEY, CHR, BP = POS, A1 = NEA, A2 = EA, BETA, FRQ = EAF, SE, P)],
    ref_genome = "GRCh38",
    dbSNP = 155,
    # The columns are already known, so don't guess which allele has the effect
    infer_eff_direction = FALSE,
    allele_flip_check = TRUE,
    allele_flip_drop = TRUE,
    allele_flip_frq = TRUE,
    # dbSNP 155 lists more than two alleles for many common SNPs, so keep them
    bi_allelic_filter = FALSE,
    flip_frq_as_biallelic = TRUE,
    # basic_check() and main() handle these. MungeSumstats' strand filter also
    # removes other SNPs that have the same rsID.
    strand_ambig_filter = FALSE,
    check_dups = FALSE,
    indels = FALSE,
    INFO_filter = 0,
    N_std = 0,
    N_dropNA = FALSE,
    nThread = threads,
    return_data = TRUE,
    return_format = "data.table",
    # It always writes a copy of the results, so don't spend time compressing it
    save_path = tempfile(fileext = ".tsv"),
    force_new = TRUE
  )
  out <- snps[munged$ROW_KEY]
  out[, FLIPPED := EA == munged$A1]
  out[, `:=`(rsID = munged$SNP, NEA = munged$A1, EA = munged$A2, BETA = munged$BETA, EAF = munged$FRQ)]
  out[, ROW_KEY := NULL][]
}

main <- function() {
  parser <- ArgumentParser(description = "Convert summary statistics to GRCh38 with MungeSumstats")
  parser$add_argument("--input", required = TRUE, help = "Tab-separated file, plain or gzipped")
  parser$add_argument("--output", required = TRUE, help = "Prefix for the output files")
  parser$add_argument("--type", required = TRUE, choices = c("binary", "continuous"), help = "Trait type")
  parser$add_argument("--mac", type = "double", required = TRUE,
                      help = "Keep variants with a minor allele count above this")
  parser$add_argument("--indels", required = TRUE, choices = c("keep", "remove"),
                      help = "Kept indels aren't checked against the genome or dbSNP")
  parser$add_argument("--chain", required = TRUE, help = "hg19 to hg38 chain file")
  parser$add_argument("--threads", type = "integer", default = 1L)
  parser$add_argument("--phenotype", required = TRUE)
  parser$add_argument("--cohort", required = TRUE)
  parser$add_argument("--population", required = TRUE)
  parser$add_argument("--col_overrides", help = "Column names, such as chrom=chr,pos=bp,ea=A1,nea=A2,beta=b,se=se,eaf=af")
  args <- parser$parse_args()
  setDTthreads(args$threads)

  stats <- list(phenotype = args$phenotype, cohort = args$cohort, population = args$population)
  count <- function(step, data) {
    stats[[step]] <<- nrow(data)
    message(format(nrow(data), big.mark = ","), " variants: ", step)
    data
  }

  data <- count("n_initial", read_input(args$input, parse_col_overrides(args$col_overrides), args$type))
  data <- count("n_after_basic_check", basic_check(data, args$type))

  genome <- BSgenome.Hsapiens.NCBI.GRCh38::BSgenome.Hsapiens.NCBI.GRCh38
  match38 <- genome_match(data, genome)
  if (is.na(match38)) stop("No usable SNPs left after the basic checks")
  if (match38 < MIN_MATCH) {
    lifted <- lift_to_38(data, args$chain)
    match19 <- genome_match(lifted, genome)
    if (is.na(match19) || match19 < MIN_MATCH) {
      stop(sprintf(paste(
        "Can't tell which genome build this file uses. %.0f%% of SNPs match GRCh38, and %.0f%% match after",
        "converting from hg19, but at least %.0f%% should. The file may use another build, or report many SNPs",
        "on the reverse strand, which this pipeline doesn't correct."
      ), 100 * match38, 100 * max(match19, 0, na.rm = TRUE), 100 * MIN_MATCH))
    }
    message("The file uses hg19, so it was converted to GRCh38")
    data <- lifted
  }
  data <- count("n_after_liftover", data)

  if (args$indels == "remove") data <- data[!is_indel(data)]
  data <- count("n_after_indels", data)
  data <- count("n_after_palindromic", data[!is_palindromic(data)])

  indels <- data[is_indel(data)]
  snps <- munge_snps(data[!is_indel(data)], args$threads)
  message(format(sum(snps$FLIPPED), big.mark = ","), " SNPs had their alleles swapped to match the genome")
  data <- count("n_after_reference", rbind(snps[, !"FLIPPED"], indels))

  data[, Z := BETA / SE]
  # Keep the row with the lowest P. Other alleles at the same position are separate variants.
  setorder(data, CHR, POS, NEA, EA, P)
  data <- count("n_after_duplicates", unique(data, by = c("CHR", "POS", "NEA", "EA")))

  data[, MAF := pmin(EAF, 1 - EAF)]
  # Rounded, because 1 - 0.975 is slightly more than 0.025
  data[, MAC := round(2 * MAF * (if (args$type == "binary") N_CASE else N), 6)]
  data <- count("n_after_mac_filter", data[!is.na(MAC) & MAC > args$mac])

  # sprintf, because paste() would write some positions like 2e+07
  data[, SNPID := sprintf("%d:%d:%s:%s", CHR, POS, NEA, EA)]
  columns <- c("SNPID", "rsID", "CHR", "POS", "EA", "NEA", "EAF", "MAF", "BETA", "SE", "Z", "P",
               "N", "N_CASE", "N_CONTROL", "INFO", "MAC")
  fwrite(data[, intersect(columns, names(data)), with = FALSE],
         paste0(args$output, ".sumstats.munged.txt.gz"), sep = "\t", na = "NA", quote = FALSE)
  fwrite(as.data.table(stats), paste0(args$output, ".filter_stats.txt"), sep = "\t", quote = FALSE)
}

if (sys.nframe() == 0) main()
