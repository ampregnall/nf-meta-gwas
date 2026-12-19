# Runs the real munge_sumstats.R on made-up results for real SNPs, with GRCh38
# and dbSNP 155. These tests only run in the mungesumstats image:
#   Rscript -e 'testthat::test_dir("tests/munge", stop_on_failure = TRUE)'

script <- file.path(
  Sys.getenv("PIPELINE_BIN", unset = normalizePath("../../bin")), "munge_sumstats.R"
)
CHAIN <- normalizePath("hg19ToHg38.test.chain")

# GRCh38 positions, with the reference allele as NEA, and the hg19 positions
KNOWN <- data.frame(
  rsID = c("rs429358", "rs7412", "rs1421085"), CHR = c(19, 19, 16),
  POS = c(44908684, 44908822, 53767042), POS19 = c(45411941, 45412079, 53800954),
  NEA = c("T", "C", "T"), EA = c("C", "T", "C")
)

sumstats <- function(CHR, POS, EA, NEA, BETA = 0.1, SE = 0.01, EAF = 0.2, P = 0.5,
                     N_CASE = 1000, N_CONTROL = 3000, ...) {
  data.frame(CHR, POS, EA, NEA, BETA, SE, EAF, P, N = N_CASE + N_CONTROL, N_CASE, N_CONTROL, ...)
}
known <- function(...) with(KNOWN, sumstats(CHR, POS, EA, NEA, ...))

# Returns the results, the filter counts, and the log. If the script fails, it
# returns only the log.
munge <- function(data, type = "binary", indels = "keep", mac = 50, overrides = NULL) {
  dir <- tempfile("munge")
  dir.create(dir)
  old <- setwd(dir)
  on.exit(setwd(old))
  write.table(data, gzfile("in.txt.gz"), sep = "\t", quote = FALSE, row.names = FALSE)
  log <- suppressWarnings(system2("Rscript", c(
    shQuote(script), "--input", "in.txt.gz", "--output", "out", "--type", type, "--mac", mac,
    "--indels", indels, "--chain", shQuote(CHAIN), "--phenotype", "T", "--cohort", "C",
    "--population", "eur", if (!is.null(overrides)) c("--col_overrides", shQuote(overrides))
  ), stdout = TRUE, stderr = TRUE))
  log <- paste(log, collapse = "\n")
  if (!file.exists("out.filter_stats.txt")) return(list(log = log))
  list(
    out = read.delim("out.sumstats.munged.txt.gz", colClasses = c(EA = "character", NEA = "character")),
    stats = read.delim("out.filter_stats.txt"), log = log
  )
}

# Real dbSNP sites on chr19, each with its reference base and a made-up alternate
real_snps <- function(n) {
  sites <- as.data.frame(BSgenome::snpsByOverlaps(
    SNPlocs.Hsapiens.dbSNP155.GRCh38::SNPlocs.Hsapiens.dbSNP155.GRCh38,
    GenomicRanges::GRanges("19", IRanges::IRanges(44900000, 44901000))
  ))
  pos <- unique(sites$pos)[seq_len(n)]
  ref <- as.character(BSgenome::getSeq(
    BSgenome.Hsapiens.NCBI.GRCh38::BSgenome.Hsapiens.NCBI.GRCh38,
    GenomicRanges::GRanges("19", IRanges::IRanges(pos, width = 1))
  ))
  data.frame(pos, ref, alt = unname(c(A = "G", G = "A", C = "T", T = "C")[ref]))
}

test_that("SNPs that match the genome aren't changed, and get rsIDs", {
  res <- munge(known())
  expect_equal(res$out$rsID, c("rs1421085", "rs429358", "rs7412")) # sorted by position
  expect_equal(res$out$SNPID, c("16:53767042:T:C", "19:44908684:T:C", "19:44908822:C:T"))
  expect_equal(res$out$BETA, rep(0.1, 3))
  expect_equal(res$out$EAF, rep(0.2, 3))
  expect_equal(res$out$Z, rep(10, 3))
  expect_equal(res$out$P, rep(0.5, 3)) # the input's P, not one from Z
  expect_equal(res$out$MAC, rep(400, 3)) # 2 * 0.2 * 1000 cases
  expect_false("STATUS" %in% names(res$out))
})

test_that("if EA is the reference allele, the alleles, BETA, Z, and EAF are swapped", {
  data <- known()
  data[1, c("EA", "NEA")] <- data[1, c("NEA", "EA")]
  res <- munge(data)$out
  swapped <- res[res$rsID == "rs429358", ]
  expect_equal(swapped$SNPID, "19:44908684:T:C")
  expect_equal(c(swapped$BETA, swapped$Z, swapped$EAF, swapped$MAF), c(-0.1, -10, 0.8, 0.2))
  expect_equal(res$BETA[res$rsID != "rs429358"], c(0.1, 0.1))
})

test_that("hg19 files are converted to GRCh38", {
  # About half of these match GRCh38 by chance, so it takes more than a few SNPs
  # to tell the builds apart
  real <- real_snps(40)
  res <- munge(rbind(
    with(KNOWN, sumstats(CHR, POS19, EA, NEA)),
    sumstats(19, real$pos + 503257, real$alt, real$ref)
  ))
  expect_match(res$log, "uses hg19")
  expect_true(all(c("16:53767042:T:C", "19:44908684:T:C", "19:44908822:C:T") %in% res$out$SNPID))
  expect_equal(nrow(res$out), 43)
})

test_that("a file on the reverse strand is an error, not an empty result", {
  data <- known()
  data$EA <- chartr("ACGT", "TGCA", data$EA)
  data$NEA <- chartr("ACGT", "TGCA", data$NEA)
  res <- munge(data)
  expect_null(res$out)
  expect_match(res$log, "reverse strand")
})

test_that("SNPs that don't match the genome, or aren't in dbSNP, are removed", {
  site <- function(pos) GenomicRanges::GRanges("19", IRanges::IRanges(pos, width = 1))
  genome <- BSgenome.Hsapiens.NCBI.GRCh38::BSgenome.Hsapiens.NCBI.GRCh38
  dbsnp <- SNPlocs.Hsapiens.dbSNP155.GRCh38::SNPlocs.Hsapiens.dbSNP155.GRCh38
  range <- GenomicRanges::GRanges("19", IRanges::IRanges(44900000, 44901000))
  real <- as.data.frame(BSgenome::snpsByOverlaps(dbsnp, range))
  real <- real[!duplicated(real$pos), ][1:20, ]
  absent <- setdiff(44900000:44901000, real$pos)
  absent <- setdiff(absent, as.data.frame(BSgenome::snpsByOverlaps(dbsnp, range))$pos)[1]
  alleles <- function(pos) {
    ref <- as.character(BSgenome::getSeq(genome, site(pos)))
    list(ref = ref, alt = unname(c(A = "G", G = "A", C = "T", T = "C")[ref]))
  }
  good <- alleles(real$pos)
  bad <- alleles(real$pos[1])
  wrong <- setdiff(c("A", "C", "G", "T"), c(bad$ref, chartr("ACGT", "TGCA", bad$ref)))[1]
  wrong_pair <- c(chartr("ACGT", "TGCA", bad$ref), wrong)
  data <- rbind(
    sumstats(19, real$pos, good$alt, good$ref),
    sumstats(19, absent, alleles(absent)$alt, alleles(absent)$ref),
    sumstats(19, real$pos[1], wrong_pair[1], wrong_pair[2])
  )
  res <- munge(data)
  expect_equal(res$stats$n_after_palindromic - res$stats$n_after_reference, 2)
  expect_equal(res$out$POS, real$pos)
  expect_equal(res$out$EA, good$alt)
})

test_that("palindromic SNPs are removed without other SNPs at the same position", {
  palindromic <- sumstats(19, 44908822, "G", "C")
  res <- munge(rbind(known(), palindromic))
  expect_equal(res$stats$n_after_indels - res$stats$n_after_palindromic, 1)
  expect_true("19:44908822:C:T" %in% res$out$SNPID)
})

test_that("SNPs with several alternate alleles are all kept", {
  res <- munge(rbind(known(), sumstats(19, 44908822, "A", "C", BETA = 0.3)))
  at <- res$out[res$out$POS == 44908822, ]
  expect_equal(at$EA, c("A", "T"))
  expect_equal(at$BETA, c(0.3, 0.1))
})

test_that("indels can be kept or removed", {
  data <- rbind(known(), sumstats(19, 44908700, "GA", "G", BETA = 0.7))
  kept <- munge(data, indels = "keep")
  expect_equal(kept$out$BETA[kept$out$SNPID == "19:44908700:G:GA"], 0.7)
  expect_equal(nrow(kept$out), 4)
  removed <- munge(data, indels = "remove")
  expect_equal(nrow(removed$out), 3)
  expect_equal(removed$stats$n_after_liftover - removed$stats$n_after_indels, 1)
})

test_that("a kept indel keeps its rsID", {
  data <- rbind(known(RSID = "rs1"), sumstats(19, 44908700, "GA", "G", RSID = "rs999"))
  out <- munge(data)$out
  expect_equal(out$rsID[out$POS == 44908700], "rs999")
  expect_equal(out$rsID[out$POS == 44908684], "rs429358") # SNPs get theirs from dbSNP
})

test_that("duplicates keep the lowest P, even if their alleles are swapped", {
  duplicate <- with(KNOWN[1, ], sumstats(CHR, POS, NEA, EA, BETA = -0.4, EAF = 0.8, P = 0.01))
  res <- munge(rbind(known(), duplicate))
  expect_equal(res$stats$n_after_reference - res$stats$n_after_duplicates, 1)
  expect_equal(res$out$BETA[res$out$rsID == "rs429358"], 0.4)
})

test_that("MungeSumstats' default filters for INFO and N are off", {
  data <- known(INFO = 0.5)
  data$N <- c(4000, 4000, 4e6)
  res <- munge(data)
  expect_equal(nrow(res$out), 3)
  expect_equal(res$out$INFO, rep(0.5, 3))
})

test_that("the MAC filter uses cases for binary traits and N for others", {
  data <- known(EAF = c(0.025, 0.026, 0.975)) # 50, 52, and 50 cases' alleles
  expect_equal(munge(data)$out$rsID, "rs7412")
  continuous <- munge(data, type = "continuous")$out
  expect_equal(nrow(continuous), 3)
  expect_false(any(c("N_CASE", "N_CONTROL") %in% names(continuous)))
})

test_that("rows that can't be used are removed, and small P values aren't", {
  bad <- known()
  bad$SE[1] <- 0
  bad$BETA[2] <- NA
  bad$CHR[3] <- "X"
  good <- known()
  good$CHR <- paste0("chr", good$CHR)
  good$P[1] <- "1e-400"
  res <- munge(rbind(good, bad))
  expect_equal(res$stats$n_initial - res$stats$n_after_basic_check, 3)
  expect_equal(nrow(res$out), 3)
  expect_equal(res$out$P[res$out$rsID == "rs429358"], 0)
})

test_that("col_overrides sets the column names", {
  data <- known()[c("CHR", "POS", "EA", "NEA", "BETA", "SE", "EAF", "N_CASE", "N_CONTROL")]
  names(data) <- c("#CHR", "bp", "A1", "A2", "b", "stderr", "freq", "cases", "controls")
  names <- "chrom=#CHR, pos=bp,ea=A1,nea=A2,beta=b,se=stderr,eaf=freq"
  out <- munge(data, overrides = paste0(names, ", N_CASE = cases,n_con=controls"))$out
  expect_equal(out$SNPID, c("16:53767042:T:C", "19:44908684:T:C", "19:44908822:C:T"))
  expect_equal(out$N, rep(4000, 3))
  expect_equal(out$P, rep(2 * pnorm(-10), 3), tolerance = 1e-6) # from BETA and SE

  fails <- function(overrides, message) expect_match(munge(data, overrides = overrides)$log, message)
  fails(names, "include n_case=<column name>")
  fails(paste0(names, ",oops"), "missing '='")
  fails(paste0(names, ",colour=red"), "Unknown override key 'colour'")
  fails(sub(",eaf=freq", "", names), "missing required keys: eaf")
  fails(paste0(names, ",n_case=nope,n_con=controls"), "no column named 'nope'")
})
