# R can write round numbers in scientific notation (20000000 as 2e+07), which
# breaks variant and locus IDs. This runs the real scripts in pipeline order.

bin_dir <- Sys.getenv("PIPELINE_BIN", unset = normalizePath("../../bin"))

run <- function(script, ...) {
  # With TESTTHAT=true, box looks for utilities.R in the working directory
  # instead of beside the script
  log <- suppressWarnings(system2(
    "Rscript", c(shQuote(file.path(bin_dir, script)), ...),
    stdout = TRUE, stderr = TRUE, env = "TESTTHAT=false"
  ))
  status <- attr(log, "status")
  if (!is.null(status)) stop(script, " failed:\n", paste(log, collapse = "\n"))
}

test_that("round positions are written in full from the meta-analysis to the FLAMES inputs", {
  dir <- tempfile("round")
  dir.create(file.path(dir, "in"), recursive = TRUE)
  old <- setwd(dir)
  on.exit(setwd(old))

  # Leads (strong signals) are far enough apart to be separate loci. 20000500
  # isn't round, and 1200000 isn't shorter in scientific notation.
  leads <- c(100000, 20000000, 100000000)
  pos <- sort(c(leads, 1200000, 20000500))
  arrow::write_parquet(data.frame(
    SNPID = paste0("2:", as.integer(pos)), rsID = paste0("rs", seq_along(pos)), CHR = 2L,
    POS = as.integer(pos), EA = "G", NEA = "A", EAF = 0.3,
    BETA = ifelse(pos %in% leads, 0.3, 0.01), SE = 0.01, N = 50000
  ), "in/c1.sumstats.parquet")

  full <- function(x) formatC(x, format = "d", big.mark = "")
  read <- function(path) read.delim(path, colClasses = "character")

  setwd("in")
  run("meta_analysis.R", "--inputs", "c1.sumstats.parquet", "--output", "../T-all", "--type", "continuous", "--chr", "2")
  setwd("..")
  meta <- read("T-all.chr2.txt")
  expect_equal(meta$POS, full(pos))
  expect_equal(meta$SNPID, paste0("2:", full(pos), ":A:G"))

  con <- gzfile("T-all.txt.gz", "w")
  writeLines(readLines("T-all.chr2.txt"), con)
  close(con)
  writeLines(c("CHR\tPOS\tGENE", paste0("2\t", full(leads), "\tG")), "leads.txt")
  run("bayesian_finemapping.R", "--input", "T-all.txt.gz", "--lead", "leads.txt",
      "--output", "T-all", "--phenotype", "T", "--population", "all")
  credset <- read("T-all.credset.txt")
  credset <- credset[order(as.numeric(credset$POS)), ]
  expect_equal(credset$LOCUS, paste0("2:", full(leads)))
  expect_equal(credset$POS, full(leads))

  run("prepare_flames_inputs.R", "--credset", "T-all.credset.txt", "--output", "T-all")
  files <- paste0("credsets/2:", full(leads), ".txt")
  expect_setequal(list.files("credsets", full.names = TRUE), files)
  expect_equal(
    vapply(files, function(f) read(f)$cred1, "", USE.NAMES = FALSE),
    paste0("2:", full(leads), ":G:A")
  )

  index <- read("T-all.index.txt")
  expect_equal(index$Filename, files)
  expect_equal(index$Annotfiles, paste0("flames-annotate/FLAMES_annotated_2:", full(leads), ".txt"))
  loci <- read("T-all.genomic-locus.txt")
  expect_equal(loci$start, full(leads - 500000))
  expect_equal(loci$end, full(leads + 500000))
})
