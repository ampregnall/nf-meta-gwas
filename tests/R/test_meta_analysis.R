# Runs the real meta_analysis.R on small made-up cohorts.
# Run from the repository root:
#   Rscript -e 'testthat::test_file("tests/R/test_meta_analysis.R", stop_on_failure = TRUE)'

script <- file.path(
  Sys.getenv("PIPELINE_BIN", unset = normalizePath("../../bin")), "meta_analysis.R"
)

variant <- function(pos, beta, se, rsid = paste0("rs", pos), n = 1000, eaf = 0.2,
                    ea = "G", nea = "A", chr = 1L) {
  data.frame(
    SNPID = paste(chr, pos, nea, ea, sep = ":"), rsID = as.character(rsid), CHR = chr,
    POS = as.integer(pos), EA = ea, NEA = nea, EAF = eaf, BETA = beta, SE = se, N = n,
    N_CASE = n / 4, N_CONTROL = n * 3 / 4
  )
}

# Each argument is one cohort. Returns the chromosome 1 results.
meta <- function(..., type = "binary") {
  dir <- tempfile("meta")
  dir.create(file.path(dir, "in"), recursive = TRUE)
  cohorts <- list(...)
  for (i in seq_along(cohorts)) {
    arrow::write_parquet(cohorts[[i]], file.path(dir, "in", paste0("c", i, ".sumstats.parquet")))
  }
  old <- setwd(file.path(dir, "in"))
  on.exit(setwd(old))
  log <- suppressWarnings(system2(
    "Rscript", c(shQuote(script), "--inputs", list.files(), "--output", shQuote(file.path(dir, "out")), "--type", type, "--chr", "1"),
    stdout = TRUE, stderr = TRUE
  ))
  out <- file.path(dir, "out.chr1.txt")
  if (!file.exists(out)) stop("meta_analysis.R failed:\n", paste(log, collapse = "\n"))
  res <- read.delim(out, colClasses = c(rsID = "character", EA = "character", NEA = "character"))
  res[order(res$POS, res$EA), ]
}

# Worked out by hand for beta 0.10 (SE 0.02) and beta 0.30 (SE 0.04):
#   weights 2500 and 625; beta = (250 + 187.5) / 3125 = 0.14; SE = 1 / sqrt(3125)
#   Q = 2500 * 0.04^2 + 625 * 0.16^2 = 4 + 16 = 20; I2 = (20 - 1) / 20 = 0.95
expect_combined <- function(res) {
  expect_equal(nrow(res), 1)
  expect_equal(res$N_CONTRIBUTIONS, 2)
  expect_equal(res$BETA, 0.14, tolerance = 1e-6)
  expect_equal(res$SE, 0.01788854, tolerance = 1e-6)
  expect_equal(res$Q, 20, tolerance = 1e-6)
  expect_equal(res$I2, 0.95, tolerance = 1e-6)
}

test_that("two cohorts are combined with inverse-variance weights", {
  res <- meta(
    variant(100, 0.10, 0.02, n = 1000, eaf = 0.2),
    variant(100, 0.30, 0.04, n = 3000, eaf = 0.4)
  )
  expect_combined(res)
  expect_equal(res$N, 4000)
  expect_equal(res$N_CASE, 1000)
  expect_equal(res$N_CONTROL, 3000)
  expect_equal(res$EAF, 0.35, tolerance = 1e-6) # weighted by N
  expect_equal(res$Z, 7.826238, tolerance = 1e-6)
  expect_equal(res$Q_DF, 1)
  expect_equal(res$Q_PVAL, 7.744216e-06, tolerance = 1e-5) # chi-squared, 1 df
})

test_that("cohorts are combined when their rsIDs differ or are missing", {
  pair <- function(a, b) {
    meta(variant(100, 0.10, 0.02, rsid = a), variant(100, 0.30, 0.04, rsid = b))
  }
  for (ids in list(c("rs999", "rs1000"), c("rs1000", "rs999"))) {
    res <- pair(ids[1], ids[2])
    expect_combined(res)
    expect_equal(res$rsID, "rs999") # lowest number, in either cohort order
  }
  for (ids in list(c("rs5", NA), c(NA, "rs5"))) {
    res <- pair(ids[1], ids[2])
    expect_combined(res)
    expect_equal(res$rsID, "rs5")
  }
  res <- pair(NA, NA)
  expect_combined(res)
  expect_true(is.na(res$rsID))
})

test_that("different alleles at one position stay separate, even with the same rsID", {
  res <- meta(
    variant(100, 0.1, 0.02, ea = "G", rsid = "rs1"),
    variant(100, 0.3, 0.04, ea = "T", rsid = "rs1")
  )
  expect_equal(res$EA, c("G", "T"))
  expect_equal(res$BETA, c(0.1, 0.3))
  expect_equal(res$N_CONTRIBUTIONS, c(1, 1))
})

test_that("single-cohort variants have no heterogeneity", {
  # Enough variants that rounding makes Q slightly above 0 for some of them
  set.seed(1)
  n <- 20000
  res <- meta(variant(seq_len(n), rnorm(n, 0, 0.05), runif(n, 0.005, 0.08)))
  expect_equal(nrow(res), n)
  expect_true(all(res$I2 == 0))
  expect_true(all(res$Q_PVAL == 1))
})

test_that("MLOG10P is correct when P rounds down to 0", {
  res <- meta(variant(100, 0.45, 0.01)) # Z = 45
  expect_equal(res$P, 0)
  expect_equal(res$MLOG10P, 441.47465, tolerance = 1e-6)
})

test_that("rows with a missing beta, a missing or zero SE, or another chromosome are left out", {
  res <- meta(rbind(
    variant(100, 0.1, 0.02), variant(200, NA, 0.02), variant(300, 0.1, NA),
    variant(400, 0.1, 0), variant(500, 0.1, 0.02, chr = 2L)
  ))
  expect_equal(res$POS, 100)
})

test_that("continuous traits have no case or control counts", {
  res <- meta(variant(100, 0.1, 0.02), type = "continuous")
  expect_false(any(c("N_CASE", "N_CONTROL") %in% names(res)))
  expect_equal(res$N, 1000)
})
