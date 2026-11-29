# Run from the repository root:
#   Rscript -e 'testthat::test_file("tests/R/test_credsets.R", stop_on_failure = TRUE)'

bin_dir <- Sys.getenv("PIPELINE_BIN", unset = normalizePath("../../bin"))
options(box.path = dirname(bin_dir))
box::use(bin/utilities[calc_credset])

N <- 5e5

# One locus whose variants have the given Z-scores
locus <- function(z, marker = "1:100") {
  data.frame(
    locus_marker = marker, id = paste0("v", seq_along(z)),
    beta = z * 0.01, se = 0.01, n = N
  )
}

# One locus whose variants have the given posterior probabilities
locus_from_pip <- function(pip, marker = "1:100") {
  locus(sqrt(50 + 2 * log(pip / min(pip))), marker)
}

credset <- function(df) {
  calc_credset(df, locus_marker, beta, se, n, cred_interval = 0.99)
}

test_that("the variant that takes the set past 99% is kept", {
  res <- credset(locus_from_pip(c(0.54, 0.46)))
  expect_equal(res$id, c("v1", "v2"))
  expect_equal(res$posterior_prob, c(0.54, 0.46))
})

test_that("the set stops once it reaches 99%", {
  res <- credset(locus_from_pip(c(0.5, 0.3, 0.15, 0.045, 0.005)))
  expect_equal(res$id, paste0("v", 1:4))
  expect_equal(sum(res$posterior_prob), 0.995)
})

test_that("a variant with a PIP above 99% is a single-variant set", {
  expect_equal(credset(locus_from_pip(c(0.995, 0.005)))$id, "v1")
})

test_that("very strong signals don't overflow", {
  for (z in c(38, 45, 100)) {
    res <- credset(locus(c(z, z - 8, 5, 1)))
    expect_equal(res$id, "v1", info = paste("Z =", z))
    expect_equal(res$posterior_prob, 1, info = paste("Z =", z))
  }
})

test_that("two equally strong signals split the probability", {
  res <- credset(locus(c(45, -45, 5)))
  expect_setequal(res$id, c("v1", "v2"))
  expect_equal(res$posterior_prob, c(0.5, 0.5))
})

test_that("posterior probabilities match the direct formula when it doesn't overflow", {
  z <- c(12, 11.8, 11.5, 11, 3, 0)
  bf <- exp(0.5 * (z^2 - log(N)))
  expected <- bf / sum(bf)
  res <- credset(locus(z))
  expect_equal(res$posterior_prob, expected[seq_along(res$id)])
  expect_equal(res$bf, bf[seq_along(res$id)])
})

test_that("each locus is handled separately", {
  res <- credset(rbind(locus(c(45, 5), "1:100"), locus_from_pip(c(0.54, 0.46), "2:200")))
  expect_equal(sum(res$locus_marker == "1:100"), 1)
  expect_equal(sum(res$locus_marker == "2:200"), 2)
})
