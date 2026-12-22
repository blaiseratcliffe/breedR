### What summary() says of a function of variances whose Sample Mean departs
### from its Estimate, or that the backend reports as not finite (#210)
context("Notes on the draws behind a function of variances (#210)")

## Prints the summary of a stored fit with the given Estimate, Sample Mean, S.E.
summary_lines <- function(values = NULL) {
  res <- load_res("ped_ar")
  if (!is.null(values)) res$funvars[, "Heritability"] <- values
  capture.output(print(summary(res)))
}

## The positions of the lines of a note: from its title to the next empty line
note_at <- function(out, title) {
  from <- grep(title, out)
  if (length(from) != 1L) return(integer(0))
  seq(from, from + which(out[from:length(out)] == "")[1] - 2L)
}
gap_at <- function(out)
  note_at(out, "^Note: for .* the Sample Mean departs from the Estimate\\.$")
nonfinite_at <- function(out)
  note_at(out, "^Note: for .* the backend reported a non-finite value")

## none of the functions is flagged
no_function <- function(funvars, ...)
  stats::setNames(logical(ncol(funvars)), colnames(funvars))

## harvey, issue #13
divergent <- c(0.71741, 0.62372, 0.70984)
## finite at the estimate, infinite at some draws
infinite <- c(0.41316, NaN, NaN)


test_that("the note on a gap says how the backend treats the draws", {
  out <- summary_lines(divergent)
  expect_identical(out[gap_at(out)], c(
    "Note: for Heritability the Sample Mean departs from the Estimate.",
    "  The S.E. is obtained by drawing the variance components from their",
    "  asymptotic distribution at the REML solution and evaluating the",
    "  function at each draw. When it is non-linear, the mean of those draws",
    "  need not equal the function of the means. A variance can be drawn",
    "  negative, and a draw where the function is undefined counts as 0.",
    "  Both tend to grow with the S.E., so a gap here means the variance",
    "  components are poorly determined: read the S.E. as indicative only."))
})


test_that("the draws are not said to be held at a boundary", {
  out <- paste(summary_lines(divergent), collapse = " ")
  expect_false(grepl("pulled back", out))
  expect_false(grepl("boundary", out))
})


test_that("the note on a non-finite value explains each of the three values", {
  out <- summary_lines(infinite)
  expect_identical(out[nonfinite_at(out)], c(
    paste("Note: for Heritability the backend reported a non-finite value",
          "(NaN, Inf or -Inf)."),
    "  An Estimate of Inf or -Inf means the function is infinite at the REML",
    "  solution, e.g. its denominator is zero there; an Estimate of NaN means it",
    "  is undefined there. A Sample Mean or S.E. that is not finite means the",
    "  function was infinite at some draws of the variance components, so its",
    "  S.E. is not available. A draw where the function is undefined counts as 0.",
    "  Check the formula given to OPTION se_covar_function."))
  ## an undefined draw counts as 0, and leaves both finite
  expect_false(grepl("undefined or infinite", paste(out, collapse = " ")))
})


test_that("the note on a gap is printed for the same fits as before", {
  ## more than a tenth of the S.E., on either side
  expect_length(gap_at(summary_lines()), 0L)
  expect_length(gap_at(summary_lines(c(0.5, 0.4901, 0.1))), 0L)
  expect_length(gap_at(summary_lines(c(0.5, 0.5099, 0.1))), 0L)
  expect_gt(length(gap_at(summary_lines(c(0.5, 0.4899, 0.1)))), 1L)
  expect_gt(length(gap_at(summary_lines(c(0.5, 0.5101, 0.1)))), 1L)
  ## a fit stopped at its cap
  expect_length(gap_at(summary_lines(rep(NA_real_, 3))), 0L)
})


test_that("the note on a non-finite value is printed for the same fits as before", {
  ## NaN, Inf or -Inf in any of the three values
  for (value in c(NaN, Inf, -Inf)) {
    for (i in 1:3) {
      values <- replace(c(0.5, 0.5, 0.1), i, value)
      expect_gt(length(nonfinite_at(summary_lines(values))), 1L)
    }
  }
  ## undefined at the estimate only: at every draw, and at some of them
  expect_gt(length(nonfinite_at(summary_lines(c(NaN, 0, 0)))), 1L)
  expect_gt(length(nonfinite_at(summary_lines(c(NaN, 0.41590, 0.87119)))), 1L)
  ## finite values, with and without a gap, and a fit stopped at its cap
  expect_length(nonfinite_at(summary_lines()), 0L)
  expect_length(nonfinite_at(summary_lines(divergent)), 0L)
  expect_length(nonfinite_at(summary_lines(rep(NA_real_, 3))), 0L)
})


test_that("the rest of the summary does not depend on the notes", {
  ## each note goes with the empty line before it
  with_gap <- summary_lines(divergent)
  with_nonfinite <- summary_lines(infinite)
  local_mocked_bindings(funvars_divergent = no_function,
                        funvars_nonfinite = no_function)

  at <- gap_at(with_gap)
  expect_gt(length(at), 1L)
  expect_identical(with_gap[-c(at[1] - 1L, at)], summary_lines(divergent))

  at <- nonfinite_at(with_nonfinite)
  expect_gt(length(at), 1L)
  expect_identical(with_nonfinite[-c(at[1] - 1L, at)], summary_lines(infinite))
})
