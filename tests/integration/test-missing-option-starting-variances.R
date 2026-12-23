### Fits from default starting variances with values far from the others that count as missing (#340, #349) ###
context("Fits from default starting variances with a large code for missing, or zeros (#340, #349)")

## 208 records of globulus, six of them missing; the reference is the same data with NA
d <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))
d$fam <- factor(d$mum)
with_six <- function(value, shift = 0) {
  d$phe_X <- d$phe_X + shift
  d$phe_X[c(3, 7, 11, 15, 20, 25)] <- value
  d
}
has_gibbs <- file.exists(file.path(breedR.getOption('breedR.bin'),
                                   if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+'))
renum <- function(data, options = NULL)
  renumf90_from_data(data, traits = 'phe_X', fixed = 'gg', random = 'bl', options = options)

test_that("the fit of data prepared with a large code, or with zeros, is that of the data with NA (#349)", {
  skip_if_not(check_renumf90(quiet = TRUE) && check_progsf90(quiet = TRUE))
  variances <- function(m) as.numeric(m$output[grep('Genetic variance|Residual variance', m$output) + 1])
  rounds <- function(m) sum(grepl('In round', m$output))
  same_as_na <- function(value, options, shift) {
    ref <- remlf90_from_renum(renum(with_six(NA, shift)))
    m <- remlf90_from_renum(renum(with_six(value, shift), options))
    expect_true(all(variances(ref) > 0))
    expect_equal(variances(m), variances(ref))
    expect_equal(m$solutions, ref$solutions, tolerance = 1e-8)
    expect_identical(rounds(m), rounds(ref))
  }
  same_as_na(-9999, 'missing -9999', 0)
  ## 0 is the code without the option, and far from a trait with a mean of about 10000
  same_as_na(0, NULL, 10000)
})

test_that("the chain of gibbsf90() with a large code is that of the data with NA (#340)", {
  skip_if_not(has_gibbs)
  run <- function(value, opt = NULL, ...)
    suppressMessages(gibbsf90(phe_X ~ gg, random = ~ fam, data = with_six(value), n_samples = 500, thin = 5,
                              seed = c(11, 22), progsf90.options = opt, ...))
  ## with a prior the initial variances are its scale, so the chain keeps their mark
  for (prior in list(NULL, c(2, 5, -1, 5))) {
    ref <- run(NA, prior = prior)
    g <- run(-9999, 'missing -9999', prior = prior)
    expect_identical(dim(ref$samples), c(100L, 2L))
    expect_equal(g$samples, ref$samples)
    expect_equal(g$solutions, ref$solutions)
  }
})

test_that("gibbsf90_from_renum() starts where the data with NA do (#349)", {
  skip_if_not(check_renumf90(quiet = TRUE) && has_gibbs)
  run <- function(rn) suppressWarnings(gibbsf90_from_renum(rn, n_samples = 200, thin = 1, seed = c(11, 22)))
  expect_equal(run(renum(with_six(-9999), 'missing -9999'))$solutions, run(renum(with_six(NA)))$solutions)
})
