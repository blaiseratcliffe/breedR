### Chains with missing responses of a categorical trait (#355, #345) ###
context("Chains with missing responses of a categorical trait (#355, #345)")

## The reference is the same model with a constant added to the linear trait, so that breedR
## takes the code 0 by itself: only the fixed effects of that trait can differ
d <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))   # 208 records
d$mum <- factor(d$mum)
d$o <- as.integer(cut(d$phe_X, stats::quantile(d$phe_X, 0:3 / 3), include.lowest = TRUE))
d$y <- d$phe_X - 14
d$y[c(5, 50, 90)] <- 0
i <- c(3, 7, 11, 15, 20, 25)
chain <- function(value, shift = 0, ...) {
  d$y <- d$y + shift
  d$o[i] <- value
  gibbsf90(cbind(y, o) ~ gg, random = ~ mum, data = d, cat = c(0, 3), n_samples = 1000, burnin = 200, thin = 10,
           seed = c(11, 22), var.ini = list(mum = diag(.3, 2), residuals = diag(1, 2)), ...)
}
has_gibbs <- file.exists(file.path(breedR.getOption('breedR.bin'),
                                   if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+'))

test_that("GIBBSF90+ leaves out the missing responses of a categorical trait, and no zero of the linear one", {
  skip_if_not(has_gibbs)
  ref <- chain(NA, 14)$samples
  same <- function(fit) {
    expect_equal(sum(grepl('Missing traits found in +6 +records', fit$output)), 1)
    expect_true(max(abs(fit$samples - ref)) < 0.02)
  }
  same(chain(NA))
  same(chain(-99, progsf90.options = 'missing -99'))
  same(chain(9, progsf90.options = 'missing 9'))
  expect_warning(fit <- chain(0), "6 of 208 in 'o'")
  same(fit)
})
