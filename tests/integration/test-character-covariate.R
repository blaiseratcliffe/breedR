context("Character covariates in fixed (#130)")

## Fits of the same model with the categorical columns stored as factors and as
## character. The factor form is the reference: its design has no redundant
## intercept. blk has fewer than 10 levels, so its levels sort alike in both.
set.seed(130)
N <- 200
dat_f <- data.frame(site = gl(4, N / 4, labels = LETTERS[1:4]),
                    blk  = factor(sample(1:5, N, replace = TRUE)),
                    x    = rnorm(N))
dat_f$y <- 10 * as.integer(dat_f$site) + 0.3 * dat_f$x +
  0.5 * as.integer(dat_f$blk) + rnorm(N)
dat_c <- transform(dat_f, site = as.character(site), blk = as.character(blk))

fit <- function(fixed, random, data)
  suppressMessages(remlf90(fixed = fixed, random = random, data = data))

models <- list(list(fixed = y ~ site,     random = NULL),
               list(fixed = y ~ site + x, random = NULL),
               list(fixed = y ~ site,     random = ~ blk))

for (m in models) {
  lbl <- paste(c(deparse(m$fixed), if (!is.null(m$random)) deparse(m$random)),
               collapse = ', ')
  test_that(paste("a character covariate fits as a factor:", lbl), {
    rf <- fit(m$fixed, m$random, dat_f)
    rc <- fit(m$fixed, m$random, dat_c)
    expect_identical(names(fixef(rc)), names(fixef(rf)))
    expect_equal(fixef(rc), fixef(rf))
    expect_equal(rc$fit[['-2logL']], rf$fit[['-2logL']])
    expect_equal(logLik(rc), logLik(rf))
    expect_equal(AIC(rc), AIC(rf))
    expect_equal(extractAIC(rc), extractAIC(rf))
    expect_equal(rc$var, rf$var)
    if (!is.null(m$random)) expect_equal(ranef(rc), ranef(rf))
  })
}
