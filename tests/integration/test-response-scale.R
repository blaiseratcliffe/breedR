### Fits of a response of small or large scale (#344) ###
context("Fits of a response of small or large scale (#344)")

## A balanced one-way design: with a mean square between groups above the one
## within, REML is the ANOVA estimator, computed here in the units of each fit.
set.seed(344)
n_g <- 20L; n_r <- 10L
dat <- data.frame(g = gl(n_g, n_r))
dat$y <- 12 + rnorm(n_g, 0, 1.5)[dat$g] + rnorm(n_g * n_r, 0, 3)
anova_reml <- function(y) {
  ms <- anova(lm(y ~ dat$g))[['Mean Sq']]
  c(g = (ms[1] - ms[2]) / n_r, Residual = ms[2])
}
## Large-sample S.E. of the ANOVA estimates, from the variances of the two mean squares
anova_se <- function(y) {
  ms <- anova(lm(y ~ dat$g))[['Mean Sq']]
  v <- 2 * ms^2 / c(n_g - 1, n_g * (n_r - 1))
  c(g = sqrt(sum(v)) / n_r, Residual = sqrt(v[2]))
}
fit <- function(k, ...) {
  d <- transform(dat, y = y * k)
  suppressMessages(remlf90(y ~ 1, random = ~ g, data = d, ...))
}
## BLUPF90+ prints five significant digits
close_to <- function(object, expected) expect_equal(unname(object / expected), rep(1, length(expected)), tolerance = 2e-4)

test_that("remlf90() gives the REML estimates whatever the units of the response (#344)", {
  expect_gt(anova_reml(dat$y)[['g']], 1)
  one <- fit(1)
  for (k in c(5e-4, 2e-3, 1, 100, 700)) {
    expect_warning(f <- fit(k), NA)
    close_to(f$var[, 'Estimated variances'], anova_reml(dat$y * k))
    close_to(f$var[, 'S.E.'], anova_se(dat$y * k))
    ## the likelihood of the same model, apart from the Jacobian of the units
    expect_equal(f$fit[['-2logL']] - one$fit[['-2logL']], 2 * (n_g * n_r - 1) * log(k), tolerance = 1e-6)
    expect_equal(fitted(f) / k, fitted(one), tolerance = 1e-5)
  }
})

test_that("so does EM-REML for a large response (#344)", {
  expect_warning(f <- fit(700, method = 'em'), NA)
  close_to(as.matrix(f$var)[, 1], anova_reml(dat$y * 700))
})

test_that("a response beyond the range that the options cover is warned of (#344)", {
  expect_warning(fit(1e5), 'multiply the response by 1e-0[56]')
})


test_that("a fit that ends at the round of its limit has converged, and cont = TRUE resumes one (#344)", {
  full <- fit(5e-4)
  expect_warning(f <- fit(5e-4, progsf90.options = paste('maxrounds', full$reml$rounds)), NA)
  expect_identical(f$var, full$var)
  log <- tempfile()
  on.exit(unlink(log))
  expect_warning(first <- fit(5e-4, progsf90.options = 'maxrounds 2', progress_file = log))
  expect_true(all(is.na(first$var[, 'Estimated variances'])))
  again <- suppressMessages(fit(5e-4, progress_file = log, cont = TRUE))
  close_to(again$var[, 'Estimated variances'], anova_reml(dat$y * 5e-4))
  close_to(again$var[, 'S.E.'], anova_se(dat$y * 5e-4))
})

## Two traits in a balanced one-way design: REML is the MANOVA estimator,
## G = (MSB - MSW) / n and R = MSW, computed here. `two_traits()` gives two
## responses of variance v, with `G` the covariances of their group effects beside
## residuals of variances near 0.7.
two_traits <- function(v, seed, G = matrix(c(.3, .1, .1, .35), 2)) {
  set.seed(seed)
  g <- gl(20, 10)
  u <- matrix(rnorm(40), 20) %*% chol(G)
  z <- u[g, ] + matrix(rnorm(400), 200) %*% chol(matrix(c(.7, .2, .2, .65), 2))
  z <- sweep(z, 2, apply(z, 2, sd), '/')
  y <- sweep(z, 2, sqrt(v), '*') + rep(5 * sqrt(v), each = 200)
  data.frame(g, a = y[, 1], b = y[, 2])
}
manova <- function(d) {
  y <- cbind(d$a, d$b)
  m <- rowsum(y, d$g) / 10
  W <- crossprod(y - m[d$g, ]) / 180
  B <- 10 * crossprod(scale(m, scale = FALSE)) / 19
  list(g = (B - W) / 10, Residual = W)
}
fit2 <- function(d, ...) suppressMessages(remlf90(cbind(a, b) ~ 1, random = ~ g, data = d, ...))
## Each (co)variance relative to the standard deviations of its two traits
expect_manova <- function(f, d, tolerance = 2e-4) {
  ref <- manova(d)
  total <- sqrt(diag(ref$g + ref$Residual))
  for (x in c('g', 'Residual'))
    expect_equal(max(abs(unname(f$var[[x, 1]]) - ref[[x]]) / outer(total, total)), 0, tolerance = tolerance)
}
## The S.E. are those of the same data with both traits of variance 12, in the
## units of each fit
expect_same_se <- function(f, one, v) {
  k <- outer(sqrt(v / 12), sqrt(v / 12))
  for (x in c('g', 'Residual'))
    expect_equal(max(abs(unname(f$var[[x, 2]]) / k / unname(one$var[[x, 2]]) - 1)), 0, tolerance = 2e-3)
}

test_that("two traits within a factor of 100, one of them large, are fitted right (#344)", {
  one <- fit2(two_traits(c(12, 12), 344))
  for (v in list(c(9e6, 9e6), c(1.2e5, 9e6), c(2e5, 3e3))) {
    d <- two_traits(v, 344)
    expect_warning(f <- fit2(d), NA)
    expect_manova(f, d)
    expect_same_se(f, one, v)
  }
})

test_that("two small traits do not stop early (#344)", {
  one <- fit2(two_traits(c(12, 12), 3, diag(c(.09, 1))))
  for (v in list(c(1.1e-5, 1e-3), c(1e-4, 9e-3))) {
    d <- two_traits(v, 3, diag(c(.09, 1)))
    expect_warning(f <- fit2(d), NA)
    expect_manova(f, d)
    expect_same_se(f, one, v)
  }
})

## The options for the scale in the parameter file of a fit
scale_options <- function(f) grep('^OPTION (conv_crit|tol|set_eig)', readLines(file.path(f$reml$dir, 'parameters')), value = TRUE)

test_that("density and yield are fitted with BLUPF90+'s own limits, and warned of (#344)", {
  d <- two_traits(c(7.2e-4, 2.2e5), 344)
  expect_warning(f <- fit2(d), 'more than 100 times larger or smaller.*multiply .a. by 100.*multiply .b. by 0.01,')
  expect_length(scale_options(f), 0L)
  ## as the warning says
  x <- transform(d, a = a * 100, b = b * 0.01)
  expect_warning(f <- fit2(x), NA)
  expect_manova(f, x)
})

## Two traits of variances v in the one-way design, with a site effect that explains
## a share of the variance of the first
site_traits <- function(v, share, seed) {
  set.seed(seed)
  g <- gl(20, 10); s <- factor(rep(1:5, 40))
  u <- matrix(rnorm(40), 20) %*% chol(matrix(c(3, 1, 1, 3), 2))
  y <- u[g, ] + matrix(rnorm(400), 200) %*% chol(matrix(c(7, 2, 2, 7), 2))
  y[, 1] <- y[, 1] + scale(as.integer(s)) * sqrt(share / (1 - share) * var(y[, 1]))
  y <- sweep(y, 2, sqrt(v) / apply(y, 2, sd), '*')
  data.frame(g, s, a = y[, 1], b = y[, 2])
}
fit_site <- function(d, ...) suppressMessages(remlf90(cbind(a, b) ~ s, random = ~ g, data = d, ...))
## The scale warnings of an expression; the others are left out, as that of a run
## that stops at its limit of rounds
scale_warnings <- function(expr) {
  msgs <- character(0)
  withCallingHandlers(expr, warning = function(w) {
    if (inherits(w, 'breedR_response_scale')) msgs <<- c(msgs, conditionMessage(w))
    invokeRestart('muffleWarning') })
  msgs
}
## The estimates and S.E. of `f`, whose traits are those of `one` times k
expect_same_fit <- function(f, one, k) {
  K <- outer(k, k)
  total <- sqrt(diag(one$var[['g', 1]] + one$var[['Residual', 1]]))
  for (x in c('g', 'Residual')) {
    expect_equal(max(abs(unname(f$var[[x, 1]]) / K - unname(one$var[[x, 1]])) / outer(total, total)), 0, tolerance = 2e-4)
    expect_equal(max(abs(unname(f$var[[x, 2]]) / K / unname(one$var[[x, 2]]) - 1)), 0, tolerance = 2e-3)
  }
}

## The data with the traits multiplied as the scale warning `w` says
rescaled <- function(d, w) {
  for (y in c('a', 'b')) if (grepl(paste0("multiply '", y, "' by "), w))
    d[[y]] <- d[[y]] * as.numeric(sub(paste0("^.*multiply '", y, "' by ([0-9.e-]*[0-9]).*$"), '\\1', w))
  d
}
scales <- function(d, d0) c(sd(d$a) / sd(d0$a), sd(d$b) / sd(d0$b))

test_that("two small traits do not end the run while a variance still moves (#344)", {
  d0 <- site_traits(c(10, 10), .8, 10)
  one <- fit_site(d0)
  d <- site_traits(c(1e-3, .09), .8, 10)
  expect_warning(f <- fit_site(d), NA)
  expect_same_fit(f, one, scales(d, d0))
  ## it has converged also where its last round is the one of the limit
  expect_warning(fit_site(d, progsf90.options = paste('maxrounds', f$reml$rounds)), NA)
})

test_that("traits more than 100 times apart are fitted as without the options, and right once rescaled as the warning says (#344)", {
  d0 <- site_traits(c(10, 10), .8, 10)
  one <- fit_site(d0)
  for (v in list(c(1, 1e6), c(1e-3, 9e3))) {
    d <- site_traits(v, .8, 10)
    w <- scale_warnings(f <- fit_site(d, progsf90.options = 'maxrounds 100'))
    expect_length(w, 1L)
    expect_length(scale_options(f), 0L)
    x <- rescaled(d, w)
    expect_warning(f <- fit_site(x), NA)
    expect_same_fit(f, one, scales(x, d0))
  }
})

## Two traits without an effect of the groups on the first, whose variance between
## groups is 0
zero_traits <- function(v, seed) {
  set.seed(seed)
  g <- gl(12, 12)
  e <- matrix(rnorm(288), 144) %*% chol(matrix(c(1, .3, .3, 1), 2))
  e[, 1] <- e[, 1] - .9 * ave(e[, 1], g)
  y <- cbind(e[, 1], rnorm(12, 0, .7)[g] + e[, 2])
  y <- sweep(y, 2, sqrt(v) / apply(y, 2, sd), '*')
  data.frame(g, a = y[, 1] + 20, b = y[, 2] + 20)
}

test_that("a variance of 0 in the smaller trait is found, whatever the factor between the traits (#344)", {
  run <- function(d) suppressMessages(remlf90(cbind(a, b) ~ 1, random = ~ g, data = d, progsf90.options = 'maxrounds 1000'))
  estimates <- function(f, d) { k <- c(sd(d$a), sd(d$b)); lapply(f$var[, 1], function(x) unname(x) / outer(k, k)) }
  d <- zero_traits(c(10, 10), 1014)
  suppressWarnings(one <- estimates(run(d), d))
  expect_lt(one$g[1, 1], 1e-3)
  for (v in list(c(30, 9e5), c(2e5, 9e6), c(1e-3, .03))) {
    d <- zero_traits(v, 1014)
    w <- scale_warnings(f <- run(d))
    expect_equal(estimates(f, d), one, tolerance = 5e-4)
    ## the first are too far apart for the options; the last are small, in a fit that
    ## ended near a bound, though it is right
    expect_length(w, 1L * (v[1] != 2e5))
    expect_length(scale_options(f), if (v[1] == 30) 0L else if (v[1] < 1) 3L else 2L)
    if (length(w)) {
      x <- rescaled(d, w)
      expect_length(scale_warnings(f <- run(x)), 0L)
      expect_equal(estimates(f, x), one, tolerance = 5e-4)
    }
  }
})

## Two traits on which the groups have the same effects: their correlation goes to 1,
## slowly
bound_traits <- function(v, seed) {
  set.seed(seed)
  g <- gl(12, 12); u <- rnorm(12)
  y <- sqrt(3) * cbind(u, u)[g, ] + matrix(rnorm(288), 144) %*% chol(matrix(c(7, 2, 2, 7), 2))
  y <- sweep(y, 2, sqrt(v) / apply(y, 2, sd), '*')
  data.frame(g, a = y[, 1], b = y[, 2])
}
## The variances of a fit, relative to those of the traits, and the warnings: their
## classes, and the text of those of the scale
bound_fit <- function(d, opt = 'maxrounds 1000') {
  w <- s <- character(0)
  f <- withCallingHandlers(suppressMessages(
    remlf90(cbind(a, b) ~ 1, random = ~ g, progsf90.options = opt, data = d)),
    warning = function(e) {
      w <<- c(w, class(e)[1])
      if (inherits(e, 'breedR_response_scale')) s <<- c(s, conditionMessage(e))
      invokeRestart('muffleWarning') })
  k <- c(sd(d$a, na.rm = TRUE), sd(d$b))
  list(est = lapply(f$var[, 1], function(x) unname(x) / outer(k, k)), rounds = f$reml$rounds, w = w, scale = s)
}

test_that("a fit on a bound ends there for two small traits (#344)", {
  ## with a conv_crit 100 times stricter in the step the run went on to other variances
  one <- bound_fit(bound_traits(c(10, 10), 7))
  expect_identical(one$w, 'breedR_fit_near_bound')
  expect_gt(stats::cov2cor(one$est$g)[1, 2], .999)
  f <- bound_fit(bound_traits(c(1e-3, 1e-3), 7))
  expect_identical(f$w, c('breedR_fit_near_bound', 'breedR_response_scale'))
  expect_lt(f$rounds, 1000)
  expect_equal(f$est, one$est, tolerance = 1e-3)
})

test_that("small traits are named after a fit that ended near a bound, and are fitted right once rescaled (#344)", {
  ## BLUPF90+ 2.73 ends the fit of the small traits at a group correlation below 1
  one <- bound_fit(bound_traits(c(10, 10), 2))
  d <- bound_traits(c(8e-4, 5e-5), 2)
  f <- bound_fit(d)
  expect_length(f$scale, 1L)
  expect_match(f$scale, "a trait has a variance below 0.01.*multiply 'a' by 100\\. .*multiply 'b' by 1000, and fit")
  x <- bound_fit(rescaled(d, f$scale))
  expect_identical(x$w, 'breedR_fit_near_bound')
  expect_equal(x$est, one$est, tolerance = 1e-3)
  ## at the limit of rounds
  w <- scale_warnings(fit2(d, progsf90.options = 'maxrounds 2'))
  expect_length(w, 1L)
  expect_match(w, 'stopped at its limit of rounds, and a trait has a variance below 0.01')
  ## an ordinary fit of the same variances
  expect_warning(fit2(two_traits(c(8e-4, 5e-5), 3)), NA)
})

test_that("following the warning does not turn a right fit on a bound into a wrong one (#344)", {
  ## 'a' has records in 4 of the 12 groups. BLUPF90+ 2.73 ended the fit at a group
  ## variance of 'b' of 0 with both variances 0.11; with 11 it took 2366 rounds
  set.seed(5014)
  g <- gl(12, 12)
  e <- matrix(rnorm(288), 144) %*% chol(matrix(c(1, .3, .3, 1), 2)); u <- rnorm(12)
  d <- data.frame(g, a = e[, 1] + .7 * u[g], b = e[, 2] + .7 * rnorm(12)[g])
  d$a[as.integer(g) > 4] <- NA
  d[-1] <- lapply(d[-1], function(y) 2 + sqrt(1.1e-5) * (y - mean(y, na.rm = TRUE)) / sd(y, na.rm = TRUE))
  f <- bound_fit(d, NULL)
  expect_length(f$scale, 1L)
  expect_gt(f$est$g[2, 2], .4)
  x <- bound_fit(rescaled(d, f$scale), NULL)
  expect_length(x$scale, 0L)
  expect_equal(x$est, f$est, tolerance = .01)
})

test_that("variance components too far apart are warned of after the fit (#344)", {
  ## both traits between 0.01 and 1e5, which get no options
  d0 <- site_traits(c(10, 10), .9, 10)
  d <- site_traits(c(.02, 9e4), .9, 10)
  w <- scale_warnings(f <- fit_site(d, progsf90.options = 'maxrounds 100'))
  expect_length(w, 1L)
  expect_length(scale_options(f), 0L)
  expect_match(w, "largest variance component is more than 2e\\+07 times.*multiply 'a' by 100\\. .*multiply 'b' by 0.01, and fit")
  ## as the warning says
  x <- rescaled(d, w)
  expect_warning(f <- fit_site(x), NA)
  expect_same_fit(f, fit_site(d0), scales(x, d0))
  ## the same variances where the site explains nothing
  d0 <- site_traits(c(10, 10), 0, 10)
  d <- site_traits(c(.02, 9e4), 0, 10)
  expect_warning(f <- fit_site(d), NA)
  expect_same_fit(f, fit_site(d0), scales(d, d0))
})

test_that("a residual variance that goes to 0 is not blamed on the units of traits alike (#344)", {
  d <- site_traits(c(10, 12), 0, 1)
  ## no variation within the groups
  d$a <- ave(d$a, d$g) * 3
  f <- NULL
  expect_length(scale_warnings(f <- fit_site(d, progsf90.options = 'maxrounds 100')), 0L)
  est <- lapply(reml_final_variances(f$reml$output), diag)
  expect_gt(max(unlist(est)), 2e7 * est[[2]][1])
})

test_that("remlf90_from_renum() warns of variance components too far apart too (#344)", {
  ## without a mean in the model, the variance between groups takes it up
  file <- tempfile('d', fileext = '.txt')
  on.exit(unlink(file))
  run <- function(k) {
    d <- two_traits(c(10, 10), 1)
    y <- cbind(d$a * k[1], d$b * k[2])
    write.table(data.frame(as.integer(d$g), format(y, digits = 12)), file, quote = FALSE, row.names = FALSE, col.names = FALSE)
    v <- diag(signif(apply(y, 2, var) / 2, 3))
    rn <- suppressWarnings(suppressMessages(renumf90(datafile = file, traits = 2:3, residual_variance = v, effects = list(
      list(pos = c(1, 1), type = 'cross', form = 'alpha', random = 'diagonal', covariances = v)))))
    scale_warnings(remlf90_from_renum(rn, progsf90.options = 'maxrounds 100'))
  }
  w <- run(c(.045, 95))
  expect_length(w, 1L)
  expect_match(w, "largest variance component is more than 2e\\+07 times.*multiply trait 1 by 100\\. .*multiply trait 2 by 0.01, and fit")
  expect_length(run(c(1, 1)), 0L)
})

test_that("remlf90_from_renum() names small traits after a fit that ended near a bound too (#344)", {
  file <- tempfile('d', fileext = '.txt')
  on.exit(unlink(file))
  run <- function(d) {
    write.table(data.frame(as.integer(d$g), format(d$a + 1, digits = 14), format(d$b + 1, digits = 14), 1), file, quote = FALSE,
                row.names = FALSE, col.names = FALSE)
    ## a start with a covariance of 0 would hold it there
    v <- signif(cov(d[, c('a', 'b')]) / 2, 3)
    rn <- suppressWarnings(suppressMessages(renumf90(datafile = file, traits = 2:3, residual_variance = v, effects = list(
      list(pos = c(4, 4), type = 'cross', form = 'alpha'),
      list(pos = c(1, 1), type = 'cross', form = 'alpha', random = 'diagonal', covariances = v)))))
    w <- scale_warnings(f <- remlf90_from_renum(rn, progsf90.options = 'maxrounds 1000'))
    k <- c(sd(d$a), sd(d$b))
    list(est = lapply(reml_final_variances(f$output), function(x) unname(x) / outer(k, k)), w = w)
  }
  one <- run(bound_traits(c(10, 10), 2))
  expect_length(one$w, 0L)
  d <- bound_traits(c(8e-4, 5e-5), 2)
  f <- run(d)
  expect_length(f$w, 1L)
  expect_match(f$w, "a trait has a variance below 0.01.*multiply trait 1 by 100\\. .*multiply trait 2 by 1000, and fit")
  x <- run(transform(d, a = a * 100, b = b * 1000))
  expect_length(x$w, 0L)
  expect_equal(x$est, one$est, tolerance = 1e-3)
  ## an ordinary fit of the same variances
  expect_length(run(two_traits(c(8e-4, 5e-5), 3))$w, 0L)
})
