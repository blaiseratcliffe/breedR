#### Context: fits with a term named as a component of the model (#204) ####
context("Fits with a term named as a component of the model")

## Each fit with a term named after a component of the model is checked
## against the same fit with the variable renamed 'fam', and the fitted values
## of each fit against their sum by position (model.matrix() and the
## solutions in the order of the effects), which does not look effects up by
## name.

d <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))   # 208 records
d$fam <- factor(rep(c('p', 'q', 'r'), length.out = nrow(d)))
ped <- d[, 1:3]
animal <- list(model = 'add_animal', pedigree = ped, id = 'self')
ar <- list(model = 'AR', coordinates = d[, c('x', 'y')], rho = c(.8, .8))

fit_quiet <- function(...) suppressWarnings(suppressMessages(remlf90(...)))
renamed <- function(nm) { x <- d; x[[nm]] <- x$fam; x }

by_position <- function(fit) {
  mml  <- model.matrix(fit)
  sols <- c(fit$fixed, fit$ranef)
  stopifnot(length(mml) == length(sols))
  Reduce(`+`, Map(function(Z, s) as.vector(as.matrix(Z %*% s[[1]]$value)),
                  mml, sols))
}

## The two fits are the same model: same estimates, and the effect of the
## term (nm in one, 'fam' in the other) has the same levels and solutions
expect_same_fit <- function(fit_nm, fit_fam, nm) {
  expect_equal(unname(fit_nm$var[, 1]), unname(fit_fam$var[, 1]),
               tolerance = 1e-6)
  expect_equal(ranef(fit_nm)[[nm]], ranef(fit_fam)$fam, tolerance = 1e-6)
  expect_equal(fitted(fit_nm), fitted(fit_fam), tolerance = 1e-6)
  expect_equal(unname(fitted(fit_nm)), by_position(fit_nm), tolerance = 1e-8)
}

## Kept by the fix: a generic element named pec without a pec component keeps
## its name and fits as under another name. (A fixed or random term named
## spatial or pec is refused always, decided in #204; that is unit-tested.)
test_that("a generic element named pec next to an animal model fits as under another name (#204)", {
  Zf <- model.matrix(~ 0 + fam, d)
  K  <- diag(3); dimnames(K) <- list(levels(d$fam), levels(d$fam))
  f_nm  <- fit_quiet(phe_X ~ 1, genetic = animal, data = d,
                     generic = list(pec = list(incidence = Zf, covariance = K)))
  f_fam <- fit_quiet(phe_X ~ 1, genetic = animal, data = d,
                     generic = list(fam = list(incidence = Zf, covariance = K)))
  expect_same_fit(f_nm, f_fam, 'pec')
  expect_identical(names(ranef(f_nm)$pec), levels(d$fam))
  expect_equal(ranef(f_nm)$genetic, ranef(f_fam)$genetic, tolerance = 1e-6)
})

## The remedy the refusal gives: the issue's cases with the variable renamed.
## fitted(), ranef() and plot() return the component's effect.
test_that("next to an animal model, the renamed term leaves ranef()$genetic to the pedigree (#204)", {
  f <- fit_quiet(phe_X ~ 1, random = ~ fam, genetic = animal, data = d)
  lab <- pedigree_labels(get_pedigree(f))
  expect_identical(names(ranef(f)$genetic), lab)
  expect_identical(names(ranef(f)$fam), levels(d$fam))
  expect_equal(unname(fitted(f)), by_position(f), tolerance = 1e-8)
  ## the default heritability is that of the genetic effect
  h2 <- f$var['genetic', 1] / sum(f$var[, 1])
  expect_equal(f$funvars['mean', 'Heritability'], h2, tolerance = 1e-3)
})

test_that("next to an AR component, the renamed term leaves ranef()$spatial and plot() to the AR effect (#204)", {
  ## remlf90() called directly, spatial given inline: plot() reads the model
  ## from the call, as a symbol it fails (#127)
  f <- suppressWarnings(suppressMessages(remlf90(phe_X ~ 1, random = ~ fam, data = d,
                 spatial = list(model = "AR", coordinates = d[, c("x", "y")],
                                rho = c(.8, .8)))))
  expect_length(ranef(f)$spatial, ncol(model.matrix(f)$spatial))
  expect_equal(unname(fitted(f)), by_position(f), tolerance = 1e-8)
  p <- plot(f, 'spatial')
  expect_s3_class(p, 'ggplot')
  expect_equal(p$data$z,
               as.vector(model.matrix(f)$spatial %*% ranef(f)$spatial))
})
