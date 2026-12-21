### Degenerate AI-REML fits (#211) ###
context("Degenerate AI-REML fits (#211)")

## Captured BLUPF90+ 2.73 fits (see inst/testdata/index.json):
##  issue211_void_ai     globulus genetic group 1, the animal model of the
##                       Heritability vignette: residual variance 0 and inverse
##                       AI matrix 0 after 2 rounds (case A)
##  issue211_void_k1_ai  one record per level of a random term, which the
##                       residual cannot be told from: residual variance 0, the
##                       inverse AI matrix not 0 (case A)
##  issue211_bound_ai    globulus genetic group 12, same model: 6277 rounds, all
##                       bent, stopped with convergence= 2.6e-8 while moving the
##                       genetic variance towards 0, where the REML estimate is
##                       (case B). Rounds 2 to 6272 are cut from the log.
##  issue211_bound_converged_ai  AR rho (0.2, 0.2) on a window of globulus:
##                       1505 rounds, all bent, convergence= 9.99e-13, below the
##                       criterion, while moving the residual variance towards
##                       0, where the REML estimate is (case B). Rounds 2 to
##                       1502 are cut from the log.
##  issue211_bound_mt_ai two traits whose group effects are the same: 76 rounds,
##                       all bent, the group correlation at 0.99935 on its way
##                       to 1 (the ANOVA estimate is outside the parameter space)
##  issue211_small_ai    a small variance that is an estimate (0.00024559 against
##                       0.000245599 from the ANOVA, which is REML for a balanced
##                       one-way model), stopped with convergence= 4.9e-9, its
##                       last round not bent
##  issue211_bound_comp_ai  a competition model on two blocks of globulus: the
##                       genetic component is a 2 x 2 matrix (direct,
##                       competition) for one trait; 376 rounds, all bent,
##                       convergence= 9.998e-13, the residual falling towards 0.
##                       Rounds 2 to 373 are cut from the log.
## and issue214_unestimable_ai of #214: three traits, residual covariances at
## exactly 0, residual variances positive.

void_tail <- paste(': this fit is void. Its variance components, their',
                   'standard errors and the functions of them are not estimates,',
                   'and its solutions and likelihood may not be either.')
void_msg <- function(what) paste0('The backend returned ', what, ' of exactly 0', void_tail)
bound_msg <- function(component)
  paste0("The AI-REML run ended with the AI matrix bent in its last round, ",
         "while moving the variance of '", component, "' towards 0: read that ",
         "variance as 0, and its standard error and those of the functions of ",
         "it as meaningless.")
bound_mt_msg <- function(component)
  paste0("The AI-REML run ended with the AI matrix bent in its last round, ",
         "while moving the (co)variance matrix of '", component, "' to a bound ",
         "of its parameter space (a variance at 0, or a correlation at 1 or -1): ",
         "read that matrix as on that bound, and its standard errors and those ",
         "of the functions of it as meaningless.")

## Evaluates expr, collecting (and muffling) the messages of its warnings
collect <- function(expr) {
  msgs <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    msgs <<- c(msgs, conditionMessage(w))
    invokeRestart('muffleWarning')
  })
  list(value = value, warnings = msgs)
}

## remlf90() up to its parameter file, no binaries: the effects and the model
## frame that remlf90() hands to parse_results()
model_of <- function(...) {
  local_mocked_bindings(
    check_progsf90 = function(...) TRUE,
    write.progsf90 = function(pf90, dir) {
      fit <- parent.frame()
      stop(structure(class = c('model_reached', 'error', 'condition'),
                     list(message = 'model reached', call = NULL,
                          effects = get('effects', fit), mf = get('mf', fit))))
    },
    .package = 'breedR')
  tryCatch(suppressMessages(remlf90(...)),
           model_reached = function(e) list(effects = e$effects, mf = e$mf))
}

## The animal model of the Heritability vignette on a genetic group of globulus
glob_model <- function(group)
  model_of(phe_X ~ 1,
           genetic = list(model = 'add_animal',
                          pedigree = breedR::globulus[, 1:3], id = 'self'),
           progsf90.options = 'out_se_covar_function',
           data = subset(breedR::globulus, gg == group))

## AR rho (0.2, 0.2) on the 264 trees of globulus with x <= 42 and y <= 56
ar_model <- function() {
  dat <- subset(breedR::globulus, x <= 42 & y <= 56)
  model_of(phe_X ~ 1, data = dat,
           spatial = list(model = 'AR', coordinates = dat[, c('x', 'y')],
                          rho = c(.2, .2)))
}

## y ~ 1 + random grp, with `levels` levels of `each` records. parse_results()
## takes the structure of the model, never the data values.
oneway_model <- function(levels, each)
  model_of(y ~ 1, random = ~ grp,
           data = data.frame(grp = factor(rep(seq_len(levels), each = each)),
                             y = seq_len(levels * each) %% 7))

## The data of issue211_bound_mt_ai: the same group effects in both traits.
## The data themselves, since the default initial covariances come from them.
mt_model <- function() {
  set.seed(2111)
  d <- data.frame(grp = factor(rep(1:30, each = 10)))
  u <- rnorm(30, sd = sqrt(.3))
  d$y_zero <- 10 + rnorm(300)
  d$y_real <- 5 + u[d$grp] + rnorm(300)
  d$y_same <- 7 + u[d$grp] * 1.2 + rnorm(300)
  model_of(cbind(y_real, y_same) ~ 1, random = ~ grp, data = d,
           progsf90.options = 'maxrounds 3000')
}

## The competition model of issue211_bound_comp_ai: the trees of the first two
## blocks of globulus
comp_model <- function() {
  dat <- droplevels(subset(breedR::globulus, bl %in% levels(breedR::globulus$bl)[1:2]))
  model_of(phe_X ~ 1, data = dat,
           genetic = list(model = 'competition',
                          pedigree = breedR::globulus[, 1:3], id = 'self',
                          coord = dat[, c('x', 'y')], competition_decay = 1),
           progsf90.options = 'maxrounds 400')
}

## The data of issue214_unestimable_ai (as in test-unestimable-residual-covariance.R)
issue214_model <- function() {
  set.seed(214)
  fam <- factor(sample(20, 300, replace = TRUE))
  site <- rep(1:3, each = 100)
  u <- matrix(rnorm(60), 20) %*% chol(matrix(.6, 3, 3) + diag(.4, 3))
  y <- 10 * site + u[cbind(as.integer(fam), site)] + rnorm(300, sd = 1.5)
  data <- data.frame(fam = fam)
  for (s in 1:3) data[[paste0('y', s)]] <- ifelse(site == s, y, NA)
  G0 <- matrix(.3, 3, 3); diag(G0) <- 1
  mf <- build.mf(call('remlf90', fixed = quote(cbind(y1, y2, y3) ~ 1),
                      random = ~ fam, data = quote(data)))
  list(effects = build.effects(mf, NULL, NULL, NULL, list(fam = G0)), mf = mf)
}

fixture_log <- function(key) readLines(file.path(testdata, paste0(key, '.log')))

parse_fixture <- function(key, model, out = fixture_log(key))
  parse_results(file.path(testdata, paste0(key, '.sol')), model$effects,
                model$mf, out, 'ai', quote(remlf90()))

## Read from the raw log, not through breedR: the `n` lines after the first
## line holding `heading`, as numbers
raw_block <- function(out, heading, n = 1L) {
  at <- grep(heading, out, fixed = TRUE)[1]
  matrix(as.numeric(unlist(strsplit(trimws(out[at + seq_len(n)]), ' +'))),
         n, byrow = TRUE)
}
raw_value <- function(out, heading) drop(raw_block(out, heading))

## The lines of the last round of a log: from the line after the previous
## 'In round' to its own 'In round'
last_round_lines <- function(out) {
  at <- tail(grep('In round', out), 2)
  seq(at[1] + 1L, at[2])
}

## The solutions file, read on its own
raw_solutions <- function(key)
  utils::read.table(file.path(testdata, paste0(key, '.sol')), skip = 1,
                    col.names = c('trait', 'effect', 'level', 'value', 's.e.'))


test_that("a residual variance and an inverse AI matrix of exactly 0 warn that the fit is void, and keep its values (#211)", {
  out <- fixture_log('issue211_void_ai')
  ## what the backend printed
  expect_identical(raw_value(out, 'Residual variance(s)'), 0)
  expect_identical(raw_value(out, 'Genetic variance(s) for effect  2'), 8.6883)
  expect_true(all(raw_block(out, 'inverse of AI matrix', 2L) == 0))
  sol <- raw_solutions('issue211_void_ai')
  expect_true(all(sol$value == 0))

  ans <- collect(parse_fixture('issue211_void_ai', glob_model(1)))
  expect_identical(ans$warnings,
                   void_msg('a residual variance and an inverse AI matrix'))
  fit <- ans$value
  ## the values are the backend's, as main returns them
  expect_identical(unname(fit$var[, 'Estimated variances']), c(8.6883, 0))
  expect_identical(unname(fit$var[, 'S.E.']), c(0, 0))
  expect_identical(unname(fit$funvars[, 'Heritability']), c(1, 1, 0))
  expect_identical(fit$fixed$Intercept[[1]]$value, 0)
  expect_identical(fit$ranef$genetic[[1]]$value, sol$value[sol$effect == 2])
  expect_identical(fit$fit[['-2logL']], 127.999999999982)
  expect_identical(fit$reml$rounds, 2)
  expect_identical(dimnames(fit$reml$invAI),
                   list(c('genetic', 'resid'), c('genetic', 'resid')))
  expect_true(all(fit$reml$invAI == 0))
})


test_that("a residual variance of exactly 0 warns that the fit is void even when the inverse AI matrix is not 0 (#211)", {
  out <- fixture_log('issue211_void_k1_ai')
  expect_identical(raw_value(out, 'Residual variance(s)'), 0)
  expect_identical(raw_value(out, 'SE for R'), 174100)
  expect_false(any(raw_block(out, 'inverse of AI matrix', 2L) == 0))

  ans <- collect(parse_fixture('issue211_void_k1_ai', oneway_model(60, 1)))
  expect_identical(ans$warnings, void_msg('a residual variance'))
  expect_identical(unname(ans$value$var[, 'Estimated variances']), c(0.94854, 0))
  expect_identical(unname(ans$value$var[, 'S.E.']), c(174100, 174100))
})


test_that("case A needs an exact 0 (#211)", {
  model <- glob_model(1)
  out <- fixture_log('issue211_void_ai')
  res <- grep('Residual variance(s)', out, fixed = TRUE) + 1L
  ai  <- grep('inverse of AI matrix', out, fixed = TRUE)[1] + 1:2

  ## the residual not 0, the inverse AI matrix still all 0: void
  out1 <- out
  out1[res] <- '  0.10000E-03'
  ans <- collect(parse_fixture('issue211_void_ai', model, out1))
  expect_identical(ans$warnings, void_msg('an inverse AI matrix'))
  expect_identical(ans$value$var['Residual', 'Estimated variances'], 1e-4)

  ## neither all 0: no warning
  out2 <- out1
  out2[ai[1]] <- '  0.10000E-03   0.0000    '
  expect_identical(collect(parse_fixture('issue211_void_ai', model, out2))$warnings,
                   character(0))

  ## a residual variance of 1e-4 where the inverse AI matrix is not 0
  k1 <- fixture_log('issue211_void_k1_ai')
  k1[grep('Residual variance(s)', k1, fixed = TRUE) + 1L] <- '  0.10000E-03'
  expect_identical(
    collect(parse_fixture('issue211_void_k1_ai', oneway_model(60, 1), k1))$warnings,
    character(0))
})


test_that("with several traits, one residual variance of exactly 0 makes the fit void, and a residual covariance of 0 does not (#211)", {
  ## No real multi-trait fit gave case A. The #214 fit has residual
  ## covariances of exactly 0 and positive residual variances: silent.
  model <- issue214_model()
  out <- fixture_log('issue214_unestimable_ai')
  res <- grep('Residual variance(s)', out, fixed = TRUE) + 1:3
  R <- raw_block(out, 'Residual variance(s)', 3L)
  expect_true(all(R[row(R) != col(R)] == 0))
  expect_true(all(diag(R) > 0))
  expect_identical(collect(parse_fixture('issue214_unestimable_ai', model))$warnings,
                   character(0))

  ## the same log with the residual variance of y2 (the second row of its final
  ## Residual block) set to 0: void, naming the trait
  expect_identical(trimws(out[res[2]]), '0.0000       1.8649       0.0000')
  out[res[2]] <- '   0.0000       0.0000       0.0000    '
  ans <- collect(parse_fixture('issue214_unestimable_ai', model, out))
  expect_identical(ans$warnings, void_msg("a residual variance for 'y2'"))
  expect_identical(ans$value$var[['Residual', 'Estimated variances']]['y2', 'y2'], 0)

  ## the residual variances of y1 and y2 (the first two rows) both 0: plural
  expect_identical(trimws(out[res[1]]), '2.1259       0.0000       0.0000')
  out[res[1]] <- '   0.0000       0.0000       0.0000    '
  ans <- collect(parse_fixture('issue214_unestimable_ai', model, out))
  expect_identical(ans$warnings, void_msg("residual variances for 'y1' and 'y2'"))
})


test_that("a run that ends with its last round bent warns that its variance is to be read as 0, and keeps its values (#211)", {
  out <- fixture_log('issue211_bound_ai')
  ## what the backend printed: not stopped at its limit of rounds (no echo,
  ## so 10000), the last round bent
  expect_false(any(grepl('maximum number of iterations', out, fixed = TRUE)))
  last <- tail(grep('In round', out), 1)
  expect_match(out[last], 'In round +6277 +convergence= +2.582124011990316E-008')
  expect_true(any(grepl('Corrections made', out[last_round_lines(out)])))
  ## the variance heading for 0 is that of effect 2, the 1089 levels of the
  ## pedigree: the genetic effect
  expect_true(any(grepl('^ +2 +cross-classified +3 +1089$', out)))
  g <- raw_value(out, 'Genetic variance(s) for effect  2')
  r <- raw_value(out, 'Residual variance(s)')
  expect_identical(c(g, r), c(0.0075826, 13.904))
  expect_lt(g / (g + r), 1e-3)

  ans <- collect(parse_fixture('issue211_bound_ai', glob_model(12)))
  expect_identical(ans$warnings, bound_msg('genetic'))
  fit <- ans$value
  expect_identical(unname(fit$var[, 'Estimated variances']), c(0.0075826, 13.904))
  expect_identical(unname(fit$var[, 'S.E.']), c(0.0032501, 3.785))
  expect_identical(unname(fit$funvars[, 'Heritability']),
                   c(0.00054508, 0.00059116, 0.00078431))
  expect_identical(fit$reml$rounds, 6277)
  expect_identical(fit$reml$convergence, 2.582124011990316e-08)
  expect_identical(fit$fit[['-2logL']], 150.411344628337)
  sol <- raw_solutions('issue211_bound_ai')
  expect_identical(fit$fixed$Intercept[[1]]$value, sol$value[sol$effect == 1])
})


test_that("a bent last round warns whatever the convergence value: a residual variance on its way to 0 (#211)", {
  out <- fixture_log('issue211_bound_converged_ai')
  ## convergence= below the criterion (no echo, so 1e-12), the last round bent
  last <- tail(grep('In round', out), 1)
  expect_match(out[last], 'In round +1505 +convergence= +9.990758595556258E-013')
  expect_true(any(grepl('Corrections made', out[last_round_lines(out)])))
  ## effect 2 is the AR field of 285 cells; the residual is the small one
  expect_true(any(grepl('^ +2 +cross-classified +3 +285$', out)))
  s <- raw_value(out, 'Genetic variance(s) for effect  2')
  r <- raw_value(out, 'Residual variance(s)')
  expect_identical(c(s, r), c(20.952, 0.032339))
  expect_lt(r / (s + r), 2e-3)

  ans <- collect(parse_fixture('issue211_bound_converged_ai', ar_model()))
  expect_identical(ans$warnings, bound_msg('Residual'))
  fit <- ans$value
  expect_identical(unname(fit$var[, 'Estimated variances']), c(20.952, 0.032339))
  expect_identical(unname(fit$var[, 'S.E.']), c(1.8299, 0.028163))
  expect_identical(fit$reml$rounds, 1505)
  expect_identical(fit$fit[['-2logL']], 1532.49490744234)
})


test_that("with several traits, the warning names the component whose matrix heads for a bound (#211)", {
  out <- fixture_log('issue211_bound_mt_ai')
  ## not at its limit of 3000 rounds, the last round bent
  expect_true(any(grepl('maximum number of iterations \\(default=10000\\): +3000$', out)))
  expect_match(out[tail(grep('In round', out), 1)], 'In round +76 ')
  expect_true(any(grepl('Corrections made', out[last_round_lines(out)])))
  ## the backend's own correlations and eigenvalues: the group matrix (effect
  ## 2) is nearly singular, a correlation of 0.99935; the residual is not
  at_g <- grep('Genetic variance(s) for effect  2', out, fixed = TRUE)
  at_r <- grep('Residual variance(s)', out, fixed = TRUE)
  g_cor <- raw_block(out[at_g:length(out)], 'correlations', 2L)
  r_cor <- raw_block(out[at_r:length(out)], 'correlations', 2L)
  expect_identical(g_cor[1, 2], 0.99935)
  expect_lt(abs(r_cor[1, 2]), .1)
  expect_identical(drop(raw_block(out[at_g:length(out)], 'eigenvalues')),
                   c(0.17786e-3, 0.54546))

  ans <- collect(parse_fixture('issue211_bound_mt_ai', mt_model()))
  expect_identical(ans$warnings, bound_mt_msg('grp'))
  expect_equal(unname(ans$value$var[['grp', 'Estimated variances']]),
               raw_block(out, 'Genetic variance(s) for effect  2', 2L))
  expect_identical(ans$value$reml$rounds, 76)
})


## The share of the total of each component of a one-trait competition fit, from
## the raw Final Estimates: the smallest eigenvalue of each block divided by the
## phenotypic variance, the sum of every variance of the trait
comp_scores <- function(out) {
  G <- raw_block(out, 'Genetic variance(s) for effect  2', 2L)
  r <- raw_value(out, 'Residual variance(s)')
  pv <- G[1, 1] + G[2, 2] + r
  c(genetic = min(eigen(G, symmetric = TRUE)$values) / pv, Residual = r / pv)
}

test_that("in a competition fit, a single variance on its way to 0 is named with the wording for one variance (#211)", {
  out <- fixture_log('issue211_bound_comp_ai')
  ## not at its limit of 400 rounds, the last round bent
  expect_true(any(grepl('maximum number of iterations \\(default=10000\\): +400$', out)))
  expect_match(out[tail(grep('In round', out), 1)],
               'In round +376 +convergence= +9.998035518744913E-013')
  expect_true(any(grepl('Corrections made', out[last_round_lines(out)])))
  ## effect 2 is the genetic group of two effects: a 2 x 2 matrix for one trait
  expect_true(any(grepl('^ +correlated random effects +2 +3$', out)))
  G <- raw_block(out, 'Genetic variance(s) for effect  2', 2L)
  expect_identical(G, matrix(c(7.9030, -0.080614, -0.080614, 1.5818), 2))
  ## the residual falls in each of the last rounds, and is the smallest share
  new_r <- as.numeric(out[grep('^ new R$', out) + 1L])
  expect_identical(tail(new_r, 3), c(0.36857e-2, 0.36761e-2, 0.36664e-2))
  expect_identical(raw_value(out, 'Residual variance(s)'), 0.36664e-2)
  sc <- comp_scores(out)
  expect_identical(names(which.min(sc)), 'Residual')

  ans <- collect(parse_fixture('issue211_bound_comp_ai', comp_model()))
  expect_identical(ans$warnings, bound_msg('Residual'))
  fit <- ans$value
  ## the values are the backend's, as main returns them
  expect_equal(unname(fit$var[['genetic', 'Estimated variances']]), G)
  expect_identical(as.vector(fit$var[['Residual', 'Estimated variances']]), 0.36664e-2)
  expect_identical(fit$reml$rounds, 376)
  expect_identical(fit$fit[['-2logL']], 688.726052765759)
})


test_that("in a competition fit, the genetic matrix of two effects is named with the wording for a matrix, even for one trait (#211)", {
  ## The capture names the residual; the line of its final residual variance
  ## ('  0.36664E-02', the line after 'Residual variance(s)') set to 2 makes
  ## the genetic matrix the smallest share
  out <- fixture_log('issue211_bound_comp_ai')
  at <- grep('Residual variance(s)', out, fixed = TRUE) + 1L
  expect_identical(out[at], '  0.36664E-02')
  out[at] <- '   2.0000    '
  sc <- comp_scores(out)
  expect_identical(names(which.min(sc)), 'genetic')

  ans <- collect(parse_fixture('issue211_bound_comp_ai', comp_model(), out))
  expect_identical(ans$warnings, bound_mt_msg('genetic'))
})


test_that("the component at a bound is scored with blocks of any size (#211)", {
  ## a 2 x 2 genetic group (direct, competition) and a residual for one trait:
  ## every element scaled by the trait's phenotypic variance, the sum of the
  ## diagonals of all the blocks
  G <- matrix(c(1, -.3, -.3, .2), 2)
  ## the smallest eigenvalue of G is 0.1
  expect_equal(min(eigen(G)$values), .1)
  expect_identical(bound_component(list(G, matrix(5))), 1L)       # .1/6.2 < 5/6.2
  expect_identical(bound_component(list(G, matrix(.01))), 2L)     # .01 < .1
  ## with a single random variance between them (pec)
  expect_identical(bound_component(list(G, matrix(.001), matrix(5))), 2L)
  expect_identical(bound_component(list(G, matrix(.5), matrix(5))), 1L)

  ## Two traits. The rows of a group of effects are effect-major, trait-inner
  ## (direct y1, direct y2, competition y1, competition y2), as BLUPF90+ reads
  ## and prints them (#252). G4 is the genetic matrix BLUPF90+ 2.73 printed
  ## for a two-trait competition fit of phe_X and a simulated trait on a
  ## scale about 30 times larger, on the first two blocks of globulus
  ## (stopped at its cap of 400 rounds, so used here as numbers only); the
  ## residual is constructed.
  G4 <- matrix(c( 7.4334,   54.221,  -0.30960,  57.076,
                 54.221,   438.77,    0.22970, 398.28,
                 -0.30960,   0.22970,  1.8197,  -4.9733,
                 57.076,   398.28,   -4.9733,  475.94), 4, byrow = TRUE)
  R2 <- diag(c(.1, 1000))
  score <- function(m, trait, pv) {
    s <- 1 / sqrt(pv[trait])
    min(eigen(m * outer(s, s), symmetric = TRUE)$values)
  }
  inner <- c(1, 2, 1, 2)
  pv2 <- c(sum(diag(G4)[inner == 1]) + R2[1, 1], sum(diag(G4)[inner == 2]) + R2[2, 2])
  expected <- which.min(c(score(G4, inner, pv2), score(R2, 1:2, pv2)))
  expect_identical(expected, 1L)
  expect_identical(bound_component(list(G4, R2), 2L), expected)
  ## read trait-major instead, the residual would be named
  major <- c(1, 1, 2, 2)
  pvm <- c(sum(diag(G4)[major == 1]) + R2[1, 1], sum(diag(G4)[major == 2]) + R2[2, 2])
  expect_identical(which.min(c(score(G4, major, pvm), score(R2, 1:2, pvm))), 2L)
})


test_that("the last round must be bent, and the run not stopped at its cap (#211)", {
  model <- glob_model(12)
  out <- fixture_log('issue211_bound_ai')
  last <- tail(grep('In round', out), 1)
  bend <- intersect(grep('Corrections made', out), last_round_lines(out))
  warns <- function(o) collect(parse_fixture('issue211_bound_ai', model, o))$warnings

  ## the last round not bent, though every round before it was
  expect_identical(warns(out[-bend]), character(0))
  ## the convergence value does not matter: below the criterion, still bent
  below <- out
  below[last] <- sub('convergence=.*$', 'convergence=  9.999999999999999E-013', out[last])
  expect_identical(warns(below), bound_msg('genetic'))
  ## stopped at its limit of rounds: only the warning of #40
  capped <- append(out, ' * maximum number of iterations (default=10000):        6277',
                   after = grep('Statistical method from OPTION', out, fixed = TRUE))
  expect_identical(warns(capped), 'The algorithm did not converge')
})


test_that("the rule of case B, on the lines it reads (#211)", {
  round_lines <- function(conv, bent)
    c('-2logL =     150.41 : AIC =     154.41  logL convergence 0.19E-08',
      if (bent) 'Corrections made:    1 , final bending proportions of AI and EM     0.990000    0.010000',
      sprintf('  In round            9  convergence=  %s', conv),
      '  delta convergence=  9.998596387923467E-007')
  two <- function(conv, bent_last, bent_before = TRUE)
    c(round_lines('3.0E-008', bent_before), round_lines(conv, bent_last))
  expect_true(reml_stopped_near_bound(two('2.6E-008', TRUE), 9, 2.6e-8))
  expect_false(reml_stopped_near_bound(two('2.6E-008', FALSE), 9, 2.6e-8))
  ## converged by the criterion: still bent
  expect_true(reml_stopped_near_bound(two('9.0E-013', TRUE), 9, 9e-13))
  ## only round: bent
  expect_true(reml_stopped_near_bound(round_lines('2.6E-008', TRUE), 9, 2.6e-8))
  ## the bending line of the round before does not count
  expect_false(reml_stopped_near_bound(two('2.6E-008', FALSE, TRUE), 9, 2.6e-8))
  ## an echoed limit of rounds that is reached: not this case
  cap <- ' * maximum number of iterations (default=10000):           9'
  expect_false(reml_stopped_near_bound(c(cap, two('2.6E-008', TRUE)), 9, 2.6e-8))
  ## ... unless the run met its criterion there, which is not a capped run
  expect_true(reml_stopped_near_bound(c(cap, two('9.0E-013', TRUE)), 9, 9e-13))
  ## no round at all
  expect_false(reml_stopped_near_bound(character(0), NA, NA))
})


test_that("a small variance that is an estimate gives no warning (#211)", {
  out <- fixture_log('issue211_small_ai')
  ## stopped above the criterion by another rule of the backend, but not bent
  last <- tail(grep('In round', out), 1)
  expect_match(out[last], 'convergence= +4.942225781258300E-009')
  expect_false(any(grepl('Corrections made', out[last_round_lines(out)])))

  ans <- collect(parse_fixture('issue211_small_ai', oneway_model(30, 10)))
  expect_identical(ans$warnings, character(0))
  expect_identical(unname(ans$value$var[, 'Estimated variances']), c(0.00024559, 1.0024))
  expect_identical(unname(ans$value$var[, 'S.E.']), c(0.027765, 0.086277))
})


test_that("ordinary, hetres and EM fits stored for other issues give no warning (#211)", {
  ## heterogeneous residuals, one stopped at round 6 with convergence= 4.2e-2 (#106)
  data <- data.frame(x  = seq(0, 2, length.out = 100),
                     g  = factor(rep(1:50, 2)),
                     y  = rep(c(9, 11), 50),
                     y3 = rep(c(2, 4), 50))
  for (k in 1:2) {
    fixed <- if (k == 1) y ~ x else cbind(y, y3) ~ x
    random <- if (k == 1) ~ g
    mf <- build.mf(call('remlf90', fixed = fixed, random = random,
                        data = quote(data)))
    eff <- build.effects(mf, NULL, NULL, NULL, if (k == 1) list(g = 3.4) else list())
    out <- readLines(file.path(testdata, paste0('airemlf90_log_hetres_', k, '.txt')))
    expect_identical(collect(parse_results(
      file.path(testdata, paste0('airemlf90_sol_hetres_', k, '.txt')),
      eff, mf, out, 'ai', quote(remlf90())))$warnings, character(0))
  }

  ## EM, two traits, its limit of rounds removed so that it reads as converged
  data <- issue40_data()
  mf <- build.mf(call('remlf90', fixed = quote(cbind(y, y2) ~ x), random = ~ g,
                      data = quote(data)))
  eff <- build.effects(mf, NULL, NULL, NULL,
                       list(g = matrix(c(3.4, .92, .92, .76), 2)))
  out <- readLines(file.path(testdata, 'issue40_capped_em_mt.log'))
  out <- out[!grepl('maximum number of iterations', out, fixed = TRUE)]
  expect_identical(collect(parse_results(file.path(testdata, 'issue40_capped_em_mt.sol'),
                                         eff, mf, out, 'em', quote(remlf90())))$warnings,
                   character(0))
})


test_that("the fits of an AR rho grid hold their warnings of #211, and the fit returned gives them (#211)", {
  ## every rho of a grid is a fit of its own, and most of a default grid can
  ## end near a bound; only the fit returned is the user's
  signal <- function(cls) {
    warning(structure(class = c(cls, 'breedR_degenerate_fit', 'warning', 'condition'),
                      list(message = cls, call = NULL)))
    'fit'
  }
  for (cls in c('breedR_void_fit', 'breedR_fit_near_bound'))
    expect_identical(collect(eval_rho_fit(quote(signal(cls)), environment()))$warnings,
                     character(0))
  ## other warnings still pass
  expect_identical(collect(eval_rho_fit(quote(warning('other')), environment()))$warnings,
                   'other')

  ## the fit returned: from the fit object alone
  bound <- suppressWarnings(parse_fixture('issue211_bound_ai', glob_model(12)))
  expect_identical(collect(warn_degenerate_remlf90(bound))$warnings, bound_msg('genetic'))
  mt <- suppressWarnings(parse_fixture('issue211_bound_mt_ai', mt_model()))
  expect_identical(collect(warn_degenerate_remlf90(mt))$warnings, bound_mt_msg('grp'))
  void <- suppressWarnings(parse_fixture('issue211_void_ai', glob_model(1)))
  expect_identical(collect(warn_degenerate_remlf90(void))$warnings,
                   void_msg('a residual variance and an inverse AI matrix'))
  small <- parse_fixture('issue211_small_ai', oneway_model(30, 10))
  expect_identical(collect(warn_degenerate_remlf90(small))$warnings, character(0))
})
