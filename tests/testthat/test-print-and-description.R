context("The description of the model, and print() of a fit (#226, #184)")

## Expected labels, names and values are read from the components of each fit
## (the classes of fit$effects, fit$var, the stored effects' parameters, fit$mf,
## fit$method, fit$reml$version), or written out in full.

## Fits to display, without the binaries: the stored fits of AI-REMLF90 1.122
## and REMLF90 1.79 (res_*.rds), and BLUPF90+ logs of inst/testdata parsed
## with the model they came from (see inst/testdata/index.json).

## remlf90() up to its parameter file: the effects and the model frame it
## hands to parse_results() (as in test-degenerate-ai-reml-fit.R)
display_model <- function(...) {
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

## build.mf() reads the data from a variable named `data` in its caller
frame_model <- function(data, fixed, random = NULL, generic = NULL, var.ini = list(),
                        traits = NULL) {
  mc <- call('remlf90', fixed = fixed, random = random, data = quote(data))
  mf <- build.mf(mc)
  list(mf = mf, effects = build.effects(mf, NULL, NULL, generic, var.ini, traits = traits))
}

## a parsed log as remlf90() returns it; `call` is what fit$call holds
display_fit <- function(key, model, call, method = 'ai') {
  ans <- suppressWarnings(
    parse_results(file.path(testdata, paste0(key, '.sol')), model$effects,
                  model$mf, readLines(file.path(testdata, paste0(key, '.log'))),
                  method, call))
  class(ans) <- c('breedR', 'remlf90')
  ans
}

build_display_fits <- function() {
  gen <- list(model = 'add_animal', pedigree = breedR::globulus[, 1:3], id = 'self')
  glob1 <- subset(breedR::globulus, gg == 1)
  glob12 <- subset(breedR::globulus, gg == 12)
  win <- subset(breedR::globulus, x <= 42 & y <= 56)
  two <- droplevels(subset(breedR::globulus, bl %in% levels(breedR::globulus$bl)[1:2]))
  data40 <- issue40_data()
  fits <- lapply(c(fixonly = 'fixonly', blk = 'blk', ar = 'ar', spl = 'spl',
                   ped_ar = 'ped_ar', mt = 'mt', mtcp = 'mtcp'), load_res)
  ## a genetic model that is void (#211); its data argument an expression
  fits$void <- display_fit('issue211_void_ai',
    display_model(phe_X ~ 1, genetic = gen, progsf90.options = 'out_se_covar_function',
                  data = glob1),
    quote(remlf90(fixed = phe_X ~ 1, genetic = gen, data = subset(globulus, gg == 1))))
  ## near a bound (#211)
  fits$bound <- display_fit('issue211_bound_ai',
    display_model(phe_X ~ 1, genetic = gen, progsf90.options = 'out_se_covar_function',
                  data = glob12),
    quote(remlf90(fixed = phe_X ~ 1, genetic = gen, data = glob12)))
  ## AR by BLUPF90+
  fits$ar_plus <- display_fit('issue211_bound_converged_ai',
    display_model(phe_X ~ 1, data = win,
                  spatial = list(model = 'AR', coordinates = win[, c('x', 'y')], rho = c(.2, .2))),
    quote(remlf90(fixed = phe_X ~ 1, spatial = sp, data = win)))
  ## competition, one trait, by BLUPF90+
  fits$comp <- display_fit('issue211_bound_comp_ai',
    display_model(phe_X ~ 1, data = two,
                  genetic = list(model = 'competition', pedigree = breedR::globulus[, 1:3],
                                 id = 'self', coord = two[, c('x', 'y')],
                                 competition_decay = 1),
                  progsf90.options = 'maxrounds 400'),
    quote(remlf90(fixed = phe_X ~ 1, genetic = comp, data = two)))
  ## stopped at its iteration cap: NA variances (#40)
  fits$capped <- display_fit('issue40_capped_ai',
    frame_model(data40, y ~ x, ~ g, var.ini = list(g = 3.4)),
    quote(remlf90(fixed = y ~ x, random = ~g, data = data40)))
  ## traits = : a random term on y1 only, by EM and by AI; a generic one (#51)
  d51 <- data.frame(rep = factor(rep(1:6, each = 4)),
                    y1 = 10 + rep(c(-3,-2,-1,1,2,3), each = 4) + rep(c(-1,1,-1,1), 6),
                    y2 = 20 + rep(c(-2,-2,2,2), 6))
  mc51 <- quote(remlf90(fixed = cbind(y1, y2) ~ 1, random = ~rep, data = d51))
  m51 <- frame_model(d51, cbind(y1, y2) ~ 1, ~ rep, var.ini = list(rep = diag(c(5, 0))),
                     traits = list(rep = c(y1 = TRUE, y2 = FALSE)))
  fits$traits_em <- display_fit('issue51_analytic_em', m51, mc51, 'em')
  fits$traits_ai <- display_fit('issue51_analytic_ai', m51, mc51, 'ai')
  inc <- matrix(0, 24, 6); g <- as.integer(d51$rep)
  inc[cbind(1:24, g)] <- .7; inc[cbind(1:24, g %% 6 + 1)] <- .3
  fits$generic <- display_fit('issue51_nested_ai',
    frame_model(d51, cbind(y1, y2) ~ 1,
                generic = list(rep = list(incidence = inc, covariance = diag(6),
                                          var.ini = diag(c(5, 0)))),
                var.ini = list(rep = diag(c(5, 0))),
                traits = list(rep = c(y1 = TRUE, y2 = FALSE))),
    quote(remlf90(fixed = cbind(y1, y2) ~ 1, generic = gen51, data = d51)))
  ## heterogeneous residual variances
  dh <- data.frame(x = seq(0, 2, length.out = 100), g = factor(rep(1:50, 2)),
                   y = rep(c(9, 11), 50))
  mh <- frame_model(dh, y ~ x, ~ g, var.ini = list(g = 3.4))
  hres <- suppressWarnings(parse_results(
    file.path(testdata, 'airemlf90_sol_hetres_1.txt'), mh$effects, mh$mf,
    readLines(file.path(testdata, 'airemlf90_log_hetres_1.txt')), 'ai',
    quote(remlf90(fixed = y ~ x, random = ~g, data = dh))))
  class(hres) <- c('breedR', 'remlf90')
  fits$hetres <- hres
  fits
}

## built once, by the first test that asks for them
fits_cache <- new.env()
display_fits <- function() {
  if (is.null(fits_cache$fits)) fits_cache$fits <- build_display_fits()
  fits_cache$fits
}

## The effects and model frame of a competition model with pec (no log of one
## is stored)
pec_model <- function() {
  two <- droplevels(subset(breedR::globulus, bl %in% levels(breedR::globulus$bl)[1:2]))
  display_model(phe_X ~ 1, data = two, method = 'em',
                genetic = list(model = 'competition', pedigree = breedR::globulus[, 1:3],
                               id = 'self', coord = two[, c('x', 'y')],
                               pec = list(present = TRUE)))
}

## The classes of the members of each random group of a fit
group_classes <- function(fit) {
  groups <- Filter(function(e) inherits(e, 'effect_group'), fit$effects)
  lapply(groups, function(g) unlist(lapply(g$effects, class)))
}

## one line for each line printed, not wrapped
shown <- function(x) {
  op <- options(width = 200)
  on.exit(options(op))
  capture.output(print(x))
}

## the lines of the printed variance table: from its heading to the blank line
## that ends it
var_lines <- function(out) {
  rest <- out[-seq_len(grep('^Variance components:$', out))]
  rest[seq_len(which(rest == '')[1] - 1)]
}

## the numbers of a printed row, without its label
row_numbers <- function(line)
  suppressWarnings(as.numeric(strsplit(trimws(line), ' +')[[1]][-1]))
row_label <- function(line) sub(' .*$', '', line)

## printed with at least four significant digits
expect_printed <- function(shown, value, ...)
  expect_equal(unname(shown), unname(value), tolerance = 1e-3, ...)


#### The description (#226) ####

test_that("the description names the components the model has, and no other (#226)", {
  fits <- display_fits()
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    d <- summary(fit)$model.description
    expect_true(is.character(d) && length(d) == 1L && !is.na(d), info = nm)
    cls <- group_classes(fit)
    has <- function(...) any(c(...) %in% unlist(cls))
    expect_identical(grepl('genetic', d), has('genetic'), info = nm)
    expect_identical(grepl('competition', d),
                     has('additive_genetic_competition'), info = nm)
    expect_false(grepl('permanent environmental', d), info = nm)
    expect_identical(grepl('spatial', d), has('ar', 'splines', 'blocks'), info = nm)
    kinds <- c(ar = 'AR', splines = 'splines', blocks = 'blocks')
    for (k in names(kinds))
      expect_identical(grepl(paste('spatial', kinds[[k]], 'effect'), d), has(k),
                       info = paste(nm, k))
    expect_identical(grepl('generic effect', d), has('generic'), info = nm)
    expect_false(grepl('pedigree', d), info = nm)
    expect_identical(grepl('heterogeneous', d), !is.null(fit$hetres), info = nm)
    expect_identical(grepl('fixed effects only', d), length(cls) == 0L, info = nm)
    ## the terms of `random`, by name
    diagonal <- names(cls)[vapply(cls, function(x) 'diagonal' %in% x, TRUE)]
    expect_identical(grepl('random effect', d), length(diagonal) > 0L, info = nm)
    for (r in diagonal) expect_true(grepl(paste('random effect', r), d), info = nm)
  }
})


test_that("the description of each kind of model (#226)", {
  fits <- display_fits()
  expected <- c(
    fixonly = 'Linear model with fixed effects only, fit by AI-REML with AI-REMLF90 ver. 1.122',
    blk = 'Linear mixed model with spatial blocks effect, fit by AI-REML with AI-REMLF90 ver. 1.122',
    ar = 'Linear mixed model with random effect gg and spatial AR effect, fit by AI-REML with AI-REMLF90 ver. 1.122',
    spl = 'Linear mixed model with spatial splines effect, fit by EM-REML with REMLF90 ver. 1.79',
    ped_ar = 'Linear mixed model with additive genetic effect and spatial AR effect, fit by AI-REML with AI-REMLF90 ver. 1.122',
    mt = 'Multi-trait (H04, C13) linear mixed model with random effect block and additive genetic effect, fit by AI-REML with AI-REMLF90 ver. 1.122',
    mtcp = 'Multi-trait (H04, C13) linear mixed model with additive genetic direct and competition effects, fit by EM-REML with REMLF90 ver. 1.79',
    void = 'Linear mixed model with additive genetic effect, fit by AI-REML with BLUPF90+ ver. 2.73',
    bound = 'Linear mixed model with additive genetic effect, fit by AI-REML with BLUPF90+ ver. 2.73',
    ar_plus = 'Linear mixed model with spatial AR effect, fit by AI-REML with BLUPF90+ ver. 2.73',
    comp = 'Linear mixed model with additive genetic direct and competition effects, fit by AI-REML with BLUPF90+ ver. 2.73',
    capped = 'Linear mixed model with random effect g, fit by AI-REML with BLUPF90+ ver. 2.73',
    traits_em = 'Multi-trait (y1, y2) linear mixed model with random effect rep on y1, fit by EM-REML with BLUPF90+ ver. 2.76',
    traits_ai = 'Multi-trait (y1, y2) linear mixed model with random effect rep on y1, fit by AI-REML with BLUPF90+ ver. 2.76',
    generic = 'Multi-trait (y1, y2) linear mixed model with generic effect rep on y1, fit by AI-REML with BLUPF90+ ver. 2.76',
    hetres = 'Linear mixed model with random effect g and heterogeneous residual variances, fit by AI-REML with BLUPF90+ ver. 2.73')
  expect_setequal(names(expected), names(fits))
  for (nm in names(expected))
    expect_identical(summary(fits[[nm]])$model.description, expected[[nm]], info = nm)
})


test_that("the description ends with the method and the program of the fit (#226, #212)", {
  fits <- display_fits()
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    method <- if (fit$method == 'ai') 'AI-REML' else 'EM-REML'
    d <- summary(fit)$model.description
    expect_true(endsWith(d, paste(', fit by', method, 'with', fit$reml$version)), info = nm)
    ## a fit without a usable version: the method alone
    for (none in list(NA_character_, character(0), '')) {
      fit$reml$version <- none
      expect_identical(summary(fit)$model.description,
                       sub(' with [^,]*$', '', d), info = paste(nm, deparse(none)))
    }
  }
  fit <- fits$blk
  fit$reml$version <- NA_character_
  expect_identical(summary(fit)$model.description,
                   'Linear mixed model with spatial blocks effect, fit by AI-REML')
  ## an object that does not say its method either
  fit$method <- NULL
  expect_identical(summary(fit)$model.description,
                   'Linear mixed model with spatial blocks effect')
})


test_that("the description names pec, and the traits and random groups in order (#226)", {
  fit <- display_fits()$comp
  m <- pec_model()
  expect_identical(names(m$effects), c('Intercept', 'genetic', 'pec'))
  expect_true('permanent_environmental_competition' %in% class(m$effects$pec$effects[[1]]))
  fit[c('effects', 'mf')] <- m[c('effects', 'mf')]
  fit$method <- 'em'
  expect_identical(summary(fit)$model.description,
                   paste('Linear mixed model with additive genetic direct and competition',
                         'effects and permanent environmental competition effect,',
                         'fit by EM-REML with BLUPF90+ ver. 2.73'))

  ## three traits, three random groups, one of them on the first and last trait
  d <- data.frame(a = gl(3, 20), b = gl(4, 15), y1 = sin(1:60), y2 = cos(1:60),
                  y3 = sin((1:60)^2))
  m <- display_model(cbind(y1, y2, y3) ~ 1, random = ~ a + b, data = d,
                     generic = list(w = list(incidence = diag(60), covariance = diag(60))),
                     traits = list(b = c('y3', 'y1')))
  fit <- display_fits()$traits_ai
  fit[c('effects', 'mf')] <- m[c('effects', 'mf')]
  expect_identical(summary(fit)$model.description,
                   paste('Multi-trait (y1, y2, y3) linear mixed model with random effect a,',
                         'random effect b on y1, y3 and generic effect w,',
                         'fit by AI-REML with BLUPF90+ ver. 2.76'))
})


test_that("a model without random effects has fixed effects only (#226)", {
  fits <- display_fits()
  ## with a response of one column in a matrix: one trait
  fit <- fits$fixonly
  fit$mf <- frame_model(breedR::globulus, cbind(phe_X) ~ gg)$mf
  expect_match(summary(fit)$model.description, '^Linear model with fixed effects only, fit by')
  ## several traits
  d <- data.frame(y1 = sin(1:20), y2 = cos(1:20))
  fit$mf <- frame_model(d, cbind(y1, y2) ~ 1)$mf
  expect_match(summary(fit)$model.description,
               '^Multi-trait \\(y1, y2\\) linear model with fixed effects only, fit by')
  ## of which some, or all, have no name in the response
  fit$mf <- frame_model(d, cbind(y1, 2 * y2) ~ 1)$mf
  expect_match(summary(fit)$model.description, '^Multi-trait \\(y1, 2\\) linear model with')
  d$Y <- unname(as.matrix(d))
  fit$mf <- frame_model(d, Y ~ 1)$mf
  expect_match(summary(fit)$model.description, '^Multi-trait \\(1, 2\\) linear model with')
  ## heterogeneous residual variances
  fit <- fits$hetres
  fit$effects <- fit$effects[!vapply(fit$effects, inherits, TRUE, 'effect_group')]
  expect_match(summary(fit)$model.description,
               paste('^Linear model with fixed effects only and heterogeneous',
                     'residual variances, fit by'))
})


#### print() (#184) ####

test_that("both print methods start with the description of the model (#184, #226)", {
  fits <- display_fits()
  for (nm in names(fits)) {
    s <- summary(fits[[nm]])
    for (out in list(shown(fits[[nm]]), shown(s))) {
      expect_identical(trimws(out[1]), s$model.description, info = nm)
      expect_true(startsWith(out[2], 'Formula: '), info = nm)
    }
  }
})


test_that("print() shows the formula, the data and the fit, and points to summary() (#184)", {
  fits <- display_fits()
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    out <- shown(fit)
    expect_false(any(out == 'NULL'), info = nm)
    ## the formula: response and every term of the model frame
    f <- grep('^Formula: ', out, value = TRUE)
    expect_length(f, 1L)
    mt <- attr(fit$mf, 'terms')
    expect_true(startsWith(f, paste0('Formula: ', deparse(mt[[2]]), ' ~ ')), info = nm)
    for (t in attr(mt, 'term.labels'))
      expect_true(grepl(t, f, fixed = TRUE), info = paste(nm, t))
    ## the same line as summary() prints
    expect_identical(f, grep('^Formula: ', shown(summary(fit)), value = TRUE), info = nm)
    ## the data, as the call names it
    expect_identical(trimws(grep('^   Data: ', out, value = TRUE)),
                     paste('Data:', deparse(fit$call$data)), info = nm)
    ## the fit measures
    i <- grep('logLik$', out)
    expect_length(i, 1L)
    ll <- logLik(fit)
    expect_printed(row_numbers(paste('x', out[i + 1])),
                   c(tryCatch(AIC(ll), error = function(e) fit$fit$AIC),
                     tryCatch(BIC(ll), error = function(e) NA),
                     as.numeric(ll)), info = nm)
    ## not the fixed effects: a pointer to summary() instead
    expect_false(any(out == 'Fixed effects:'), info = nm)
    expect_identical(tail(out, 1), 'Fixed effects and further details: summary()', info = nm)
    ## returned invisibly and unchanged
    capture.output(r <- withVisible(print(fit)))
    expect_false(r$visible)
    expect_identical(r$value, fit)
  }
})


test_that("the variance table of one trait shows every component with its estimate (#184)", {
  fits <- display_fits()
  one <- Filter(function(fit) is.numeric(fit$var), fits)
  expect_true(all(c('fixonly', 'blk', 'ar', 'spl', 'ped_ar', 'void', 'bound', 'ar_plus',
                    'capped', 'hetres') %in% names(one)))
  for (nm in names(one)) {
    v <- one[[nm]]$var
    rows <- var_lines(shown(one[[nm]]))[-1]
    expect_identical(row_label(rows), rownames(v), info = nm)
    for (i in seq_along(rows))
      expect_printed(row_numbers(rows[i]), v[i, ], info = paste(nm, rownames(v)[i]))
  }
  ## a capped fit (#40) shows its NA, a void one (#211) its 0
  expect_true(all(is.na(unlist(lapply(var_lines(shown(fits$capped))[-1], row_numbers)))))
  expect_identical(row_numbers(var_lines(shown(fits$void))[3])[1], 0)
})


test_that("the variance table of a group or several traits shows every (co)variance (#184)", {
  fits <- display_fits()
  ## AI: one row per element of the lower triangle, component by component
  for (nm in c('mt', 'comp', 'traits_ai', 'generic')) {
    fit <- fits[[nm]]
    rows <- var_lines(shown(fit))[-1]
    expected <- do.call(rbind, lapply(rownames(fit$var), function(k) {
      est <- fit$var[[k, 1]]; se <- fit$var[[k, 2]]
      ij <- unname(which(lower.tri(est, diag = TRUE), arr.ind = TRUE))
      lab <- paste(k, rownames(est), sep = '.')
      if (nrow(est) == 1L) lab <- k
      data.frame(label = ifelse(ij[, 1] == ij[, 2], lab[ij[, 1]],
                                paste(lab[ij[, 2]], lab[ij[, 1]], sep = '_')),
                 est = est[ij], se = se[ij], stringsAsFactors = FALSE)
    }))
    expect_identical(row_label(rows), expected$label, info = nm)
    for (i in seq_along(rows))
      expect_printed(row_numbers(rows[i]), c(expected$est[i], expected$se[i]),
                     info = paste(nm, expected$label[i]))
  }
  ## EM: the matrix of each component, under its name
  for (nm in c('mtcp', 'traits_em')) {
    v <- fits[[nm]]$var
    out <- shown(fits[[nm]])
    expect_identical(grep('^\\$', out, value = TRUE), paste0('$', names(v)), info = nm)
    for (k in names(v)) {
      rows <- out[match(paste0('$', k), out) + 1 + seq_len(nrow(v[[k]]))]
      expect_identical(row_label(rows), rownames(v[[k]]), info = paste(nm, k))
      for (i in seq_along(rows))
        expect_printed(row_numbers(rows[i]), v[[k]][i, ], info = paste(nm, k, i))
    }
  }
})


test_that("print() shows the parameters of the spatial component, from its stored effect (#184)", {
  fits <- display_fits()
  param_line <- function(fit) {
    p <- fit$effects$spatial$effects[[1]]$param
    paste0('spatial: ', names(p), ': ', paste(p[[1]], collapse = ' '))
  }
  for (nm in names(fits)) {
    out <- shown(fits[[nm]])
    i <- grep('^Parameters of special components:$', out)
    if (is.null(fits[[nm]]$effects$spatial)) {
      ## no heading without parameters
      expect_length(i, 0L)
    } else {
      expect_length(i, 1L)
      expect_identical(out[i + 1:2], c(param_line(fits[[nm]]), ''), info = nm)
    }
  }
  expect_identical(param_line(fits$ar), 'spatial: rho: 0.85 0.8')
  expect_identical(param_line(fits$spl), 'spatial: n.knots: 8 8')
})


test_that("print() keeps the notes on absent effects and on the residual model (#184)", {
  fits <- display_fits()
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    out <- shown(fit)
    ## an effect that `traits` keeps from some trait
    active <- fit$effects$rep$trait.active
    absent <- if (!is.null(active))
      paste0('Absent random effects: rep on ',
             paste(colnames(model.response(fit$mf))[!active], collapse = ', '), '.')
    expect_identical(grep('^Absent', out, value = TRUE), as.character(absent), info = nm)
    expect_identical(sum(out == 'NA for these combinations means not fitted.'),
                     length(absent), info = nm)
    ## the coefficients of the residual variance
    i <- grep('^Residual variance model: ', out)
    expect_length(i, if (is.null(fit$hetres)) 0L else 1L)
    for (j in seq_len(NROW(fit$hetres))) {
      expect_identical(row_label(out[i + 1 + j]), rownames(fit$hetres)[j], info = nm)
      expect_printed(row_numbers(out[i + 1 + j]), fit$hetres[j, ], info = nm)
    }
  }
  expect_true('Absent random effects: rep on y2.' %in% shown(fits$traits_ai))
  expect_identical(NROW(fits$hetres$hetres), 2L)
})


test_that("a long formula is shown on one line, as the model frame has it (#184)", {
  fits <- display_fits()
  long <- phe_X ~ gg + x + y + I(x^2) + I(y^2) + I(x * y) + I(x^2 * y) + I(x * y^2)
  expect_gt(length(deparse(terms(long))), 1L)
  one_line <- paste('phe_X ~ gg + x + y + I(x^2) + I(y^2) + I(x * y) +',
                    'I(x^2 * y) + I(x * y^2)')
  ## alone, and followed by the component that is not in the model frame
  for (nm in c('fixonly', 'blk')) {
    fit <- fits[[nm]]
    fit$mf <- stats::model.frame(long, breedR::globulus)
    expected <- paste0(one_line, if (nm == 'blk') ' + spatial')
    expect_identical(summary(fit)$formula, expected)
    for (out in list(shown(fit), shown(summary(fit))))
      expect_identical(grep('^Formula: ', out, value = TRUE), paste('Formula:', expected, ''))
  }
})


test_that("a submitted job still prints its status (#184)", {
  local_mocked_bindings(
    breedR.qstat = function(id) structure(list(list(no = 1, id = id$id, status = 'Running')),
                                          class = 'breedR.q'),
    .package = 'breedR')
  job <- structure(list(id = 'job-1', effects = list(), mf = NULL, method = 'ai',
                        mcout = quote(remlf90()), reml = list(dir = tempdir())),
                   class = c('breedR', 'remlf90'))
  expect_identical(capture.output(print(job)), '\t Job: 1 \tId: job-1 \tStatus: Running ')
})
