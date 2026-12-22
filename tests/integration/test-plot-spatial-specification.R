### The spatial plots of a fit do not depend on how the specification was given
### to remlf90() (#127)

d <- droplevels(subset(globulus, x <= 42 & y <= 56))
xy <- d[, c('x', 'y')]
quiet <- function(e) suppressWarnings(suppressMessages(e))

## The specifications, and the same written inline
specs <- list(
  blocks  = list(model = 'blocks', coord = xy, id = 'bl'),
  AR      = list(model = 'AR', coord = xy, rho = c(.85, .8)),
  AR_grid = list(model = 'AR', coord = xy, rho = rbind(c(.8, .8), c(.85, .8))),
  splines = list(model = 'splines', coord = xy, n.knots = c(3, 3)))
inline <- list(
  blocks  = function() remlf90(phe_X ~ 1, data = d, method = 'em',
    spatial = list(model = 'blocks', coord = xy, id = 'bl')),
  AR      = function() remlf90(phe_X ~ 1, data = d, method = 'em',
    spatial = list(model = 'AR', coord = xy, rho = c(.85, .8))),
  AR_grid = function() remlf90(phe_X ~ 1, data = d, method = 'em',
    spatial = list(model = 'AR', coord = xy,
                   rho = rbind(c(.8, .8), c(.85, .8)))),
  splines = function() remlf90(phe_X ~ 1, data = d, method = 'em',
    spatial = list(model = 'splines', coord = xy, n.knots = c(3, 3))))

ways <- list(
  variable = function(spec)
    remlf90(phe_X ~ 1, spatial = spec, data = d, method = 'em'),
  function_call = function(spec) {
    make_spec <- function() spec
    remlf90(phe_X ~ 1, spatial = make_spec(), data = d, method = 'em')
  },
  wrapper_argument = function(spec) {
    fit <- function(sp) remlf90(phe_X ~ 1, spatial = sp, data = d, method = 'em')
    fit(spec)
  },
  wrapper_dots = function(spec) {
    fit <- function(...) remlf90(phe_X ~ 1, data = d, method = 'em', ...)
    fit(spatial = spec)
  },
  do_call = function(spec)
    do.call(remlf90, list(phe_X ~ 1, spatial = spec, data = d, method = 'em')))

## The spatial predictions, computed here from the solutions in the fit and the
## coordinates. Positions are 3 m apart, 15 by 19, and start at (0, 0).
obs  <- data.frame(x = as.numeric(xy$x), y = as.numeric(xy$y))
grid <- expand.grid(x = 3 * (0:14), y = 3 * (0:18))
ar_values <- function(fit, at)
  fit$ranef$spatial[[1]]$value[at$x / 3 + 15 * at$y / 3 + 1]
spatial_values <- list(
  blocks  = function(fit, at)
    fit$ranef$spatial[[1]]$value[as.integer(d$bl)],
  AR      = ar_values,
  AR_grid = ar_values,
  splines = function(fit, at) {
    k <- fit$effects$spatial$effects[[1]]$knots
    Bx <- splines::splineDesign(k$x, at$x, ord = 4)
    By <- splines::splineDesign(k$y, at$y, ord = 4)
    b  <- matrix(fit$ranef$spatial[[1]]$value, ncol(By), ncol(Bx))
    rowSums((By %*% b) * Bx)
  })

panels <- function(p) as.character(ggplot2::ggplot_build(p)$layout$layout$model)

## The plots of a fit of `model`, against its own solutions and the documented
## name of the model
expect_spatial_plots <- function(fit, model, info) {
  for (type in c('spatial', 'fullspatial')) {
    at <- if (type == 'spatial' || model == 'blocks') obs else grid
    lab <- paste(info, type)
    p <- tryCatch(plot(fit, type), error = function(e) conditionMessage(e))
    if (is.character(p)) {
      fail(paste0(lab, ': ', p))
      next
    }
    expect_s3_class(p, 'ggplot')
    expect_equal(p$data$x, at$x, info = lab)
    expect_equal(p$data$y, at$y, info = lab)
    expect_equal(p$data$z, spatial_values[[model]](fit, at), info = lab)
    expect_identical(panels(p), sub('_grid', '', model), info = lab)
  }
}

for (model in names(specs)) local({
  model <- model
  test_that(paste0("the spatial plots are those of the inline call: ", model, " (#127)"), {
    ref <- quiet(inline[[model]]())
    expect_spatial_plots(ref, model, 'inline')
    for (way in names(ways)) {
      fit <- quiet(ways[[way]](specs[[model]]))
      expect_equal(fit$fit, ref$fit, info = way)
      expect_equal(fit$ranef, ref$ranef, info = way)
      expect_spatial_plots(fit, model, way)
    }
  })
})

## remlf90() accepts an abbreviated model: the panel has its full name
test_that("the panel is labelled with the documented name of an abbreviated model (#127)", {
  spl <- quiet(remlf90(phe_X ~ 1, data = d, method = 'em',
    spatial = list(model = 'spl', coord = xy, n.knots = c(3, 3))))
  expect_spatial_plots(spl, 'splines', 'spl')
  ar <- quiet(remlf90(phe_X ~ 1, data = d, method = 'em',
    spatial = list(model = 'A', coord = xy, rho = c(.85, .8))))
  expect_spatial_plots(ar, 'AR', 'A')
})
