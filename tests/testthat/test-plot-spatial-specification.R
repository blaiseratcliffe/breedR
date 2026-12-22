### plot(fit, 'spatial') and plot(fit, 'fullspatial') take the model of the
### spatial component from the fitted effect, not from the call, which holds
### the argument as it was written (#127). No binaries needed.

## The panel labels that are drawn
panels <- function(p) as.character(ggplot2::ggplot_build(p)$layout$layout$model)

## The spatial predictions of the stored fits, computed here from the solutions
## in the fit and the coordinates of the data. Positions are 3 m apart, 32 by
## 36, and start at (0, 0).
obs  <- data.frame(x = as.numeric(globulus$x), y = as.numeric(globulus$y))
grid <- expand.grid(x = 3 * (0:31), y = 3 * (0:35))

spatial_values <- list(
  blocks = function(fit, at)
    fit$ranef$spatial[[1]]$value[as.integer(factor(globulus$bl))],
  ar = function(fit, at)
    fit$ranef$spatial[[1]]$value[at$x / 3 + 32 * at$y / 3 + 1],
  splines = function(fit, at) {
    k <- fit$effects$spatial$effects[[1]]$knots
    Bx <- splines::splineDesign(k$x, at$x, ord = 4)
    By <- splines::splineDesign(k$y, at$y, ord = 4)
    b  <- matrix(fit$ranef$spatial[[1]]$value, ncol(By), ncol(Bx))
    rowSums((By %*% b) * Bx)
  })

## The stored fits, with the class of their spatial effect, the documented name
## of the model and the positions drawn by 'fullspatial'
cases <- list(
  blk    = list(class = 'blocks',  label = 'blocks',  full = obs),
  ar     = list(class = 'ar',      label = 'AR',      full = grid),
  spl    = list(class = 'splines', label = 'splines', full = grid),
  ped_ar = list(class = 'ar',      label = 'AR',      full = grid))

## What the call holds for each way of giving the specification
written <- list(
  'a variable'                   = quote(spmodel),
  'the dots of a wrapper'        = quote(..1),
  'a function call'              = quote(make_spec()),
  'a list with a variable model' = quote(list(model = m, coord = xy)))

expect_spatial_plots <- function(fit, case) {
  expect_s3_class(fit$effects$spatial$effects[[1]], case$class)
  for (type in c('spatial', 'fullspatial')) {
    at <- if (type == 'spatial') obs else case$full
    p <- tryCatch(plot(fit, type), error = function(e) conditionMessage(e))
    if (is.character(p)) {
      fail(paste0(type, ': ', p))
      next
    }
    expect_s3_class(p, 'ggplot')
    expect_equal(p$data$x, at$x, info = type)
    expect_equal(p$data$y, at$y, info = type)
    expect_equal(p$data$z, spatial_values[[case$class]](fit, at), info = type)
    expect_identical(panels(p), case$label, info = type)
  }
}

for (key in names(cases)) local({
  key  <- key
  case <- cases[[key]]

  test_that(paste0("the spatial plots of an inline specification keep their data and label: ", key), {
    expect_spatial_plots(load_res(key), case)
  })

  for (way in names(written)) local({
    way <- way
    test_that(paste0("the spatial plots work when the specification was given by ", way, " (#127): ", key), {
      fit <- load_res(key)
      fit$call$spatial <- written[[way]]
      expect_spatial_plots(fit, case)
    })
  })
})

test_that("a fit without a spatial component still has no spatial plot", {
  fit <- load_res('fixonly')
  sp::coordinates(fit) <- globulus[, c('x', 'y')]
  for (type in c('spatial', 'fullspatial'))
    expect_error(plot(fit, type), 'no spatial effect')
})
