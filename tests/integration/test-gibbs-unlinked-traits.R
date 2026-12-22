### gibbsf90(): covariances of traits that the data do not link, in the backend (#290) ###
context("gibbsf90+ and covariances of traits that the data do not link (#290)")

## Sites as traits: 36 records, 12 in each of three sites, each record observing
## its own site only. block is nested in the sites (four blocks a site, three
## records a block), so no block has records of two sites.
sites_290 <- function() {
  set.seed(290)
  site <- rep(1:3, each = 12)
  y <- c(10, 20, 30)[site] + rnorm(36, sd = c(1, 2, 3)[site])
  d <- data.frame(block = factor(paste0('s', site, ':', rep(1:4, each = 3, times = 3))))
  for (s in 1:3) d[[paste0('y', s)]] <- ifelse(site == s, y, NA)
  d
}

## Half the variance of each trait over its own records, and the same with
## each correlation 0.1, two significant digits
halfvar <- function(d) unname(signif(vapply(d[c('y1', 'y2', 'y3')], stats::var,
                                            0, na.rm = TRUE)/2, 2))
start_0.1 <- function(d) {
  s <- vapply(d[c('y1', 'y2', 'y3')], stats::var, 0, na.rm = TRUE)/2
  m <- 0.1 * sqrt(outer(s, s))
  diag(m) <- s
  unname(signif(m, 2))
}
off <- function(m) row(m) != col(m)

## The number of (co)variance components that gibbsf90+ samples and stores, as
## it declares it on the first line of gibbs_samples. Read from the file, so
## that it does not depend on how breedR parses the samples.
declared <- function(g)
  as.integer(strsplit(trimws(readLines(file.path(g$dir, 'gibbs_samples'),
                                       n = 1L)), '\\s+')[[1]][2])

## The 3 x 3 matrix that gibbsf90+ prints after its last 'ave G' or 'ave R'
ave_of <- function(g, what) {
  i <- tail(grep(paste0('^\\s*ave ', what, '\\s*$'), g$output), 1L)
  unname(as.matrix(utils::read.table(text = g$output[i + 1:3])))
}

test_that("gibbsf90+ holds the default zeros, and samples a given non-zero residual covariance of traits never observed together (#290)", {
  d <- sites_290()
  run <- function(...)
    suppressMessages(gibbsf90(cbind(y1, y2, y3) ~ 1, random = ~ block,
                              data = d, n_samples = 500L, burnin = 0L,
                              thin = 10L, seed = c(11L, 13L), ...))

  ## The default, without and with a prior: the block and residual
  ## covariances are 0, held there, and not stored: 3 block variances and 3
  ## residual ones
  for (prior in list(NULL, c(2, 5, -1, 5))) {
    expect_warning(g <- run(prior = prior), NA)
    expect_identical(declared(g), 6L)
    for (what in c('G', 'R')) {
      m <- ave_of(g, what)
      expect_identical(m[off(m)], rep(0, 6))
      expect_true(all(diag(m) > 0))
    }
    unlink(g$dir, recursive = TRUE)
  }

  ## Residual covariances given non-zero: a warning, and gibbsf90+ samples and
  ## stores them (3 more components); the block zeros given are still held
  expect_warning(
    g <- run(var.ini = list(block = diag(halfvar(d)), residuals = start_0.1(d))),
    "both traits of y1 and y2, y1 and y3, y2 and y3, so their residual.*gibbsf90\\+ samples it from no information",
    class = 'breedR_unestimable_residual')
  on.exit(unlink(g$dir, recursive = TRUE), add = TRUE)
  expect_identical(declared(g), 9L)
  ## and breedR returns all 9 for each of the 50 stored rounds (#299)
  expect_identical(dim(g$samples), c(50L, 9L))
  G <- ave_of(g, 'G')
  expect_identical(G[off(G)], rep(0, 6))
  R <- ave_of(g, 'R')
  expect_true(all(R[off(R)] != 0))
})

test_that("samples of a random term that gibbsf90+ sets to zero are not returned without it (#299)", {
  ## Two traits and a term of 3 levels. Without a prior, gibbsf90+ holds its
  ## (co)variances at 0 in every round and stores the 3 residual ones only
  set.seed(203)
  b <- factor(rep(1:3, each = 30))
  Y <- matrix(rnorm(180), 90) + matrix(rnorm(6), 3)[b, ]
  d <- data.frame(b, y1 = Y[, 1], y2 = Y[, 2])
  run <- function(...)
    suppressMessages(gibbsf90(cbind(y1, y2) ~ 1, random = ~ b, data = d,
                              n_samples = 50L, burnin = 0L, thin = 1L,
                              seed = c(1L, 13L), ...))
  expect_warning(g <- run(), 'lists 0 of the 3 \\(co\\)variances',
                 class = 'breedR_gibbs_samples_unread')
  on.exit(unlink(g$dir, recursive = TRUE), add = TRUE)
  expect_identical(declared(g), 3L)
  expect_null(g$samples)

  ## With one, all 6 are sampled and returned
  expect_warning(g2 <- run(prior = c(2, 10, -1, 10)), NA)
  on.exit(unlink(g2$dir, recursive = TRUE), add = TRUE)
  expect_identical(dim(g2$samples), c(50L, 6L))
})
