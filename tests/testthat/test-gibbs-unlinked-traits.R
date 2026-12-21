### gibbsf90(): initial covariances of traits that share no level of a random term (#290) ###
context("gibbsf90() initial covariances of traits that the data do not link (#290)")

## Sites as traits: 36 records, 12 in each of three sites, each record observing
## its own site only. block is nested in the sites (four blocks a site, three
## records a block); fam crosses them (each of its six levels has records in
## every site). id serves the genetic effect.
sites_290 <- function() {
  set.seed(290)
  site <- rep(1:3, each = 12)
  y <- c(10, 20, 30)[site] + rnorm(36, sd = c(1, 2, 3)[site])
  d <- data.frame(block = factor(paste0('s', site, ':', rep(1:4, each = 3, times = 3))),
                  fam = factor(rep(1:6, 6)), id = 1:36)
  for (s in 1:3) d[[paste0('y', s)]] <- ifelse(site == s, y, NA)
  d
}

## Half the variance of each trait over its own records, two significant
## digits, as ?default_initial_variance takes it when no record observes every
## trait
halfvar <- function(d, traits = c('y1', 'y2', 'y3'))
  unname(signif(vapply(d[traits], stats::var, 0, na.rm = TRUE)/2, 2))

## The default with no zero: each correlation 0.1, two significant digits
start_0.1 <- function(d, traits = c('y1', 'y2', 'y3')) {
  s <- vapply(d[traits], stats::var, 0, na.rm = TRUE)/2
  m <- 0.1 * sqrt(outer(s, s))
  diag(m) <- s
  unname(signif(m, 2))
}
off <- function(m) row(m) != col(m)

## gibbsf90() up to its parameter file, written by the package's own writer
## into a directory of the test: gibbsf90+ is never run (an empty file stands
## for it, which gibbsf90() only looks for). Returns the file's lines.
gibbs_parameters <- function(...) {
  bin <- breedR_workdir()
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  pardir <- tempfile('issue290-')
  dir.create(pardir)
  on.exit(unlink(pardir, recursive = TRUE), add = TRUE)
  real_write <- write.progsf90
  local_mocked_bindings(
    write.progsf90 = function(pf90, dir) {
      real_write(pf90, pardir)
      unlink(dir, recursive = TRUE)
      stop('parameter file reached')
    },
    .package = 'breedR')
  expect_error(suppressMessages(gibbsf90(..., breedR.bin = bin, n_samples = 10L)),
               'parameter file reached')
  readLines(file.path(pardir, 'parameters'))
}

## The matrices of the parameter file, read as numbers from the n lines after
## each '(CO)VARIANCES' (one per RANDOM_GROUP, in the order of the groups), and
## after 'RANDOM_RESIDUAL VALUES'
read_block <- function(par, at, n)
  unname(as.matrix(utils::read.table(text = par[at + seq_len(n)])))
groups_of <- function(par, n)
  lapply(which(par == '(CO)VARIANCES'), function(i) read_block(par, i, n))
residual_of <- function(par, n)
  read_block(par, which(par == 'RANDOM_RESIDUAL VALUES'), n)


test_that("gibbsf90() starts a random term nested in the traits at zero covariances; one crossing them, and the genetic effect, do not (#290)", {
  d <- sites_290()
  ## the design, by hand: no block has records of two sites; every family has
  ## records of all three
  expect_true(all(crossprod(table(d$block, rep(1:3, each = 12)) > 0)[off(diag(3))] == 0))
  expect_true(all(table(d$fam, rep(1:3, each = 12)) > 0))
  ped <- data.frame(self = 1:36, sire = 0, dam = 0)
  par <- gibbs_parameters(cbind(y1, y2, y3) ~ 1, random = ~ block + fam, data = d,
                          genetic = list(model = 'add_animal', pedigree = ped, id = 'id'))
  g <- groups_of(par, 3)
  expect_length(g, 3L)
  ## block: each site's half variance, and an exact zero for every pair
  expect_identical(g[[1]][off(g[[1]])], rep(0, 6))
  expect_equal(diag(g[[1]]), halfvar(d))
  ## fam and genetic: the 0.1 correlations, as before
  expect_equal(g[[2]], start_0.1(d))
  expect_equal(g[[3]], start_0.1(d))
  ## the residual: zero covariances, as before (#71)
  r <- residual_of(par, 3)
  expect_identical(r[off(r)], rep(0, 6))
})

test_that("gibbsf90() writes the same zeros with prior and with fixed_var (#290)", {
  d <- sites_290()
  for (extra in list(list(prior = c(2, 5, -1, 5)), list(fixed_var = 'mean'))) {
    par <- do.call(gibbs_parameters, c(list(cbind(y1, y2, y3) ~ 1, random = ~ block,
                                            data = d), extra))
    ## the option is in the file, so the matrix below is the prior's scale or
    ## the value held
    expect_true(any(grepl(paste0('^OPTION ', names(extra)), par)))
    block <- groups_of(par, 3)[[1]]
    expect_identical(block[off(block)], rep(0, 6))
    expect_equal(diag(block), halfvar(d))
  }
})

test_that("gibbsf90(): a single level with records of two traits keeps their covariance (#290)", {
  d <- sites_290()
  ## one more record, of site 2, in block s1:1
  d <- rbind(d, transform(d[1, ], y1 = NA, y2 = 21.5, id = 37))
  block <- groups_of(gibbs_parameters(cbind(y1, y2, y3) ~ 1, random = ~ block,
                                      data = d), 3)[[1]]
  expect_equal(block[1, 2], start_0.1(d)[1, 2])
  expect_identical(c(block[1, 3], block[2, 3]), c(0, 0))
  expect_equal(diag(block), halfvar(d))
})

test_that("gibbsf90() warns of a non-zero initial covariance of traits that share no level, and keeps it (#290)", {
  d <- sites_290()
  R <- diag(halfvar(d))
  given <- function(G) gibbs_parameters(cbind(y1, y2, y3) ~ 1, random = ~ block,
                                        data = d, var.ini = list(block = G, residuals = R))
  expect_warning(given(start_0.1(d)),
                 "'block'.*y1 and y2, y1 and y3, y2 and y3, so.*gibbsf90\\+ samples it from no information",
                 class = 'breedR_unestimable_covariance')
  ## one pair only, and the value is kept as given
  G <- diag(halfvar(d)); G[1, 3] <- G[3, 1] <- 0.1 * sqrt(G[1, 1] * G[3, 3])
  expect_warning(par <- given(G), "both traits of y1 and y3, so")
  expect_equal(groups_of(par, 3)[[1]], G)
  ## zeros: no warning
  expect_warning(given(diag(halfvar(d))), NA)
})

test_that("gibbsf90() warns of a non-zero residual covariance of traits that no record observes together, and keeps it (#290)", {
  d <- sites_290()
  G <- diag(halfvar(d))
  given <- function(R) gibbs_parameters(cbind(y1, y2, y3) ~ 1, random = ~ block,
                                        data = d, var.ini = list(block = G, residuals = R))
  ## every pair: no record of this design observes two sites
  expect_warning(given(start_0.1(d)),
                 "both traits of y1 and y2, y1 and y3, y2 and y3, so their residual.*gibbsf90\\+ samples it from no information",
                 class = 'breedR_unestimable_residual')
  ## one pair only, and the value is kept as given
  R <- diag(halfvar(d)); R[2, 3] <- R[3, 2] <- 0.1 * sqrt(R[2, 2] * R[3, 3])
  expect_warning(par <- given(R), "both traits of y2 and y3, so their residual")
  expect_equal(residual_of(par, 3), R)
  ## zeros: no warning; and the defaults give none
  expect_warning(given(diag(halfvar(d))), NA)
  expect_warning(gibbs_parameters(cbind(y1, y2, y3) ~ 1, random = ~ block, data = d), NA)
})
