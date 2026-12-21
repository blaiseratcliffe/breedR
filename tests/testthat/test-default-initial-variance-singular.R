### Default initial variance when the records observing every trait have a singular covariance (#297) ###
context("Default initial variance from a singular complete-record covariance (#297)")

## The issue's data: nc records observing all k traits, then n1 records
## observing one trait each, the generator of the issue verbatim for k = 3,
## nc = 2
gen297 <- function(seed, k, nc, n1 = 60) {
  set.seed(seed)
  x <- matrix(stats::rnorm((nc + n1) * k, 10, 2), nc + n1)
  for (i in nc + seq_len(n1)) x[i, -sample(k, 1)] <- NA
  colnames(x) <- paste0('y', seq_len(k))
  x
}
## A trait that is the sum of the two others, on every record
dep297 <- function(seed) {
  set.seed(seed)
  d <- data.frame(y1 = stats::rnorm(100, 10, 2), y2 = stats::rnorm(100, 5, 1))
  d$y3 <- d$y1 + d$y2
  as.matrix(d)
}

## Smallest eigenvalue of the correlation matrix of S, from base R
min_cor_eigen <- function(S) {
  S <- unname(as.matrix(S))
  min(eigen(S / sqrt(outer(diag(S), diag(S))), symmetric = TRUE,
            only.values = TRUE)$values)
}

## The rule of #71 for fewer than two complete records, restated: each
## variance half the trait's sample variance over its own records; each
## correlation that of the records observing both traits (0.1 for fewer than
## two such records, or when one trait is constant on them); the correlations
## shrunk toward 0 by one common factor for a smallest eigenvalue of 0.05
## (then 0.1, 0.2, ... if rounding to two significant digits breaks it)
pairwise_bent <- function(x, digits = 2) {
  x <- unname(as.matrix(x))
  k <- ncol(x)
  s2 <- vapply(seq_len(k), function(j) stats::var(x[, j], na.rm = TRUE), 0)/2
  R <- diag(k)
  for (i in seq_len(k)) for (j in seq_len(k)) if (i != j) {
    both <- !is.na(x[, i]) & !is.na(x[, j])
    r <- if (sum(both) < 2) NA else suppressWarnings(stats::cor(x[both, i], x[both, j]))
    R[i, j] <- if (is.na(r) || r == 0) 0.1 else r
  }
  mu <- min(eigen(R, symmetric = TRUE, only.values = TRUE)$values)
  for (eps in c(0.05, 0.1, 0.2, 0.4, 0.8)) {
    lambda <- if (mu >= eps) 0 else (eps - mu)/(1 - mu)
    S <- signif(((1 - lambda) * R + diag(lambda, k)) * sqrt(outer(s2, s2)), digits)
    if (min_cor_eigen(S) > 1e-12) return(S)
  }
  stop('not reached for these data')
}

## remlf90() up to the parameter file, written by the package's own writer
## into a directory of the test: no binaries involved. Returns its lines.
write_parameters <- function(...) {
  pardir <- tempfile('issue297-')
  dir.create(pardir)
  on.exit(unlink(pardir, recursive = TRUE))
  real_write <- write.progsf90
  local_mocked_bindings(
    check_progsf90 = function(...) TRUE,
    write.progsf90 = function(pf90, dir) {
      real_write(pf90, pardir)
      stop('parameter file reached')
    },
    .package = 'breedR')
  expect_error(suppressMessages(remlf90(...)), 'parameter file reached')
  f <- file.path(pardir, 'parameters')
  if (file.exists(f)) readLines(f) else character()
}
## The k x k matrix after 'RANDOM_RESIDUAL VALUES', read as numbers (NULL if
## the file was not written)
residual_of <- function(par, k) {
  at <- which(par == 'RANDOM_RESIDUAL VALUES')
  if (length(at)) unname(as.matrix(utils::read.table(text = par[at + seq_len(k)])))
}

msg297 <- 'Could not build the default initial variances'


test_that("the issue's two complete records have a singular covariance, of rank one (#297)", {
  ## Facts about the inputs, true before #297 too
  x <- gen297(1, 3, 2)
  cc <- x[stats::complete.cases(x), ]
  expect_identical(nrow(cc), 2L)
  ## Two records: their sample covariance is (x1 - x2)(x1 - x2)' / 2
  expect_equal(unname(stats::var(cc)), tcrossprod(cc[1, ] - cc[2, ])/2)
  ## y3 = y1 + y2: (1, 1, -1) is in the null space of the covariance
  expect_equal(unname(drop(stats::var(dep297(2)) %*% c(1, 1, -1))), c(0, 0, 0))
})

test_that("the issue's example gets an error that says why the default cannot be built (#297)", {
  x <- gen297(1, 3, 2)
  ## Before #297: two digits of the singular matrix, refused later as a var.ini
  expect_error(default_initial_variance(x, dim = 1, cor.effect = 0.1, digits = 2),
               paste0(msg297, '.*2 records that observe all 3 traits is singular',
                      '.*fewer than 4 such records'))
  ## It says what the user can do, and nothing about what the data can give
  msg <- tryCatch(default_initial_variance(x, digits = 2), error = conditionMessage)
  expect_true(endsWith(msg, paste(
    'traits is singular (fewer than 4 such records). Give var.ini (and the',
    'var.ini of each component) to start from values of your own, or remove',
    'a trait if the records that observe the others have a covariance matrix',
    'that is not singular.')))
  expect_error(default_initial_variance(x, dim = 2, cor.effect = 0.1, digits = 2),
               msg297)
  ## Also without rounding
  expect_error(default_initial_variance(x), msg297)
})

test_that("remlf90() stops with that error, not one about var.ini (#297)", {
  x <- as.data.frame(gen297(1, 3, 2))
  ## Before #297: 'residuals must be a SPD matrix in the var.ini specification'
  expect_error(remlf90(cbind(y1, y2, y3) ~ 1, data = x), msg297)
  x$bl <- factor(rep(1:4, length.out = nrow(x)))
  expect_error(remlf90(cbind(y1, y2, y3) ~ 1, random = ~ bl, data = x), msg297)
})

test_that("a singular default that rounding let pass gets that error too (#297)", {
  ## Two and three complete records of three traits, and a trait that is the
  ## sum of the two others: singular before rounding, positive definite to two
  ## digits, so that before #297 the rounded matrix was the default
  for (x in list(gen297(5, 3, 2), gen297(2, 3, 3), dep297(2), dep297(4))) {
    H <- unname(stats::var(x, na.rm = TRUE))/2
    expect_lt(min_cor_eigen(H), 1e-12)
    expect_gt(min_cor_eigen(signif(H, 2)), 1e-12)
    expect_error(default_initial_variance(x, dim = 1, cor.effect = 0.1, digits = 2),
                 msg297)
  }
  expect_error(default_initial_variance(gen297(2, 3, 3), digits = 2),
               '3 records that observe all 3 traits is singular')
  expect_error(default_initial_variance(dep297(2), digits = 2),
               'linear combination of others in them')
})

test_that("dependent traits whose rounded default was refused get that error (#297)", {
  x <- dep297(3)
  H <- unname(stats::var(x))/2
  expect_lt(min_cor_eigen(H), 1e-12)
  expect_lt(min_cor_eigen(signif(H, 2)), 0)
  expect_error(default_initial_variance(x, dim = 1, cor.effect = 0.1, digits = 2),
               paste0(msg297, '.*100 records that observe all 3 traits is singular',
                      '.*linear combination of others in them'))
})

test_that("a trait constant on the complete records only is not called constant (#297)", {
  x <- gen297(1, 3, 5)
  x[stats::complete.cases(x), 1] <- 10
  expect_gt(stats::var(x[, 1], na.rm = TRUE), 0)
  ## Before #297: 'Trait 1 is constant.'
  expect_error(default_initial_variance(x, digits = 2), msg297)
})

test_that("gibbsf90() stops with that error too (#297)", {
  x <- as.data.frame(gen297(1, 3, 2))
  bin <- breedR_workdir()
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  ## Before #297: 'residuals must be a SPD matrix in the var.ini specification'
  expect_error(gibbsf90(cbind(y1, y2, y3) ~ 1, data = x, breedR.bin = bin,
                        n_samples = 10L), msg297)
})

test_that("defaults from a positive definite complete-record covariance are unchanged (#297)", {
  ## The formula before #297, restated: half the complete-record covariance to
  ## the fewest significant digits from two that keep it positive definite
  ## (#201, #289), or the pairwise rule without two complete records. k + 1
  ## complete records are enough, however many records observe one trait only.
  for (k in 3:4) for (nc in c(0, 1, k + 1, k + 4, 10)) for (s in 1:10) {
    x <- gen297(s, k, nc)
    v <- unname(default_initial_variance(x, dim = 1, cor.effect = 0.1, digits = 2))
    H <- unname(stats::var(x, na.rm = TRUE))/2
    expected <- if (nc < 2) pairwise_bent(x) else {
      expect_gt(min_cor_eigen(H), 1e-12)
      d <- 2
      while (min_cor_eigen(signif(H, d)) <= 1e-12) d <- d + 1
      signif(H, d)
    }
    expect_equal(v, expected, tolerance = 1e-14)
  }
  ## A trait constant on every record of its own is reported as before
  x <- gen297(1, 3, 5)
  x[!is.na(x[, 2]), 2] <- 4
  expect_error(default_initial_variance(x, digits = 2), 'Trait 2 is constant.')
})

test_that("a var.ini given for such data is used as given (#297)", {
  x <- as.data.frame(gen297(1, 3, 2))
  vi <- diag(c(1.8, 1.5, 1.9))
  par <- write_parameters(cbind(y1, y2, y3) ~ 1, data = x,
                          var.ini = list(residuals = vi))
  expect_identical(residual_of(par, 3), vi)
})

test_that("a default made not positive definite by cor.trait is rounded with no search (#289)", {
  ## cor.trait = -0.5 for three traits: the correlation matrix has the
  ## eigenvalue 1 - 2 x 0.5 = 0, so the matrix is singular before rounding
  ## (the data's own covariance is positive definite). To two digits it is
  ## indefinite, to three positive definite: a search for more digits would
  ## stop at three, but #289 rounds a matrix singular before rounding to
  ## `digits` with no search.
  x <- gen297(11, 3, 10)
  h <- diag(unname(stats::var(x, na.rm = TRUE)))/2
  C <- matrix(-0.5, 3, 3) + diag(1.5, 3)
  S <- sqrt(outer(h, h)) * C
  expect_gt(min_cor_eigen(unname(stats::var(x, na.rm = TRUE))), 1e-12)
  expect_lt(min_cor_eigen(signif(S, 2)), -1e-3)
  expect_gt(min_cor_eigen(signif(S, 3)), 1e-12)
  v <- default_initial_variance(x, cor.trait = -0.5, digits = 2)
  expect_equal(unname(v), signif(S, 2), tolerance = 1e-14)
})

## A competition model on 200 trees of globulus, with three traits of which
## the third is the sum of the two others on every record. Every var.ini of
## the model is given; pec is given as `pec`, or left out.
competition297 <- function(seed, pec) {
  g <- globulus[1:200, ]
  set.seed(seed)
  g$y1 <- stats::rnorm(200, 10, 2)
  g$y2 <- stats::rnorm(200, 5, 1)
  g$y3 <- g$y1 + g$y2
  vi <- diag(1.5, 3) + 0.2 - diag(0.2, 3)
  genetic <- list(model = 'competition', pedigree = g[, 1:3], id = 'self',
                  coordinates = g[, c('x', 'y')],
                  var.ini = kronecker(matrix(0.1, 2, 2) + diag(0.9, 2), vi))
  if (!missing(pec)) genetic$pec <- pec
  list(fixed = cbind(y1, y2, y3) ~ 1, genetic = genetic,
       data = g, var.ini = list(residuals = vi))
}

test_that("a competition model without pec does not build the default of pec (#297)", {
  ## Seeds 2, 4 and 5 ran before #297 (two digits of the singular default of
  ## the pec it does not have happened to be positive definite); 1, 3 and 6
  ## stopped with 'pec$var.ini must be a SPD matrix'. All now reach the
  ## parameter file: every var.ini of the model is given.
  for (s in 1:6) {
    sp <- competition297(s)
    H <- unname(stats::var(as.matrix(sp$data[, c('y1', 'y2', 'y3')])))/2
    expect_lt(min_cor_eigen(H), 1e-12)
    par <- suppressWarnings(do.call(write_parameters, sp))
    expect_true(length(par) > 0)
    ## The same file as with a var.ini of its own for the absent pec, which
    ## is never used
    par0 <- suppressWarnings(do.call(write_parameters, competition297(
      s, pec = list(present = FALSE, var.ini = diag(1.5, 3)))))
    expect_identical(par, par0)
  }
})

test_that("a competition model with pec and no var.ini still stops with that error (#297)", {
  sp <- competition297(2, pec = TRUE)
  sp$genetic$var.ini <- sp$var.ini <- NULL
  expect_error(suppressMessages(do.call(remlf90, sp)), msg297)
})
