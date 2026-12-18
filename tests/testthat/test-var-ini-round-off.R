### Singular initial variances are refused whatever the sign of round-off (#289) ###
context("Singular initial variances and round-off (#289)")

## The smallest eigenvalue that eigen() computes for a singular matrix is
## round-off, positive or negative depending on the entries, their order and
## the LAPACK build. Every matrix below is shown singular, or positive
## definite, by exact integer arithmetic done here, never by eigen() or by the
## function under test: the expectations hold whichever sign the round-off
## takes, since on the correlation scale it is below 1e-14 in absolute value,
## far from the threshold of 1e-12.

## Exact determinant of a small integer matrix, by cofactors
det_int <- function(M) {
  stopifnot(all(M == round(M)), nrow(M) == ncol(M))
  if (nrow(M) == 1L) return(M[1, 1])
  sum(vapply(seq_len(ncol(M)), function(j)
    (-1)^(j + 1) * M[1, j] * det_int(M[-1, -j, drop = FALSE]), 0))
}
## Positive definite, exactly: every leading principal minor positive
pd_exact <- function(M)
  all(vapply(seq_len(nrow(M)),
             function(i) det_int(M[1:i, 1:i, drop = FALSE]), 0) > 0)

refused <- function(S, ...)
  inherits(try(validate_variance(S, ...), silent = TRUE), 'try-error')

## Complete records of nrow(H) traits whose sample covariance is 2 H, up to
## round-off: half of it is the default initial variance before rounding
with_halfcov <- function(H, n = 60) {
  set.seed(289)
  k <- nrow(H)
  z <- qr.Q(qr(cbind(1, matrix(stats::rnorm(k * n), n))))[, 1 + seq_len(k)]
  (z * sqrt(n - 1)) %*% chol(2 * H)
}

## The issue's matrix: (0.4, 0.3) %o% (0.4, 0.3) x 1000, exact integers
S289 <- matrix(c(160, 120, 120, 90), 2)

## Positive definite, but with a correlation of 1 - 1e-13, inside the band
## that is refused: its smallest correlation eigenvalue is about 1e-13. The
## covariance c is a double strictly between 0 and 120, and 160 x 90 = 120^2,
## so its determinant 160 x 90 - c^2 is positive exactly. Its smallest
## eigenvalue, about 1e-11, is far above round-off: accepted by a test of
## eigen() > 0 on any build.
c_band <- 120 * (1 - 1e-13)
S_band <- matrix(c(160, c_band, c_band, 90), 2)


test_that("a singular var.ini is refused, whatever the sign of its round-off (#289)", {
  expect_identical(det_int(S289), 0)
  ## Scaled by powers of 2 it stays exactly singular in binary
  for (s in c(1, 2^-20, 2^20))
    expect_error(validate_variance(S289 * s, what = 'block',
                                   where = 'var.ini specification'),
                 'block must be a SPD matrix in the var.ini specification')
  ## As decimals, 0.16, 0.12 and 0.09: singular, and each double within
  ## round-off of its decimal
  expect_error(validate_variance(S289 / 1000, what = 'block',
                                 where = 'var.ini specification'),
               'block must be a SPD matrix in the var.ini specification')

  ## Rank-deficient matrices of 2 to 4 traits, S = D L L' D with integer L
  ## and D a power of 2 for each trait: exactly singular in binary too
  set.seed(2890)
  n_tried <- 0
  for (i in 1:200) {
    k <- sample(2:4, 1)
    L <- matrix(sample(-3:3, k * (k - 1), TRUE), k, k - 1)
    L <- L[, seq_len(sample(k - 1, 1)), drop = FALSE]
    M <- tcrossprod(L)
    if (any(diag(M) == 0)) next   # a zero variance is refused for another reason
    expect_identical(det_int(M), 0)
    D <- diag(2^sample(-10:10, k, TRUE), k)
    expect_true(refused(D %*% M %*% D))
    n_tried <- n_tried + 1
  }
  expect_gt(n_tried, 150)
})

test_that("the threshold is 1e-12 on the correlation scale (#289)", {
  expect_true(c_band > 0 && c_band < 120)
  expect_error(validate_variance(S_band), 'must be a SPD matrix')
  ## Two traits correlated r: the eigenvalues of the correlation matrix are
  ## 1 - |r| and 1 + |r|. Round-off in r and in the eigenvalues is about
  ## 1e-16, far below the distance of 1e-14 between these two r and the
  ## threshold, whatever the variances.
  for (g in c(1.01e-12, 0.99e-12)) for (sg in c(1, -1))
    for (sd in list(c(1, 1), c(1e3, 1e-3), c(1e-100, 1e100),
                    sqrt(c(3.7, 0.021)))) {
      r <- sg * (1 - g)
      S <- diag(sd) %*% matrix(c(1, r, r, 1), 2) %*% diag(sd)
      expect_identical(refused(S), g < 1e-12)
    }
  ## A bare number is a 1 x 1 matrix
  expect_true(is_positive_definite(0.5))
  expect_false(is_positive_definite(0))
  expect_false(is_positive_definite(-1))
})

test_that("check_var.ini() refuses a singular term or residual variance (#289)", {
  response <- cbind(y1 = c(1, 3, 2, 5, 4, 6), y2 = c(2, 1, 4, 3, 6, 5))
  expect_error(check_var.ini(list(block = S289, residuals = diag(2)),
                             ~ block, response),
               'block must be a SPD matrix in the var.ini specification')
  expect_error(check_var.ini(list(block = diag(2), residuals = S289),
                             ~ block, response),
               'residuals must be a SPD matrix in the var.ini specification')
  ## Positive definite, within 1e-12 of singular on the correlation scale
  expect_error(check_var.ini(list(block = S_band, residuals = diag(2)),
                             ~ block, response),
               'block must be a SPD matrix in the var.ini specification')
  expect_error(check_var.ini(list(block = diag(2), residuals = S_band),
                             ~ block, response),
               'residuals must be a SPD matrix in the var.ini specification')
})

test_that("a singular active block of a restricted effect is refused (#289)", {
  S <- matrix(0, 3, 3)
  S[c(1, 3), c(1, 3)] <- S289
  S[2, 2] <- 7                              # an inactive trait: ignored
  active <- c(y1 = TRUE, y2 = FALSE, y3 = TRUE)
  expect_error(validate_variance(S, what = 'rep', active = active),
               "The active covariance block for 'rep' must be SPD \\(traits: y1, y3\\)")
  S[c(1, 3), c(1, 3)] <- S_band
  expect_error(validate_variance(S, what = 'rep', active = active),
               "The active covariance block for 'rep' must be SPD \\(traits: y1, y3\\)")
  S[c(1, 3), c(1, 3)] <- S289
  ## Positive definite by its leading minors, 160 and 160 x 91 - 120^2 = 160
  S[3, 3] <- 91
  expect_true(pd_exact(S[c(1, 3), c(1, 3)]))
  expect_true(validate_variance(S, what = 'rep', active = active))
})

test_that("strongly correlated traits are accepted, whatever their units (#289)", {
  ## Equicorrelated, with integer entries a on the diagonal and b off it. Its
  ## leading minors are (a - b)^(i - 1) (a + (i - 1) b), all positive when
  ## a - b and every a + (i - 1) b are: the correlation b / a is then valid.
  ## The smallest eigenvalue of the correlation matrix is 1e-6 or more here.
  for (k in 2:4) {
    for (ab in list(c(100, 99), c(1000, 999), c(10^4, 10^4 - 1),
                    c(10^6, 10^6 - 1),
                    ## correlation -1/(k - 1) + 1e-6
                    c((k - 1) * 10^6, -10^6 + (k - 1)))) {
      a <- ab[1]; b <- ab[2]
      expect_true(a - b > 0 && all(a + (seq_len(k) - 1) * b > 0))
      R <- matrix(b, k, k); diag(R) <- a
      for (v in list(1, c(1, 1e6), c(1, 1e12), c(1e-6, 1e6))) {
        ## A positive diagonal scaling keeps it positive definite
        D <- diag(sqrt(rep(v, length.out = k)), k)
        expect_true(validate_variance(D %*% (R / a) %*% D))
      }
    }
  }
  ## A single variance of any positive size
  for (s in c(1e-300, 1e-12, 1, 1e12)) expect_true(validate_variance(s))
})

test_that("the default is not rounded to two digits that make it singular (#289)", {
  ## Half the covariance: 0.16, 0.11988, 0.09 (correlation 0.999). To two and
  ## three digits it is S289 / 1000, singular; to four, positive definite.
  H <- matrix(c(0.16, 0.11988, 0.11988, 0.09), 2)
  x <- with_halfcov(H)
  expect_equal(stats::var(x)/2, H, tolerance = 1e-12)
  expect_identical(det_int(round(signif(H, 2) * 100)), 0)
  expect_identical(det_int(round(signif(H, 3) * 1000)), 0)
  N4 <- round(signif(H, 4) * 10000)
  expect_true(pd_exact(N4))                  # 1600 and 1600 x 900 - 1199^2

  v1 <- default_initial_variance(x, dim = 1, cor.effect = 0.1, digits = 2)
  expect_identical(unname(v1), N4 / 10000)
  ## Two effects: psi %x% H, singular to two and three digits as H is, and
  ## psi %x% signif(H, 4) to four, positive definite as both factors are
  psi <- matrix(c(1, 0.1, 0.1, 1), 2)
  v2 <- default_initial_variance(x, dim = 2, cor.effect = 0.1, digits = 2)
  expect_identical(unname(v2), signif(kronecker(psi, N4 / 10000), 4))
})

test_that("a later rounding step does not keep a singular default (#289)", {
  ## The issue's three traits, correlated 0.999 with alternating signs:
  ## singular to two digits, and to three, where row 3 is minus row 2
  H <- matrix(c( 0.365657, -0.366070,  0.366045,
                -0.366070,  0.367317, -0.366928,
                 0.366045, -0.366928,  0.367480), 3)
  x <- with_halfcov(H)
  expect_equal(stats::var(x)/2, H, tolerance = 1e-12)
  expect_identical(det_int(round(signif(H, 2) * 100)), 0)
  N3 <- round(signif(H, 3) * 1000)
  expect_identical(N3[3, ], -N3[2, ])
  expect_identical(det_int(N3), 0)
  N4 <- round(signif(H, 4) * 10000)
  expect_true(pd_exact(N4))

  v <- default_initial_variance(x, dim = 1, cor.effect = 0.1, digits = 2)
  expect_identical(unname(v), N4 / 10000)
})

test_that("a default that no rounding makes positive definite is refused as before (#289)", {
  ## The second trait is 0.75 times the first: half their covariance is
  ## S289 / 1000 to every number of digits up to 14, and within round-off of
  ## it to 15
  x1 <- with_halfcov(matrix(0.16))[, 1]
  x <- cbind(x1, 0.75 * x1)
  H <- unname(stats::var(x))/2
  for (d in 2:14) expect_identical(signif(H, d), S289 / 1000)
  v <- default_initial_variance(x, dim = 1, cor.effect = 0.1, digits = 2)
  expect_identical(unname(v), S289 / 1000)
  expect_error(validate_variance(v), "must be a SPD matrix")
})

test_that("a default within 1e-12 of singular at every digit count is refused (#289)", {
  ## Half covariance 0.16, 0.12 (1 - 1e-13), 0.09: a correlation of
  ## 1 - 1e-13. To 2 to 13 digits it is S289 / 1000, singular; to 14 and 15
  ## positive definite (0 < c < 0.12, and 0.16 x 0.09 = 0.12^2) but still
  ## within 1e-12 of singular: 1 - c / 0.12 < 1e-12. So no digit count
  ## would pass, and the default, itself within 1e-12 of singular before
  ## rounding, is rounded to 2 digits and refused.
  c13 <- 0.12 * (1 - 1e-13)
  x <- with_halfcov(matrix(c(0.16, c13, c13, 0.09), 2))
  H <- unname(stats::var(x))/2
  for (d in 2:13) expect_identical(signif(H, d), S289 / 1000)
  for (d in 14:15) {
    N <- round(signif(H, d) * 10^d)
    expect_identical(diag(N), c(16, 9) * 10^(d - 2))
    expect_true(N[1, 2] > 0 && N[1, 2] < 12 * 10^(d - 2))
    expect_true(12 * 10^(d - 2) - N[1, 2] < 12 * 10^(d - 2) * 1e-12)
  }
  v <- default_initial_variance(x, dim = 1, cor.effect = 0.1, digits = 2)
  expect_identical(unname(v), S289 / 1000)
  expect_error(validate_variance(v), "must be a SPD matrix")
})

test_that("a default singular before rounding is rounded to two digits, with no search (#289)", {
  ## Two records: half their covariance is delta delta', of rank 1. With
  ## these dyadic values every step of var() is exact in binary.
  delta <- c(3.75, -4.25)
  x <- rbind(delta, -delta, deparse.level = 0)
  H <- unname(stats::var(x))/2
  expect_identical(H, outer(delta, delta))
  expect_identical(det_int(H * 16), 0)
  ## To two digits, 14, -16 and 18: indefinite, 14 x 18 - 16^2 = -4. To three,
  ## 14.1, -15.9 and 18.1: positive definite by its minors 141 and
  ## 141 x 181 - 159^2 = 240, so a search for more digits would stop there.
  N2 <- signif(H, 2)
  expect_identical(det_int(N2), -4)
  expect_true(pd_exact(round(signif(H, 3) * 10)))
  ## Also for two effects, psi %x% H: singular before rounding, as H is
  psi <- matrix(c(1, 0.1, 0.1, 1), 2)
  for (dim in 1:2) {
    v <- default_initial_variance(x, dim = dim, cor.effect = 0.1, digits = 2)
    expect_identical(unname(v), signif(kronecker(psi[1:dim, 1:dim], N2), 2))
    expect_error(validate_variance(v), "must be a SPD matrix")
  }
})

test_that("pairwise_halfvar() does not return a default that rounding made singular (#289)", {
  ## Half variances 1.649 and 0.904 and half covariance 1.151: a
  ## correlation of 0.943, so the smallest eigenvalue of the correlation
  ## matrix, 0.057, is above the first bending target 0.05, and nothing is
  ## bent. To two digits that is S289 / 100, singular.
  H <- matrix(c(1.649, 1.151, 1.151, 0.904), 2)
  x <- with_halfcov(H)
  expect_equal(stats::var(x)/2, H, tolerance = 1e-12)
  expect_identical(round(signif(H, 2) * 100), S289)
  ## Bent to the next target 0.1, the correlation is 0.9 and the half
  ## covariance 0.9 x sqrt(1.649 x 0.904) = 1.099: to two digits 1.6, 1.1
  ## and 0.9, positive definite by its minors 16 and 16 x 9 - 11^2
  N <- matrix(c(16, 11, 11, 9), 2)
  expect_true(pd_exact(N))
  expect_identical(pairwise_halfvar(x, digits = 2), N / 10)
})

test_that("a resumed fit does not start from a round with a singular matrix (#289)", {
  mat <- function(m, fmt = "%13.5G") apply(m, 1L, function(z)
    paste0(" ", paste(sprintf(fmt, z), collapse = " ")))
  rnd <- function(i, G, fmt = "%13.5G")
    c(paste(" In round", i, "convergence= 0.1"),
      " new R", mat(diag(2)), " new G", mat(G, fmt))
  log <- c(" BLUPF90+ ver. 2.76", " Number of Traits 2", " Number of Effects 1",
           " Residual (co)variance Matrix", mat(diag(2)),
           rnd(1, matrix(c(2, 1, 1, 2), 2)), rnd(2, S289), " solutions stored")
  ## Round 1's G is positive definite by its minors 2 and 3
  expect_true(pd_exact(matrix(c(2, 1, 1, 2), 2)))
  ck <- last_reml_checkpoint(log, n_groups = 1L)
  expect_identical(attr(ck, 'round'), 1L)
  expect_equal(unname(ck[[1]]), matrix(c(2, 1, 1, 2), 2))
  ## Round 2's G within 1e-12 of singular, printed to full precision
  log <- c(" BLUPF90+ ver. 2.76", " Number of Traits 2", " Number of Effects 1",
           " Residual (co)variance Matrix", mat(diag(2)),
           rnd(1, matrix(c(2, 1, 1, 2), 2)), rnd(2, S_band, "%24.17E"),
           " solutions stored")
  ck <- last_reml_checkpoint(log, n_groups = 1L)
  expect_identical(attr(ck, 'round'), 1L)
})
