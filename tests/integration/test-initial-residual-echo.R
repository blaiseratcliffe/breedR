### Fits whose echo of the initial residual runs values together (#265) ###
context("Fits whose echo of the initial residual runs values together (#265)")

## The issue's data
issue265_data <- function() {
  set.seed(2); n <- 300
  d <- data.frame(fam = factor(sample(1:30, n, TRUE)))
  fe <- rnorm(30)
  d$y1 <- fe[d$fam] + rnorm(n); d$y2 <- 0.5 * fe[d$fam] + rnorm(n); d$y3 <- rnorm(n)
  d
}

## n rows of numbers after the line `heading`, split on blanks
rows_after <- function(x, heading, n) {
  at <- grep(heading, x, fixed = TRUE)[1]
  do.call(rbind, lapply(strsplit(trimws(x[at + seq_len(n)]), ' +'), as.numeric))
}

## The rows of the inverse AI matrix, by hand, from the parameter file: a row
## for each (co)variance whose initial value is not 0, lower triangle by columns
names_from_start <- function(component, start, traits) {
  ans <- character()
  for (j in seq_along(traits)) for (i in j:length(traits))
    if (start[i, j] != 0)
      ans <- c(ans, if (i == j) paste0(component, '.', traits[i])
               else paste0(component, '.', traits[j], '_', component, '.', traits[i]))
  ans
}

## The echo of the initial residual in the backend's output
echo_lines <- function(fit) {
  at <- grep('Residual (co)variance Matrix', fit$reml$output, fixed = TRUE)
  extract_block(at + 1L, fit$reml$output)
}

## Each row of the inverse AI matrix named as the parameter file written says,
## and at the trait pair whose S.E. the backend prints. Returns the parameter
## file.
check_names <- function(fit, traits = c('y1', 'y2', 'y3')) {
  n <- length(traits)
  par <- readLines(file.path(fit$reml$dir, 'parameters'))
  out <- fit$reml$output
  expected <- c(names_from_start('fam', rows_after(par, '(CO)VARIANCES', n), traits),
                names_from_start('resid', rows_after(par, 'RANDOM_RESIDUAL VALUES', n), traits))
  expect_identical(length(expected), as.integer(sub('.*=', '', grep(
    '# free parameters=', out, value = TRUE))))
  expect_identical(rownames(fit$reml$invAI), expected)
  ## the S.E. are looked up by name: only where the names are there
  if (!identical(rownames(fit$reml$invAI), expected)) return(invisible(par))
  seG <- rows_after(out, 'SE for G', n); seR <- rows_after(out, 'SE for R', n)
  for (nm in expected) {
    ij <- match(sub('^[a-z]+\\.', '', strsplit(nm, '_')[[1]]), traits)
    if (length(ij) == 1L) ij <- c(ij, ij)
    se <- if (startsWith(nm, 'fam.')) seG else seR
    expect_equal(sqrt(fit$reml$invAI[nm, nm]), se[ij[1], ij[2]], tolerance = 1e-4,
                 info = nm)
  }
  invisible(par)
}

test_that("the issue's fit with traits= is returned, its inverse AI matrix named (#265)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")
  R2 <- diag(1, 3); R2[1, 2] <- R2[2, 1] <- 0.05; R2[1, 3] <- R2[3, 1] <- -0.05
  fit <- NULL
  expect_error(fit <- suppressMessages(
    remlf90(cbind(y1, y2, y3) ~ 1, random = ~ fam, data = issue265_data(),
            method = 'ai', var.ini = list(fam = diag(0.5, 3), residuals = R2),
            traits = list(fam = c('y1', 'y2')))), NA)
  skip_if(is.null(fit), 'no fit to check')
  expect_s3_class(fit, 'remlf90')
  expect_identical(echo_lines(fit)[1], '  1.0000     0.50000E-01-0.50000E-01')
  par <- check_names(fit)
  expect_identical(par[which(par == 'RANDOM_RESIDUAL VALUES') + 1:3],
                   c('1 0.05 -0.05', '0.05 1 0', '-0.05 0 1'))
})

test_that("default initial variances can run values together as well (#265)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")
  ## three traits of small variance and weak correlation: the default residual
  ## start has small covariances, one of them negative
  set.seed(7); n <- 300
  d <- data.frame(fam = factor(sample(1:30, n, TRUE)))
  for (y in c('y1', 'y2', 'y3'))
    d[[y]] <- rnorm(30, sd = .15)[d$fam] + rnorm(n, sd = .3)
  fit <- NULL
  expect_error(fit <- suppressMessages(
    remlf90(cbind(y1, y2, y3) ~ 1, random = ~ fam, data = d, method = 'ai',
            traits = list(fam = c('y1', 'y2')))), NA)
  skip_if(is.null(fit), 'no fit to check')
  ## the premise: a negative value in E notation right after another
  expect_match(echo_lines(fit), 'E-0[0-9]-0\\.', all = FALSE)
  check_names(fit)
})

test_that("a run-together start of covariances no record observes is warned of, and named (#214, #265)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")
  set.seed(214)
  fam <- factor(sample(20, 300, replace = TRUE))
  site <- rep(1:3, each = 100)
  u <- matrix(rnorm(60), 20) %*% chol(matrix(.6, 3, 3) + diag(.4, 3))
  y <- 10 * site + u[cbind(as.integer(fam), site)] + rnorm(300, sd = 1.5)
  dat <- data.frame(fam = fam)
  for (s in 1:3) dat[[paste0('y', s)]] <- ifelse(site == s, y, NA)
  G0 <- matrix(.3, 3, 3); diag(G0) <- 1
  R0 <- matrix(-0.05, 3, 3); diag(R0) <- 2
  expect_warning(fit <- suppressMessages(
    remlf90(cbind(y1, y2, y3) ~ 1, random = ~ fam, data = dat,
            var.ini = list(fam = G0, residuals = R0))),
    'y1 and y2, y1 and y3, y2 and y3, .*cannot be estimated')
  ## the premise: a negative value in E notation right after another
  expect_match(echo_lines(fit), 'E-01-0\\.', all = FALSE)
  check_names(fit)
  ## the covariances held at 0 have rows of zeros
  skip_if(is.null(rownames(fit$reml$invAI)), 'inverse AI matrix not named')
  cov_names <- c('resid.y1_resid.y2', 'resid.y1_resid.y3', 'resid.y2_resid.y3')
  expect_true(all(fit$reml$invAI[cov_names, ] == 0))
})
