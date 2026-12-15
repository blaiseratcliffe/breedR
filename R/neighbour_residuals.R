#' Residuals against the residuals of the neighbouring trees
#'
#' Pairs the residual of each tree with the weighted mean of the residuals of
#' its neighbours and gives the correlation between the two. For a model
#' without effects that neighbouring trees share, a negative correlation is a
#' sign of competition and a positive one of spatial dependence at short range
#' that the model has not taken up, and the correlation comes with a test. The
#' residuals of a model with a spatial effect, blocks or competition effects
#' are correlated between neighbours even when the model is right and there
#' is no competition: for such a model the test does not apply and the
#' correlation cannot be read in this way. See the section Interpretation.
#'
#' @details
#' The neighbours of a tree are those of the competition model of
#' \code{\link{remlf90}}: the trees next to it on the grid in the eight
#' directions (N, NE, E, SE, S, SW, W and NW). They are found from the
#' coordinates with the code of that model, so the model in \code{x} need not
#' have a competition component.
#'
#' The value paired with the residual \eqn{e_i} of tree \eqn{i} is the
#' weighted mean of the residuals of its neighbours,
#' \deqn{m_i = \frac{\sum_j d_{ij}^{-\alpha} e_j}{\sum_j d_{ij}^{-\alpha}},}{%
#' m_i = sum_j d_ij^(-alpha) e_j / sum_j d_ij^(-alpha),}
#' where the sums are over the neighbours \eqn{j} that have a residual,
#' \eqn{d_{ij}} is the distance between the two trees and \eqn{\alpha} is
#' \code{decay}. The weights are those of a competition model with that decay,
#' apart from their scale: there the squares of the weights of a tree add up
#' to one, here the weights add up to one. They are the weights of the
#' competition model fitted in \code{x} only if \code{decay} is given the
#' \code{competition_decay} of that fit: the function does not take it from
#' the fit. A mean has the same expectation whatever the number of
#' neighbours, so the values of trees at the border, which have three or five
#' neighbours, are on the scale of those of the other trees, and the result
#' does not change when a constant is added to all the residuals, apart from
#' rounding, which matters only for a constant many orders of magnitude
#' larger than the spread of the residuals. Its variance does depend on the
#' number of neighbours: for independent residuals of variance
#' \eqn{\sigma^2} it is
#' \eqn{\sigma^2 \sum_j w_{ij}^2}, with \eqn{w_{ij}} the weights scaled to add
#' up to one, which for \code{decay = 1} and the same spacing in both
#' directions is \eqn{0.13 \sigma^2} with eight neighbours, \eqn{0.21 \sigma^2}
#' with five and \eqn{0.34 \sigma^2} with three. The cloud of points is
#' therefore wider for the trees with few neighbours.
#'
#' A record with a missing residual (\code{NA}), which is what a record with a
#' missing response has, is left out of the means of its neighbours, whose
#' remaining weights are scaled to add up to one. It makes no pair itself,
#' and neither does a tree none of whose neighbours has a residual. A record
#' with a missing coordinate has no position: it has no neighbours and is the
#' neighbour of no tree. All of them keep their row in the element
#' \code{pairs} of the result, which has the records in the order of the
#' data, so that it can be put side by side with the data.
#'
#' The positions must form a regular grid with at least three rows and three
#' columns, as for the competition model, with every position a whole number
#' of spacings away from the first one, and with no more than one record at a
#' position. Empty positions, rows and columns are allowed. Values that are
#' \code{NaN} or infinite are refused, and so are values that are all the
#' same, or so small or so large that their variance cannot be computed, for
#' which there is no correlation.
#'
#' @section The correlation and its test:
#' The correlation is Pearson's, between \eqn{e_i} and \eqn{m_i}, over the
#' \eqn{n} trees that have both. Write \eqn{W} for the \eqn{n \times n}{n x n}
#' matrix of the weights \eqn{w_{ij}}, \eqn{M} for the matrix that centres a
#' vector on its mean, and \eqn{K = M (W + W') M / 2}. The correlation is
#' \eqn{e' M W e / \sqrt{e' M e \cdot e' W' M W e}}{e'MWe / sqrt(e'Me e'W'MWe)}.
#' For independent normal residuals with the same variance, and with the
#' denominator replaced by its expectation, it has mean
#' \eqn{-1 / \sqrt{(n - 1) tr(W' M W)}}{-1 / sqrt((n - 1) tr(W'MW))} and
#' variance \eqn{2 tr(K^2) / ((n - 1) tr(W' M W))}. These approximations are
#' the \code{null.mean} and the square of the \code{null.sd} of the result.
#' The test compares the correlation with a normal distribution with that
#' mean and standard deviation, and is two-sided. It is a test for independent
#' values: the section Interpretation says for which models the residuals are
#' near enough to that.
#'
#' That variance is close to \eqn{2 / n}, twice that of a correlation between
#' \eqn{n} independent pairs: the pairs are not independent, because each
#' tree is a neighbour of its neighbours, so the product of the residuals of
#' two neighbouring trees enters the sum twice. \code{\link[stats]{cor.test}}
#' on the pairs ignores this. On independent normal values it rejected a true
#' null hypothesis at the 5\% level in 16 to 21\% of 3000 simulated samples on
#' each of five layouts of 36 to 500 trees, with and without empty positions
#' and missing values, where the test of this function rejected in 4.6 to
#' 5.3\%. The mean is a little more negative than the approximation says
#' (-0.035 against -0.026 on a 10 by 10 grid), which makes the test slightly
#' more ready to reject on the negative side than on the positive side.
#'
#' The slope of the regression of \eqn{m_i} on \eqn{e_i} is Moran's \eqn{I}
#' of the residuals with these weights (Cliff and Ord, 1981), and the plot is,
#' with its axes exchanged, the Moran scatterplot of Anselin (1996).
#'
#' @section Interpretation:
#' What the correlation says depends on the model that the residuals come
#' from. A model with effects that neighbouring trees share leaves residuals
#' that are correlated between neighbours when the model is right and there
#' is no competition. Effects that make neighbours alike, which are blocks, a
#' splines effect and an autoregressive effect with positive autocorrelation,
#' make the correlation negative: in 250 simulated trials of 100 trees without
#' competition, each fitted with a model that was right for its data, the
#' mean correlation was -0.31 with an autoregressive spatial effect of
#' autocorrelation 0.8 and -0.11 with four fixed blocks of 25 trees, and the
#' test of this function rejected at the 5\% level in 57\% and in 10\% of the
#' trials. Effects that make neighbours differ can make it positive. One is
#' an autoregressive effect with negative autocorrelation: for one of -0.5 in
#' both directions and a variance equal to the residual one, the formula
#' given below puts the correlation of a model that is right at 0.21. The
#' others are those of a competition model: fitted to 38 data sets simulated
#' from it, the competition model left residuals with a mean correlation of
#' 0.31, from 0.00 to 0.50 and positive in 37 of them. How far the
#' correlation is moved depends on the size of the effects: little by an
#' effect of small variance. For such a model the correlation need not be
#' near \code{null.mean}, the test does not apply, and a correlation of
#' either sign, however far from zero, is not by itself a sign of competition
#' or of anything else that the model lacks. The print method leaves the test
#' out for the models in which the function recognises such effects.
#'
#' For a model without such effects, such as an additive genetic model of
#' trees planted at random, the residuals are close to independent when the
#' model is right, and the test applies: in 250 simulated trials of 100 trees
#' fitted with that model, the correlation had mean -0.03 and standard
#' deviation 0.15, as for independent values, and the test rejected at the
#' 5\% level in 7\% of them. In such a model a negative correlation points to
#' competition: trees that do better than the model predicts have neighbours
#' that do worse. Competition of the kind that the competition model of
#' \code{\link{remlf90}} describes gives a negative correlation only where
#' the negative covariance between the direct and the competition effects
#' prevails over the variances of the competition effects, as the last
#' paragraph of this section shows, so a correlation near zero does not show
#' that there is no competition. A positive correlation points to spatial
#' dependence at short range that the model has not taken up, such as patches
#' or a trend in the environment: in data with an autoregressive spatial
#' effect fitted without one, the correlation was positive in 200 of 200
#' trials with an autocorrelation of 0.8 (mean 0.40) and in 199 of 200 with
#' 0.5 (mean 0.32). Neither reading is proof.
#'
#' The element \code{shared.effects} of the result names the effects that
#' neighbouring trees share which the function recognises in \code{x}. These
#' are the spatial component of the model, that is, an autoregressive effect,
#' a splines effect or blocks given in the argument \code{spatial} of
#' \code{\link{remlf90}}, and its competition effects, genetic and permanent
#' environmental. It cannot recognise the others: blocks, plots or any other
#' factor given in \code{fixed} or \code{random} whose levels group
#' neighbouring trees, covariates of the position, effects given in
#' \code{generic}, and a genetic effect when relatives are planted side by
#' side. For a model with any of these the first paragraph holds all the
#' same, although the test is printed. With 100 trees in half-sib families
#' of four planted in plots of 2 by 2 and a heritability of 0.5, for example,
#' the formula below gives an expected correlation of -0.16 for an additive
#' genetic model that is right, against -0.03 with the same families planted
#' at random. Without \code{x} nothing is known of the model, and the element
#' is \code{NA}. In a multi-trait model the effects named are those of the
#' model, also where one of them is left out of the trait whose residuals are
#' given in \code{z}: the test is then not shown for a trait for which it
#' might apply.
#'
#' What the correlation of a model with such effects has to be compared with
#' is its distribution under that model, which this function does not
#' compute. With variance components taken as known, the residuals
#' \eqn{y - X b - Z u} of a mixed model with residual variance
#' \eqn{\sigma^2} have covariance matrix \eqn{C = \sigma^4 P}, where
#' \eqn{P = V^{-1} - V^{-1} X (X' V^{-1} X)^{-1} X' V^{-1}} and \eqn{V} is the
#' covariance matrix of the observations, and the correlation is centred
#' near \eqn{tr(M W C) / \sqrt{tr(M C) tr(W' M W C)}}{tr(MWC) / sqrt(tr(MC)
#' tr(W'MWC))}. That gives -0.32 for the autoregressive effect and -0.10 for
#' the four blocks of the simulations of the first paragraph, and -0.25 for a
#' splines effect with a variance equal to the residual one. The other way
#' is to simulate data from the fitted model, fit each with the same model
#' and look at their correlations. breedR has no function that does either
#' from a fit: \code{\link{breedR.sample.phenotype}} simulates from values of
#' the parameters given in its arguments, with a pedigree of its own on a
#' full rectangular grid, and not from a fit with its pedigree and its
#' layout.
#'
#' Competition of the kind that the competition model describes does not
#' always make the correlation negative in a model that leaves it out. A
#' negative covariance between the direct and the competition genetic
#' effects makes a tree differ from its neighbours. But the competition
#' effect of a tree, genetic or permanent environmental, is received by all
#' its neighbours, and that makes trees with a neighbour in common alike. In
#' data simulated on a 12 by 12 grid with a residual variance of 0.5 and
#' fitted with an additive genetic model without competition, the mean
#' correlation was -0.26 with direct and competition genetic variances of 2
#' and 0.5, a correlation of -0.9 between them and a variance of 0.05 for the
#' permanent environmental effect; -0.09 with variances 2 and 1, a
#' correlation of -0.7 and the same permanent environmental variance; and
#' 0.04 with that variance raised to 0.5. The competition model fitted to
#' data of the first of these settings is the one that left the mean
#' correlation of 0.31 of the first paragraph.
#'
#' @param x a model fitted with \code{\link{remlf90}}. It can be left out if
#'   both \code{coord} and \code{z} are given. For the \code{print} and
#'   \code{plot} methods, the result of \code{neighbour_residuals}.
#' @param decay numeric. The positive exponent \eqn{\alpha} of the distance in
#'   the weights, as \code{competition_decay} in the competition model.
#'   Default: 1, whatever the model in \code{x}: the value is not taken from a
#'   fitted competition model. Give the \code{competition_decay} of the fit
#'   to have the weights of its model.
#' @param coord (optional) a two-column matrix or data frame with the
#'   coordinates of the records, in the order of the data. By default, the
#'   coordinates of the fit, as given by
#'   \code{\link[=coordinates_breedR]{coordinates}}. Needed if the model has
#'   neither a spatial nor a competition component and no coordinates were
#'   assigned to it.
#' @param z (optional) a numeric vector, or a matrix with one column or one
#'   row, with one value for each record, in the order of the data whatever
#'   its names, to be used in place of the residuals of \code{x}. Needed for
#'   a multi-trait model, with the residuals of one trait.
#'
#' @return An object of class \code{breedR.neighbour_residuals}: a list with
#'   elements
#'   \describe{
#'   \item{\code{pairs}}{a data frame with one row for each record, in the
#'   order of the data and with the names of the residuals as row names, and
#'   columns \code{residual}, the residual of the record; \code{neighbours},
#'   the weighted mean of the residuals of its neighbours, \code{NA} if no
#'   neighbour has a residual; and \code{n}, the number of neighbours in that
#'   mean, \code{NA} for a record without coordinates.}
#'   \item{\code{cor}}{the correlation between \code{residual} and
#'   \code{neighbours}, over the records that have both.}
#'   \item{\code{null.mean}, \code{null.sd}}{the approximate mean and standard
#'   deviation of that correlation for independent residuals.}
#'   \item{\code{statistic}}{\code{(cor - null.mean) / null.sd}.}
#'   \item{\code{p.value}}{the two-sided p-value of \code{statistic} under a
#'   standard normal distribution.}
#'   \item{\code{n.pairs}}{the number of records that have both values.}
#'   \item{\code{decay}}{the value of \code{decay}.}
#'   \item{\code{shared.effects}}{a character vector with the effects that
#'   neighbouring trees share which were recognised in the model \code{x},
#'   also when \code{z} is given: of length zero if there is none, and
#'   \code{NA} if \code{x} was not given. See the section Interpretation for
#'   what is recognised.}
#'   }
#'   \code{null.mean}, \code{null.sd}, \code{statistic} and \code{p.value}
#'   are computed in the same way whatever the model. Printing the result
#'   shows the correlation, and the test unless \code{shared.effects} names
#'   some effect. \code{plot} returns a \pkg{ggplot2} object.
#'
#' @references
#' Anselin, L. (1996). The Moran scatterplot as an ESDA tool to assess local
#' instability in spatial association. In M. Fischer, H. J. Scholten and D.
#' Unwin (eds), \emph{Spatial Analytical Perspectives on GIS}, 111-125. Taylor
#' and Francis, London.
#'
#' Cliff, A. D. and Ord, J. K. (1981). \emph{Spatial Processes: Models and
#' Applications}. Pion, London.
#'
#' @seealso \code{\link{variogram}} for the dependence of the residuals at all
#'   distances; \code{\link{remlf90}} for the competition model.
#'
#' @examples
#' ## Independent values on a 10 x 10 grid
#' coord <- expand.grid(x = 1:10, y = 1:10)
#' set.seed(2)
#' neighbour_residuals(coord = coord, z = rnorm(100))
#'
#' ## Values with a smooth trend: neighbours are alike
#' set.seed(1)
#' z <- sin(coord$x / 2) + cos(coord$y / 3) + rnorm(100, sd = 0.5)
#' nr <- neighbour_residuals(coord = coord, z = z)
#' nr
#' head(nr$pairs)
#' plot(nr)
#'
#' \dontrun{
#' ## These examples fit a model with the BLUPF90+ backend, which is
#' ## downloaded at install time and unavailable during R CMD check.
#'
#' ## A model without a spatial effect has no coordinates: give them
#' res <- remlf90(fixed   = phe_X ~ gg,
#'                genetic = list(model    = 'add_animal',
#'                               pedigree = globulus[, 1:3],
#'                               id       = 'self'),
#'                data    = globulus)
#' neighbour_residuals(res, coord = globulus[, c('x', 'y')])
#'
#' ## A model with a spatial effect: the residuals of neighbours are
#' ## correlated when the model is right, and the test is not shown
#' res.ar <- remlf90(fixed   = phe_X ~ gg,
#'                   genetic = list(model    = 'add_animal',
#'                                  pedigree = globulus[, 1:3],
#'                                  id       = 'self'),
#'                   spatial = list(model       = 'AR',
#'                                  coordinates = globulus[, c('x', 'y')],
#'                                  rho         = c(.8, .8)),
#'                   data    = globulus)
#' nr.ar <- neighbour_residuals(res.ar)
#' nr.ar
#' nr.ar$shared.effects
#' }
#' @importFrom stats cor pnorm complete.cases
#' @export
neighbour_residuals <- function(x, decay = 1, coord, z) {

  if (missing(x)) {
    if (missing(coord) || missing(z))
      stop('This function works on models fitted with breedR, ',
           'or with both arguments coord and z.', call. = FALSE)
  } else if (!inherits(x, 'breedR')) {
    stop("'x' must be a model fitted with breedR.", call. = FALSE)
  }

  if (!is.numeric(decay) || length(decay) != 1 || !is.finite(decay) ||
      decay <= 0)
    stop("'decay' must be a positive number.", call. = FALSE)

  ## Coordinates of the records: those given, or else those of the fit
  if (missing(coord)) {
    coord <- suppressMessages(coordinates(x))
    if (length(coord) == 0)
      stop('This model has no coordinates. Give them in the argument ',
           "'coord', or assign them with coordinates(x) <- .", call. = FALSE)
  }
  coord <- as.data.frame(coord)
  if (ncol(coord) != 2 || !all(vapply(coord, is.numeric, TRUE)))
    stop("'coord' must have two numeric columns.", call. = FALSE)

  ## Effects of the model that neighbouring trees share: unknown without it
  shared <- if (missing(x)) NA_character_ else neighbour_shared_effects(x)

  ## Values of the records: those given, or else the residuals of the fit
  z.given <- !missing(z)
  if (!z.given) z <- residuals(x)
  ## A matrix with one column is a vector of values, and so is one with one
  ## row when it is given
  if (inherits(z, 'Matrix')) z <- as.matrix(z)
  if (z.given && is.matrix(z) && nrow(z) == 1)
    z <- structure(as.vector(z), names = colnames(z))
  if (NCOL(z) > 1) {
    if (z.given)
      stop("'z' has ", NCOL(z), ' columns, as the residuals of a multi-trait ',
           'model. Give the values of one trait, e.g. z = residuals(x)[, 1].',
           call. = FALSE)
    stop('This is a multi-trait model. Give the residuals of one trait ',
         "in the argument 'z', e.g. z = residuals(x)[, 1].", call. = FALSE)
  }
  if (!is.numeric(z))
    stop("'z' must be a numeric vector.", call. = FALSE)
  z <- if (is.null(dim(z))) z else structure(as.vector(z),
                                             names = rownames(z))
  if (any(is.nan(z) | is.infinite(z)))
    stop('Some values are not finite (NaN or Inf). ',
         'Missing values must be NA.', call. = FALSE)
  ## The records are matched with their coordinates by position
  if (length(z) != nrow(coord))
    stop('There are ', length(z), ' values and ', nrow(coord),
         ' rows of coordinates. There must be one value and one row of ',
         'coordinates for each record.', call. = FALSE)

  ## A record without a complete coordinate has no position:
  ## it has no neighbours and is the neighbour of none
  pos <- which(complete.cases(coord))
  cpos <- coord[pos, , drop = FALSE]
  if (anyDuplicated(cpos))
    stop('More than one record at the same position. ',
         'This function needs one value for each position.', call. = FALSE)

  ## The requirements of the competition model on the layout
  if (any(vapply(cpos, function(v) length(unique(v)), 1L) < 3))
    stop('The positions must form a grid with at least three rows and ',
         'three columns.', call. = FALSE)
  ## build_grid() refuses some layouts with a message that sends to an
  ## argument of its other callers: those refusals are reworded, and any
  ## other error is passed on as it is
  grid <- tryCatch(build_grid(cpos), error = function(e) {
    msg <- trimws(strsplit(conditionMessage(e), '\n', fixed = TRUE)[[1]])
    if (!grepl('^This does not seem to be a regular grid|^There is a hole in',
               msg[1]))
      stop(e)
    msg <- msg[nzchar(msg) & !grepl('autofill|regular grid', msg)]
    stop(paste(c('The positions do not form a regular grid.', msg),
               collapse = ' '), call. = FALSE)
  })
  if (!grid$regular)
    stop('The positions do not form a regular grid.', call. = FALSE)

  ## competition_neighbours() takes the spacing as the smallest distance
  ## between lines. Check that the grid it builds is the one of the records.
  line <- cbind((grid$idx - 1) %% grid$length[1],
                (grid$idx - 1) %/% grid$length[1])
  off <- abs(as.matrix(cpos) - (rep(grid$origin, each = nrow(cpos)) +
                                  line * rep(grid$step, each = nrow(cpos))))
  if (any(off > 1e-6 * rep(grid$step, each = nrow(cpos))))
    stop('Some positions are not a whole number of spacings (',
         paste(format(grid$step), collapse = ' and '),
         ') away from the first position: this is not a regular grid.',
         call. = FALSE)

  ## Neighbours of each record and their weights in the competition model.
  ## Those weights are the powers of the distance scaled by a constant in
  ## each row, so they give the same weighted mean.
  B16 <- competition_neighbours(cpos, decay)
  np <- length(pos)
  j <- as.vector(B16[, 8 + 1:8])
  is.nb <- j > 0
  B <- Matrix::sparseMatrix(i = rep(seq_len(np), 8)[is.nb],
                            j = j[is.nb],
                            x = as.vector(B16[, 1:8])[is.nb],
                            dims = c(np, np))

  ## Leave out the neighbours without a value
  zp <- as.vector(z)[pos]
  obs <- !is.na(zp)
  B <- B %*% Matrix::Diagonal(x = as.numeric(obs))
  B <- Matrix::drop0(B)
  n.nb <- Matrix::rowSums(B != 0)
  w.sum <- Matrix::rowSums(B)
  has.nb <- n.nb > 0

  ## Weights that add up to one over the neighbours with a value
  W <- Matrix::Diagonal(x = ifelse(has.nb, 1 / w.sum, 0)) %*% B
  nb.mean <- as.vector(W %*% ifelse(obs, zp, 0))
  nb.mean[!has.nb] <- NA

  pairs <- data.frame(residual   = as.vector(z),
                      neighbours = NA_real_,
                      n          = NA_integer_)
  pairs$neighbours[pos] <- nb.mean
  pairs$n[pos] <- as.integer(n.nb)
  if (!is.null(names(z)) && !anyDuplicated(names(z)))
    rownames(pairs) <- names(z)

  ## Records that make a pair. Their neighbours with a value are among them:
  ## each has a value and at least one neighbour with a value.
  used <- obs & has.nb
  n <- sum(used)
  if (n < 3)
    stop('Fewer than three records have a value and a neighbour with a ',
         'value.', call. = FALSE)
  ## No correlation without variation among the values that make the pairs.
  ## The means of equal values differ by the rounding of a few operations.
  flat <- function(v) diff(range(v)) <= 8 * .Machine$double.eps * max(abs(v))
  if (flat(zp[used]))
    stop('The values are all the same: they have no correlation with the ',
         'means of their neighbours.', call. = FALSE)
  if (flat(nb.mean[used]))
    stop('The means of the neighbours are all the same: they have no ',
         'correlation with the values.', call. = FALSE)
  ## Where long double is no wider than double, cor() warns that the standard
  ## deviation is zero for values whose squares underflow; the check below
  ## gives the error for every result that is not a number (#215)
  r <- suppressWarnings(cor(zp[used], nb.mean[used]))
  if (!is.finite(r))
    stop('The correlation cannot be computed: the values are too small or ',
         'too large for their variance to be a number.', call. = FALSE)

  ## Mean and variance of the correlation for independent values
  Wu <- W[used, used, drop = FALSE]
  Ws <- (Wu + Matrix::t(Wu)) / 2
  ws <- Matrix::rowSums(Ws)
  trK2 <- sum(Ws^2) - 2 * sum(ws^2) / n + (sum(ws) / n)^2
  trWMW <- sum(Wu^2) - sum(Matrix::colSums(Wu)^2) / n
  null.mean <- -1 / sqrt((n - 1) * trWMW)
  null.sd <- sqrt(2 * trK2 / ((n - 1) * trWMW))
  statistic <- (r - null.mean) / null.sd

  ans <- list(pairs     = pairs,
              cor       = r,
              null.mean = null.mean,
              null.sd   = null.sd,
              statistic = statistic,
              p.value   = 2 * pnorm(-abs(statistic)),
              n.pairs   = n,
              decay     = decay,
              shared.effects = shared)
  class(ans) <- 'breedR.neighbour_residuals'
  return(ans)
}


# Effects of a fitted model that neighbouring trees share
#
# Names the effects of a fitted model whose class says that they are arranged
# in space: the spatial effects (autoregressive, splines and blocks) and the
# competition effects, which are of class 'spatial' as well. Returns a
# character vector, of length zero if there is none. A factor given as a fixed
# or a random effect, a generic effect and a genetic effect cannot be told to
# be shared by neighbours or not, and are not reported.
neighbour_shared_effects <- function(x) {
  kind <- function(ef) {
    if (!inherits(ef, 'spatial')) return(NA_character_)
    if (inherits(ef, 'additive_genetic_competition'))
      return('genetic competition effect')
    if (inherits(ef, 'permanent_environmental_competition'))
      return('permanent environmental competition effect')
    if (inherits(ef, 'competition')) return('competition effect')
    if (inherits(ef, 'ar')) return('autoregressive spatial effect')
    if (inherits(ef, 'splines')) return('splines spatial effect')
    if (inherits(ef, 'blocks')) return('blocks')
    return('spatial effect')
  }
  ## The effects of the model, taken out of their groups
  efs <- do.call('c', unname(lapply(x$effects, function(e) {
    if (inherits(e, 'effect_group')) unname(e$effects) else list(e)
  })))
  ans <- vapply(efs, kind, '')
  return(unique(unname(ans[!is.na(ans)])))
}


#' @rdname neighbour_residuals
#' @param digits number of significant digits to print.
#' @param ... not used.
#' @method print breedR.neighbour_residuals
#' @export
print.breedR.neighbour_residuals <- function(x, digits = 3, ...) {
  nb <- table(x$pairs$n[!is.na(x$pairs$residual) & !is.na(x$pairs$neighbours)])
  cat('Residuals against the weighted mean residual of the neighbours\n',
      '(neighbours in the eight directions, weights: distance^-',
      format(x$decay), ')\n\n', sep = '')
  cat('Records with both values: ', x$n.pairs, ' of ', nrow(x$pairs), '\n',
      'By number of neighbours:  ',
      paste0(names(nb), ': ', nb, collapse = ', '), '\n\n', sep = '')
  cat('Correlation: ', format(x$cor, digits = digits), '\n', sep = '')
  ref <- paste0('mean ', format(x$null.mean, digits = digits), ', s.d. ',
                format(x$null.sd, digits = digits))
  shared <- x$shared.effects
  if (is.null(shared)) shared <- NA_character_

  if (length(shared) > 0 && !anyNA(shared)) {
    ## The reference of independent values does not apply: no test
    cat('\nThis model has effects that neighbouring trees share:\n',
        paste0('  ', shared, '\n'),
        'The residuals of such a model are correlated between neighbours ',
        'when the\n',
        'model is right and there is no competition. Blocks, splines and ',
        'an effect\n',
        'with positive autocorrelation make the correlation negative; ',
        'negative\n',
        'autocorrelation and competition effects can make it positive.\n',
        'The reference of independent values (', ref, ') does not\n',
        'apply to this model, and no test is shown. The correlation is to ',
        'be compared\n',
        'with those of data simulated from the fitted model, which this ',
        'function does\n',
        'not do: see the section Interpretation of ?neighbour_residuals.\n',
        sep = '')
  } else {
    cat('For independent values: ', ref, '\n',
        'z = ', format(x$statistic, digits = digits), ', p-value = ',
        format.pval(x$p.value, digits = digits), '\n\n', sep = '')
    if (length(shared) == 0) {
      cat('The test takes the residuals as independent values. That is ',
          'nearly so for a\n',
          'model that is right and has no effects that neighbouring trees ',
          'share. No\n',
          'spatial or competition component was found in this model; ',
          'blocks, family\n',
          'plots and other such effects given in another way cannot be ',
          'recognised,\n',
          'and with them the test does not apply: see ?neighbour_residuals.\n',
          sep = '')
    } else {
      cat('The test is for independent values. It does not apply to the ',
          'residuals of a\n',
          'model with effects that neighbouring trees share, such as a ',
          'spatial effect,\n',
          'blocks or competition effects: see ?neighbour_residuals.\n',
          sep = '')
    }
  }
  invisible(x)
}


#' @rdname neighbour_residuals
#' @method plot breedR.neighbour_residuals
#' @import ggplot2
#' @export
plot.breedR.neighbour_residuals <- function(x, ...) {
  dat <- x$pairs[!is.na(x$pairs$residual) & !is.na(x$pairs$neighbours), ]
  ggplot(dat, aes(x = .data$neighbours, y = .data$residual)) +
    geom_point() +
    stat_smooth(method = 'lm', formula = y ~ x, se = FALSE) +
    labs(x = 'Weighted mean of the residuals of the neighbours',
         y = 'Residual')
}
