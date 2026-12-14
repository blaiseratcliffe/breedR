#' Residuals against the residuals of the neighbouring trees
#'
#' A diagnostic for competition, and for short-range spatial dependence that a
#' model has not taken up. Pairs the residual of each tree with the weighted
#' mean of the residuals of its neighbours and gives the correlation between
#' the two, with a test.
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
#' \code{decay}. The weights are those of the competition model apart from
#' their scale: there the squares of the weights of a tree add up to one,
#' here the weights add up to one. A mean has the same expectation whatever
#' the number of neighbours, so the values of trees at the border, which have
#' three or five neighbours, are on the scale of those of the other trees,
#' and the result does not change when a constant is added to all the
#' residuals. Its variance does depend on the number of neighbours: for
#' independent residuals of variance \eqn{\sigma^2} it is
#' \eqn{\sigma^2 \sum_j w_{ij}^2}, with \eqn{w_{ij}} the weights scaled to add
#' up to one, which for \code{decay = 1} and the same spacing in both
#' directions is \eqn{0.13 \sigma^2} with eight neighbours, \eqn{0.21 \sigma^2}
#' with five and \eqn{0.34 \sigma^2} with three. The cloud of points is
#' therefore wider for the trees with few neighbours.
#'
#' A record with a missing residual, which is what a record with a missing
#' response has, is left out of the means of its neighbours, whose remaining
#' weights are scaled to add up to one. It makes no pair itself, and neither
#' does a tree none of whose neighbours has a residual. A record with a
#' missing coordinate has no position: it has no neighbours and is the
#' neighbour of no tree. All of them keep their row in the element
#' \code{pairs} of the result, which has the records in the order of the
#' data, so that it can be put side by side with the data.
#'
#' The positions must form a regular grid with at least three rows and three
#' columns, as for the competition model, with every position a whole number
#' of spacings away from the first one, and with no more than one record at a
#' position. Empty positions, rows and columns are allowed.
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
#' mean and standard deviation, and is two-sided.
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
#' A negative correlation points to competition: trees that do better than
#' the model predicts have neighbours that do worse. A positive correlation
#' points to spatial dependence at short range that the model has not taken
#' up, such as patches or a trend in the environment. Neither is proof, and
#' both readings depend on the model that the residuals come from. The
#' p-value is a guide and not an exact probability.
#'
#' The test takes the residuals as independent. That holds well enough for a
#' model whose effects are not arranged in space, such as the genetic values
#' of trees planted at random: in 250 simulated trials of 100 trees fitted
#' with an additive genetic model, the correlation had mean -0.03 and
#' standard deviation 0.15, as for independent values, and the test rejected
#' at the 5\% level in 7\% of them. In data with an autoregressive spatial
#' effect and a model without one, the correlation was positive in 200 of 200
#' such trials with an autocorrelation of 0.8 (mean 0.40) and in 199 of 200
#' with 0.5 (mean 0.32).
#'
#' It does not hold for a model with effects that neighbouring trees share,
#' whether or not the model is right. With variance components taken as
#' known, the residuals \eqn{y - X b - Z u} of a mixed model with residual
#' variance \eqn{\sigma^2} have covariance matrix \eqn{C = \sigma^4 P}, where
#' \eqn{P = V^{-1} - V^{-1} X (X' V^{-1} X)^{-1} X' V^{-1}} and \eqn{V} is the
#' covariance matrix of the observations, and the correlation is centred
#' near \eqn{tr(M W C) / \sqrt{tr(M C) tr(W' M W C)}}{tr(MWC) / sqrt(tr(MC)
#' tr(W'MWC))} and not near \code{null.mean}. An effect that gives
#' neighbours something in common leaves residuals that are negatively
#' correlated between neighbours. In 250 simulated trials on a 10 by 10 grid
#' without competition, the mean correlation was -0.11 for a model with four
#' fixed blocks of 25 trees, and -0.31 for a model with an autoregressive
#' spatial effect fitted to data that had that effect; the test rejected in
#' 10\% and in 57\% of the trials. The effects of a competition model can act
#' the other way: fitted to 11 data sets simulated from it, the competition
#' model left residuals with a mean correlation of 0.32, the first of the
#' settings below. For a model with blocks, a spatial effect or competition
#' effects, then, compare the correlation with that of data simulated from
#' the fitted model, and not with \code{null.mean}: a negative correlation
#' is not by itself a sign of competition there.
#'
#' Competition of the kind the competition model of \code{\link{remlf90}}
#' describes does not always make the correlation negative in a model that
#' leaves it out. A negative covariance between the direct and the
#' competition genetic effects makes a tree differ from its neighbours. But
#' the competition effect of a tree, genetic or permanent environmental, is
#' received by all its neighbours, and that makes trees with a neighbour in
#' common alike. In data simulated on a 12 by 12 grid with a residual
#' variance of 0.5 and fitted with an additive genetic model without
#' competition, the mean correlation was -0.27 with direct and competition
#' genetic variances of 2 and 0.5, a correlation of -0.9 between them and a
#' variance of 0.05 for the permanent environmental effect; -0.09 with
#' variances 2 and 1, a correlation of -0.7 and the same permanent
#' environmental variance; and 0.04 with that variance raised to 0.5. A
#' correlation near zero does not show that there is no competition.
#'
#' @param x a model fitted with \code{\link{remlf90}}. It can be left out if
#'   both \code{coord} and \code{z} are given. For the \code{print} and
#'   \code{plot} methods, the result of \code{neighbour_residuals}.
#' @param decay numeric. The positive exponent \eqn{\alpha} of the distance in
#'   the weights, as \code{competition_decay} in the competition model.
#'   Default: 1.
#' @param coord (optional) a two-column matrix or data frame with the
#'   coordinates of the records, in the order of the data. By default, the
#'   coordinates of the fit, as given by
#'   \code{\link[=coordinates_breedR]{coordinates}}. Needed if the model has
#'   neither a spatial nor a competition component and no coordinates were
#'   assigned to it.
#' @param z (optional) a numeric vector with one value for each record, in the
#'   order of the data, to be used in place of the residuals of \code{x}.
#'   Needed for a multi-trait model, with the residuals of one trait.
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
#'   }
#'   Printing it shows the correlation and the test. \code{plot} returns a
#'   \pkg{ggplot2} object.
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
#' ## Values on a 10 x 10 grid with a smooth trend: neighbours are alike
#' coord <- expand.grid(x = 1:10, y = 1:10)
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

  ## Values of the records: those given, or else the residuals of the fit
  if (missing(z)) {
    z <- residuals(x)
    if (NCOL(z) > 1)
      stop('This is a multi-trait model. Give the residuals of one trait ',
           "in the argument 'z', e.g. z = residuals(x)[, 1].", call. = FALSE)
  }
  if (NCOL(z) > 1 || !is.numeric(z))
    stop("'z' must be a numeric vector.", call. = FALSE)
  z <- if (is.null(dim(z))) z else structure(as.vector(z),
                                             names = rownames(z))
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
  grid <- build_grid(cpos)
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
  r <- cor(zp[used], nb.mean[used])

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
              decay     = decay)
  class(ans) <- 'breedR.neighbour_residuals'
  return(ans)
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
  cat('Correlation: ', format(x$cor, digits = digits), '\n',
      'For independent residuals: mean ',
      format(x$null.mean, digits = digits), ', s.d. ',
      format(x$null.sd, digits = digits), '\n',
      'z = ', format(x$statistic, digits = digits), ', p-value = ',
      format.pval(x$p.value, digits = digits), '\n', sep = '')
  cat('The residuals of a fitted model are not independent: ',
      'the p-value is a guide.\n', sep = '')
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
