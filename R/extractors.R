#' Extract results from a fitted model
#'
#' The functions that take estimates, predictions and other results out of a
#' model fitted with \code{\link{remlf90}}, and what each of them returns. The
#' methods shown under Usage are documented on this page. \code{fixef},
#' \code{ranef}, \code{vcov}, \code{get_pedigree}, \code{coordinates},
#' \code{plot}, \code{variogram} and \code{neighbour_residuals} have pages of
#' their own, linked from the list under Details. \code{all.equal} is
#' described only in that list. The print methods have no entry of their own:
#' what they show is described with \code{summary}.
#'
#' @details
#' The functions that apply to a fitted model \code{object} are:
#' \describe{
#'   \item{\code{summary(object)}}{the fit with a table of the fixed effects,
#'   the log-likelihood, AIC and BIC added. Printing it shows these and the
#'   variance components. Printing the fit itself shows at present only the
#'   name of the data.}
#'   \item{\code{\link{fixef}(object)}}{the estimates of the fixed effects and
#'   their standard errors, in a list with one element per effect.}
#'   \item{\code{\link{ranef}(object)}}{the predictions of the random effects
#'   (BLUPs) and their standard errors, in a list with one element per effect.
#'   Genetic values are named by individual. The levels of \code{pec} are in
#'   the order of the rows of \code{data}, and those of the spatial effect in
#'   the order of the columns of its incidence matrix.}
#'   \item{\code{coef(object)}}{the estimates of the fixed effects followed by
#'   the predictions of the random effects, in one named vector, without
#'   standard errors.}
#'   \item{\code{fitted(object)}, \code{residuals(object)}}{the fitted values,
#'   which include the random effects, and the observations minus them.}
#'   \item{\code{model.matrix(object)}}{a list with the incidence matrix of
#'   each effect.}
#'   \item{\code{model.frame(object)}}{the data frame with the response and the
#'   variables of the \code{fixed} and \code{random} formulas.}
#'   \item{\code{nobs(object)}}{the number of values of the response that
#'   enter the likelihood.}
#'   \item{\code{logLik(object)}, \code{extractAIC(object)}}{the restricted
#'   log-likelihood, and the AIC as one number.}
#'   \item{\code{\link[=vcov.remlf90]{vcov}(object, effect)}}{the covariance
#'   matrix of the values that a genetic, spatial or \code{pec} effect takes at
#'   the records: a sparse matrix with one row and one column per record. For
#'   single-trait fits.}
#'   \item{\code{\link{get_pedigree}(object)}}{the pedigree of the genetic
#'   effect, of class \code{\link[pedigreemm:pedigree-class]{pedigree}}, or
#'   \code{NULL} if the model has no genetic effect.}
#'   \item{\code{\link[=coordinates_breedR]{coordinates}(object)}}{a data
#'   frame with the two coordinates of each record, if the model has a spatial
#'   or a competition component or coordinates were assigned to the fit;
#'   otherwise \code{NULL}.}
#'   \item{\code{\link[=plot.remlf90]{plot}(object, type)}}{a map of the
#'   phenotype, the fitted values, the spatial effect or the residuals, as a
#'   \pkg{ggplot2} object. The fit needs coordinates.}
#'   \item{\code{\link{variogram}(object)}}{the empirical variograms of the
#'   residuals, of class \code{breedR.variogram}. The fit needs coordinates,
#'   unless they are given in the argument \code{coord}, and a multi-trait fit
#'   needs the residuals of one trait in the argument \code{z}.}
#'   \item{\code{\link{neighbour_residuals}(object)}}{the residual of each
#'   record paired with the weighted mean of the residuals of the neighbouring
#'   trees, and the correlation between the two, of class
#'   \code{breedR.neighbour_residuals}. In a model without effects that
#'   neighbouring trees share it is a diagnostic for competition and for
#'   spatial dependence at short range, with a test; with a spatial or a
#'   competition component the correlation can be far from zero for a model
#'   that is right, and no test is shown. The fit needs coordinates, unless
#'   they are given in the argument \code{coord}, and a multi-trait fit needs
#'   the residuals of one trait in the argument \code{z}.}
#'   \item{\code{all.equal(target, current)}}{compares the estimates,
#'   predictions, variance components and fit measures of two fits, leaving
#'   out the call, the data and the backend's output. \code{TRUE} or a
#'   description of the differences.}
#' }
#'
#' The estimated variance components have no extractor. They are in the
#' element \code{var} of the fit, with their standard errors when the method
#' is \code{'ai'}, and \code{summary()} prints them. See the Value section of
#' \code{\link{remlf90}} for other elements of a fit.
#'
#' @param object,fit,formula a model fitted with \code{\link{remlf90}}.
#' @param REML logical. Only \code{TRUE} (default) is accepted: the backend
#'   computes the restricted log-likelihood only, so \code{REML = FALSE} is an
#'   error.
#' @param scale,k ignored.
#' @param ... not used.
#'
#' @return \describe{
#'   \item{\code{coef}}{A named numeric vector with the estimates of
#'   \code{fixef()} followed by the predictions of \code{ranef()}, without
#'   their standard errors. The effects are in the order of those two lists.
#'   Within an effect of a multi-trait model the values of the first trait
#'   come first, and within a trait the levels are in the order they have in
#'   \code{fixef()} and \code{ranef()}. Combinations of effect and trait
#'   excluded with the argument \code{traits} are \code{NA}.
#'
#'   Each name joins by dots the name of the effect, the name of the trait
#'   (multi-trait models only) and a label of the level: \code{gg.3},
#'   \code{orig.H04.pA}. An effect with a single coefficient, such as the
#'   intercept or a covariate, has no level label: \code{Intercept},
#'   \code{x.H04}. For the fixed effects and the terms of \code{random} the
#'   label is the level of the factor. For the other random effects it is
#'   the name of the level in \code{ranef()}: the code of the individual for
#'   the genetic effects and for \code{pec}, whose levels are the records, so
#'   that an individual with several records gives its code to each of them;
#'   the row name of the structure matrix for a generic effect (a generic
#'   effect whose structure matrix has no row names keeps the row numbers
#'   \code{ranef()} gives it); and for the spatial effect, whose levels have
#'   no names in \code{ranef()}, the position of the level (1, 2, ...) in the
#'   order of the columns of its incidence matrix: \code{genetic.92},
#'   \code{genetic.H04.92}, \code{spatial.1}. A name that repeats finds its
#'   first value only.}
#'
#'   \item{\code{fitted}}{The fitted values, one per record of \code{data} in
#'   the order of its rows: a numeric vector, or in multi-trait models a
#'   matrix with one column per trait, in the order of the traits in the
#'   response. Each value is the sum of the contributions of all the effects
#'   in the model, the random ones (genetic, spatial, competition, generic
#'   and any other) included, where the contribution of an effect is its
#'   incidence matrix (see \code{model.matrix} below) times its estimates or
#'   predictions. They are thus predictions of the records given the predicted
#'   random effects, and not the means given by the fixed effects alone. An
#'   effect excluded from a trait with the argument \code{traits} adds nothing
#'   to that trait. A record with a missing response has a fitted value like
#'   any other.
#'
#'   The values are named by the row names of \code{data}, as the residuals
#'   are, and in multi-trait models the matrix has those row names and the
#'   names of the traits as column names.}
#'
#'   \item{\code{residuals}}{The response minus the fitted values, with the
#'   shape of \code{fitted()}: a numeric vector named by the row names of
#'   \code{data}, or in multi-trait models a matrix with those row names and
#'   the names of the traits as column names. They are raw residuals, not
#'   standardised. The residual of a missing response (see \code{nobs} below)
#'   is \code{NA}.}
#'
#'   \item{\code{logLik}}{An object of class \code{logLik}: the restricted
#'   log-likelihood at the estimates, which is minus one half of the
#'   \code{-2logL} reported by the backend (\code{object$fit}). The backend
#'   computes no maximum likelihood, so \code{REML = FALSE} is an error. It
#'   has three attributes:
#'   \describe{
#'     \item{\code{df}}{the number of variances and covariances estimated, as
#'     the backend counts them for its own AIC (its output line
#'     \code{# free parameters=}): an estimated covariance between two traits,
#'     or between the direct and the competition genetic effects, counts
#'     once. Entries that are not estimated are not counted: a covariance
#'     held at zero by its initial value (by default, that of two traits in a
#'     term of \code{random} none of whose levels has records of both), and
#'     the variances and covariances of a trait excluded with \code{traits}.
#'     The backend does count one
#'     entry that it does not estimate: the residual covariance of two traits
#'     that no record observes together, such as two sites fitted as traits,
#'     if its initial value is not 0. It holds that covariance at 0 but counts
#'     it, and \code{remlf90()} warns (see Initial variances in
#'     \code{?remlf90}). Its default initial value is 0. The coefficients of
#'     the fixed effects are not counted. If the output does not report the
#'     number, as with earlier versions of the backend, \code{df} is the
#'     character string \code{"unknown"}.}
#'     \item{\code{nall}}{the number of values of the response in the
#'     likelihood, as given by \code{nobs()}.}
#'     \item{\code{nobs}}{\code{nall - p}, where \code{p} is the rank of the
#'     design of the fixed effects over those values, summed over the traits:
#'     the number of error contrasts whose likelihood is the restricted
#'     likelihood. \code{p} is the number of equations of the fixed effects
#'     that the backend found not singular when it factorised the mixed
#'     model equations, as ASReml counts it: the rank it reports less the
#'     number of random equations. So a covariate that the backend takes as
#'     redundant, as it does with one far from 0 for its spread, is not
#'     counted. Where that count does not hold or the output does not give
#'     it (an effect excluded from a trait with \code{traits}, a generic
#'     effect given by a precision matrix, \code{OPTION use_yams}), \code{p}
#'     is computed from the design.}
#'   }
#'   \code{\link[stats]{AIC}} and \code{\link[stats]{BIC}} of a fit are
#'   computed from these attributes, as \code{-2 logLik + 2 df} and
#'   \code{-2 logLik + log(nobs) df}. That AIC equals the one of the backend,
#'   which \code{extractAIC()} returns. Both functions fail if \code{df} is
#'   unknown.}
#'
#'   \item{\code{extractAIC}}{A single number, where the generic
#'   \code{\link[stats]{extractAIC}} returns the pair \code{c(edf, AIC)}: the
#'   AIC reported by the backend (\code{object$fit$AIC}), which is
#'   \code{-2logL} plus twice the number of variances and covariances that
#'   the backend counts, the \code{df} of \code{logLik()}. \code{scale} and
#'   \code{k} are ignored, so the penalty for each parameter is always 2.}
#'
#'   \item{\code{nobs}}{The number of values of the response that enter the
#'   likelihood. A record with a missing response or with a weight of zero is
#'   left out, and in a multi-trait model each trait observed in a record
#'   counts, so that a record counts once for each of its observed traits. A
#'   response is missing if it is \code{NA} or if it is equal to the code that
#'   the backend took for missing values, such as that of an option
#'   \code{missing} in the argument \code{progsf90.options} of
#'   \code{\link{remlf90}}.}
#'
#'   \item{\code{model.frame}}{The data frame kept in the fit
#'   (\code{object$mf}), with one row per record of \code{data}, in the same
#'   order and with the same row names, records with a missing response
#'   included: the response is \code{NA} there, also where \code{data} has the
#'   code of an option \code{missing} (see \code{nobs} above). Its columns are
#'   the response, which in multi-trait models is
#'   one column holding a matrix, the variables of the \code{fixed} and
#'   \code{random} formulas, and a column \code{Intercept} of ones if the
#'   model has an \code{Intercept} effect. Variables used only by the
#'   \code{genetic}, \code{spatial} or \code{generic} components are not in
#'   it. It carries the attribute \code{terms}.}
#'
#'   \item{\code{model.matrix}}{A named list with one incidence matrix per
#'   effect, and not a single matrix: first the fixed effects and then the
#'   random effects, with the names and in the order of
#'   \code{c(fixef(object), ranef(object))}. Each matrix has one row per
#'   record of \code{data}, in the order of its rows, and one column per level
#'   of the effect, in the order the levels have in \code{fixef()} and
#'   \code{ranef()}. A multi-trait model has the same matrices as a
#'   single-trait one: each serves all the traits. The matrix of a fixed
#'   effect is an ordinary matrix, with an indicator column for every level of
#'   a factor (none is dropped), or the single column of a covariate or of the
#'   intercept. The matrix of a random effect is a sparse matrix of package
#'   \pkg{Matrix}. That of the direct genetic effect (\code{genetic}, or
#'   \code{genetic_direct} in competition models) has a single 1 in each row,
#'   in the column of the individual of the record, so
#'   \code{model.matrix(object)$genetic \%*\% ranef(object)$genetic} gives the
#'   predicted breeding value of the individual of each record. In competition
#'   models, the matrices of \code{genetic_competition} and \code{pec} have in
#'   each row the weights of the neighbours of the record. The matrix of a
#'   spatial effect has rows for the records only, not for the whole grid.}
#'
#'   \item{\code{summary}}{An object of class \code{summary.remlf90}: the fit
#'   with some elements added. \code{coefficients} is a data frame with the
#'   estimates of the fixed effects and their standard errors (columns
#'   \code{value} and \code{s.e.}), with one row per coefficient, named as in
#'   \code{coef()}. \code{model.fit} is a data frame of one row with
#'   \code{AIC}, \code{BIC} and \code{logLik}; the first two are computed
#'   from \code{logLik(object)} as described above, and where that fails the
#'   AIC is the one of the backend and the BIC is \code{"unknown"}.
#'   \code{model.description} is a sentence that names the kinds of random
#'   effect in the model, its traits if there are several, the REML method and,
#'   when the fit holds it, the program that made the fit and its version.
#'   \code{formula} is a character string that describes the model. In
#'   multi-trait fits with \code{method = 'ai'}, the element \code{var} is
#'   rearranged into a data frame with one row per variance or covariance.
#'   Printing the summary shows the description of the model, the formula, the
#'   name of the data, the fit measures, the parameters of the spatial
#'   component, the variance components, the functions of variances and the
#'   table of fixed effects.}
#' }
#'
#' @seealso \code{\link{remlf90}}
#' @family extractors
#' @examples
#' \dontrun{
#' ## These examples fit a model with the BLUPF90+ backend, which is
#' ## downloaded at install time and unavailable during R CMD check.
#' res <- remlf90(fixed   = phe_X ~ gg,
#'                random  = ~ bl,
#'                genetic = list(model    = 'add_animal',
#'                               pedigree = globulus[, 1:3],
#'                               id       = 'self'),
#'                data    = globulus)
#'
#' summary(res)
#'
#' ## Estimates and predictions, with standard errors, by effect
#' fixef(res)
#' str(ranef(res))
#'
#' ## All of them in one vector
#' head(coef(res))
#'
#' ## The fitted values include the random effects
#' head(fitted(res))
#' head(residuals(res))
#'
#' ## One incidence matrix per effect
#' Z <- model.matrix(res)
#' sapply(Z, dim)
#'
#' ## Predicted breeding values of the trees, in the order of the data
#' bv <- Z$genetic %*% ranef(res)$genetic
#'
#' nobs(res)
#' logLik(res)
#' extractAIC(res)   # one number: the AIC reported by the backend
#' }
#' @name extractors
#' @aliases extractors_remlf90
NULL
