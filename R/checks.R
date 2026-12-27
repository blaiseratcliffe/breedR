## Functions for checking model components
## Internal - not exported


#' Check initial variances specification
#' 
#' If the user specified initial values, verify that all random effects were
#' included. Otherwise, set default values. In any case, validate all initial
#' values.
#' 
#' With the package's default initial variance, the default residual
#' covariance of two traits that no record observes together is an exact 0.
#' So is, given \code{mf}, the default covariance of two traits in a term of
#' \code{random} none of whose levels has records of both.
#'
#' @return A list with initial covariance matrices for all random effects in the
#'   model. A logical attribute `var.ini.default` is TRUE if values were set by
#'   default.
#' 
#' @param x list. user specification of var.ini (or NULL)
#' @param random formula. user specification of random effects.
#' @param response numeric vector or matrix.
#' @param traits internal named list of logical trait-presence masks.
#' @param from_checkpoint logical. Whether \code{remlf90()} is resuming from a
#'   progress file, which replaces every initial variance: defaults are then
#'   placeholders.
#' @param mf the model frame, with a column for each term of \code{random}, or
#'   NULL. Without it the default covariances of the random terms are not
#'   zeroed.
#' @param generic.names character. The names of the generic components of the
#'   model, or NULL. A name in \code{x} that could be one of them is not taken
#'   for the residual.
#' @return  matrix of observation values.
check_var.ini <- function (x, random, response, traits = NULL,
                           from_checkpoint = FALSE, mf = NULL,
                           generic.names = NULL) {
  
  
  ## terms in the random component + 'residual'
  random.terms <- switch( is.null(random) + 1,
                          c(attr(stats::terms(random), 'term.labels'), 'residuals'),
                          'residuals')
  
  if (!is.null(x)) {
    
    ## set flag: initial variances not specified by user
    attr(x, 'var.ini.default') <- FALSE
    
    ## normalize names, after checking that every required variance is given
    ## once and nothing else is (#131)
    names(x) <- var_ini_names(names(x), length(x),
                              head(random.terms, -1L), generic.names)
  } else {
    
    ## set default values and flag
    div_fun <- breedR.getOption('default.initial.variance')
    default_ini <- if (isTRUE(from_checkpoint))
      resume_placeholder_variance(response)
      else eval(div_fun)(response, dim = 1, cor.effect = 0.1, digits = 2)
    x <- lapply(random.terms, function(x) default_ini)
    names(x) <- random.terms
    ## Residual covariances of traits that no record observes together do not
    ## enter the likelihood. Start them at an exact 0: BLUPF90+ holds them
    ## there anyway, and a zero keeps them out of its parameter count, and so
    ## out of logLik()'s df (#71, #8). Other effects keep the non-zero seed,
    ## but for the random terms below.
    never <- crossprod(!is.na(as.matrix(response))) == 0
    if (!isTRUE(from_checkpoint) && any(never) &&
        identical(div_fun, quote(default_initial_variance)))
      x$residuals <- pairwise_halfvar(as.matrix(response), digits = 2,
                                      zero = never)
    ## The covariance in a random term of two traits that share none of its
    ## levels does not enter the likelihood either, and the backend estimates
    ## or samples it from no information unless its initial value is 0
    ## (#213, #290). Start it at an exact 0, as the residual one; bending
    ## keeps the result positive definite.
    if (!isTRUE(from_checkpoint) && !is.null(mf) &&
        identical(div_fun, quote(default_initial_variance))) {
      for (term in setdiff(random.terms, 'residuals')) {
        apart <- unlinked_traits(mf[[term]], response)
        if (any(apart))
          x[[term]] <- pairwise_halfvar(as.matrix(response), digits = 2,
                                        zero = apart)
      }
    }
    attr(x, 'var.ini.default') <- TRUE
  }
  
  ## validate values
  for (i in seq_along(x)) {
    active <- if (names(x)[i] != 'residuals') traits[[names(x)[i]]]
    if (is.null(active)) {
      validate_variance(x[[i]], what = names(x)[i], where = "var.ini specification")
    } else {
      validate_variance(x[[i]], dimension = rep(ncol(as.matrix(response)), 2),
                        what = names(x)[i], where = "var.ini specification",
                        active = active)
      x[[i]] <- mask_variance(x[[i]], active)
    }
  }
  
  ## return component with names normalised and 
  ## possibly default values added
  return(x)
}

## The component that each element of a user's var.ini is for, by its name nm
## (n elements): a term of `random`, by its label in `terms`, or 'residuals'
## (#131). A name is matched as pmatch() does, exactly or by a unique start, so
## the names accepted before (bl, b, resid, residual) still are. A name that
## matches nothing is the residual if it is, in any case, the start of
## 'residuals' and of no term nor generic component (by its name in `others`):
## 'Residual', as summary() prints it. An unnamed
## element, a name that matches nothing, two elements for one component and a
## missing component are refused by name before any name is changed, so that
## no value can move to another component. An unnamed one-element list in a
## model without random terms is the residual, as before.
var_ini_names <- function(nm, n, terms, others = NULL) {
  expected <- c(terms, 'residuals')
  if (is.null(nm) && n == 1L && !length(terms)) return('residuals')
  ## a term named 'residuals' would take the residual's element, or share it
  if ('residuals' %in% terms)
    stop("var.ini cannot tell a term of 'random' named 'residuals' from the ",
         'residual. Rename the variable in data, and in the formula.',
         call. = FALSE)
  if (is.null(nm)) nm <- character(n)
  quoted <- function(x) toString(paste0('"', x, '"'))
  each <- paste0('Expected one element for each of: ', toString(expected), '.')
  unnamed <- which(is.na(nm) | !nzchar(nm))
  if (length(unnamed))
    stop('Every element of var.ini must be named after its component, and ',
         if (length(unnamed) > 1L) 'elements ' else 'element ',
         toString(unnamed), if (length(unnamed) > 1L) ' are' else ' is',
         ' not. ', each, call. = FALSE)
  i <- pmatch(nm, expected, duplicates.ok = TRUE)
  low <- tolower(nm)
  residual <- is.na(i) & startsWith('residuals', low) &
    !vapply(low, function(s) any(startsWith(tolower(c(terms, others)), s)),
            TRUE)
  i[residual] <- length(expected)
  if (anyNA(i)) {
    bad <- nm[is.na(i)]
    starts <- lapply(bad, function(s) expected[startsWith(expected, s)])
    bad <- paste0('"', bad, '"', vapply(starts, function(s)
      if (length(s) > 1L) paste0(' (the start of ', toString(s), ')') else '', ''))
    stop(if (length(bad) > 1L) 'Unknown names' else 'Unknown name',
         ' in var.ini: ', toString(bad), '. ', each,
         ' The initial variances of the genetic, spatial and generic ',
         'components go inside those components, as their element var.ini.',
         call. = FALSE)
  }
  dup <- unique(i[duplicated(i)])
  if (length(dup))
    stop('More than one element of var.ini for ',
         paste0(expected[dup], ' (', vapply(dup, function(d) quoted(nm[i == d]),
                                            ''), ')', collapse = ', '),
         '.', call. = FALSE)
  missing <- setdiff(seq_along(expected), i)
  if (length(missing))
    stop('Some initial variances missing in var.ini: ',
         toString(expected[missing]), '.\n Please specify either all or none.',
         call. = FALSE)
  expected[i]
}


## Pairs of traits that no record observes together, and whose initial
## residual covariance is not 0. That covariance does not enter the
## likelihood, and BLUPF90+ holds it at 0, but it counts it among its free
## parameters, and so in its AIC and in the df of logLik(), unless its initial
## value is 0 (#8). The value is kept as given, with a warning naming the
## pairs (#214). The warning has class 'breedR_unestimable_residual', so that
## the fits of an AR rho grid, which share the residual matrix of the call
## that has already warned, can muffle it. The pairs are returned, invisibly,
## as a two-column matrix of trait indices. gibbsf90() passes gibbs = TRUE:
## gibbsf90+ samples such a covariance (#290).
warn_unestimable_residual <- function(residual, response, gibbs = FALSE) {
  response <- as.matrix(response)
  residual <- as.matrix(residual)
  never <- crossprod(!is.na(response)) == 0
  if (!identical(dim(residual), dim(never))) return(invisible(NULL))
  pairs <- which(never & residual != 0 & upper.tri(never), arr.ind = TRUE)
  if (!nrow(pairs)) return(invisible(NULL))
  pairs <- pairs[order(pairs[, 1L], pairs[, 2L]), , drop = FALSE]
  tr <- colnames(response)
  if (is.null(tr)) tr <- paste('trait', seq_len(ncol(response)))
  msg <- paste0('No record observes both traits of ',
                paste(tr[pairs[, 1L]], 'and', tr[pairs[, 2L]], collapse = ', '),
                if (gibbs)
                  paste0(', so their residual covariance cannot be estimated. ',
                         'Its initial value is not 0, so gibbsf90+ samples it ',
                         'from no information (with fixed_var, holds it at ',
                         'that value). An initial value of 0 holds it at 0.')
                else
                  paste0(', so their residual covariance cannot be estimated: ',
                         'the backend holds it at 0. Its initial value is not ',
                         '0, so it is counted as a parameter in the AIC and in ',
                         'the df of logLik(). An initial value of 0 leaves it ',
                         'out.'))
  warning(structure(class = c('breedR_unestimable_residual', 'warning',
                              'condition'),
                    list(message = msg, call = NULL)))
  invisible(unname(pairs))
}


## Pairs of traits that share no level of the random term f: no level has a
## record of both. A record of a trait is a value of the response that is not
## missing, and a record whose value of f is missing has no level. A logical
## matrix, TRUE off the diagonal for such a pair (#213).
unlinked_traits <- function(f, response) {
  observed <- !is.na(as.matrix(response))
  f <- as.factor(f)
  keep <- !is.na(f)
  by_level <- rowsum(1 * observed[keep, , drop = FALSE], f[keep]) > 0
  ans <- crossprod(by_level) == 0
  diag(ans) <- FALSE
  ans
}

# Warn of a response for which reml_scale_options() was not found to give the fit
# (#344): a variance `v`, by trait, below or above REML_SCALED_VARIANCE (above it
# the sparse solver of BLUPF90+ drops equations with a pivot under 1e-8; EM-REML
# gives the variances of a small response), or, under AI-REML, traits further
# apart than REML_SCALED_RATIO of which one is outside REML_PLAIN_VARIANCE. One
# warning that names each trait to rescale: those outside REML_PLAIN_VARIANCE and,
# when they are too far apart, all that scale_factor() changes. Returns whether it
# warned.
warn_response_scale <- function(v, method) {
  seen <- is.finite(v) & v > 0
  if (!any(seen)) return(invisible(FALSE))
  ai <- method == 'ai'
  outside <- any(v[seen] > REML_SCALED_VARIANCE[2L] |
                   (ai & v[seen] < REML_SCALED_VARIANCE[1L]))
  off <- seen & (v < REML_PLAIN_VARIANCE[1L] | v > REML_PLAIN_VARIANCE[2L])
  apart <- ai && any(off) && max(v[seen]) / min(v[seen]) > REML_SCALED_RATIO
  if (!outside && !apart) return(invisible(FALSE))
  if (apart) off <- seen & scale_factor(v) != 1
  why <- c(if (outside) paste('a response with a variance outside',
                              format(REML_SCALED_VARIANCE[1L]), 'to',
                              format(REML_SCALED_VARIANCE[2L])),
           if (apart) paste('a trait with a variance outside',
                            format(REML_PLAIN_VARIANCE[1L]), 'to',
                            format(REML_PLAIN_VARIANCE[2L]),
                            'beside one with a variance more than',
                            format(REML_SCALED_RATIO), 'times larger or smaller'))
  signal_response_scale(not_relied_on(paste(why, collapse = ', nor for ')), v,
                        which(off))
  invisible(TRUE)
}

# Warn of an AI-REML fit of several traits of variances `v`, from its output, when
# their units can have made it wrong (#344). For fits that warn_response_scale() has
# not warned of; not where `v` is not known.
#
# With a trait below REML_PLAIN_VARIANCE: when the run ended near a bound or at its
# limit of rounds. The limits are scaled to such traits, but on a bound the fit can
# still end at wrong variances or go on to the limit: 36 of 128 in trials with a
# correlation of 1, all right once rescaled. Many right fits end near a bound too, and
# the output does not tell them apart.
#
# Otherwise, when the largest variance component is more than REML_COMPONENT_RATIO
# times the smallest residual variance. BLUPF90+ cannot take components that far
# apart, and they can be further apart than the variances of the traits, as when the
# fixed effects explain most of a small one. A small variance of another term does no
# harm. Not where the traits of those two components have variances within a factor
# of 100: scale_factor() can leave them as far apart, so rescaling is not sure to
# bring them nearer, and the units are not the cause, as when a residual variance
# goes to 0 (#211). Nor where the output has no variances.
warn_fit_scale <- function(reml.out, v, method) {
  if (method != 'ai' || length(v) < 2L || !isTRUE(all(v > 0)))
    return(invisible(FALSE))
  off <- which(scale_factor(v) != 1)
  if (min(v) < REML_PLAIN_VARIANCE[1L]) {
    last <- utils::tail(grep('In round', reml.out, value = TRUE), 1)
    round <- first_number(sub('^.*In round', '', last))
    convergence <- first_number(sub('^.*convergence=', '', last))
    bound <- reml_stopped_near_bound(reml.out, round, convergence)
    if (!bound && !reml_stopped_at_cap(reml.out, round, convergence))
      return(invisible(FALSE))
    ## beside the warning of a bound, which says to read the fit as on it
    signal_response_scale(
      paste0('The AI-REML run ',
             if (bound) paste('ended near a bound of the parameter space (a',
                              'variance at 0, or a correlation at 1 or -1)')
             else 'stopped at its limit of rounds',
             ', and a trait has a variance below ',
             format(REML_PLAIN_VARIANCE[1L]), '. The units of a trait this small ',
             'can be the cause, and the fit wrong.'),
      v, off, if (bound) ' before you read this fit as on that bound')
    return(invisible(TRUE))
  }
  if (!any(grepl('Residual variance', reml.out, fixed = TRUE)))
    return(invisible(FALSE))
  est <- tryCatch(suppressWarnings(lapply(reml_final_variances(reml.out), diag)),
                  error = function(e) list(NA))
  residual <- est[[length(est)]]
  ## the trait of each row of a block, as in bound_component()
  trait <- (sequence(lengths(est)) - 1L) %% length(v) + 1L
  high <- which.max(unlist(est))
  low <- which.min(residual)
  if (!isTRUE(unlist(est)[high] > REML_COMPONENT_RATIO * residual[low]) ||
      !isTRUE(v[trait[high]] > 100 * v[low])) return(invisible(FALSE))
  signal_response_scale(
    not_relied_on(paste('a fit whose largest variance component is more than',
                        format(REML_COMPONENT_RATIO),
                        'times its smallest residual variance')), v, off)
  invisible(TRUE)
}

# What to multiply a trait of variance `v` by: the power of 10 that leaves a variance
# of 10^0.5 to 10^2.5, about 3 to 300. Not less: with a variance of 0.1 to 1,
# BLUPF90+'s own limits still got some fits of two traits on a bound wrong, and the
# advice could turn a right fit into a wrong one.
scale_factor <- function(v) 10^-floor((log10(v) - .5) / 2)

not_relied_on <- function(what)
  paste0('BLUPF90+ cannot be relied on for ', what,
         ': the fit can be wrong and look like any other.')

# The warning of the two functions above: `why`, what to multiply the traits `off`,
# of variances `v`, by, and to fit again, `before` something. The class lets an AR rho
# grid warn once.
signal_response_scale <- function(why, v, off, before = NULL) {
  trait <- if (length(v) == 1L) 'the response'
           else if (is.null(names(v))) paste('trait', off)
           else paste0("'", names(v)[off], "'")
  by <- vapply(scale_factor(v[off]), format, '')
  warning(structure(
    class = c('breedR_response_scale', 'warning', 'condition'),
    list(message = paste0(
      why, ' ',
      paste0('The variance of ', trait, ' is ',
             vapply(v[off], format, '', digits = 2),
             ': multiply ', trait, ' by ', by, collapse = '. '),
      ', and fit the model again', before, '.'), call = NULL)))
}


## Random terms whose initial covariance of two traits that share none of
## their levels is not 0: one warning per term, naming the pairs (#213). The
## warning has class 'breedR_unestimable_covariance', muffled in the fits of
## an AR rho grid as the residual one is. gibbsf90() passes gibbs = TRUE:
## gibbsf90+ samples such a covariance (#290).
warn_unestimable_covariance <- function(var.ini, mf, response, gibbs = FALSE) {
  response <- as.matrix(response)
  tt <- attr(attr(mf, 'terms'), 'term.types')
  tr <- colnames(response)
  if (is.null(tr)) tr <- paste('trait', seq_len(ncol(response)))
  for (term in names(tt)[tt == 'random']) {
    v <- as.matrix(var.ini[[term]])
    apart <- unlinked_traits(mf[[term]], response)
    if (!identical(dim(v), dim(apart))) next
    pairs <- which(apart & v != 0 & upper.tri(apart), arr.ind = TRUE)
    if (!nrow(pairs)) next
    pairs <- pairs[order(pairs[, 1L], pairs[, 2L]), , drop = FALSE]
    msg <- paste0("No level of the random term '", term, "' has records of ",
                  "both traits of ",
                  paste(tr[pairs[, 1L]], 'and', tr[pairs[, 2L]], collapse = ', '),
                  ", so their covariance in '", term, "' cannot be ",
                  "estimated. Its initial value is not 0, so ",
                  if (gibbs)
                    paste0("gibbsf90+ samples it from no information (with ",
                           "fixed_var, holds it at that value). ")
                  else
                    paste0("the backend estimates it from no information and ",
                           "counts it as a parameter in the AIC and in the df ",
                           "of logLik(). "),
                  "An initial value of 0 holds it at 0.")
    warning(structure(class = c('breedR_unestimable_covariance', 'warning',
                                'condition'),
                      list(message = msg, call = NULL)))
  }
  invisible(NULL)
}


## Codes of individuals written in x, one integer per element (#137). A number,
## or text that as.numeric() reads as one ("05", "5.0"), is read as that number
## if it is whole and within the integer range; anything else gives NA, as a
## missing value does. as.integer() alone would truncate 5.7 to 5 and read
## TRUE as 1, attaching the record to another individual.
whole_codes <- function(x) {
  if (!is.numeric(x)) x <- as.character(x)
  num <- if (is.numeric(x)) x else suppressWarnings(as.numeric(x))
  codes <- suppressWarnings(as.integer(num))
  codes[!is.na(codes) & codes != num] <- NA_integer_
  codes
}

## The elements of a component list reach its checker through do.call(), so
## they are the leading arguments of the checker's call, `call`, in their order
## in the list. R gives an element without a name to the first argument that
## the named ones leave free: after them, it was used as another element or
## ignored without a message, such as an unnamed 2 taken as competition_decay
## (#251). Such an element is refused, naming its position in the list. A ...
## in `call`, from a caller that passes its own on, is expanded from `envir`.
refuse_unnamed_elements <- function(call, envir, component) {
  call <- match.call(function(...) NULL, call, envir = envir)
  nm <- names(call)[-1]
  if (is.null(nm)) nm <- character(length(call) - 1L)
  pos <- which(!nzchar(nm))
  if (length(pos))
    stop(if (length(pos) > 1) 'Elements ' else 'Element ', toString(pos),
         ' of the ', component, ' component ',
         if (length(pos) > 1) 'have' else 'has', ' no name. Every element',
         ' must be named, as in ?remlf90.', call. = FALSE)
  invisible(TRUE)
}

## Checks and completes the specification of a genetic model
check_genetic <- function(model = c('add_animal', 'competition'),
                          pedigree,
                          id,
                          coordinates,
                          competition_decay = 1,
                          pec = FALSE,
                          autofill = TRUE,
                          var.ini,
                          data,
                          response,
                          trait.active = NULL,
                          pec.trait.active = NULL,
                          ...,
                          from_checkpoint = FALSE) {
  
  ## do not include data in the call
  ## data is an auxiliar for checking and substituting id
  ## but it is not part of the genetic component specification
  mc <- match.call()
  mc <- mc[!names(mc) %in% c('data', 'response', 'trait.active',
                             'pec.trait.active', 'from_checkpoint')]

  ## The elements of the genetic component are the formals above. The dots
  ## take only the simulation-only elements of ?simulation, which
  ## breedR.sample.phenotype() passes along with the rest of its genetic list.
  ## Any other name is refused: ignored, it would leave its default in place
  ## and fit another model without notice (#180).
  dots <- match.call(expand.dots = FALSE)$...
  dots <- if (is.null(names(dots))) character(length(dots)) else names(dots)
  unknown <- unique(dots[!dots %in% c('Nparents', 'sigma2_a',
                                      'check.factorial', 'relations')])
  if (length(unknown)) {
    shown <- ifelse(nzchar(unknown), paste0("'", unknown, "'"),
                    'an element without a name')
    stop('Unknown element', if (length(unknown) > 1) 's',
         ' in the genetic component: ', toString(shown), '.',
         if ('decay' %in% unknown)
           " The decay of the competition weights is called 'competition_decay'.",
         call. = FALSE)
  }

  ## An element without a name (#251)
  refuse_unnamed_elements(sys.call(), parent.frame(), 'genetic')

  ## Mandatory arguments
  for (arg in c('model', 'pedigree', 'id')) {
    if (eval(call('missing', as.name(arg))) || 
        eval(call('is.null', as.name(arg))))
      stop(paste('Argument', arg, 'required in the genetic component.'))
  }
  
  ## Match argument model
  mc$model <- match.arg(model)
  
  ## Check type of argument pedigree 
  ## recode if necessary and always return a 'pedigree'
  if (!inherits(pedigree, 'pedigree')){
    ped.df <- try(as.data.frame(pedigree))
    if (inherits(ped.df, 'try-error')) 
      stop(paste('The argument pedigree in the genetic component',
                 'must be coercible to data.frame'))
    if (!ncol(ped.df) == 3)
      stop(paste('The argument pedigree in the genetic component',
                 'must have exactly 3 columns\ncorresponding to the',
                 'individual, its father and its mother respectively.'))
    pedigree <- build_pedigree(1:3, data = ped.df)
  }
  if (!all(check_pedigree(pedigree))) {
    pedigree <- build_pedigree(1:3, data = as.data.frame(pedigree))
  }
  mc$pedigree <- eval(pedigree, parent.frame())
  
  
  ## id must be either a variable name in data
  ## or a vector of codes in the pedigree
  if (length(id) == 1) {
    if (is.character(id) && id %in% names(data)) {
      ids <- data[, id]
      ## Anything not numeric is read by its text: a factor by its labels,
      ## since as.integer() alone returns its level codes, which are the codes
      ## of other individuals (#125); a logical as "TRUE"/"FALSE", which is
      ## not a code (#137).
      if (!is.numeric(ids)) ids <- as.character(ids)
      codes <- whole_codes(ids)
      ## A value that is not a whole number comes back as NA (#137). A
      ## missing id is left for pedigree_index() to report below.
      if (any(bad <- is.na(codes) & !is.na(ids))) {
        bad_ids <- unique(ids[bad])
        stop("The following values of the variable '", id, "' in the genetic ",
             "component cannot be read as codes of individuals:\n ",
             toString(paste0("'", utils::head(bad_ids, 10L), "'")),
             if (length(bad_ids) > 10L) ", ...",
             call. = FALSE)
      }
      mc$id <- codes
    } else
      stop(paste('The argument id in the genetic component',
                 'must be either a vector of codes or a variable',
                 'name in the argument data.'))
  } else {
    mc$id <- id
  }

  ## The codes in id must correspond to valid codes in the pedigree
  ## possibly recoded. pedigree_index() stops naming those that do not.
  id.internal <- pedigree_index(mc$pedigree, mc$id)

  ## flag indicating whether the var.ini was taken by default
  ## or specified by the user
  attr(mc, 'var.ini.default') <- FALSE

  ## default initial variance function
  div_fun <- breedR.getOption('default.initial.variance')
  
  ## dimension of the genetic effect
  dim <- switch(mc$model, add_animal = 1, competition = 2)
  
  ## Set default var.ini if missing
  if (missing(var.ini) || is.null(var.ini)) {

    ## default initial covariance matrix
    var.ini <- if (isTRUE(from_checkpoint))
      resume_placeholder_variance(response, dim)
      else eval(div_fun)(response, dim = dim, cor.effect = 0.1, digits = 2)
    
    ## set flag indicating a default initial value
    attr(mc, 'var.ini.default') <- TRUE
  }
  
  ## Validate initial variance (SPD, dimensions, etc.)
  active <- if (!is.null(trait.active))
    expand_trait_mask(trait.active, ncol(as.matrix(response)), dim)
  validate_variance(
    var.ini,
    dimension = rep(dim*ncol(as.matrix(response)), 2),
    where = 'genetic component.', active = active)
  var.ini <- mask_variance(var.ini, active)
  
  ## Checks specific to competition models
  if (mc$model == 'competition') {
    
    ## Mandatory arguments
    for (arg in c('coordinates')) {
      if (eval(call('missing', as.name(arg))))
        stop(paste('Argument', arg, 'required in the genetic component.'))
    }
    
    mc$coordinates <- normalise_coordinates(coordinates,
                                            where = 'genetic component')

    ## A record without coordinates has no position: it has no neighbours
    ## and is nobody's neighbour. That leaves the fit unchanged only for a
    ## record without a phenotype, such as a founder that
    ## breedR.sample.phenotype() returns (#179). A record with a phenotype
    ## needs both coordinates, and one with a single coordinate missing is
    ## refused even without a phenotype: it may stand somewhere and compete.
    nopos <- !stats::complete.cases(mc$coordinates)
    half <- xor(is.na(mc$coordinates[[1]]), is.na(mc$coordinates[[2]]))
    bad <- half
    if (any(nopos) && NROW(response) == nrow(mc$coordinates))
      bad <- bad | (nopos & rowSums(!is.na(as.matrix(response))) > 0)
    if (any(bad)) {
      rows <- which(bad)
      stop('In the competition model each record needs both coordinates, ',
           'or neither if it has no phenotype, but some records have a ',
           'missing coordinate (rows ', toString(utils::head(rows, 10L)),
           if (length(rows) > 10L) ', ...', ' of coord).', call. = FALSE)
    }

    ## Each position holds one individual (#191). competition() places one
    ## record per cell, so of the records of different individuals at one
    ## position all but the last would be nobody's neighbour. Repeated
    ## records of one individual at its position are accepted. A record
    ## without a complete position is left out here (#179).
    if (length(id.internal) == nrow(mc$coordinates)) {
      ok <- stats::complete.cases(mc$coordinates)
      key <- paste(mc$coordinates[[1]], mc$coordinates[[2]], sep = '\r')
      n.ind <- tapply(id.internal[ok], key[ok], function(i) length(unique(i)))
      if (any(n.ind > 1)) {
        rows <- which(ok & key %in% names(n.ind)[n.ind > 1])
        stop('In the competition model each position holds one individual, ',
             'but records of different individuals share a position ',
             '(rows ', toString(utils::head(rows, 10L)),
             if (length(rows) > 10L) ', ...', ' of coord).', call. = FALSE)
      }
    }
    
    ## Check pec argument
    # Specification of Permanent Environmental Effect
    ## Must be a list or a logical
    ## in the latter case, make it a list
    if (!is.list(pec)) {
      if (length(pec) == 1) {
        if (is.logical(pec)) {
          pec <- list(present = pec)
        } else {
          if (is.numeric(pec) && pec > 0) {
            pec <- list(present = TRUE, var.ini = pec)
          } else {
            stop('pec must be either list, a logical value or a positive number')
          }
        }
      } else {
        stop('pec must be either a list, a logical value or a positive number')
      }
    }
    
    ## Must be named
    if (is.null(names(pec)) || !all(nchar(names(pec))>0))
      stop('pec must be a named list')
    
    ## Match names
    names(pec) <- match.arg(names(pec), c('present', 'var.ini'), several.ok = TRUE)
    
    ## If there is no specification of 'present' it means it is present
    if (!'present' %in% names(pec)) {
      pec$present <- TRUE
    }
    
    ## Default initial variance, for a pec in the model only: that of an
    ## absent pec is never used, and could stop a call whose var.ini are all
    ## given (#297)
    if (!'var.ini' %in% names(pec) && pec$present) {
      if (!attr(mc, 'var.ini.default') && pec$present) {
        stop(paste0('var.ini must be specified for pec as well, ',
                    'in the competition specification.\n',
                    'e.g. pec = list(present = TRUE, var.ini = 1)'))
      }
      
      ## default initial covariance matrix
      pec$var.ini <- if (isTRUE(from_checkpoint))
        resume_placeholder_variance(response)
        else eval(div_fun)(response, dim = 1, cor.effect = 0.1, digits = 2)
    }
    
    ## Validate initial variance in pec, if any
    if ('var.ini' %in% names(pec)) {
      validate_variance(pec$var.ini,
                        what = "pec$var.ini",
                        where = "genetic component",
                        dimension = if (is.null(pec.trait.active)) dim(as.matrix(pec$var.ini))
                                    else rep(ncol(as.matrix(response)), 2),
                        active = pec.trait.active)
      pec$var.ini <- mask_variance(pec$var.ini, pec.trait.active)
    }
    
    ## At this point, names should match exactly those
    if (!all(idx <- names(pec) %in% c('present', 'var.ini'))) {
      bad.args <- names(pec)[!idx]
      stop(paste0('Unrecognized argument',
                  ifelse(length(bad.args) == 1, '', 's'), ' ',
                  paste(bad.args, collapse = ', '), ' in pec'))
    }
    if (!is.logical(pec$present) | length(pec$present) != 1)
      stop('one logical value expected in pec$present')
    mc$pec <- pec
    
    ## TODO: check here whether none or all var.ini were specified
    ## and return var.ini.default as an attribute
    
    ## If missing, assume the default value
    stopifnot(is.numeric(competition_decay))
    stopifnot(competition_decay > 0)
    mc$competition_decay <- competition_decay
  }
  
  mc$var.ini <- var.ini
  mc$autofill <- autofill
  
  return(structure(as.list(mc[-1]),
                   var.ini.default = attr(mc, 'var.ini.default')))
}



check_spatial <- function(model = c('splines', 'AR', 'blocks'),
                          coordinates,
                          id,
                          n.knots,
                          rho,
                          autofill = TRUE,
                          sparse   = TRUE,
                          var.ini,
                          data,
                          response,
                          trait.active = NULL,
                          from_checkpoint = FALSE) {

  ## do not include data in the call
  ## data is an auxiliar for checking and substituting id
  ## but it is not part of the genetic component specification
  mc <- match.call()
  mc <- mc[!names(mc) %in% c('data', 'response', 'trait.active',
                             'from_checkpoint')]
  refuse_unnamed_elements(sys.call(), parent.frame(), 'spatial')

  for (arg in c('model', 'coordinates')) {
    if (eval(call('missing', as.name(arg))))
      stop(paste('Argument', arg, 'required in the spatial component.'))
  }
  
  mc$model <- match.arg(model)
  
  mc$coordinates <- normalise_coordinates(coordinates, 'spatial component')
  
  ## If blocks model, include the values of the relevant covariate
  if (model == "blocks") {
    
    ## id must be either a variable name in data
    ## or a vector of codes in the pedigree
    if (length(id) == 1) {
      if (is.character(id) && id %in% names(data)) {
        ids <- data[, id]
        ## Read the column as it is: as.integer() cut codes such as 1.1 and
        ## 1.2 to one block, made character labels NA and replaced the labels
        ## of a factor by its level codes (#126). A double column of whole
        ## codes within the integer range is made integer first, so that 1e5
        ## is labelled "100000" rather than "1e+05" (as in #43). Codes that are
        ## not whole, or are out of range, are kept as they are, never cut.
        ## Classed columns, such as dates, are made a factor as they are.
        if (is.double(ids)) {
          ## Infinite codes are refused; NaN is missing, as NA: no block
          if (any(is.infinite(ids)))
            stop(paste0("The variable '", id, "' giving the blocks has ",
                        "non-finite codes (",
                        paste(unique(unclass(ids)[is.infinite(ids)]),
                              collapse = ', '),
                        "). A block code must be finite or missing."))
          ids[is.nan(ids)] <- NA
          if (!is.object(ids) &&
              all(is.na(ids) | (ids == trunc(ids) &
                                abs(ids) <= .Machine$integer.max)))
            ids <- as.integer(ids)
        }
        ## Only blocks with records are fitted: unused levels are dropped
        mc$id <- droplevels(as.factor(ids))
      } else
        stop(paste('The argument id in the block component',
                   'must be either a vector of codes or a variable',
                   'name in the argument data.'))
    }
    mc$id <- eval(mc$id)
    
    # Only factors make sense for blocks
    # If it is already a factor, it may have
    # unobserved levels. Otherwise, make it a factor.
    if( !is.factor(mc$id) )
      mc$id <- as.factor(mc$id)
    
  }
  
  ## checks for splines models
  if (mc$model == 'splines') {
    if (!missing(n.knots)) {
      ## If n.knots specified, check consistency
      if (!is.vector(n.knots) || length(n.knots) !=2 || !all(n.knots%%1==0))
        stop(paste('n.knots must be a vector of two integers'))
      mc$n.knots <- n.knots
    }
  }
  
  ## checks for AR models
  if (model == 'AR'){
    
    ## rho not specified: make it NA in both dimensions
    if (missing(rho) || is.null(rho)) rho <- matrix(c(NA, NA), 1, 2)
    
    if (any(is.na(rho))) {
      ## A bare length-two vector is one row (one candidate pair, possibly with
      ## an NA to search that dimension's default grid) -- not two rows of a
      ## single column, which is what as.data.frame() would otherwise make of
      ## it inside build.AR.rho.grid().
      if (is.null(dim(rho)) && is.atomic(rho)) {
        if (length(rho) != 2)
          stop('rho must contain exactly two components')
        rho <- matrix(rho, nrow = 1, ncol = 2)
      }
      rho.grid <- build.AR.rho.grid(rho)
    } else {
      ## Fully specified: keep a plain vector as-is (a single fit, not a grid --
      ## downstream code tests is.null(nrow(spatial$rho)) to tell the two apart).
      ## A matrix/data.frame is an actual grid; convert it to a data.frame so
      ## transform(spatial$rho, ...) in remlf90() dispatches on
      ## transform.data.frame rather than falling through to transform.default,
      ## which evaluates in the wrong frame.
      rho.grid <- if (is.null(dim(rho))) rho else as.data.frame(rho)
    }
    

    check_rho_values <- function(rho) {
     if (!all(vapply(rho, is.numeric, TRUE)))
      stop('Argument rho in the spatial component must be numeric')
      if (any(abs(rho)>=1))
        stop('rho must contain numbers strictly between -1 and 1')
      if (!is.vector(rho))
        stop('rho must be a vector')
      if (length(rho)!=2)
        stop('rho must contain exactly two components')
      
      return(invisible(TRUE))
    }
    
    if (is.null(nrow(rho.grid))) {
      ## i.e. if is not really a grid
      check_rho_values(rho.grid)
    } else {
      ## grid case
      apply(rho.grid, 1, check_rho_values)
    }
    
    mc$rho <- rho.grid
  }
  
  ## flag indicating whether the var.ini was taken by default
  ## or specified by the user
  attr(mc, 'var.ini.default') <- FALSE
  
  ## default initial variance function
  div_fun <- breedR.getOption('default.initial.variance')

  ## dimension of the spatial effect
  dim <- 1
  
  if (missing(var.ini) || is.null(var.ini)) {
    
    ## default initial covariance matrix
    var.ini <- if (isTRUE(from_checkpoint))
      resume_placeholder_variance(response, dim)
      else eval(div_fun)(response, dim, cor.effect = 0.1, digits = 2)
    
    ## set flag indicating a default initial value
    attr(mc, 'var.ini.default') <- TRUE
  } 

  ## Validate initial variance (SPD, dimensions, etc.)
  validate_variance(
    var.ini,
    dimension = rep(dim*ncol(as.matrix(response)), 2),
    where = 'spatial component.', active = trait.active
  )
  mc$var.ini <- mask_variance(var.ini, trait.active)
  
  ## evaluate remaining parameters
  mc$autofill <- autofill
  mc$sparse   <- sparse
  
  return(structure(as.list(mc[-1]),
                   var.ini.default = attr(mc, 'var.ini.default')))
}



check_generic <- function(x, response, traits = NULL, from_checkpoint = FALSE){
  
  mc <- match.call()
  
  if (missing(x)) return(NULL)
  
  ## check general specification
  if (!is.list(x) || is.null(names(x)))
    stop('The generic component must be a named list.', call. = FALSE)
  if (!all(nchar(names(x))>0))
    stop('All elements of the generic component must be named.', call. = FALSE)
  if (any(duplicated(names(x))))
    stop('Duplicated names in generic elements.', call. = FALSE)
  if (!all(idx <- sapply(x,is.list))) {
    nm <- names(x)[!idx]
    if (length(nm) > 1)
      msg <- paste("Elements", paste(nm, collapse = ", "),
                   "of the generic component must be lists.")
    else
      msg <- paste("Element", paste(nm, collapse = ", "),
                   "of the generic component must be a list.")
    stop(msg, call. = FALSE)
  }
  
  ## validate individual elements
  for (arg.idx in seq_along(x)){ 
    id <- paste("generic component", names(x)[arg.idx])
    result <- do.call(
      'validate_generic_element', 
      c(x[[arg.idx]],
        response = list(response),
        where = id,
        trait.active = list(traits[[generic_effect_names(x)[arg.idx]]]),
        from_checkpoint = from_checkpoint)
    )
    ## If valid, the original spec might have been completed
    ## with a default initial variance
    x[[arg.idx]] <- result
  }
  
  ## Check default var.ini values
  ## Either all specified or all by default
  var.ini.default <- vapply(x, attr, TRUE, 'var.ini.default')
  if (any(var.ini.default) && any(!var.ini.default)) {
    stop(paste('Some initial variances missing in the generic component.\n',
               'Please specify either all or none.'), call. = FALSE)
  }
  
  ## Merge individual attributes into the list object
  for (i in seq_along(x)) attr(x[[i]], 'var.ini.default') <- NULL
  attr(x, 'var.ini.default') <- any(var.ini.default)
  
  return(x)
}


validate_generic_element <- function(incidence, 
                                     covariance, 
                                     precision, 
                                     var.ini, 
                                     response,
                                     where,
                                     trait.active = NULL,
                                     from_checkpoint = FALSE) {
  
  mc <- match.call()
  mc <- mc[!names(mc) %in% c('response', 'where', 'trait.active',
                             'from_checkpoint')]
  
  for (arg in c('incidence')) {
    if (eval(call('missing', as.name(arg))))
      stop(paste('Argument', arg, 'required in the', where), call. = FALSE)
  }
  if (!xor(missing(covariance), missing(precision)))
    stop(paste('Exactly one argument between covariance',
               'and precision must be specified in the', where), call. = FALSE)
  
  if (missing(covariance)) {
    structure <- precision
    str.name <- 'precision'
  }
  else {
    structure <- covariance
    str.name <- 'covariance'
  }
  if(!is.matrix(incidence) && !inherits(incidence, 'Matrix'))
    stop(paste('Argument incidence must be of type matrix in the', where),
         call. = FALSE)
  if(!is.matrix(structure) && !inherits(structure, 'Matrix'))
    stop(paste(str.name, 'must be of type matrix in the', where), call. = FALSE)
  if(ncol(incidence) != nrow(structure))
    stop(paste('Non conformant incidence and', str.name, 'matrices in the', where),
         call. = FALSE)

  ## flag indicating whether the var.ini was taken by default
  ## or specified by the user
  attr(mc, 'var.ini.default') <- FALSE
  
  ## default initial variance function
  div_fun <- breedR.getOption('default.initial.variance')
  
  ## dimension of the generic effect
  dim <- 1
  
  if (missing(var.ini) || is.null(var.ini)) {
    ## If not specified, return function that gives the value
    ## in order to check later whether the value is default or specified
    var.ini <- if (isTRUE(from_checkpoint))
      resume_placeholder_variance(response, dim)
      else eval(div_fun)(response, dim, cor.effect = 0.1, digits = 2)
    
    ## set flag indicating a default initial value
    attr(mc, 'var.ini.default') <- TRUE
  }
  
  ## Validate initial variance 
  ## even if default: the user could have changed the default function
  validate_variance(
    var.ini,
    dimension = rep(dim*ncol(as.matrix(response)), 2),
    where = where, active = trait.active)
  
  mc$var.ini <- mask_variance(var.ini, trait.active)
  
  return(structure(as.list(mc[-1]),
                   var.ini.default = attr(mc, 'var.ini.default')))
}


#' Normalise coordinates specification
#' 
#' If checks succeed, returns a complete normalised specification.
#' 
#' @param x matrix-like object to be checked. Factor and character columns are
#'   read by their values; a value that is not a number is refused, a missing
#'   or blank one is left NA.
#' @param where string. Model component where coordinates were specified. For 
#'   error messages only. E.g. \code{where = 'genetic component'}.
#'   
#' @return a two-column data.frame, with numeric values.
normalise_coordinates <- function (x, where = '') {

    ## Check coordinates and cast to data.frame
  coord <- try(as.data.frame(x))
  if (inherits(coord, 'try-error') || !is.data.frame(coord))
    stop(paste('Argument coordinates in the', where,
              'not coercible to a data.frame'))

  ## A factor holds the coordinates in its labels: as.numeric() alone returns
  ## its level codes, which close the gaps of the grid (#139). A label or a
  ## character value that is not a number is refused. A missing value (NA, or
  ## a blank string, which as.numeric() reads as NA) is left missing.
  for (j in seq_along(coord)) {
    v <- coord[[j]]
    if (!is.factor(v) && !is.character(v)) next
    if (is.factor(v)) v <- levels(v)[v]
    num <- suppressWarnings(as.numeric(v))
    bad <- is.na(num) & !is.nan(num) & !is.na(v) & !grepl('^[[:space:]]*$', v)
    if (any(bad)) {
      bad_v <- unique(v[bad])
      stop('Argument coordinates in the ', where, ": column '",
           names(coord)[j], "' has values that are not numbers: ",
           toString(paste0("'", utils::head(bad_v, 10L), "'")),
           if (length(bad_v) > 10L) ', ...',
           call. = FALSE)
    }
    coord[[j]] <- num
  }

  ## Recast to data.frame. If nrow(coord) == 1, vapply returns
  ## a named vector, not a data.frame. E.g.:
  ## is.data.frame(vapply(data.frame(x=1, y=2), as.numeric, rep(1, 1)))
  coord <- try(as.data.frame(vapply(coord,
                                    as.numeric,
                                    rep(1, nrow(coord)))))
  
  if (inherits(coord, 'try-error'))
    stop(paste('Argument coordinates in the', where, 'not numeric'))
  if (ncol(coord) != 2)
    stop(paste('Only two dimensions admitted for coordinates',
               'in the', where))
  return(coord)
}


## Whether the symmetric matrix x is positive definite beyond round-off
## (#289): every variance positive and the smallest eigenvalue of the
## correlation matrix above 1e-12. For a singular matrix, eigen() returns
## round-off of either sign as the smallest eigenvalue, a few times 1e-15 at
## most on the correlation scale, where the test does not depend on the
## units of the traits. Shared by every check that a matrix of (co)variances
## is positive definite, so that a default never fails validate_variance().
is_positive_definite <- function(x) {
  x <- as.matrix(x)
  d <- diag(x)
  if (!isTRUE(all(d > 0))) return(FALSE)
  ## Each entry divided by both square roots in turn: dividing by
  ## sqrt(d %o% d) instead would underflow or overflow in d %o% d for
  ## variances beyond 1e+-154
  r <- x / sqrt(d) / rep(sqrt(d), each = length(d))
  min(eigen(r, symmetric = TRUE, only.values = TRUE)$values) > 1e-12
}


#' Check properties for a covariance matrix
#'
#' @details A matrix is taken as positive definite when every variance is
#'   positive and the smallest eigenvalue of its correlation matrix is above
#'   1e-12, so that a singular matrix is refused whatever the sign of the
#'   round-off in its computed eigenvalues (#289).
#'
#' @param x number or matrix.
#' @param dimension numeric vector with dimensions of the matrix
#' @param what string. What are we validating
#' @param where string. Model component where coordinates were specified. For 
#'   error messages only. E.g. \code{where = 'competition specification'}.
#' @param active optional logical vector selecting the covariance coordinates
#'   that must form a positive-definite principal submatrix. The full matrix
#'   must still be finite, symmetric, and of the specified dimensions.
#'
#' @return \code{TRUE} if all checks pass
validate_variance <- function (x, dimension = dim(as.matrix(x)),
                               what = 'var.ini', where = '', active = NULL) {

  stopifnot(
    is.numeric(x <- as.matrix(x)),
    is.numeric(dimension),
    length(dimension) == 2
  )
  
  if (nrow(x)!=ncol(x))
    stop(paste(what, "must be a square matrix in the", where), call. = FALSE)
  if (length(x) != prod(dimension))
    stop(paste(what, "must be a", paste(dimension, collapse = 'x'),
               "matrix in the", where), call. = FALSE)
  if (!is.null(active)) {
    active <- trait_mask(active, nrow(x))
    if (!all(is.finite(x)) || !isSymmetric(x, check.attributes = FALSE))
      stop(paste(what, 'must be finite and symmetric in the', where), call. = FALSE)
    retained <- x[active, active, drop = FALSE]
    if (!is_positive_definite(retained))
      stop("The active covariance block for '", what, "' must be SPD",
           if (!is.null(names(active))) paste0(' (traits: ',
             paste(unique(names(active)[active]), collapse = ', '), ')'),
           '.', call. = FALSE)
    return(TRUE)
  }
  if (!isSymmetric(x, check.attributes = FALSE) || !is_positive_definite(x))
    stop(paste(what, "must be a SPD matrix in the", where), call. = FALSE)
  
  return(TRUE)
}


## Default initial variance under remlf90(cont = TRUE). The checkpoint
## replaces every initial variance after build.effects(), so the
## data-based default would be discarded, and it is undefined (all NA)
## when no record observes every trait (#71). Any SPD matrix of the right
## dimension passes the validations it meets first, and the checkpoint's
## dimension check is keyed on it.
resume_placeholder_variance <- function(response, dim = 1) {
  diag(dim * ncol(as.matrix(response)))
}


## Trait presence is independent of starting values and observation missingness.
## Keep these helpers shared by all effects, backend translation and recovery.
trait_mask <- function(trait.active, ntraits) {
  if (is.null(trait.active)) return(rep(TRUE, ntraits))
  if (!is.logical(trait.active) || length(trait.active) != ntraits ||
      anyNA(trait.active) || !any(trait.active))
    stop('Invalid internal trait-presence mask.', call. = FALSE)
  trait.active
}

expand_trait_mask <- function(trait.active, ntraits, size = 1L) {
  rep(trait_mask(trait.active, ntraits), times = size)
}

effect_trait_mask <- function(effect, ntraits) {
  trait_mask(effect$trait.active, ntraits)
}

effect_covariance_mask <- function(effect, ntraits) {
  expand_trait_mask(effect$trait.active, ntraits, length(effect$effects))
}

has_trait_restrictions <- function(effects) {
  any(vapply(effects, function(x) !is.null(x$trait.active) &&
               any(!x$trait.active), TRUE))
}

solution_trait_masks <- function(effects, ntraits) {
  masks <- lapply(effects, function(g)
    rep(list(effect_trait_mask(g, ntraits)), max(1L, length(g$effects))))
  stats::setNames(unlist(masks, recursive = FALSE), get_efnames(effects))
}

mask_variance <- function(x, active) {
  if (is.null(active) || all(active)) return(x)
  x <- as.matrix(x)
  x[!active, ] <- 0
  x[, !active] <- 0
  x
}

generic_effect_names <- function(generic) {
  nm <- names(generic)
  special <- nm %in% c('genetic', 'spatial')
  nm[special] <- paste0('generic_', nm[special])
  nm
}

random_group_names <- function(mf, genetic, spatial, generic) {
  tt <- attr(attr(mf, 'terms'), 'term.types')
  c(names(tt)[tt == 'random'],
    if (!is.null(genetic)) 'genetic',
    if (!is.null(genetic) && identical(genetic$model, 'competition') &&
        isTRUE(genetic$pec$present)) 'pec',
    if (!is.null(spatial)) 'spatial', generic_effect_names(generic))
}

## remlf90() names each effect of the fit: a fixed or random term by its label, the
## components genetic (genetic_direct and genetic_competition in the competition
## model), pec and spatial, and each generic element by generic_effect_names().
## The extractors look the effects up by these names and take the first of two,
## and an effect named genetic is taken for the genetic component whether there is
## one or not (components$pedigree, the default heritability). The names of the
## effects must be distinct, and genetic, spatial and pec are not names of terms
## (#204).
refuse_effect_name_clashes <- function(mf, genetic, spatial, generic) {
  terms <- names(attr(attr(mf, 'terms'), 'term.types'))
  competition <- identical(genetic$model, 'competition')
  component <- c(
    if (!is.null(genetic)) 'genetic',
    if (competition) c('genetic_direct', 'genetic_competition'),
    if (competition && isTRUE(genetic$pec$present)) 'pec',
    if (!is.null(spatial)) 'spatial')
  quoted <- function(x) toString(paste0("'", x, "'"))
  bad <- terms[terms %in% c('genetic', 'spatial', 'pec', component)]
  if (length(bad))
    stop('Fixed or random terms cannot take the name of a component of the ',
         'model, which remlf90() gives to its effect: ', quoted(bad),
         '. Rename the variable in data, and in the formula.', call. = FALSE)
  gen <- generic_effect_names(generic)
  bad <- names(generic)[gen %in% component]
  if (length(bad))
    stop('Generic elements cannot take the name of a component of the model, ',
         'which remlf90() gives to its effect: ', quoted(bad),
         '. Rename the element.', call. = FALSE)
  bad <- terms[terms %in% gen]
  if (length(bad))
    stop('Fixed or random terms cannot take the name of an element of the ',
         'generic component: ', quoted(bad),
         '. Rename the variable, or the element.', call. = FALSE)
  dup <- unique(gen[duplicated(gen)])
  if (length(dup))
    stop(paste0('The generic elements ',
                vapply(dup, function(x) paste(paste0("'", names(generic)[gen == x], "'"),
                                              collapse = ' and '), ''),
                ' are both stored as ', paste0("'", dup, "'"), collapse = '; '),
         '. Rename one of them.', call. = FALSE)
  invisible(TRUE)
}

check_effect_traits <- function(traits, response) {
  if (is.null(traits) || (is.list(traits) && !length(traits))) return(NULL)
  nm <- names(traits)
  if (!is.list(traits) || is.null(nm) || anyNA(nm) ||
      any(!nzchar(nm)) || anyDuplicated(nm))
    stop("'traits' must be a list with unique, nonempty random-effect group names.",
         call. = FALSE)
  tr <- colnames(response)
  if (ncol(response) < 2L || is.null(tr) || anyNA(tr) ||
      any(!nzchar(tr)) || anyDuplicated(tr))
    stop("'traits' requires a multivariate response with unique, nonempty column names.",
         call. = FALSE)
  lapply(stats::setNames(nm, nm), function(n) {
    selected <- traits[[n]]
    if (!is.character(selected) || !length(selected) || anyNA(selected) ||
        any(!nzchar(selected)) || anyDuplicated(selected))
      stop("traits[['", n, "']] must contain unique, nonmissing response names ",
           'and select at least one trait.', call. = FALSE)
    unknown <- setdiff(selected, tr)
    if (length(unknown))
      stop("Unknown trait '", paste(unknown, collapse = "', '"),
           "' for random-effect group '", n, "'. Available traits: ",
           paste(tr, collapse = ', '), '.', call. = FALSE)
    stats::setNames(tr %in% selected, tr)
  })
}

check_trait_groups <- function(traits, mf, genetic, spatial, generic) {
  if (is.null(traits)) return(NULL)
  groups <- random_group_names(mf, genetic, spatial, generic)
  tt <- attr(attr(mf, 'terms'), 'term.types')
  all_names <- c(names(tt)[tt == 'fixed'], groups)
  for (nm in names(traits)) {
    if (!nm %in% groups || sum(all_names == nm) != 1L)
      stop("Unknown or ambiguous random-effect group '", nm,
           "' in 'traits'. Available groups: ", paste(unique(groups), collapse = ', '),
           '. For different fixed effects by trait, use renumf90().', call. = FALSE)
  }
  traits <- traits[!vapply(traits, all, TRUE)]
  if (!length(traits)) NULL else traits
}
