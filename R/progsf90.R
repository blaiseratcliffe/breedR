# Build effects parameters
# 
# This function builds a list of effects parameters
# as required by Misztal's progsf90 suite of programs
# @references
# \url{http://nce.ads.uga.edu/wiki/lib/exe/fetch.php?media=blupf90.pdf}
build.effects <- function (mf, genetic, spatial, generic, var.ini, traits = NULL) {
  
  # Build up effects data (position, levels, type)

  # Model terms
  mt <- attr(mf, 'terms')

  effects <- list()

  ## Fixed effects
  effects <- c(effects,
               lapply(mf[, names(which(attr(mt, 'term.types') == 'fixed')),
                         drop = FALSE],
                      fixed))
  
  ## Random effects
  mf.rnd <- mf[, names(which(attr(mt, 'term.types') == 'random')),
               drop = FALSE]

  for (x in names(mf.rnd)) {
    effect.item <- effect_group(list(diagonal(mf.rnd[[x]])),
                                cov.ini = var.ini[[x]],
                                ntraits = ncol(stats::model.response(mf)),
                                trait.active = traits[[x]])
    effect.item.list <- structure(list(effect.item),
                                  names = x)
    effects <- c(effects, effect.item.list)
  }
  
  # Genetic effect
  # Both the additive genetic and spatial terms are "cross"
  # The competition effect is nested into the additive genetic and it is 'cov'
  # with the funny structure of zeroes to produce the sum of effects
  # For pedigree effects, there might be more levels than those
  # present in the data. We must declare the levels present in the pedigree.
  
  if (!is.null(genetic)) {
    
    ## additive-genetic effect
    gen_direct <- additive_genetic_animal(
      pedigree = genetic$pedigree,
      idx      = genetic$id)
    
    ## effect-group with direct and eventually competition effects
    if (genetic$model == 'add_animal') {
      
      ## additive-genetic only
      effect.item <- effect_group(list(direct = gen_direct),
                                  cov.ini = genetic$var.ini,
                                  ntraits = ncol(stats::model.response(mf)),
                                  trait.active = traits[['genetic']])
      effect.item.list <- list(genetic = effect.item)
    } else {
      
      ## both direct and competition effects
      stopifnot(genetic$model == 'competition')
      gen_comp <- additive_genetic_competition(
        pedigree    = genetic$pedigree,
        coordinates = genetic$coordinates,
        id          = genetic$id,
        decay       = genetic$competition_decay,
        autofill    = genetic$autofill)
      
      effect.item <- effect_group(list(genetic_direct = gen_direct,
                                       genetic_competition = gen_comp),
                                  cov.ini = genetic$var.ini,
                                  ntraits = ncol(stats::model.response(mf)),
                                  trait.active = traits[['genetic']])
      effect.item.list <- list(genetic = effect.item)
      
      ## eventually, a second effect-group for pec      
      if (genetic$pec$present) {
        pec <- permanent_environmental_competition(
          coordinates = genetic$coordinates,
          decay       = genetic$competition_decay,
          autofill    = genetic$autofill
        )
        effect.item <- effect_group(list(pec = pec),
                                    cov.ini = genetic$pec$var.ini,
                                    ntraits = ncol(stats::model.response(mf)),
                                    trait.active = traits[['pec']])
        effect.item.list <- c(
          effect.item.list,
          list(pec = effect.item)
        )
      }
    }
    
    effects <- c(effects, effect.item.list)
  }
  
  # Spatial effect if applicable
  # We only have spatial coordinates of the dataset elements
  # TODO: let the user determine the degree/order of the B-splines
  # the functions build.*.model need to return a list with 
  # an element B
  if (!is.null(spatial)) {
    
    ## call the corresponding model constructor
    breedr_builder <- paste('breedr', tolower(spatial$model), sep = '_')
    sp <- do.call(breedr_builder, spatial)
    
    ## build the effect group with the (single) spatial model
    effect.item <- effect_group(structure(list(sp), names = class(sp)[1]),
                                cov.ini = spatial$var.ini,
                                ntraits = ncol(stats::model.response(mf)),
                                trait.active = traits[['spatial']])
    
    effects <- c(effects, list(spatial = effect.item))
  }
  
  
  ## Generic effect if applicable
  
  if( !is.null(generic) ) {
    
    ## From each element in the generic list, we build a generic object
    ## and make an effect_group with it alone, and the corresponding var.ini
    make_group <- function(x, name) {
      stopifnot('var.ini' %in% names(x))
      go <- do.call('generic', x[-grep('var.ini', names(x))])
      ef <- effect_group(list(go),
                         x[['var.ini']],
                         ntraits = ncol(stats::model.response(mf)),
                         trait.active = traits[[name]])
      return(ef)
    }
    group.names <- generic_effect_names(generic)
    generic.groups <- Map(make_group, generic, group.names)
    names(generic.groups) <- group.names
    
    effects <- c(effects,
                 generic.groups)
  }
  
  return(effects)
}


#' progsf90 class
#' 
#' This function parses a model frame and extracts the relevant fields
#' that are to be written in the parameter, data and auxiliary files
#' of the progsf90 programs.
#' 
#' @param mf model.frame for fixed and diagonal random effects
#' @param weights a vector of weights for the residual variance
#' @param effects breedr_modelframe
#' @param opt character. Options to be passed to Misztal's programs
#' @param res.var.ini positive number. Initial value for the residual variance.
#' @family progsf90
progsf90 <- function (mf, weights, effects, opt = c("sol se"), res.var.ini = 10) {
  
  ## Build models for random effects (in 'random')
  mt <- attr(mf, 'terms')
  
  ## types of effects (fixed / random)
  eff_types <- sapply(effects, effect_type)
  
  ## names of random groups
  rangroup.idx <- which(eff_types == 'random')

  # Number of traits
  # TODO: Should I pass only the response instead of the whole mf?
  # or maybe only ntraits?, or maybe include the response in effects?
  # (size of the response vector or matrix)
  ntraits <- ncol(as.matrix(stats::model.response(mf)))
  
  # Weights position
  w_pos <- ifelse(is.null(weights), '', ntraits + 1)

  ## renderpf90 all the effects
  ## positions in data file starting after offset for traits and weights
  effects.pf90 <- renderpf90.breedr_modelframe(effects, ntraits, w_pos>0)

  # Builds the lines in the EFFECTS section
  
  setup_effectline <- function(x) {
    with(x, paste(pos, levels, type, nest))
  }
  
  effect.lst <- lapply(effects.pf90, setup_effectline)

  # Phenotype
  Y <- mf[, attr(attr(mf, 'terms'), 'response')]
  
  # Code for missing observations
  # Use 0 if outside range of variation. Otherwise, use option 'missing'.
  # Overriden by user specification, whose code the NA are given too: the
  # backend stops reading the data at a line with the text NA (#332)
  if (is.null(user_code <- user_missing_code(opt))) {
    missing_code <- pf90_code_missing(Y)
    Y[which(is.na(Y))] <- missing_code
    if (!identical(missing_code, 0)) {
      opt <- c(opt, paste('missing', missing_code))
    }
  } else if (anyNA(Y)) {
    if (is.na(user_code))
      stop("The response has NA values, and the code of the option 'missing' ",
           "in 'progsf90.options' cannot be read as a whole number between ",
           "-", .Machine$integer.max, " and ", .Machine$integer.max,
           ". Correct it, or drop the option and give the missing responses ",
           "as NA.", call. = FALSE)
    Y[which(is.na(Y))] <- user_code
  }
  
  parse.rangroup <- function(x) {
    group.size <- nrow(as.matrix(effects.pf90[[x]]$var))/ntraits
    ## The group 'head' is the first effect with a number of levels > 0
    group.head <- head(which(effects.pf90[[x]]$levels != 0), 1)
    # Determine the right position in the effects list
    group.head.abs <- sum(sapply(effect.lst, length)[1:(x-1)]) + group.head
    
    ans <- list(pos = group.head.abs + 1:group.size - 1,
                type = effects.pf90[[x]]$model, 
                file = effects.pf90[[x]]$file_name, 
                cov  = effects.pf90[[x]]$var)
    if (!is.null(effects[[x]]$trait.active))
      ans$trait.active <- effects[[x]]$trait.active
    return(ans)
  }
  # Parameters  
  par <- list(datafile = 'data',
              ntraits  = ntraits,
              neffects = sum(sapply(effect.lst, length)),
              observations = paste(seq_len(ntraits), collapse = " "),
              weights  = w_pos,
              effects  = effect.lst,
              residvar = res.var.ini,
              rangroup = lapply(rangroup.idx, parse.rangroup),
              options = opt
  )
  
  # Data 
  # Columns ordered as in the effects list
  # after the trait(s) 
  dat.l <- lapply(effects.pf90, function(x) x$data)
  if (length(unique(nr <- sapply(dat.l, nrow))) > 1) {
    most.common.size <- as.numeric(names(which.max(table(nr))))
    offending.effects <- which(nr != most.common.size)
    msg <- paste('The incidence matrix of',
                  toString(names(offending.effects)),
                  'has not the expected number of rows.')
    stop(msg)
  }
  dat <- do.call(cbind, 
                 c(list(phenotype = Y),
                   list(w = weights),
                   dat.l))
  
  # Forbid missing values in dependent variables
  if (anyNA(dat[, -(1:ntraits)])) {
    idx <- which(is.na(dat[, -(1:ntraits), drop = FALSE]), arr.ind = TRUE)[, 1]
    stop('\nMissing values in covariates are not allowed\n',
         paste('check individuals:', paste(idx, collapse = ', ')))
  }

  # Additional Files
  build.file.single <- function(ef) {
    
    if (ef$file_name != '') {
      return(list(fname = ef$file_name,
                  file  = ef$file))
    }
  }
  files <- lapply(effects.pf90[rangroup.idx], build.file.single)
  
  ans <- list(parameter = par, data = dat, files = files)
  class(ans) <- 'progsf90'
  return(ans)
}


write.progsf90 <- function (pf90, dir) {
  
  write_matrix <- function(x) {
    apply(as.matrix(x), 1, paste, collapse = " ")
  }
  
  write_rangroup <- function(x) {
    c('RANDOM_GROUP',
      paste(x$pos, collapse = ' '),
      'RANDOM_TYPE',
      x$type,
      'FILE',
      x$file,
      '(CO)VARIANCES',
      write_matrix(x$cov))
  }
  
  # Parameter file
  parameter.file <- 
    with(pf90$parameter, 
         c('DATAFILE', datafile, 
           'NUMBER_OF_TRAITS', ntraits,
           'NUMBER_OF_EFFECTS', neffects,
           'OBSERVATION(S)', observations,
           'WEIGHT(S)', weights,
           'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT [EFFECT NESTED]',
           paste(unlist(effects)),
           'RANDOM_RESIDUAL VALUES', write_matrix(residvar),
           c(sapply(rangroup, write_rangroup), recursive = TRUE),
           paste('OPTION', options)))
  
  writeLines(as.character(parameter.file),
             con = file.path(dir, 'parameters'))

  # Data file
  utils::write.table(pf90$data,
              file = file.path(dir, pf90$parameter$datafile),
              row.names = FALSE, col.names = FALSE)

  for(fl in pf90$files) {
    if(!is.null(fl)) {
    # NAs are written as 0
    utils::write.table(fl$file, file=file.path(dir, fl$fname),
                row.names = FALSE, col.names = FALSE, na = "0")
    }
  }
}



# Leading number of each string, as a numeric vector (NA where there is none).
# Some fields in the REML output carry trailing text after their value, e.g.
#   -2logL = 5748.877 : AIC = 5754.877  logL convergence 0.7277E-14
# where coercing the whole AIC field would give NA with a warning.
first_number <- function(x) {
  m <- regexpr('[-+]?[0-9]*\\.?[0-9]+([EeDd][-+]?[0-9]+)?', x)
  ## An NA input gives an NA match position, which as a subscript below
  ## selects nothing to assign to and fails with 'replacement has length
  ## zero' -- an unreadable way to report a line that simply was not there.
  ## Treat it as what it is: no number.
  m[is.na(m)] <- -1L
  ans <- rep(NA_real_, length(x))
  ans[m != -1L] <- as.numeric(regmatches(x, m))
  ans
}


# The code of the `missing` option among `opts`, as BLUPF90+ and GIBBSF90+ read
# it from the parameter file (found with 2.73): the first line 'OPTION missing'
# counts, in lower case and with a blank, not a tab, after each word; a later
# one is ignored even if the first has no value, which leaves the default, 0;
# the decimals are dropped (#262). NULL without such a line, and NA if the value
# is not a plain number that fits in an integer: the backend stops at most of
# those, and reads others in ways not followed here (2*5, /, -1e20).
user_missing_code <- function(opts) {
  x <- unlist(strsplit(paste('OPTION', opts), '\n', fixed = TRUE))
  x <- grep('^ *OPTION +missing( |$)', x, value = TRUE)
  if (!length(x)) return(NULL)
  x <- trimws(sub('^ *OPTION +missing', '', x[1L]), whitespace = '[ \t]')
  if (!nzchar(x)) return(0)
  number <- '^([-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([EeDd][-+]?[0-9]+)?)([ \t,/].*)?$'
  if (!grepl(number, x)) return(NA_real_)
  ## as.numeric() does not read the exponent letter D
  code <- trunc(as.numeric(sub('[Dd]', 'e', sub(number, '\\1', x))))
  if (abs(code) > .Machine$integer.max) NA_real_ else code
}


# Options that make the limits of BLUPF90+ follow the scale of the response, when
# a variance in `v`, by trait, is outside REML_PLAIN_VARIANCE (#344).
#
# The limits are absolute numbers, found with 2.73 by moving them:
# - an AI-REML run ends in one of two ways: when delta convergence=, the mean
#   absolute step of the variances, is below sqrt(conv_crit), 1e-6, which every step
#   is for a response in small units; or when convergence=, the squared steps of the
#   variances of the random effects relative to their squares, both summed over the
#   traits, is below conv_crit, 1e-12, which the largest trait decides;
# - a pivot of the AI matrix, which is of the order of 1/variance^2, is taken as 0
#   below tol, 1e-12, and one of a (co)variance matrix below tol or set_eig. The
#   variance then stays at its start, and since convergence= looks at the random
#   effects only, the run ends at once, or later with wrong standard errors.
# Once the larger traits have settled, neither end says anything of a small one, so
# conv_crit follows the smallest variance relative to the largest, or to 10 if that is
# larger. The step may be 100 times what it is for a variance of 10: a fit on a bound,
# such as a correlation of 1, nears it slowly, and with a stricter criterion it went on
# to the limit of rounds where BLUPF90+'s own ends it with the right variances.
# The pivots are made to be for every trait what they are for a variance of 10. They
# must meet the demands of the smallest and of the largest variance at once, hence the
# product. Under AI-REML that was found to work up to a factor of REML_SCALED_RATIO
# between them, unless the variance components are further apart (see
# warn_component_scale()). EM-REML has no absolute step, and was right with its own
# limits unless a variance is large. An option that `opts` has stays the user's.
reml_scale_options <- function(v, method, opts = NULL) {
  v <- v[is.finite(v) & v > 0]
  if (!length(v) || max(v) > REML_SCALED_VARIANCE[2L]) return(NULL)
  large <- max(v) > REML_PLAIN_VARIANCE[2L]
  if (method == 'ai') {
    if (min(v) < REML_SCALED_VARIANCE[1L] ||
        max(v) / min(v) > REML_SCALED_RATIO ||
        (!large && min(v) >= REML_PLAIN_VARIANCE[1L]))
      return(NULL)
  } else if (!large) return(NULL)
  tol <- 1e-12 * min(1, min(v) / 10) * min(1, (10 / max(v))^2)
  crit <- signif(REML_CONV_CRIT * (100 * min(v) / max(10, v))^2, 3)
  ans <- c(conv_crit = if (method == 'ai' && crit < REML_CONV_CRIT) crit,
           tol = tol, set_eig = tol)
  ## As the backend reads them: a string can hold several lines, and a name is
  ## followed by a blank, not a tab or '='
  lines <- unlist(strsplit(paste('OPTION', opts), '\n', fixed = TRUE,
                           useBytes = TRUE))
  given <- vapply(names(ans), function(o)
    any(grepl(paste0('^ *OPTION +', o, '( |$)'), lines, useBytes = TRUE)), NA)
  ans <- ans[!given]
  if (length(ans)) paste(names(ans), sprintf('%.3g', ans))
}


# The variance of each trait of a response, a vector or a matrix. NULL for one
# that is not of numbers, which the fit refuses elsewhere.
response_variances <- function(response) {
  y <- as.matrix(response)
  if (is.numeric(y) || is.logical(y)) apply(y, 2L, stats::var, na.rm = TRUE)
}


# The model frame with NA for the responses that the backend left out because
# they are equal to its code for missing, as for those that are NA in the data
# (#262). The code is read from the output and not from the options: BLUPF90+
# follows the first OPTION missing only, drops the decimals of its value, and
# keeps its default, 0, if it does not recognise the option. It prints
#   * missing observation (default=0):         -99
# when it takes the option, and always
#  Value of Missing Trait/Observation           0
na_coded_response <- function(mf, reml.out) {
  echoed <- c(grep('missing observation (default=0):', reml.out,
                   fixed = TRUE, value = TRUE),
              grep('Value of Missing Trait/Observation', reml.out,
                   fixed = TRUE, value = TRUE))
  if (!length(echoed)) return(mf)
  code <- first_number(sub('^.*(:|Observation)', '', echoed[1L]))
  resp <- attr(attr(mf, 'terms'), 'response')
  mf[[resp]] <- na_if_coded(mf[[resp]], code)
  mf
}


# The response y, a vector or a matrix, with NA for the values that the backend
# finds equal to its code for missing. It compares in single precision the
# values as written in the data file, with 15 significant digits, where numbers
# below the smallest normal one are 0 (#262).
na_if_coded <- function(y, code) {
  as_read <- function(x) {
    x <- readBin(writeBin(signif(as.double(x), 15), raw(), size = 4L),
                 'double', length(x), size = 4L)
    ifelse(abs(x) < 2^-126, 0, x)
  }
  coded <- which(as_read(y) == as_read(code))
  if (length(coded)) y[coded] <- NA
  y
}


# -2logL and AIC of the last REML round in the backend's output, as
# c(-2logL, AIC); NA where there is none.
#
# The -2logL line usually sits immediately above the last 'In round', but not
# always: BLUPF90+ writes a 'Corrections made: ... final bending proportions
# of AI and EM' line in between whenever it has to bend the AI matrix, which
# it does routinely for a negative rho. Taking the line by a fixed offset
# therefore picked up the bending line, gave NA, and killed the whole fit in
# first_number() with 'replacement has length zero' -- a fit that had in fact
# converged perfectly well. Search back for the line instead.
#
# Used by parse_results() and by the parallel AR grid search, which read the
# value with a regex of its own that missed a negative -2logL (issue #73).
parse_logl <- function(reml.out) {
  last.round.idx <- utils::tail(grep('In round', reml.out), 1)
  if (!length(last.round.idx)) return(c(NA_real_, NA_real_))
  logl.idx <- utils::tail(grep('-2logL', reml.out[seq_len(last.round.idx)]), 1)
  if (length(logl.idx))
    first_number(strsplit(strsplit(reml.out[logl.idx],
                                   split='-2logL =')[[1]][2],
                          split=': AIC =')[[1]])
  else
    c(NA_real_, NA_real_)
}


# Whether a REML run stopped at its iteration cap rather than converging.
#
# BLUPF90+ marks neither: a capped run goes from its last 'In round' to
# 'Final Estimates' exactly as a converged one does (#40). It stops a
# converging run once convergence= falls below its criterion, and echoes
# OPTION conv_crit and OPTION maxrounds when they are set,
#   * convergence criterion (default=1e-12):  1.0000000E-12
#   * maximum number of iterations (default=10000):          80
# applying its defaults otherwise. Read from the output rather than the
# options, so that breedR.qget(), which has only the log, is covered too.
# A run at its cap whose last round met the criterion did converge. So did one
# whose last delta convergence=, the mean step of the variances, is below the
# square root of the criterion, which is AI-REML's other rule. That is looked at
# only for a criterion stricter than the default, as for a response in small
# units (#344): there the step ends the run, with convergence= still above it.
reml_stopped_at_cap <- function(reml.out, round, convergence) {
  echoed <- function(pattern, default) {
    at <- grep(pattern, reml.out)
    x <- if (length(at))
      first_number(sub('^.*[)]:', '', reml.out[at[1]])) else NA
    if (is.na(x)) default else x
  }
  cap  <- echoed('^ *[*] maximum number of iterations [(]default=',
                 MAX_REML_ITERATIONS)
  crit <- echoed('^ *[*] convergence criterion [(]default=', REML_CONV_CRIT)
  step <- NA
  if (crit < REML_CONV_CRIT) {
    at <- grep('delta convergence=', reml.out)
    if (length(at))
      step <- first_number(sub('^.*delta convergence=', '', reml.out[max(at)]))
  }
  isTRUE(round >= cap) && !isTRUE(convergence < crit) &&
    !isTRUE(step < sqrt(crit))
}


# Whether an AI-REML run ended on its way to a bound of the parameter space
# (#211): its last round bent the AI matrix, and it was not stopped by its limit
# of rounds (#40 reports that case). BLUPF90+ prints 'Corrections made: ...
# bending proportions of AI and EM' above the 'In round' line of each round
# whose AI matrix it had to bend. Whether convergence= met the criterion does
# not matter: a run bent to its end has the S.E. of the bending, not of the data.
reml_stopped_near_bound <- function(reml.out, round, convergence) {
  at <- grep('In round', reml.out)
  if (!length(at)) return(FALSE)
  from <- if (length(at) > 1L) at[length(at) - 1L] + 1L else 1L
  any(grepl('Corrections made', reml.out[seq.int(from, at[length(at)])],
            fixed = TRUE)) &&
    !reml_stopped_at_cap(reml.out, round, convergence)
}


# Index of the component whose (co)variance matrix, scaled by the phenotypic
# variances, has the smallest eigenvalue. For one trait and single variances:
# the variance with the smallest share of the total. A component can be a group
# of several effects (the direct and competition genetic effects of a
# competition model), whose rows are effect-major, trait-inner, as BLUPF90+
# reads and prints them (#252): row i is of trait (i - 1) %% ntraits + 1. The
# phenotypic variance of a trait is the sum of the diagonal elements of its rows
# in all components, and each element is scaled by those of the traits of its
# row and column. Rows with a variance of exactly 0 are left out: a trait absent
# from the component (traits =) or a variance held at 0 by its start, neither
# estimated.
bound_component <- function(est, ntraits = 1L) {
  est <- lapply(est, as.matrix)
  trait_of <- function(m) (seq_len(nrow(m)) - 1L) %% ntraits + 1L
  pv <- vapply(seq_len(ntraits), function(t)
    sum(vapply(est, function(m) sum(diag(m)[trait_of(m) == t]), 0)), 0)
  score <- vapply(est, function(m) {
    keep <- diag(m) != 0
    if (!any(keep)) return(Inf)
    s <- 1 / sqrt(pv[trait_of(m)][keep])
    min(eigen(m[keep, keep, drop = FALSE] * outer(s, s), symmetric = TRUE,
              only.values = TRUE)$values)
  }, 0)
  which.min(score)
}


# Warn of an AI-REML fit whose values are not REML estimates (#211), from the
# backend's output alone, so that breedR.qget() and the fit an AR rho grid
# returns are covered too. Nothing is changed: the values stay as printed.
#
# Case A, a void fit: a residual variance (a diagonal element of the final
# residual block, not under hetres, which has none) of exactly 0, or an inverse
# AI matrix (absent under EM) every printed entry of which is exactly 0. A
# residual covariance of 0 does not count: traits never observed together have
# one (#214).
# Case B, otherwise: the last round was bent and the run was not stopped at its
# cap (reml_stopped_near_bound()). The component named is bound_component()'s.
#
# vc_names: the names of the components, in the order of the blocks of the
# output (random groups, then 'Residual' unless hetres); trait_names: NULL for
# one trait.
warn_degenerate_fit <- function(reml.out, vc_names, trait_names, round,
                                convergence) {
  est <- reml_final_variances(reml.out)
  is_hetres <- any(grepl(hetres_coef_re, reml.out))
  void <- character(0)
  if (!is_hetres && length(est)) {
    zero <- diag(as.matrix(est[[length(est)]])) == 0
    if (any(zero)) {
      void <- 'a residual variance'
      if (!is.null(trait_names)) {
        tr <- paste0("'", trait_names[zero], "'")
        void <- if (length(tr) > 1L)
          paste0('residual variances for ',
                 paste(paste(tr[-length(tr)], collapse = ', '), 'and',
                       tr[length(tr)]))
          else paste0(void, ' for ', tr)
      }
    }
  }
  at <- grep('inverse of AI matrix', reml.out)
  if (length(at) == 2L && at[2] - at[1] > 1L &&
      isTRUE(all(parse.txtmat(reml.out[(at[1] + 1L):(at[2] - 1L)]) == 0)))
    void <- c(void, 'an inverse AI matrix')
  if (length(void)) {
    warning(structure(
      class = c('breedR_void_fit', 'breedR_degenerate_fit', 'warning',
                'condition'),
      list(message = paste0(
        'The backend returned ', paste(void, collapse = ' and '),
        ' of exactly 0: this fit is void. Its variance components, their ',
        'standard errors and the functions of them are not estimates, and ',
        'its solutions and likelihood may not be either.'),
        call = NULL)))
  } else if (reml_stopped_near_bound(reml.out, round, convergence)) {
    ## the wording for a matrix for several traits, or for a component of
    ## several effects (competition) of one trait
    at_bound <- bound_component(est, max(1L, length(trait_names)))
    component <- paste0("'", vc_names[at_bound], "'")
    warning(structure(
      class = c('breedR_fit_near_bound', 'breedR_degenerate_fit', 'warning',
                'condition'),
      list(message = paste0(
        'The AI-REML run ended with the AI matrix bent in its last round, ',
        if (is.null(trait_names) && length(as.matrix(est[[at_bound]])) == 1L)
          paste0('while moving the variance of ', component, ' towards 0: ',
                 'read that variance as 0, and its standard error and those ',
                 'of the functions of it as meaningless.')
        else
          paste0('while moving the (co)variance matrix of ', component,
                 ' to a bound of its parameter space (a variance at 0, or a ',
                 'correlation at 1 or -1): read that matrix as on that bound, ',
                 'and its standard errors and those of the functions of it as ',
                 'meaningless.')),
        call = NULL)))
  }
  invisible(NULL)
}


# Read the backend's fixed-width solution fields, including touching trait and
# effect columns when a virtual effect has four digits (issue #24).
read_pf90_solutions <- function(solfile, restricted = FALSE) {
  sol.file <- try(utils::read.table(solfile, header = FALSE, skip = 1),
                  silent = restricted)
  if (inherits(sol.file, 'try-error') ||
      (restricted && ncol(sol.file) == 4L)) {
    sol.file <- utils::read.table(solfile, header = FALSE, skip = 1, fill = TRUE)
    if (restricted && ncol(sol.file) == 4L) sol.file[[5]] <- NA_real_
    bug.idx <- which(is.na(sol.file[, 5]))
    stopifnot(all(!is.na(sol.file[bug.idx, -5])))
    if (restricted) {
      trait <- sol.file[bug.idx, 1] %/% 1e4
      effect <- sol.file[bug.idx, 1] %% 1e4
      sol.file[bug.idx, ] <- cbind(trait, effect, sol.file[bug.idx, 2:4])
    } else {
      ## Preserve the original single-trait compatibility branch.
      stopifnot(all(substr(sol.file[bug.idx, 1], 1, 1) == '1'))
      sol.file[bug.idx, 1] <- sol.file[bug.idx, 1] - 1e4
      sol.file[bug.idx, ] <- cbind(1, sol.file[bug.idx, 1:4])
    }
  }
  colnames(sol.file) <- c('trait', 'effect', 'level', 'value', 's.e.')
  sol.file
}


# Solution-bearing rows in the backend's virtual-effect layout. A nested
# incidence matrix may render several zero-level rows before its one anchor.
pf90_effect_layout <- function(effects, ntraits) {
  rendered <- lapply(effects, renderpf90)
  offset <- c(0L, head(cumsum(vapply(rendered,
                                    function(x) length(x$levels), 1L)), -1L))
  layout <- do.call(rbind, lapply(seq_along(effects), function(i) {
    anchors <- which(rendered[[i]]$levels > 0)
    data.frame(effect = offset[i] + anchors, group = i,
               member = seq_along(anchors),
               levels = rendered[[i]]$levels[anchors])
  }))
  if (nrow(layout) != length(get_efnames(effects)))
    stop('Backend effect layout does not match the model.', call. = FALSE)
  layout$name <- get_efnames(effects)
  layout
}


# Align by all three backend keys before displaying absent coordinates as NA.
# Missing rows are legitimate only for combinations explicitly omitted by the
# model. Active zero solutions are ordinary estimates and must remain zero.
parse_trait_solutions <- function(sol, effects, ntraits, trait_names) {
  layout <- pf90_effect_layout(effects, ntraits)
  fail <- function(detail)
    stop('Invalid backend solution layout: ', detail, '.', call. = FALSE)
  keys <- sol[, c('effect', 'trait', 'level')]
  if (!all(vapply(keys, is.numeric, TRUE)) ||
      anyNA(keys) || any(!is.finite(as.matrix(keys))) ||
      any(as.matrix(keys) != floor(as.matrix(keys))))
    fail('effect, trait and level keys must be integers')
  if (anyDuplicated(keys)) fail('duplicate effect/trait/level keys')
  anchor <- match(sol$effect, layout$effect)
  if (anyNA(anchor) || any(sol$trait < 1 | sol$trait > ntraits) ||
      any(sol$level < 1 | sol$level > layout$levels[anchor]))
    fail('out-of-range effect/trait/level keys')

  result <- lapply(seq_len(nrow(layout)), function(i) {
    active <- effect_trait_mask(effects[[layout$group[i]]], ntraits)
    tabs <- lapply(seq_len(ntraits), function(t) {
      rows <- which(sol$effect == layout$effect[i] & sol$trait == t)
      idx <- match(seq_len(layout$levels[i]), sol$level[rows])
      if (active[t] && anyNA(idx))
        fail(paste('missing active solution rows for', layout$name[i],
                   'trait', trait_names[t]))
      ans <- data.frame(value = rep(NA_real_, layout$levels[i]),
                        s.e. = rep(NA_real_, layout$levels[i]))
      if (active[t]) ans[] <- sol[rows[idx], c('value', 's.e.')]
      ans
    })
    stats::setNames(tabs, trait_names)
  })
  stats::setNames(result, layout$name)
}


# Keep full covariance blocks even when only one trait remains, or a fit fails
# to converge. The legacy scalar representation is untouched for old models.
parse_trait_variances <- function(x, effects, sizes, vc_names, trait_names,
                                  method, converged, is_hetres) {
  subnames <- lapply(names(sizes), function(name)
    names_effect(names(effects[[name]]$effects), trait_names))
  read_blocks <- function(pattern) {
    at <- grep(pattern, x) + 1L
    if (length(at) != length(sizes))
      stop('Backend covariance layout does not match the model.', call. = FALSE)
    out <- lapply(seq_along(sizes), function(i) {
      m <- parse.txtmat(extract_block(at[i], x), subnames[[i]])
      if (!identical(dim(m), rep(as.integer(sizes[i]), 2L)))
        stop('Backend covariance layout does not match the model.', call. = FALSE)
      m
    })
    stats::setNames(out, vc_names)
  }
  if (converged) {
    estimates <- read_blocks('Genetic variance|Residual variance')
    if (method == 'ai')
      se <- read_blocks(if (is_hetres) 'SE for G' else 'SE for G|SE for R')
  } else {
    estimates <- stats::setNames(lapply(seq_along(sizes), function(i)
      matrix(NA_real_, sizes[i], sizes[i],
             dimnames = list(subnames[[i]], subnames[[i]]))), vc_names)
    if (method == 'ai') se <- estimates
  }
  if (method == 'ai')
    cbind('Estimated variances' = estimates, 'S.E.' = se)
  else estimates
}


## Program and version from the banner of the backend's output, blanks squeezed:
## 'BLUPF90+ ver. 2.73', 'AI-REMLF90 ver. 1.122', 'REMLF90 ver. 1.79' (#212).
## NA if no line has the banner's shape.
reml_version <- function(reml.out) {
  banner <- grep('^\\s*[[:graph:]]+ +ver\\. +[0-9]', reml.out, value = TRUE)[1]
  gsub('\\s+', ' ',
       sub('^\\s*([[:graph:]]+ +ver\\. +[0-9.]*).*$', '\\1', banner))
}


# Parse results from a progsf90 'solutions' file
parse_results <- function (solfile, effects, mf, reml.out, method, mcout) {

  
  ## Parse the AI matrix from AIREML output
  parse_invAI <- function(x) {
    ## precedent and subsequent line numbers
    idx <- grep('inverse of AI matrix', x)
    stopifnot(length(idx) == 2)
    mat.txt <- x[(idx[1]+1):(idx[2]-1)]
    
    invAI <- parse.txtmat(mat.txt)
    return(invAI)
  }

  
  ## Parse functions of (co)variances
  ## from OPTION se_covar_function
  parse_functions <- function(x) {
    
    parse_function <- function(x) {
      pick_nmbr <- function(x) {
        conv <- suppressWarnings(as.numeric(x))
        stopifnot(sum(idx <- !is.na(conv) | is.nan(conv)) == 1)
        return(conv[idx])
      }
      structure(sapply(strsplit(x, ' '), pick_nmbr),
                names = c('mean', 'sample mean', 'sample sd'))
    }
    
    pattern <- "^.*? SE for function of \\(co\\)variances (\\S+) .*$"
    labels.idx <- grep(pattern, x)
    labels <- gsub(pattern, "\\1", x[labels.idx])
    idx <- grep('  - Function:', x)
    stopifnot((N <- length(idx)) == length(labels.idx))
    
    ans <- sapply(lapply(idx, function(i) x[i+1:3]), parse_function)
    if (N > 0L) colnames(ans) <- labels
    return(ans)
  }

  
  ## The backend can exit 0 after a fatal, setup-time error (#14): a missing
  ## data file, a malformed NUMBER_OF_EFFECTS, or a truncated parameter file
  ## all abort before the REML loop ever starts. Every run that reaches the
  ## loop prints at least one 'In round' line, so its absence is a clean,
  ## version-agnostic signal that this run never got that far -- unlike a
  ## run that merely exhausts its iteration cap without converging, which
  ## still has 'In round' lines and is handled as a warning further down.
  ## Checked here, ahead of the solutions-file read below, so both
  ## remlf90()'s synchronous call and breedR.qget()'s recovery call share
  ## the same diagnostic instead of "cannot open the connection" or
  ## "subscript out of bounds".
  if (!any(grepl('In round', reml.out)))
    stop("The REML backend produced no solutions.\n",
         "Output:\n", paste(utils::tail(reml.out, 20), collapse = "\n"),
         call. = FALSE)

  ## Number and names of traits
  ntraits <- as.numeric(tail(unlist(strsplit(
    grep("Number of Traits", reml.out, value = TRUE),
    ' +')), 1))
  trait_names <- colnames(stats::model.response(mf))  # NULL for 1 trait
  restricted <- has_trait_restrictions(effects)
  
  # Parsing the results
  sol.file <- read_pf90_solutions(solfile, restricted)
  
  # trait < level < effect
  split_by <- function(x, var) {
    col.id <- match(var, names(x))
    split(x[, -col.id], x[[col.id]])
  }
  if (restricted) {
    result <- parse_trait_solutions(sol.file, effects, ntraits, trait_names)
  } else {
    result_by_effect <- split_by(sol.file[, -3], 'effect')
    result <- lapply(result_by_effect, split_by, 'trait')

    # Name the results according to effects and traits.
    names(result) <- get_efnames(effects)
    result <- lapply(result, structure, names = trait_names)
  }

  # Different results can be associated to a single (group) effect
  effect.size <- vapply(effects, dim, numeric(2))["size", ]

  # count fixed effects as of size 1
  effect.size[effect.size == 0] <- 1
  
  # for each result, a pointer to its corresponding effect
  result_effect.map <- 
    unlist(sapply(seq_along(effects),
                  function(idx) rep(idx, effect.size[idx])))
    
  # Identify factors in model terms
  mt <- attr(mf, 'terms')
  isF <- sapply(attr(mt, 'dataClasses'), 
                function(x) x %in% c('factor', 'ordered'))
  
  # Flags for specific effects
  isGenetic <- exists('genetic', effects)
  isSpatial <- exists('spatial', effects)
  
  # write labels for factor levels in results
  for (x in names(isF)[which(isF)] ) {
    for (trait in seq_len(ntraits)) {
      rownames(result[[x]][[trait]]) <- levels(mf[[x]])
    }
  }
  
  # Random and Fixed effects indices with respect to the 'effects' list
  effect.type <- vapply(effects, effect_type, '')
  
  ## Heterogeneous residual variances (OPTION hetres_pos/hetres_pol).
  ## The backend then estimates the coefficients of log(var(e)) in place of
  ## the residual (co)variances and prints no 'Residual variance' block, so
  ## there is no residual component to parse, count or label. Detected from
  ## the output rather than from the options, so that fits collected by
  ## breedR.qget() are covered as well.
  is_hetres <- any(grepl(hetres_coef_re, reml.out))
  vc_names <- c(names(effects)[effect.type == 'random'],
                if (!is_hetres) 'Residual')

  # Random effects coefficients
  ranef <- result[result_effect.map %in% which(effect.type == 'random')]

  # REML info
  # TODO: 'delta convergence' only for AI-REML?
  last.round.idx <- tail(grep('In round', reml.out), 1)
  last.round <- as.numeric(strsplit(strsplit(reml.out[last.round.idx],
                                             split='In round')[[1]][2],
                                    split='convergence=')[[1]])
  
  converged <- !reml_stopped_at_cap(reml.out, last.round[1], last.round[2])
  if (!converged) warning('The algorithm did not converge')

  ## Dimension of random effects
  rangroup.sizes <- c(effect.size[effect.type == 'random'],
                      if (!is_hetres) c(resid = 1))*ntraits

  ## index of variance component results
  varcomp.idx <- grep('Genetic variance|Residual variance', reml.out) + 1
  
  # Variance components
  if (restricted) {
    varcomp <- parse_trait_variances(reml.out, effects, rangroup.sizes,
                                     vc_names, trait_names, method,
                                     converged, is_hetres)
  } else {
    # Variance components
    sd.label <- 'SE'
    
    # There should be one variance for each random effect plus one resid. var.
    # (no resid. var. under hetres)
    stopifnot(identical(length(varcomp.idx), length(vc_names)))

    if (all(rangroup.sizes == 1)){
      varcomp <- cbind('Estimated variances' = as.numeric(reml.out[varcomp.idx]))
      rownames(varcomp) <- vc_names
    } else {
      ## Variance component blocks
      varcomp.str <- 
        lapply(varcomp.idx, extract_block, x = reml.out)
      
      ## Check that blocks sizes are a multiple of effect sizes
      stopifnot(
        all(
          vapply(
            seq_along(rangroup.sizes),
            function(i) length(varcomp.str[[i]]) %% rangroup.sizes[[i]] == 0,
            TRUE
          )
        )
      )

      # names for the members of a group (if more than one)
      get_subnames <- function(name) {
        ## effect sub-names (or NULL)
        esn <- names(effects[[name]]$effects)
        names_effect(esn, trait_names)
      }
      
      subnames <- lapply(names(rangroup.sizes), get_subnames)
      varcomp <- mapply(parse.txtmat, varcomp.str, subnames, SIMPLIFY = FALSE)
      names(varcomp) <- vc_names
    }
    
    # EM-REML does not print Standard Errors for variance components
    if (method == 'ai') {
      ## Under hetres the backend's 'SE for R' does not belong to any residual
      ## variance, and does not even match the coefficients (for one trait it
      ## gives a0's alone). The coefficients take theirs from the inverse AI
      ## matrix below.
      varsd.idx <- grep(paste(sd.label, if (is_hetres) 'for G' else 'for G|for R'),
                        reml.out) + 1
      # There should be one variance for each random effect plus one resid. var.
      stopifnot(identical(length(varcomp.idx), length(vc_names)))
      
      if (all(rangroup.sizes == 1)){
        varcomp <- cbind(varcomp, 'S.E.' = as.numeric(reml.out[varsd.idx]))
      } else {
        varsd.str <- 
          lapply(varsd.idx, extract_block, x = reml.out)

        ## Check that blocks sizes are a multiple of effect sizes
        stopifnot(
          all(
            vapply(
              seq_along(rangroup.sizes),
              function(i) length(varsd.str[[i]]) %% rangroup.sizes[[i]] == 0,
              TRUE
            )
          )
        )
        
        varsd <- mapply(parse.txtmat, varsd.str, subnames, SIMPLIFY = FALSE)
        names(varsd) <- vc_names
        varcomp <- cbind("Estimated variances" = varcomp,
                         "S.E." = varsd)
      }
    }
  }
  
  ## Coefficients of the heterogeneous residual variance model. Their S.E.
  ## are filled in from the inverse AI matrix further down.
  if (is_hetres) hetres <- parse_hetres(reml.out, ntraits, trait_names)

  # REML algorithm
  reml <- list(
    version = reml_version(reml.out),
    rounds = last.round[1],
    convergence = last.round[2],
    delta.conv = as.numeric(strsplit(reml.out[last.round.idx+1],
                                     split='delta convergence=')[[1]][2]),
    output = reml.out
  )
  
  ## AI matrix
  if (method == 'ai') {

    reml$invAI <- parse_invAI(reml.out)
    
    ## names of components of inverse AI matrix: those the backend
    ## estimates, which are those whose initial value is not 0 (#8), whatever
    ## their estimate. A residual covariance of two traits that no record
    ## observes together is estimated at exactly 0, and still has its row if
    ## its initial value is not 0 (#214). The initial residual is the one the
    ## backend read, from its echo of the parameter file.
    comp_names <- unname(unlist(
      mapply(vcnames, names(rangroup.sizes), rangroup.sizes,
             MoreArgs = list(trnames = trait_names), SIMPLIFY = FALSE)))
    initial <- lapply(effects[effect.type == 'random'], function(g) g$cov.ini)
    if (!is_hetres) {
      at <- grep('Residual (co)variance Matrix', reml.out, fixed = TRUE)
      parse_echo <- function()
        parse_residual_echo(extract_block(at + 1L, reml.out), ntraits)
      ## Read by its fields: the backend runs a negative value into the one
      ## before it (#265). If the echo cannot be read, a fit with traits=
      ## stops; any other falls back to the estimates (#214).
      residual.ini <- if (length(at) == 1L) {
        if (restricted) parse_echo()
        else tryCatch(suppressWarnings(parse_echo()), error = function(e) NULL)
      }
      initial <- if (identical(dim(residual.ini), rep(as.integer(ntraits), 2L)) &&
                     !anyNA(residual.ini))
        c(initial, list(residual.ini))
    }
    free <- unlist(lapply(initial, function(x) {
      x <- as.matrix(x)
      x[lower.tri(x, diag = TRUE)] != 0
    }))
    if (length(free) == length(comp_names)) {
      comp_names <- comp_names[free]
    } else if (restricted) {
      stop('Backend AI layout does not match the active covariance parameters.',
           call. = FALSE)
    } else {
      ## no usable echo of the initial residual: leave out the components
      ## estimated at exactly 0
      estvar <- unlist(lapply(varcomp[, 1],
                              function(x) x[lower.tri(x, diag = TRUE)]))
      idx <- vapply(estvar, identical, TRUE, 0)
      comp_names <- comp_names[!idx]
    }
    
    ## under hetres the coefficients follow the G components, in the order
    ## they are printed (coefficient-major, trait-inner)
    if (is_hetres) comp_names <- c(comp_names, rownames(hetres))

    ## assign component names to the invAI matrix
    ## but don't break everything if dimensions don't match
    if (nrow(reml$invAI) == length(comp_names)) {
      dimnames(reml$invAI) <- list(comp_names, comp_names)
      ## same rule as the backend's own 'SE for G'
      ## Coefficients occupy the trailing entries. Select by position because
      ## a random effect can have the same name as a coefficient (a0, a1, ...).
      if (is_hetres)
        hetres[, 'S.E.'] <- utils::tail(sqrt(diag(reml$invAI)), nrow(hetres))
    } else if (restricted) {
      stop('Backend AI layout does not match the active covariance parameters.',
           call. = FALSE)
    }
  }

  # Display absence only after the compact AI parameter order is established.
  if (restricted) {
    for (nm in names(effects)[effect.type == 'random']) {
      active <- effect_covariance_mask(effects[[nm]], ntraits)
      absent <- !outer(active, active, '&')
      if (method == 'ai') {
        for (j in seq_len(ncol(varcomp))) varcomp[[nm, j]][absent] <- NA_real_
      } else varcomp[[nm]][absent] <- NA_real_
    }
  }

  ## A fit stopped by its iteration cap has no estimates (#40): its
  ## variance components and their S.E., the functions of them and the
  ## hetres coefficients are NA, in the structure of a converged fit.
  funvars <- parse_functions(reml.out)
  if (!converged) {
    if (is.list(varcomp))
      varcomp[] <- lapply(varcomp, function(m) { m[] <- NA_real_; m })
    else varcomp[] <- NA_real_
    if (is_hetres) hetres[] <- NA
    if (length(funvars)) funvars[] <- NA_real_
  }
  nonfinite <- funvars_nonfinite(funvars)
  if (any(nonfinite))
    warning('The backend reported a non-finite value (NaN, Inf or -Inf) for the ',
            ngettext(sum(nonfinite), 'function', 'functions'),
            ' of (co)variances ', paste(names(nonfinite)[nonfinite], collapse = ', '),
            '. The values are kept as reported in funvars; see summary().',
            call. = FALSE)
  ## A void fit, or one that ended on its way to a bound (#211): warned of,
  ## its values kept as printed.
  warn_degenerate_fit(reml.out, vc_names, trait_names, last.round[1],
                      last.round[2])

  # Fit info
  last.fit <- parse_logl(reml.out)
  fit <- list(
    '-2logL' = last.fit[1],
    AIC = last.fit[2]
  )

  ans <- list(
    call = mcout,
    method = method,
    components = list(pedigree = isGenetic,
                      spatial  = isSpatial),
    effects = effects,
    mf = na_coded_response(mf, reml.out),
    fixed = result[result_effect.map %in% which(effect.type == 'fixed')],
    ranef = ranef,
    var = varcomp,
    funvars = funvars,
    fit = fit,
    reml = reml
  )
  ## only for hetres fits, so that every other object keeps its structure
  if (is_hetres) ans$hetres <- hetres
  return(ans)
}


## A coefficient line of a heterogeneous residual variance model, as BLUPF90+
## prints it in every 'new R' block under OPTION hetres_pos/hetres_pol:
##   1 -th trait:           2 -th coefficient =  0.779007867141735
## Homoscedastic output never contains one.
hetres_coef_re <- '^\\s*([0-9]+) -th trait:\\s+([0-9]+) -th coefficient =\\s*(\\S+)'

## Coefficients of log(var(e)) = a0 + a1*X1 + ... from a hetres log.
##
## Reads the coefficient lines that follow the last 'new R' heading, which are
## the final estimates. They come coefficient-major, trait-inner (a0 of every
## trait, then a1 of every trait, ...), which is also their order in the
## inverse AI matrix. The printed indices are checked against that order, so
## that a change in the backend's format fails here rather than assigning
## values to the wrong coefficient or trait.
##
## Returns a matrix with columns 'Estimate' and 'S.E.' (all NA; the caller
## fills them in from the inverse AI matrix) and rows a0, a1, ... suffixed with
## the trait names when there is more than one trait.
parse_hetres <- function(x, ntraits, trait_names) {

  layout_error <- function()
    stop('Unexpected layout of the hetres coefficients in the REML output: ',
         'expected ', ntraits, ' trait(s) per coefficient, coefficient-major.',
         call. = FALSE)

  new_r <- utils::tail(grep('^\\s*new R\\s*$', x), 1)
  if (!length(new_r)) layout_error()

  ## the coefficient lines run on from the heading
  is_coef <- grepl(hetres_coef_re, x[-seq_len(new_r)])
  n <- if (all(is_coef)) length(is_coef) else which(!is_coef)[1] - 1L
  lines <- x[new_r + seq_len(n)]
  m <- regmatches(lines, regexec(hetres_coef_re, lines))
  trait <- as.integer(vapply(m, `[`, '', 2))
  coef  <- as.integer(vapply(m, `[`, '', 3))

  K <- n %/% ntraits
  if (K < 1L || n != K * ntraits ||
      !identical(trait, rep(seq_len(ntraits), K)) ||
      !identical(coef, rep(seq_len(K), each = ntraits)))
    layout_error()

  ans <- cbind(Estimate = as.numeric(vapply(m, `[`, '', 4)),
               S.E. = NA_real_)
  rownames(ans) <- names_effect(paste0('a', seq_len(K) - 1L), trait_names)
  ans
}


# Build Model Frame
# 
# Merges fixed and random terms into a single call
# and returns the corresponding model frame
# optionally removing the intercept term
build.mf <- function(call) {
	terms.list <- list()
	
  # Don't use the model.frame intercept
  # Make sure there is something for the rhs
  terms.list$int <- 0

  ## Fixed effects
  fxd <- eval(call$fixed, parent.frame(2))
  tfxd <- stats::terms(fxd)
  
	# Add an intercept manually only if the user requested it
  # *and* there are no other *categorical* fixed effects
  # (factors, and the classes converted to factors under 'Strings as factors')
  tempmf <- eval(call('model.frame',
                      formula = fxd,
                      data = quote(data)),
                 parent.frame())
  tempt <- stats::terms(tempmf)
  tempc <- attr(tempt, 'dataClasses')[attr(tempt, 'term.labels')]
  any.cat <- any(tempc %in% c('factor', 'ordered', 'character', 'other'))
	
  if( attr(tfxd, 'intercept') == 1L & !any.cat ) {
	  fxd <- update(fxd, " ~ Intercept + .")
	}
	terms.list$fxd <- attr(stats::terms(fxd), 'term.labels')
	
	
	## Random effects (unstructured)
	rnd <- eval(call$random, parent.frame(2))
  if(!is.null(rnd))
    terms.list$rnd <- attr(stats::terms(rnd), 'term.labels')
	
	## Join fixed and random
	lhs <- deparse(fxd[[2]], width.cutoff = 500)
	rhs <- paste(do.call(c, terms.list), collapse = '+')  
	fml <- stats::as.formula(paste(lhs, rhs, sep = '~'), env = parent.frame(2))
	
  # Build Model Frame
  # Use na.pass to allow missing observations which will be handled later
	mfcall <- call('model.frame',
                 formula = fml,
                 data = quote(transform(data, Intercept = 1)),
                 na.action = stats::na.pass)
	mf <- eval(mfcall, parent.frame())
  mt <- attr(mf, 'terms')
  
  
  # Add attribute indicating 'fixed' or 'random'
  stopifnot(length(attr(mt, 'term.labels')) == 
              length(terms.list$fxd) + length(terms.list$rnd))
  label_var <- function(x, label) sapply(x, function(x) label)
  tl <- c(label_var(terms.list$fxd, 'fixed'),
          label_var(terms.list$rnd, 'random'))
  attr(attr(mf, 'terms'), 'term.types') <- tl

	
	## Strings as factors
	str.idx <- which(attr(mt, 'dataClasses') == 'character' | 
	                   attr(mt, 'dataClasses') == 'other')
	if(length(str.idx)) {
	  mf[str.idx] <- lapply(mf[str.idx], as.factor)
    attr(attr(mf, 'terms'), 'dataClasses')[str.idx] <- 'factor'
	}
  return(mf)
}


#' Determine a numeric code for missing observations
#' 
#' This function returns a code outside the range of variation of the observed values.
#' 
#' If the range of variation strictly excludes zero, then it is used as the code
#' for missing observations (which is the default code in PROGSF90). Otherwise, 
#' returns 1 - the second power of 10 greater than the maximum observed 
#' magnitude. This ensures a code an order of magnitude greater than the
#' observed values. E.g., for observations in the range -40 -- 28, the code is
#' -999. For observations between -1 and 1 the code is -9: the backend drops
#' the decimals of a code, and 0 may be an observation. Magnitudes over 10^8
#' are an error, since the backend cannot read their code.
#' 
#' @param x a numeric vector.
#' 
#' @examples 
#'   breedR:::pf90_code_missing(rnorm(100))
pf90_code_missing <- function(x) {
  if (min(x, na.rm = TRUE) > 0 || max(x, na.rm = TRUE) < 0) return(0)
  
  ## Second power of 10 greater than maximum observed magnitude. At least 10:
  ## the backend drops the decimals of the code, and 0 can be observed (#333)
  p10 <- 10^(1+ceiling(log10(max(1, abs(x), na.rm = TRUE))))
  if (p10 > .Machine$integer.max)
    stop("The response has zeros or values of both signs, and magnitudes ",
         "over 1e+08: the code for its missing values would be too large for ",
         "the backend. Rescale the response.", call. = FALSE)
  return(1-p10)
}



#' Default formula for heritability
#' 
#' If all random effects are independent, and there is an additive-genetic
#' effect, computes a default formula in PROGSF90 notation by dividing the
#' genetic variance by the sum of all variance components plus the residual
#' variance.
#' 
#' @return A character vector with one option specification per trait.
#' 
#' @param rglist list of random groups in the parameters of a
#'   \code{\link{progsf90}} object
#' @param traits A character vector with trait names, or NULL for single trait.
#' @param quiet logical. If FALSE, the function issues a message when it fails
#'   to build a formula.
#'   
#' @references 
#'    http://nce.ads.uga.edu/wiki/doku.php?id=readme.aireml#options
pf90_default_heritability <- function (rglist, traits = NULL, quiet = FALSE) {
  
  stopifnot(is.list(rglist))
  
  ## Positions of random effects in the list of random groups
  ranef.idx <- sapply(rglist, function(x) x$pos)
  
  ## trait indices
  tr_idx <- seq_along(traits)
  if (is.null(traits)) tr_idx <- 1
  
  if (length(rglist) > 0 &&                       # there is at least one group
      all(vapply(ranef.idx, length, 1) == 1) &&   # all of them of size 1
      'genetic' %in% names(ranef.idx)) {          # there is a genetic effect
    
    ## Compose a formula term for the variance of random effect x
    ## trait # is 1. vector-friendly
    fterm <- function(x) paste('G', x, x, tr_idx, tr_idx, sep = '_')
    
    ## Additive-genetic variance in the numerator
    ## (Potentially more than one)
    numerator <- fterm(ranef.idx[['genetic']])
    
    ## All variance estimates plus residual variance in the denominator
    trait_component <- cbind(
      matrix(sapply(ranef.idx, fterm), ncol = length(ranef.idx)),
      paste('R', tr_idx, tr_idx, sep = '_')
    )
    denom <- apply(trait_component, 1, paste, collapse = '+')
    
    H2fml <- paste0(numerator, "/(", denom, ")")
    
    H2lbl <- "Heritability"
    if (!is.null(traits)) H2lbl <- paste(H2lbl, traits, sep = ":")
    option.str <- paste('se_covar_function', H2lbl, H2fml)
    if (any(vapply(rglist, function(g) !is.null(g$trait.active), TRUE))) {
      active <- vapply(rglist, function(g)
        trait_mask(g$trait.active, length(tr_idx)), logical(length(tr_idx)))
      denom <- vapply(seq_along(tr_idx), function(i)
        paste(trait_component[i, c(active[i, ], TRUE)], collapse = '+'), '')
      H2fml <- paste0(numerator, '/(', denom, ')')
      option.str <- paste('se_covar_function', H2lbl, H2fml)
      option.str <- option.str[active[, 'genetic']]
      if (!length(option.str)) option.str <- NULL
    }
    
  } else {
    
    option.str <- NULL
    if (!quiet)
      message("Can't compute the heritability formula automatically.")
  }
  
  return(option.str)
}


## The backend's echo of the initial residual (co)variance matrix: Fortran
## G12.5 fields with no blank between them, 20 to a line, a row of more
## traits continuing on the next line. A negative value in E notation fills
## its field and runs into the value before it, 0.50000E-01-0.50000E-01,
## which splitting by blanks cannot read (#265). Such an echo is read field
## by field, row by row; any other as before. A three-digit exponent is
## printed without its E: 0.10000+101.
parse_residual_echo <- function(x, ntraits) {
  m <- tryCatch(suppressWarnings(parse.txtmat(x)), error = function(e) NULL)
  if (identical(dim(m), rep(as.integer(ntraits), 2L)) && !anyNA(m)) return(m)
  fields <- unlist(lapply(x, function(l) {
    k <- seq_len(ceiling(nchar(l) / 12))
    substring(l, 12L * k - 11L, 12L * k)
  }))
  fields <- sub('([0-9])([-+][0-9]{3})$', '\\1E\\2', trimws(fields))
  if (length(fields) != ntraits^2)
    stop('Could not read the echo of the initial residual (co)variance matrix.',
         call. = FALSE)
  matrix(suppressWarnings(as.numeric(fields)), ntraits, ntraits, byrow = TRUE)
}


#' Parse a matrix from a text output robustly
#' 
#' Each row of the matrix is a string. If rows are too long, they can
#' continue in another line. Hence, the number of lines might be a
#' multiple of the number of columns
#' 
#' @param x A character vector with space-separated numbers
#' @param names A character vector with row and column names for the output matrix.
#' @param square logical. Whether to assume that the matrix is square.
#' 
#' If the matrix is not necessarily
parse.txtmat <- function(x, names = NULL, square = TRUE) {
  ## numeric values from the strings, spliting by spaces.
  ## Trim first rather than dropping the first field: Fortran carriage control
  ## usually leaves column 1 blank, but a negative value wide enough to fill
  ## its field starts flush against it, and dropping token 1 then eats the
  ## value instead of the leading blank.
  ans <- unname(
    lapply(x, function(x) as.numeric(strsplit(trimws(x), ' +')[[1]]))
  )
  
  ## concatenate rows in groups of p
  fix_rows <- function(x, p) {
    grp <- split(x, rep(seq_len(length(x)/p), each = p))
    return(unname(lapply(grp, unlist)))
  }

  row_lengths <- sapply(ans, length)
  nonzero_drl <- diff(row_lengths) != 0L

  ## Handle potential line wrapping
  if( any(nonzero_drl) ) {
    ## row-lengths not constant: e.g. drl = 10 10 2 10 10 2 ...
    ## concatenate lines by period
    period <- head(which(nonzero_drl), 1) + 1
    ans <- fix_rows(ans, period)
    
    ## row lengths should be constant by now
    row_lengths <- sapply(ans, length)
    nonzero_drl <- diff(row_lengths) != 0L
    stopifnot(!any(nonzero_drl))
  }
  
  if ( square && (m <- length(ans)) != (n <- row_lengths[1]) ) {
    ## square matrix not square
    ## check rows are multiple of cols
    if (m %% n != 0) stop("Could not figure out square matrix dimensions.")
    period <- m %/% n
    ans <- fix_rows(ans, period)
  }
  
  ## ensure matrix even if only a number
  ans <- t(as.matrix(simplify2array(ans)))
  
  ## if no sub-names passed, remove all naming
  if( is.null(names) ) names(ans) <- dimnames(ans) <- NULL
  # otherwise, put the given names in both dimensions (covariance matrix)
  else dimnames(ans) <- list(names, names)
  
  return(ans)
}



#' Extract a block of lines from a section of the REML log
#'
#' @param l numeric. Line number where the block starts. Just
#'   \emph{after} the section heading.
#' @param x character vector. Lines of the log.
#' @param text_lines integer vector. Line numbers of the non-numeric lines of
#'   \code{x}. Computed by default; supply it to avoid rescanning the whole log
#'   once per block when extracting many blocks from the same vector. It
#'   \emph{must} have been computed from the very \code{x} passed here — an
#'   index taken from a different vector silently yields wrong block bounds.
#'
#' @return character vector. Lines of text corresponding to numeric
#'   values under the section.
#'
#' @examples
#'   test_log <-
#'     c("REML log",
#'       "Some info",
#'       "Covariance matrix",
#'       "   1.23E2   4.56E-02   7.89E-03    ",
#'       "   1.23E2   4.56E-02   7.89E-03    "
#'       )
#'   breedR:::extract_block(4, test_log)
extract_block <- function(l, x, text_lines = which(!is_numericlog(x))) {

  ## The content of the line l-1 must be text (section heading)
  ## While the current one must be numeric (beginning of the block)
  stopifnot(
    !is_numericlog(x[l-1]),
    is_numericlog(x[l])
  )

  ## Next text line (beginning of next block)
  ## There is always a last block of SE
  if ( l - 1 == tail(text_lines, 1) ) {
    ## last block in the file
    end.l <- length(x)
  } else{
    end.l <- head(text_lines[text_lines > l-1], 1) - 1
  }

  ## The content of the lines in between must be numeric
  stopifnot( all(is_numericlog(x[l:end.l])) )
  
  return(x[l:end.l])
}


#' Test whether a string from a REML log is numeric
#' 
#' A numeric string is a text string that contains only numbers
#' that can be expressed in scientific format.
#' 
#' Some alphabetic symbols are expected. For instance, in 1.23E-02.
#' However, while spaces are expected, an empty line is not considered
#' numeric.
#'
#' @param x character vector.
#'
#' @return logical value.
#'
#' @examples
#' breedR:::is_numericlog("  1.23E-02   1  ")
#' breedR:::is_numericlog("  var   1  ")
#' breedR:::is_numericlog("   ")
is_numericlog <- function(x) {
  num_re <- "^[-+E[:digit:][:space:]\\.]*$"
  grepl(num_re, x) & !grepl("^[[:space:]]*$", x)
}

