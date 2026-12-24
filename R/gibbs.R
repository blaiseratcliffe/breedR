### GIBBSF90+ — Bayesian variance component estimation via Gibbs sampling ###


#' Bayesian variance component estimation via Gibbs sampling
#'
#' Fits a linear mixed model using Gibbs sampling via GIBBSF90+. Supports
#' threshold/categorical traits, heterogeneous residual variances, and
#' genomic models (ssGBLUP). Provides posterior distributions for variance
#' components and breeding values.
#'
#' @inheritParams remlf90
#' @details The model is specified as for \code{\link{remlf90}}: see the
#'   'Details' of \code{\link{remlf90}} for the \code{fixed} formula, the
#'   elements of the \code{genetic}, \code{spatial} and \code{generic}
#'   components, and \code{var.ini}.
#'
#'   As in \code{\link{remlf90}}, by default the covariance of two traits in a
#'   term of \code{random} none of whose levels has records of both, and the
#'   residual covariance of two traits that no record observes together, start
#'   at 0, and GIBBSF90+ holds them there: they are not sampled, and
#'   \code{samples} has no column for them. With \code{prior} the initial
#'   matrices are also the prior's scale, and with \code{fixed_var} the values
#'   held, so these zeros are both. A non-zero value given in \code{var.ini}
#'   for such a covariance is kept, and sampled (held under \code{fixed_var}),
#'   with a warning. Without \code{prior}, the variances of such a term can mix
#'   slowly or not settle, since most of its levels have no record of most
#'   traits; a prior helps.
#' @param n_samples integer. Total number of MCMC samples (default 10000).
#' @param burnin integer. Number of initial samples to discard (default 0).
#'   Set to 0 for a first run, then inspect convergence with
#'   \code{\link{postgibbsf90}} to determine an appropriate burn-in.
#' @param thin integer. Save every n-th sample (default 10).
#' @param cat integer vector or NULL. Category specification per trait.
#'   0 = linear, 2 = binary, 3+ = ordinal with that many categories.
#'   Categories are numbered from 1. A missing response is \code{NA}; 0 is
#'   missing too, with a warning that gives the number of zeros, since in a
#'   trait coded 0 and 1 they are a category: add 1 to such a trait.
#'   GIBBSF90+ leaves a missing response of a categorical trait out only if the
#'   code for missing is 0. A fit with such responses is therefore written with
#'   that code, whatever option \code{missing} is in \code{progsf90.options}:
#'   the responses equal to the code of that option are missing as before, and
#'   a zero of a linear trait stays an observation (it is written as 1e-20),
#'   unless the option is \code{missing 0}.
#' @param thresholds numeric vector or NULL. Fixed thresholds for ordinal
#'   traits. Not needed for binary traits.
#' @param prior numeric vector or NULL. Degree of belief for each effect.
#'   Format: eff1 db1 eff2 db2 ... -1 db_residual.
#' @param seed integer vector of length 2 or NULL. Random seeds.
#' @param fixed_var character or NULL. "mean" or "all" — estimate solutions
#'   with known (fixed) variances from the parameter file.
#' @param save_samples character or NULL. "mean" (posterior means + SDs only)
#'   or "all" (store all samples — creates large files).
#' @param save_effects integer vector or NULL. Which effects to save.
#' @param cont logical. Must be \code{FALSE} (the default). Continuing a
#'   previous run is not supported, and \code{TRUE} is an error: each call runs
#'   in a new folder, without the files GIBBSF90+ would continue from. Run the
#'   whole chain in one call, with a larger \code{n_samples}. The argument of
#'   the same name of \code{\link{remlf90}} does resume a fit, from its log.
#' @param save_halfway integer or NULL. Save checkpoint every N rounds.
#'   Emitted as \code{OPTION save_halfway_samples}. \code{gibbsf90()} cannot
#'   restart from the files this writes in \code{dir}: they only serve to
#'   continue a run by hand, with GIBBSF90+ itself. There is no counterpart in
#'   \code{\link{remlf90}}: a REML log already holds a checkpoint for every
#'   round, so there is no interval to choose.
#' @param hetres_int list or NULL. Heterogeneous residual variances.
#'   List with \code{col} and \code{n}.
#' @param residual_var numeric or NULL. Fixed residual variance for
#'   categorical traits.
#' @param progsf90.options character. Additional options, passed directly to
#'   the OPTIONS field of GIBBSF90+. No checks are performed, handle with care.
#' @return A list with components:
#'   \describe{
#'     \item{solutions}{data.frame of posterior means + SDs for solutions}
#'     \item{samples}{matrix of the sampled (co)variance components, followed
#'       by the thresholds sampled for an ordinal trait of 4 or more
#'       categories: one row per stored round, named by its number, and one
#'       column per component or threshold, in the order of the mapping lines
#'       at the head of the file \code{gibbs_samples} in \code{dir}.
#'       \code{NULL} if that file is empty, as with \code{fixed_var}, and,
#'       with a warning, if it cannot be read, such as when some of its rounds
#'       hold fewer components than its header lists, or when GIBBSF90+ has set
#'       (co)variances of the random effects to zero, so that its header lists
#'       fewer than start non-zero. That happens in chains that degenerate and,
#'       without \code{prior}, for a random effect with one level more than
#'       there are traits (2 levels for one trait, 3 for two)}
#'     \item{deviance}{numeric vector of -2logL per round}
#'     \item{output}{character vector of program stdout}
#'     \item{dir}{path to working directory with all output files}
#'     \item{n_samples}{total samples requested}
#'     \item{burnin}{burn-in used}
#'     \item{thin}{thinning interval used}
#'     \item{pedigree}{only when the model has a genetic effect: the pedigree
#'       used, as \code{\link{get_pedigree}} returns it for a
#'       \code{\link{remlf90}} fit. The levels of a genetic (or competition)
#'       effect in \code{solutions} are its internal codes. When
#'       \code{\link{build_pedigree}} recoded the pedigree, the id of level
#'       \code{k} is \code{match(k, attr(pedigree, 'map'))}; otherwise the
#'       level is the id.}
#'   }
#' @examples
#' \dontrun{
#' # Linear model with Gibbs sampling
#' res <- gibbsf90(phe_X ~ gg,
#'   genetic = list(model = 'add_animal', pedigree = dat[, 1:3], id = 'self'),
#'   data = dat, n_samples = 50000, burnin = 5000, thin = 10)
#'
#' # Posterior means for variance components
#' colMeans(res$samples)
#'
#' # Threshold model for binary survival, coded 1 and 2
#' res_bin <- gibbsf90(survival ~ site,
#'   genetic = list(model = 'add_animal', pedigree = ped, id = 'self'),
#'   data = dat, n_samples = 100000, burnin = 20000, thin = 10,
#'   cat = 2)
#' }
#' @export
gibbsf90 <- function(fixed,
                      random = NULL,
                      genetic = NULL,
                      spatial = NULL,
                      generic = NULL,
                      genomic = NULL,
                      data,
                      var.ini = NULL,
                      n_samples = 10000L,
                      burnin = 0L,
                      thin = 10L,
                      cat = NULL,
                      thresholds = NULL,
                      prior = NULL,
                      seed = NULL,
                      fixed_var = NULL,
                      save_samples = "mean",
                      save_effects = NULL,
                      cont = FALSE,
                      save_halfway = NULL,
                      hetres_int = NULL,
                      residual_var = NULL,
                      breedR.bin = breedR.getOption("breedR.bin"),
                      progsf90.options = NULL,
                      weights = NULL) {

  mc <- match.call()

  ## gibbsf90+ continues a run from the files in its folder, and every call has
  ## a new folder (#301)
  if (!is.null(cont) && !isFALSE(cont))
    stop("'cont' must be FALSE: continuing a previous run is not supported, ",
         "because each call runs in a new folder, without the files of a ",
         "previous run. ",
         "Run the whole chain in one call, with a larger 'n_samples'.",
         call. = FALSE)

  # Validate MCMC parameters
  n_samples <- as.integer(n_samples)
  burnin <- as.integer(burnin)
  thin <- as.integer(thin)
  if (n_samples < 1) stop("'n_samples' must be positive.", call. = FALSE)
  if (burnin < 0) stop("'burnin' must be non-negative.", call. = FALSE)
  if (thin < 1) stop("'thin' must be positive.", call. = FALSE)

  # Check binary
  gibbs_name <- "gibbsf90+"
  if (breedR.os.type() == 'windows') gibbs_name <- paste0(gibbs_name, ".exe")
  if (!file.exists(file.path(breedR.bin, gibbs_name)))
    stop("gibbsf90+ binary not found. Run install_genomic_programs().",
         call. = FALSE)

  ## --- Shared model-building pipeline (same as remlf90) ---

  # Build model frame
  mf <- build.mf(mc)
  responsem <- as.matrix(stats::model.response(mf))
  gibbs_opts <- build_gibbs_options(
    cat = cat, thresholds = thresholds, prior = prior, seed = seed,
    fixed_var = fixed_var, save_samples = save_samples,
    save_effects = save_effects, cont = cont,
    save_halfway = save_halfway, hetres_int = hetres_int,
    residual_var = residual_var
  )
  ## In a categorical trait 0 is missing, as NA is, with a warning (#345). First of
  ## all, so that the zeros are counted under an option 'missing 0' too
  ## (the options in the order in which progsf90() writes them below)
  categorical <- categorical_traits(c(gibbs_opts, if (is.list(genomic)) genomic$extra_options,
                                      progsf90.options), ncol(responsem))
  responsem <- zero_category_as_na(responsem, categorical, names(mf)[attr(attr(mf, 'terms'), 'response')])
  ## NA for the responses that the user coded as missing, for the checks and
  ## the default initial variances below, as in remlf90() (#340). mf keeps
  ## them as given.
  user_code <- user_missing_code(progsf90.options)
  if (!is.null(user_code) && !is.na(user_code))
    responsem <- na_if_coded(responsem, user_code)

  # Validate components
  if (!is.null(genetic))
    genetic <- do.call('check_genetic',
      c(genetic, list(data = data, response = responsem)))

  if (!is.null(spatial))
    spatial <- do.call('check_spatial',
      c(spatial, list(data = data, response = responsem)))

  if (!is.null(generic))
    generic <- check_generic(generic, response = responsem)

  if (!is.null(genomic)) {
    if (is.null(genetic))
      stop("'genomic' requires a 'genetic' component.", call. = FALSE)
    genomic <- check_genomic(genomic)
  }

  var.ini <- check_var.ini(var.ini, random, responsem,
                           generic.names = names(generic), mf = mf)
  ## Covariances of traits that the data do not link, started non-zero by
  ## var.ini: gibbsf90+ samples them (#290)
  warn_unestimable_residual(var.ini$residuals, responsem, gibbs = TRUE)
  warn_unestimable_covariance(var.ini, mf, responsem, gibbs = TRUE)

  # Build effects
  effects <- build.effects(mf, genetic, spatial, generic, var.ini)
  ## The pedigree of the genetic effect, as remlf90() keeps it: the genomic
  ## XrefID is built from it, and the result carries it so that the levels of
  ## a recoded pedigree can be translated back to its ids (#55, #64)
  ped <- get_pedigree.breedr_modelframe(effects)

  ## --- Gibbs-specific options ---

  genomic_opts <- if (!is.null(genomic)) build_genomic_options(genomic)
                  else NULL

  # Build progsf90 object (no 'sol se' or 'method VCE' — Gibbs doesn't use these)
  coded <- missing_as_zero(mf, responsem, categorical,
                           c(gibbs_opts, genomic_opts, progsf90.options))
  pf90 <- progsf90(coded$mf, weights = weights, effects, opt = coded$opts,
                    res.var.ini = var.ini$residuals)

  ## One directory per run, for the same reason remlf90() takes one: gibbsf90()
  ## writes the same fixed names as every other run in the session, so sharing
  ## tempdir() means a second run silently consumes the first one's samples.
  ## The path is recorded on the result below, and postgibbsf90() reads it.
  tmpdir <- breedR_workdir('breedR_gibbs_')
  write.progsf90(pf90, dir = tmpdir)

  # Genomic preprocessing (if needed)
  pregs_out <- NULL
  if (!is.null(genomic)) {
    pipeline <- run_pregsf90_pipeline(genomic, genomic_opts, pf90,
                                      tmpdir, breedR.bin, pedigree = ped)
    pf90 <- pipeline$pf90
    pregs_out <- pipeline$pregs_out
    write.progsf90(pf90, dir = tmpdir)
  }

  ## --- Run GIBBSF90+ ---

  gibbs_src <- file.path(breedR.bin, gibbs_name)
  gibbs_bin <- file.path(tmpdir, gibbs_name)
  file.copy(gibbs_src, gibbs_bin, overwrite = TRUE)

  cdir <- setwd(tmpdir)
  on.exit({
    setwd(cdir)
    unlink(gibbs_bin)
  })

  args <- c("parameters",
            "--samples", as.character(n_samples),
            "--burnin", as.character(burnin),
            "--interval", as.character(thin))

  out <- system2(file.path(".", gibbs_name), args = args,
                 stdout = TRUE, stderr = TRUE)

  if (!is.null(attr(out, 'status'))) {
    writeLines(out, file.path(tmpdir, "gibbsf90.out"))
    stop("gibbsf90+ failed with exit code ",
         attr(out, 'status'), ".\nOutput:\n",
         paste(utils::tail(out, 20), collapse = "\n"),
         call. = FALSE)
  }

  writeLines(out, file.path(tmpdir, "gibbsf90.out"))
  check_gibbs_finished(out, tmpdir)

  ## --- Parse results ---

  result <- parse_gibbs_results(tmpdir, file.path(tmpdir, 'parameters'))
  result$output <- out
  result$call <- mc
  result$n_samples <- n_samples
  result$burnin <- burnin
  result$thin <- thin
  result$dir <- tmpdir

  if (!is.null(genomic)) {
    result$genomic <- parse_pregsf90_qc(
      tmpdir, pedigree = get_pedigree.breedr_modelframe(effects))
  }
  result$pedigree <- ped

  return(result)
}


## The categorical traits, by position, from the option `cat` among `opts` as
## GIBBSF90+ reads it (found with 3.24): like `missing`, the first line counts, with
## a blank and not a tab after each word
categorical_traits <- function(opts, ntraits) {
  x <- unlist(strsplit(paste('OPTION', opts), '\n', fixed = TRUE))
  x <- grep('^ *OPTION +cat ', x, value = TRUE)
  if (!length(x)) return(integer(0))
  x <- strsplit(trimws(sub('^ *OPTION +cat', '', x[1L])), '[ \t,]+')[[1]]
  which(suppressWarnings(as.numeric(x))[seq_len(ntraits)] > 0)
}


## The response, a matrix, with NA for the zeros of its categorical traits, and one
## warning for all of them. Categories are numbered from 1, but in a trait coded 0
## and 1 the zeros can be half of the records (#345). `name` is that of a response
## that is a vector, whose matrix has no column names
zero_category_as_na <- function(response, categorical, name) {
  y <- response[, categorical, drop = FALSE]
  zero <- is.na(na_if_coded(y, 0)) & !is.na(y)
  if (!any(zero)) return(response)
  trait <- colnames(response)
  if (is.null(trait)) trait <- if (ncol(response) == 1L) name else rep('', ncol(response))
  trait <- ifelse(nzchar(trait), paste0("'", trait, "'"), paste('trait', seq_along(trait)))[categorical]
  n <- colSums(zero)
  warning('Responses of 0 in a categorical trait are missing, and are left out of the fit: ',
          paste(n[n > 0], 'of', nrow(y), 'in', trait[n > 0], collapse = ', '), '. Categories are numbered ',
          'from 1: if 0 is a category, as in a trait coded 0 and 1, add 1 to the trait. If it stands for a ',
          'missing response, NA gives no warning.', call. = FALSE)
  response[, categorical][zero] <- NA
  response
}


## GIBBSF90+ leaves a missing response of a categorical trait out only if the code for
## missing is 0. It takes a negative code for the liability of the record, and so a 0
## under it, and stops at a positive one (found with 3.24, #355). So a fit with such
## responses gets the code 0, whatever breedR or the user would take: a first option
## `missing`, which the program follows, and NA in the response, for progsf90() to
## write as that code. One code holds for all traits: a 0 of a linear trait, which is
## an observation, becomes 1e-20. The program does not take that for 0, and the
## samples are those of the 0. `observed` is the response as a matrix, with NA for
## what is missing. Other fits stay as they are.
missing_as_zero <- function(mf, observed, categorical, opts) {
  ans <- list(mf = mf, opts = opts)
  if (!length(categorical)) return(ans)
  resp <- attr(attr(mf, 'terms'), 'response')
  code <- user_missing_code(opts)
  ## Without any response progsf90() gets 0, and warns of it: once is enough
  if (is.null(code)) code <- if (all(is.na(mf[[resp]]))) 0 else pf90_code_missing(mf[[resp]])
  if (is.na(code) || code == 0) return(ans)
  observed <- na_if_coded(observed, code)
  if (!anyNA(observed[, categorical])) return(ans)
  linear <- observed[, -categorical, drop = FALSE]
  linear[is.na(na_if_coded(linear, 0)) & !is.na(linear)] <- 1e-20
  observed[, -categorical] <- linear
  ans$mf[[resp]][] <- observed
  ans$opts <- c('missing 0', opts)
  ans
}


## A categorical trait with missing values under a code other than 0, in data that
## RENUMF90 has written: see missing_as_zero(). They cannot be changed for one fit
refuse_categorical_code <- function(par, dir) {
  code <- renum_missing_code(par)
  if (is.null(code) || is.na(code) || code == 0) return(invisible(NULL))
  pos <- as.integer(strsplit(trimws(par[grep('^OBSERVATION', par, useBytes = TRUE)[1L] + 1L]), '\\s+')[[1]])
  opts <- sub('^ *OPTION +', '', grep('^ *OPTION +cat', par, value = TRUE, useBytes = TRUE))
  categorical <- categorical_traits(opts, length(pos))
  if (!length(categorical)) return(invisible(NULL))
  rows <- renum_fields(readLines(file.path(dir, 'renf90.dat'), warn = FALSE))
  rows <- rows[lengths(rows) > 0L]
  has <- vapply(categorical, function(j) {
    y <- renum_number(vapply(rows, `[`, '', pos[j]))
    anyNA(na_if_coded(na_if_coded(y, code), 0))
  }, NA)
  if (!any(has)) return(invisible(NULL))
  code <- format(code, scientific = FALSE)
  stop(if (sum(has) == 1L) paste('Trait', categorical[has], 'is categorical and has')
       else paste('Traits', paste(utils::head(categorical[has], -1L), collapse = ', '), 'and',
                  utils::tail(categorical[has], 1L), 'are categorical and have'),
       ' missing values, and the code of ',
       "the option 'missing' is ", code, '. GIBBSF90+ leaves the missing values of a categorical ',
       'trait out only if that code is 0, and would use them here. Run renumf90() ',
       "and this fit without the option 'missing', with every value equal to ", code, ', in every ',
       'trait, as NA. Then 0 is missing in every trait: categories are numbered from 1, so add 1 to ',
       'a trait coded 0 and 1, and if zeros of a linear trait are observations, give them as 1e-20, ',
       'as gibbsf90() writes them.', call. = FALSE)
}


## gibbsf90+ exits 0 also when it stops on an error it found itself: an option it
## refuses, a matrix that is not positive definite, a missing file. Whatever is
## then in its folder is not the result of the run: nothing, the rounds before
## the stop, or the files of an earlier run. Only a run that reached its end
## prints this line, whichever files its options make it write (#301).
check_gibbs_finished <- function(out, dir) {
  if (!any(grepl("*** End program ***", out, fixed = TRUE)))
    stop("gibbsf90+ stopped before the end of its run; its files are in ", dir,
         ".\nOutput:\n", paste(utils::tail(out, 20), collapse = "\n"),
         call. = FALSE)
}


## Parse GIBBSF90+ output files. par_file is the parameter file of the run
parse_gibbs_results <- function(dir, par_file = NULL) {

  result <- list()

  # Final solutions (posterior means + SDs)
  # Format: header line, then "trait effect level solution SD"
  sol_file <- file.path(dir, "final_solutions")
  if (file.exists(sol_file) && file.info(sol_file)$size > 0) {
    sol <- tryCatch(
      utils::read.table(sol_file, header = TRUE, row.names = NULL),
      error = function(e) NULL
    )
    if (!is.null(sol)) {
      col_names <- c("trait", "effect", "level", "solution", "sd")
      names(sol) <- col_names[seq_len(ncol(sol))]
      result$solutions <- sol
    }
  }

  # Gibbs samples (variance components per round). gibbsf90+ leaves the file
  # empty when it stores no round (fixed_var, or a burn-in past the last
  # round), which gives no samples.
  samples_file <- file.path(dir, "gibbs_samples")
  if (file.exists(samples_file) && file.info(samples_file)$size > 0)
    result$samples <- read_gibbs_samples(samples_file, par_file)

  # Deviance per round
  deviance_file <- file.path(dir, "fort.99")
  if (file.exists(deviance_file) && file.info(deviance_file)$size > 0) {
    result$deviance <- tryCatch(
      scan(deviance_file, quiet = TRUE),
      error = function(e) NULL
    )
  }

  return(result)
}


## Read the gibbs_samples file of GIBBSF90+: a matrix with one row per stored
## round and one column per (co)variance component. Verified against output of
## gibbsf90+ ver. 3.24: a header of one line whose second field is the number k
## of components, followed by one effect/trait mapping line per component, then
## for each round
##   round_number  k
##   value1  value2  ...  value7
##   value8  ...  valuek
## with the values seven to a line, and an empty line after a line of seven
## that ends them. Value j is the component of mapping line j.
##
## The header is therefore as long as the model is wide. It is found here by its
## end rather than assumed (#77), and the values of a round are all those up to
## the next round line, on however many lines (#299). Only the round lines hold
## nothing but two integers: the first header line has three fields, the mapping
## lines five, and the values are always written as reals.
##
## gibbsf90+ can also write rounds of fewer or more than k values, without
## saying which components they hold. Every round must declare and hold exactly
## k numbers, or the file gives NULL and a warning. That is all that is checked
## of the rounds: values swapped inside a round, and rounds repeated or out of
## order, which only a file edited by hand would have, are read as they are.
##
## Nor do k values make a round hold the components of the header. In each
## round gibbsf90+ writes the (co)variances of the random effects that are not
## zero, then every residual one that starts non-zero. It can set some of the
## first to zero, not always the same ones, and the header lists those of the
## first stored round: a later round can hold as many values of other
## components. A (co)variance of a random effect that started at zero was never
## seen to leave it, so a header that lists every one that par_file starts
## non-zero lists all that a round can hold, and a round of k values holds them
## all. A file whose header lists fewer gives NULL and the warning too. Without
## par_file, or without a header, this is not checked.
read_gibbs_samples <- function(file, par_file = NULL) {

  unread <- function(why) {
    warning(structure(
      class = c('breedR_gibbs_samples_unread', 'warning', 'condition'),
      list(message = paste0('The samples in ', file, ' were not read, ',
                            'and samples is NULL: ', why, '.'),
           call = NULL)))
    NULL
  }
  fields <- function(l) strsplit(trimws(l), '\\s+')

  ## A number cut short can still read as a number, in a round that then holds
  ## its k values: only the missing line end tells
  bytes <- readBin(file, 'raw', file.info(file)$size)
  if (bytes[length(bytes)] != as.raw(10L))
    return(unread(paste('the file does not end with a line end, so its last',
                        'line may be cut short')))

  lines <- readLines(file)
  lines <- lines[nzchar(trimws(lines))]
  is_round <- grepl('^\\s*[0-9]+\\s+[0-9]+\\s*$', lines)
  if (!any(is_round)) return(unread('it has no round line'))

  ## One row per round: its number and how many values it declares
  rounds <- matrix(as.integer(unlist(fields(lines[is_round]))), ncol = 2L,
                   byrow = TRUE)

  ## The number of components: from the header, or from the first round in a
  ## file that starts at a round line
  k <- rounds[1L, 2L]
  header <- fields(lines[seq_len(which(is_round)[1L] - 1L)])
  if (length(header) > 0L) {
    k <- suppressWarnings(as.integer(header[[1L]][2L]))
    pos <- suppressWarnings(as.integer(vapply(header[-1L], `[`, '', 1L)))
    if (length(header[[1L]]) != 3L || is.na(k) || k < 1L ||
        !identical(pos, seq_len(k)))
      return(unread(paste('its header is not one line giving the number of',
                          'components followed by one line per component')))

    if (!is.null(par_file)) {
      ## The second field is the effect: 0 or less for a residual or a threshold
      listed <- sum(!grepl('^(0|-)', vapply(header[-1L], `[`, '', 2L)))
      started <- tryCatch(
        suppressWarnings(count_start_covariances(readLines(par_file))),
        error = function(e) NA_integer_)
      if (is.na(started))
        return(unread(paste('the starting (co)variances of the random effects',
                            'could not be read from', par_file)))
      if (listed < started)
        return(unread(sprintf(paste('its header lists %d of the %d',
                                    '(co)variances of the random effects that',
                                    'start non-zero, so gibbsf90+ set the',
                                    'others to zero, and its rounds need not',
                                    'hold the same ones'), listed, started)))
    }
  } else if (k < 1L) {
    return(unread(sprintf('round %d declares 0 components', rounds[1L, 1L])))
  }

  ## The values, and the round (row of rounds) that each belongs to
  is_value <- !is_round & cumsum(is_round) > 0L
  tokens <- fields(lines[is_value])
  owner <- rep(cumsum(is_round)[is_value], lengths(tokens))
  tokens <- unlist(tokens)
  values <- suppressWarnings(as.numeric(tokens))

  n_values <- tabulate(owner, nbins = nrow(rounds))
  bad <- which(rounds[, 2L] != k | n_values != k)[1L]
  if (!is.na(bad)) {
    if (rounds[bad, 2L] != k)
      return(unread(sprintf('round %d declares %d components, not %d',
                            rounds[bad, 1L], rounds[bad, 2L], k)))
    return(unread(sprintf('round %d has %d values, not %d',
                          rounds[bad, 1L], n_values[bad], k)))
  }
  bad <- which(is.na(values) & !is.nan(values))[1L]
  if (!is.na(bad))
    return(unread(sprintf("round %d has the value '%s', not a number",
                          rounds[owner[bad], 1L], tokens[bad])))

  matrix(values, ncol = k, byrow = TRUE,
         dimnames = list(rounds[, 1L], paste0('V', seq_len(k))))
}


## The number of (co)variances of the random effects that the lines of a
## parameter file start at a value other than zero, each pair counted once.
## NA if a value is not a number, and an error if a matrix is not square. Its
## size comes from how many numbers it has, not from its lines: RENUMF90 writes
## seven to a line, so that a row of 14 is two lines like any other. In upper
## case, since extract_block() does not know the exponents that R writes (5e+09)
count_start_covariances <- function(par) {
  par <- toupper(trimws(par))
  sum(vapply(which(par == '(CO)VARIANCES'), function(l) {
    x <- as.numeric(unlist(strsplit(extract_block(l + 1L, par), '\\s+')))
    n <- sqrt(length(x))
    if (n != round(n)) stop('a matrix of (co)variances that is not square')
    m <- matrix(x, n, n, byrow = TRUE)
    sum(m[upper.tri(m, diag = TRUE)] != 0)
  }, 1L))
}


#' Build OPTION lines for GIBBSF90+
#'
#' Converts Gibbs-specific R arguments into OPTION strings for the
#' GIBBSF90+ parameter file.
#'
#' @param cat integer vector or NULL. Category specification per trait.
#'   0 = linear, 2+ = categorical with that many categories.
#' @param thresholds numeric vector or NULL. Fixed thresholds for
#'   categorical traits. Not needed for binary (2-category) traits.
#' @param prior numeric vector or NULL. Degree of belief for each random
#'   effect and residual. Format: eff1 db1 eff2 db2 ... -1 db_residual.
#' @param seed integer vector of length 2 or NULL. Seeds for reproducibility.
#' @param fixed_var character or NULL. If "mean", compute posterior means
#'   with known (fixed) variances. If "all", also store all samples.
#' @param save_samples character or NULL. "mean" = posterior means + SDs
#'   only. "all" = store all samples (large files).
#' @param save_effects integer vector or NULL. Which effects to save
#'   solutions for. NULL = all.
#' @param cont logical. Continue from a previous run (requires checkpoint
#'   files from save_halfway).
#' @param save_halfway integer or NULL. Save checkpoint every N rounds
#'   for cold restart.
#' @param hetres_int list or NULL. Heterogeneous residual variances by
#'   class. List with \code{col} (data column) and \code{n} (number of
#'   classes).
#' @param residual_var numeric or NULL. Fixed residual variance for
#'   categorical traits (automatically 1 for binary).
#' @return Character vector of OPTION strings (without "OPTION" prefix).
build_gibbs_options <- function(cat = NULL,
                                 thresholds = NULL,
                                 prior = NULL,
                                 seed = NULL,
                                 fixed_var = NULL,
                                 save_samples = NULL,
                                 save_effects = NULL,
                                 cont = FALSE,
                                 save_halfway = NULL,
                                 hetres_int = NULL,
                                 residual_var = NULL) {

  opts <- character(0)

  # Categorical trait specification
  if (!is.null(cat)) {
    if (!is.numeric(cat) || any(cat < 0))
      stop("'cat' must be a non-negative integer vector.", call. = FALSE)
    opts <- c(opts, paste("cat", paste(as.integer(cat), collapse = " ")))
  }

  # Fixed thresholds
  if (!is.null(thresholds)) {
    if (!is.numeric(thresholds))
      stop("'thresholds' must be numeric.", call. = FALSE)
    opts <- c(opts, paste("thresholds",
                           paste(format(thresholds, scientific = FALSE),
                                 collapse = " ")))
  }

  # Prior degrees of belief
  if (!is.null(prior)) {
    if (!is.numeric(prior))
      stop("'prior' must be a numeric vector.", call. = FALSE)
    opts <- c(opts, paste("prior",
                           paste(prior, collapse = " ")))
  }

  # Random seeds
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 2)
      stop("'seed' must be an integer vector of length 2.", call. = FALSE)
    opts <- c(opts, paste("seed", seed[1], seed[2]))
  }

  # Fixed variance mode (known variances, estimate solutions only)
  if (!is.null(fixed_var)) {
    if (!fixed_var %in% c("mean", "all"))
      stop("'fixed_var' must be 'mean' or 'all'.", call. = FALSE)
    fv_line <- paste("fixed_var", fixed_var)
    if (!is.null(save_effects))
      fv_line <- paste(fv_line, paste(as.integer(save_effects), collapse = " "))
    opts <- c(opts, fv_line)
  } else if (!is.null(save_samples)) {
    # Solution saving (when variances are estimated)
    if (!save_samples %in% c("mean", "all"))
      stop("'save_samples' must be 'mean' or 'all'.", call. = FALSE)
    sol_line <- paste("solution", save_samples)
    if (!is.null(save_effects))
      sol_line <- paste(sol_line, paste(as.integer(save_effects), collapse = " "))
    opts <- c(opts, sol_line)
  }

  # Continue from previous run
  if (isTRUE(cont))
    opts <- c(opts, "cont 1")

  # Save checkpoint for cold restart
  if (!is.null(save_halfway)) {
    if (!is.numeric(save_halfway) || save_halfway <= 0)
      stop("'save_halfway' must be a positive integer.", call. = FALSE)
    opts <- c(opts, paste("save_halfway_samples", as.integer(save_halfway)))
  }

  # Heterogeneous residual variances (native in Gibbs)
  if (!is.null(hetres_int)) {
    if (!is.list(hetres_int) || is.null(hetres_int$col) || is.null(hetres_int$n))
      stop("'hetres_int' must be a list with 'col' and 'n'.", call. = FALSE)
    opts <- c(opts, paste("hetres_int", hetres_int$col, hetres_int$n))
  }

  # Fixed residual variance for categorical traits
  if (!is.null(residual_var))
    opts <- c(opts, paste("residual", residual_var))

  return(opts)
}


### POSTGIBBSF90 — Post-processing of Gibbs samples ###


#' Post-process Gibbs samples for convergence diagnostics
#'
#' Runs POSTGIBBSF90 on the output of \code{\link{gibbsf90}} to compute
#' posterior means, standard deviations, HPD intervals, effective sample
#' sizes, Geweke convergence diagnostics, and autocorrelations.
#'
#' Must be called in the same R session as \code{\link{gibbsf90}}, whose
#' working directory it reads. Each \code{gibbsf90()} run has its own; pass
#' the result object (or its \code{dir}) rather than relying on the session.
#'
#' @param gibbs_result output from \code{\link{gibbsf90}}, or a character
#'   path to the directory containing \code{gibbs_samples} and
#'   \code{fort.99}.
#' @param burnin integer. Burn-in for post-processing. If NULL, defaults
#'   to the burn-in used in the \code{gibbsf90()} call.
#' @param thin integer. Thinning interval for post-processing. If NULL,
#'   defaults to the thinning used in the \code{gibbsf90()} call.
#' @return A list with:
#'   \describe{
#'     \item{posterior_means}{data.frame with posterior means per parameter}
#'     \item{posterior_sd}{data.frame with posterior SDs per parameter}
#'     \item{hpd}{data.frame with 95\% HPD intervals}
#'     \item{effective_size}{numeric vector of effective sample sizes}
#'     \item{geweke}{numeric vector of Geweke convergence diagnostics}
#'     \item{autocorrelations}{data.frame of autocorrelations at lag 1, 10, 50}
#'     \item{log_marginal_density}{numeric, log marginal density for Bayes factor}
#'     \item{diagnostics_raw}{character vector of raw postout file content}
#'     \item{output}{character vector of POSTGIBBSF90 stdout}
#'   }
#' @export
postgibbsf90 <- function(gibbs_result,
                          burnin = NULL,
                          thin = NULL) {

  # Determine working directory
  if (is.character(gibbs_result)) {
    dir <- gibbs_result
  } else if (is.list(gibbs_result) && !is.null(gibbs_result$dir)) {
    dir <- gibbs_result$dir
    if (is.null(burnin)) burnin <- gibbs_result$burnin
    if (is.null(thin)) thin <- gibbs_result$thin
  } else {
    stop("'gibbs_result' must be a gibbsf90() result or a directory path.",
         call. = FALSE)
  }

  if (is.null(burnin)) burnin <- 0L
  if (is.null(thin)) thin <- 1L

  # Check required input files
  if (!file.exists(file.path(dir, "gibbs_samples")))
    stop("gibbs_samples file not found in ", dir, call. = FALSE)
  if (!file.exists(file.path(dir, "fort.99")))
    stop("fort.99 file not found in ", dir, call. = FALSE)

  # Run POSTGIBBSF90
  out <- run_postgibbsf90_bin(dir, breedR.getOption('breedR.bin'),
                               burnin, thin)
  writeLines(out, file.path(dir, "postgibbsf90.out"))

  # Parse output
  result <- parse_postgibbsf90(dir, out)
  result$output <- out

  return(result)
}


## Execute POSTGIBBSF90 binary
## Interactive program — pipe parameter file name, burnin, thin, "0" via stdin
run_postgibbsf90_bin <- function(dir, bin_path, burnin, thin) {

  postg_name <- "postgibbsf90"
  if (breedR.os.type() == 'windows') postg_name <- paste0(postg_name, ".exe")
  postg_src <- file.path(bin_path, postg_name)

  if (!file.exists(postg_src))
    stop("postgibbsf90 binary not found. Run install_genomic_programs().",
         call. = FALSE)

  # Copy binary to working directory (DLL isolation)
  postg_bin <- file.path(dir, postg_name)
  file.copy(postg_src, postg_bin, overwrite = TRUE)

  cdir <- setwd(dir)
  on.exit({
    setwd(cdir)
    unlink(postg_bin)
  })

  # POSTGIBBSF90 prompts:
  # 1. "name of parameter file?" → parameter file name
  # 2. "Burn-in?" → integer
  # 3. "Give n to read every n-th sample?" → integer
  # 4. "Choose a graph..." → "0" to exit
  input_lines <- c("parameters",
                    as.character(as.integer(burnin)),
                    as.character(as.integer(thin)),
                    "0")

  out <- system2(file.path(".", postg_name), input = input_lines,
                 stdout = TRUE, stderr = TRUE)

  if (!is.null(attr(out, 'status'))) {
    writeLines(out, file.path(dir, "postgibbsf90.out"))
    stop("postgibbsf90 failed with exit code ",
         attr(out, 'status'), ".\nOutput:\n",
         paste(utils::tail(out, 20), collapse = "\n"),
         call. = FALSE)
  }

  return(out)
}


## Parse POSTGIBBSF90 output files and stdout
parse_postgibbsf90 <- function(dir, out) {

  result <- list()

  # Parse postmean file
  postmean_file <- file.path(dir, "postmean")
  if (file.exists(postmean_file) && file.info(postmean_file)$size > 0) {
    result$posterior_means <- tryCatch(
      utils::read.table(postmean_file),
      error = function(e) NULL)
  }

  # Parse postsd file
  postsd_file <- file.path(dir, "postsd")
  if (file.exists(postsd_file) && file.info(postsd_file)$size > 0) {
    result$posterior_sd <- tryCatch(
      utils::read.table(postsd_file),
      error = function(e) NULL)
  }

  # Parse postout file — the main diagnostics table
  postout_file <- file.path(dir, "postout")
  if (file.exists(postout_file) && file.info(postout_file)$size > 0) {
    postout_lines <- readLines(postout_file)
    result$diagnostics_raw <- postout_lines
    result <- c(result, parse_postout_tables(postout_lines))
  }

  # Parse postgibbs_samples (thinned samples for external use)
  pg_samples_file <- file.path(dir, "postgibbs_samples")
  if (file.exists(pg_samples_file) && file.info(pg_samples_file)$size > 0) {
    result$samples <- tryCatch(
      as.matrix(utils::read.table(pg_samples_file)),
      error = function(e) NULL)
  }

  # Extract log marginal density from stdout
  lmd_line <- grep("log\\(p\\)", out, value = TRUE)
  if (length(lmd_line) > 0) {
    lmd_val <- as.numeric(sub(".*=\\s*", "", trimws(lmd_line[1])))
    if (!is.na(lmd_val)) result$log_marginal_density <- lmd_val
  }

  return(result)
}


## Parse the postout diagnostics tables
## Two sections: "Monte Carlo Error" and "Posterior Standard Deviation"
parse_postout_tables <- function(lines) {

  result <- list()

  # Find numeric data lines (lines starting with position numbers)
  # Format: Pos eff1 eff2 trt1 trt2 value1 value2 ...
  data_lines <- grep("^\\s*[0-9]+\\s+[0-9]+", lines, value = TRUE)

  if (length(data_lines) == 0) return(result)

  # Split into two tables: MCE table and PSD table
  # They're separated by the "Posterior Standard Deviation" header
  psd_header <- grep("Posterior Standard Deviation", lines)

  if (length(psd_header) > 0) {
    # Find which data lines come before and after the PSD header
    data_line_nums <- grep("^\\s*[0-9]+\\s+[0-9]+", lines)
    mce_lines <- data_line_nums[data_line_nums < psd_header[1]]
    psd_lines <- data_line_nums[data_line_nums > psd_header[1]]

    # Parse MCE table
    if (length(mce_lines) > 0) {
      mce_data <- tryCatch({
        con <- textConnection(lines[mce_lines])
        df <- utils::read.table(con)
        close(con)
        # Columns: Pos, eff1, eff2, trt1, trt2, MCE, Mean, HPD_low, HPD_high,
        #          EffSampleSize, Median, Mode, IndChainSize
        col_names <- c("pos", "eff1", "eff2", "trt1", "trt2",
                        "mce", "mean", "hpd_lower", "hpd_upper",
                        "effective_size", "median", "mode",
                        "independent_chain_size")
        if (ncol(df) <= length(col_names))
          names(df) <- col_names[seq_len(ncol(df))]
        df
      }, error = function(e) NULL)

      if (!is.null(mce_data)) {
        result$mce_table <- mce_data
        result$hpd <- mce_data[, c("pos", "eff1", "eff2", "trt1", "trt2",
                                     "hpd_lower", "hpd_upper")]
        result$effective_size <- mce_data$effective_size
      }
    }

    # Parse PSD table
    if (length(psd_lines) > 0) {
      psd_data <- tryCatch({
        con <- textConnection(lines[psd_lines])
        df <- utils::read.table(con)
        close(con)
        # Columns: Pos, eff1, eff2, trt1, trt2, PSD, Mean, PSD_low, PSD_high,
        #          Geweke, AutoCorr_lag1, lag10, lag50, IndBatches
        col_names <- c("pos", "eff1", "eff2", "trt1", "trt2",
                        "psd", "mean", "psd_lower", "psd_upper",
                        "geweke", "autocorr_lag1", "autocorr_lag10",
                        "autocorr_lag50", "independent_batches")
        if (ncol(df) <= length(col_names))
          names(df) <- col_names[seq_len(ncol(df))]
        df
      }, error = function(e) NULL)

      if (!is.null(psd_data)) {
        result$psd_table <- psd_data
        result$geweke <- psd_data$geweke
        result$autocorrelations <- psd_data[, c("pos", "autocorr_lag1",
                                                  "autocorr_lag10",
                                                  "autocorr_lag50")]
      }
    }
  }

  return(result)
}


#' Fit a Gibbs sampling model using RENUMF90 output
#'
#' Takes the output of \code{\link{renumf90}} and runs GIBBSF90+ for
#' Bayesian variance component estimation. Supports threshold/categorical
#' traits via the \code{cat} parameter.
#'
#' Each call runs under the options given to \code{\link{renumf90}} and its own
#' only. It rewrites \file{renf90.par} in the folder of \code{renum}, and does
#' not use \code{OPTION} lines added to that file: give them in
#' \code{progsf90.options}. The call stops if the file differs from the lines
#' RENUMF90 wrote in anything but \code{OPTION} or blank lines at its end.
#'
#' The call also stops if the data or pedigree files, or the \file{_XrefID} file
#' beside a SNP file, are not those that RENUMF90 wrote for \code{renum}: they
#' were edited or removed, or another \code{renumf90()} call in the same
#' \code{dir}, or with the same SNP file, replaced them. The SNP file itself is
#' not checked, nor is a file that did not exist when \code{renumf90()} ran, such
#' as the \file{_XrefID} file that a user writes afterwards for a SNP file named
#' in an \code{OPTION} line: a later replacement of it is not noticed. A
#' \code{renum} without checksums (component \code{md5}), saved by an earlier
#' version of breedR or made by hand, is fitted with a warning.
#'
#' @param renum output from \code{\link{renumf90}}.
#' @param n_samples integer. Total MCMC samples.
#' @param burnin integer. Burn-in samples to discard.
#' @param thin integer. Thinning interval.
#' @param cat integer vector or NULL. Category specification per trait
#'   (0 = linear, 2 = binary, 3+ = ordinal). Categories are numbered from 1; a
#'   0 is missing, without a warning. The call stops if a categorical trait has
#'   missing values and an option \code{missing}, given to \code{\link{renumf90}}
#'   or here, has another code than 0: GIBBSF90+ would use those values.
#' @param progsf90.options character vector. Additional OPTIONS.
#' @param prior numeric vector or NULL. Degree of belief.
#' @param seed integer vector of length 2 or NULL.
#' @param save_samples character. "mean" or "all".
#' @return A list with solutions, variance samples, deviance, and
#'   the RENUMF90 output.
#' @export
gibbsf90_from_renum <- function(renum,
                                 n_samples = 10000L,
                                 burnin = 0L,
                                 thin = 10L,
                                 cat = NULL,
                                 progsf90.options = NULL,
                                 prior = NULL,
                                 seed = NULL,
                                 save_samples = "mean") {

  if (is.null(renum$par_file) || !file.exists(renum$par_file))
    stop("RENUMF90 parameter file not found. Run renumf90() first.",
         call. = FALSE)

  dir <- renum$dir
  bin_path <- breedR.getOption('breedR.bin')

  gibbs_name <- "gibbsf90+"
  if (breedR.os.type() == 'windows') gibbs_name <- paste0(gibbs_name, ".exe")
  if (!file.exists(file.path(bin_path, gibbs_name)))
    stop("gibbsf90+ binary not found. Run install_genomic_programs().",
         call. = FALSE)

  # Build Gibbs options
  gibbs_opts <- build_gibbs_options(
    cat = cat, prior = prior, seed = seed, save_samples = save_samples
  )

  # The parameter file as RENUMF90 wrote it, plus this call's options
  par_lines <- renum_parameters(renum)
  par_lines <- c(par_lines,
                  if (length(gibbs_opts) > 0) paste("OPTION", gibbs_opts),
                  if (!is.null(progsf90.options))
                    paste("OPTION", progsf90.options))
  refuse_categorical_code(par_lines, dir)
  refuse_late_missing(renum, progsf90.options)
  writeLines(par_lines, file.path(dir, "renf90.par"))

  # Run GIBBSF90+
  gibbs_src <- file.path(bin_path, gibbs_name)
  gibbs_bin <- file.path(dir, gibbs_name)
  file.copy(gibbs_src, gibbs_bin, overwrite = TRUE)

  cdir <- setwd(dir)
  on.exit({
    setwd(cdir)
    unlink(gibbs_bin)
  })

  args <- c("renf90.par",
            "--samples", as.character(as.integer(n_samples)),
            "--burnin", as.character(as.integer(burnin)),
            "--interval", as.character(as.integer(thin)))

  out <- system2(file.path(".", gibbs_name), args = args,
                 stdout = TRUE, stderr = TRUE)

  if (!is.null(attr(out, 'status')))
    stop("gibbsf90+ failed with exit code ", attr(out, 'status'),
         ".\nOutput:\n", paste(utils::tail(out, 20), collapse = "\n"),
         call. = FALSE)

  writeLines(out, file.path(dir, "gibbsf90.out"))
  check_gibbs_finished(out, dir)
  check_records_read(out, count_records("renf90.dat"), dir)

  # Parse results
  result <- parse_gibbs_results(dir, file.path(dir, 'renf90.par'))
  result$output <- out
  result$n_samples <- as.integer(n_samples)
  result$burnin <- as.integer(burnin)
  result$thin <- as.integer(thin)
  result$dir <- dir
  result$renum <- renum

  return(result)
}
