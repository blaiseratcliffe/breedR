## Export: breedR.setOption breedR.getOption

#' Set and get global options for breedR
#'
#' Set and get global options for breedR. The options are stored in the variable 
#'\code{breedR.options} in the \code{.GlobalEnv}-environment, and will therefore persist during the session. If you want to set some options permanently do it in a file names \code{.breedRrc} in your home directory. See Examples.
#'
#' @param ... Option and value,  like \code{option=value} or \code{option, 
#'  value}; see the Examples.
#' @param option The option to get. If missing or \code{NULL}, then 
#'  \code{breedR.getOption} will display the current defaults, otherwise, 
#'  \code{option} must be one of
#'  
#'  \code{ar.eval}: numeric vector of values in (-1, 1) where the autoregressive
#'  parameters should be evaluated if not otherwise specified
#'  
#'  \code{splines.nok}: a function of the number of individuals in a row which 
#'  gives the number of knots (nok) to be used for a splines model, if not 
#'  otherwise specified
#'  
#'  \code{default.initial.variance}: a function of the numeric response vector
#'  or matrix which returns a default initial value for a variance component
#'  
#'  \code{col.seq}: a vector with the specification of default extreme breedR 
#'  col for sequential scales in spatial quantitative plots. See Details.
#'  
#'  \code{col.div}: a vector with the specification of default extreme breedR 
#'  col for diverging scales in spatial quantitative plots. See Details.
#'  
#'  \code{cygwin}: the home of the Cygwin installation (default "C:/cygwin") 
#'  [Remote computing for Windows only]
#'  
#'  \code{cygwin.home}: the user's home in the Cygwin installation [Remote 
#'  computing for Windows only]
#'  
#'  \code{ssh.auth.sock}: the ssh bind-address (value of $SSH_AUTH_SOCK in the 
#'  Cygwin-shell). [Remote computing for Windows only]
#'  
#'  \code{remote.host}: (IP or DNS) address of a Linux server for remote 
#'  computing
#'  
#'  \code{remote.user}: user name with ssh-keys access to the server (see 
#'  details)
#'  
#'  \code{breedR.bin}: full path for breedR backend binaries
#'  
#'  \code{remote.port}: port for ssh connection
#'  
#'  \code{remote.bin}: path to the binaries directory in the remote installation
#'  of breedR. Usually the output of \code{system.file('bin/linux',
#'  package='breedR')} in a remote server's R-session.
#'  
#'  \code{ssh.options}: ssh options. You shouldn't need to change this.
#'  
#' @details
#'
#' Sequential scales are used for variables not necessarily centered such as a 
#'response variable, or the fitted values of a model. The colour scale is built 
#'as a gradient between two extreme colours which are specified as hex codes or 
#'colour names in the option \code{col.seq}.
#'
#' Diverging scales are used for plots such as residuals, centered (hopefully) 
#'around zero, with positive and negative values represented with different 
#'colours whose intensity is linked to the magnitude. The option \code{col.div} 
#'is a vector of two hex codes or colour names of the most intense colours.
#'
#' @name breedR.option
#' @aliases breedR.options breedR.setOption breedR.getOption
#' @examples
#' ## Set default values for the autoregressive parameters
#' breedR.setOption("ar.eval", 3*(-3:3)/10)
#' ## alternative format
#' breedR.setOption(ar.eval = 3*(-3:3)/10) 
#' ## check it 
#' breedR.getOption("ar.eval")
#' 
#' \dontrun{
#' # Set up some options permanently in $HOME/.breedRrc
#' writeLines(c("remote.host = '123.45.678.999'",
#'              "remote.user = 'uname'",
#'              "remote.bin  = 'remote/path/to/breedR/bin/linux'"),
#'            con = file.path(Sys.getenv('HOME'), '.breedRrc')
#' }
#' @export breedR.setOption breedR.getOption



breedR.getOption <- function(option = c("ar.eval",
                                        "breedR.bin",
                                        "splines.nok",
                                        "default.initial.variance",
                                        "col.seq",
                                        "col.div",
                                        "cygwin",
                                        "cygwin.home",
                                        "ssh.auth.sock",
                                        "remote.host",
                                        "remote.user",
                                        "remote.port",
                                        "remote.bin",
                                        "ssh.options")) {
  envir <- breedR.get.breedREnv()

  # opt: options set by the user
  option <- match.arg(option, several.ok = TRUE)
  if( exists("breedR.options", envir = envir) ) {
    opt = get("breedR.options", envir = envir)
  } else {
    opt = list()
  }

  # default options in the package
  default.opt = list(
    breedR.bin  = breedR.bin.builtin(),
    ar.eval     = c(-8, -2, 2, 8)/10,
    splines.nok = quote(determine.n.knots),
    default.initial.variance = quote(default_initial_variance),
    col.seq = c('#034E7B', '#FDAE6B'),
    col.div = c('#3A3A98FF', '#832424FF'),
    cygwin = 'C:/cygwin',
    cygwin.home = paste("/home/", breedR.get.USER(), sep=""),
    ssh.auth.sock = paste("/tmp/ssh-auth-sock-", breedR.get.USER(), sep=""),
    remote.host = "your.computing.server",
    remote.user = "yourusername",
    remote.port = 22,
    remote.bin  = "path_to/breedR/bin/linux",
    ssh.options = "-x -o BatchMode=yes -o TCPKeepAlive=yes -e none"
  )
  
  # overriden default through a configuration file
  if( file.exists(file.path(breedR.get.HOME(), '.breedRrc')) ) {
    rc <- new.env()
    sys.source(file.path(breedR.get.HOME(), '.breedRrc'), rc)
    rc <- as.list(rc)
    
    # Check that all options in .breedRrc are legal options
    if( !all(names(rc) %in% names(default.opt)) ) {
      unknown_opt <- ls(rc)[which(!ls(rc) %in% names(default.opt))]
      stop(paste('Option(s) not recognized in ~/.breedRrc:',
                 paste(unknown_opt, collapse = ', ')))
    }
    
    # Override defaults from .breedRrc
    default.opt[names(rc)] <- rc
  }
  
  # if asked for no particular option, then show all
  if (missing(option) | is.null(option))
    option <- names(default.opt)
  #     return(default.opt)   
  #     stop("argument is required.")
  
  # Return current values for the requested options if set,
  # or default values if not set.
  res = vector('list', length(option))
  names(res) <- option
  for (i in seq_along(option)) {
    if (breedR.is.element(option[i], opt)) {
      res[[option[i]]] <- breedR.get.element(option[i], opt)
    } else {
      res[[option[[i]]]] <- breedR.get.element(option[i], default.opt)
    }
  }
  
  # Return only the value if only one option was requested
  # (instead of a list of length one)
  if(length(res) == 1L) res <- res[[1L]]
  
  return (res)
}



## supports the following formats:
##     breedR.setOption("ar.eval", .5)
##     breedR.setOption(ar.eval = .5)
##     breedR.setOption(ar.eval = .5, default.initial.variance = 10)
#' @rdname breedR.option
breedR.setOption <- function(...) {
  
  breedR.setOption.core <-  function(option = c("ar.eval",
                                                "breedR.bin",
                                                "splines.nok",
                                                "default.initial.variance",
                                                "col.seq",
                                                "col.div",
                                                "cygwin",
                                                "cygwin.home",
                                                "ssh.auth.sock",
                                                "remote.host",
                                                "remote.user",
                                                "remote.port",
                                                "remote.bin",
                                                "ssh.options"),
                                     value) {
    
    if(is.list(option)) return(do.call('breedR.setOption', args = option))
    
    envir = breedR.get.breedREnv()
    
    option = match.arg(option, several.ok = FALSE)
    if (!exists("breedR.options", envir = envir))
      assign("breedR.options", list(), envir = envir)
    if (is.character(value)) {
      #       eval(parse(text = paste("breedR.options$", option, "=", shQuote(value), sep="")),
      #            envir = envir)
      envir$breedR.options[[option]] = value
    } else {
      envir$breedR.options[[option]] <- value
    }
    return (invisible())
  }
  called = list(...)
  
  # Current options
  op <- lapply(names(called), function(x) do.call('breedR.getOption', args = list(x)))
  names(op) <- names(called)

  len = length(names(called))
  if (len > 0L) {
    for(i in 1L:len) {
      do.call(breedR.setOption.core, args = list(names(called)[i], called[[i]]))
    }
  } else {
    breedR.setOption.core(...)
  }
  return (invisible(op))
}

#' Default initial value for variance components
#' 
#' A function of the response vector or matrix (multi-trait case) returning a
#' SPD matrix of conforming dimensions.
#' 
#' The default initial covariance matrix across traits is computed as the
#' Kronecker product of a Positive-Definite matrix with Compound Symmetry
#' Structure with a constant diagonal with value 1 and constant off-diagonal
#' elements with the positive value given by \code{cor.effect}, and half the
#' empirical covariance, i.e. \deqn{\Sigma = \psi(dim) \otimes Var(x)/2,}{Sigma
#' = psi(dim) \%x\% Var(x)/2,} with rows and columns in effect-major,
#' trait-inner order (for two traits and two effects: effect 1 trait 1, effect 1
#' trait 2, effect 2 trait 1, effect 2 trait 2), the order of \code{var.ini} in
#' \code{\link{remlf90}}. This implies that the default
#' initial \strong{correlations} across traits equal the empirical correlations,
#' except if \code{cor.trait} is not \code{NULL}.
#' 
#' Rounding is entry by entry, which for strongly correlated traits can make
#' a positive definite matrix indefinite or singular: it then keeps as many
#' more significant digits (up to 15) as it needs to stay positive definite,
#' by the criterion of \code{validate_variance()}. If
#' none does, it is rounded to \code{digits} as before, and refused as not a
#' SPD matrix. A matrix built with \code{cor.trait} that is not positive
#' definite before rounding is rounded to \code{digits}, with no search for
#' more digits.
#' 
#' \eqn{\psi(dim)} is intended to model correlated random effects within
#' traits, and only has an effect when \code{dim} > 1.
#' 
#' When fewer than two records observe every trait (e.g. sites in a
#' site-as-trait model), the empirical covariance is not defined. Each variance
#' is then taken from the trait's own records, and each correlation from the
#' records observing both traits. Pairs of traits never observed together get
#' a correlation of 0.1, and if the resulting matrix is not positive definite
#' all correlations are shrunk toward zero by a common factor until it is. This
#' is a starting value, which REML estimates. Two covariances that do not
#' enter the likelihood are not taken from it: \code{remlf90()} and
#' \code{gibbsf90()} start them at an exact zero instead. They are the residual
#' covariance of two traits that no record observes together, and the
#' covariance of two traits in a term of
#' \code{random} none of whose levels has records of both (see Initial
#' variances in \code{?remlf90}). To hold any other covariance at zero, pass
#' \code{var.ini} with an exact zero in that cell.
#' 
#' When two or more records observe every trait but their covariance matrix is
#' singular (by the criterion of \code{validate_variance()}, so also within
#' 1e-12 of singular on the correlation scale), as with 2 to k such records
#' for k traits, or with a trait that is constant or a linear combination of
#' others in them, the function stops with an error: no default is built from
#' that matrix. Give \code{var.ini} to start from values of your own, or remove
#' a trait if the records observing the others have a covariance matrix that
#' is not singular. For the examples of issue #297 (one with two records
#' observing all three traits, one with a trait that is the sum of two others
#' on every record), fits from every start tried ended void or with a
#' correlation of plus or minus 1. Other such data can be fitted from a
#' supplied \code{var.ini}, as with a trait constant only on the records
#' observing every trait.
#' 
#' If any column in \code{x} is constant (i.e. empirical variance of 0) then the
#' function stops. It is better to remove this trait from the analysis. It also
#' stops if a trait has fewer than two observations.
#'  
#' @param x numeric vector or matrix with the phenotypic observations. Each 
#'   trait in one column.
#' @param dim integer. dimension of the random effect for each trait. Default is
#'   1.
#' @param cor.trait a number strictly in (-1, 1). The initial value for the 
#'   correlation across traits. Default is NULL, which makes the function to 
#'   take the value from the data. See Details.
#' @param cor.effect a number strictly in (0, 1). The initial value for the
#'   correlation across the different dimensions of the random effect. Default
#'   is 0.1.
#' @param digits numeric. If not NULL, the matrix is rounded to \code{digits}
#'   significant digits, or to the fewest more that keep it positive
#'   definite. Default NULL: no rounding.
#' @examples 
#'    ## Initial covariance matrix for a bidimensional random effect
#'    ## acting independently over three traits
#'    x <- cbind(rnorm(100, sd = 1), rnorm(100, sd = 2), rnorm(100, sd = 3))
#'    breedR:::default_initial_variance(x, dim = 2, cor.effect = 0.5)
default_initial_variance <- 
  function(x, dim = 1, cor.trait = NULL, cor.effect = 0.1, digits = NULL) {
  
  x <- as.matrix(x)
  n.traits <- ncol(x)
  
  ## Empirical half-variances of each trait
  halfvar <- stats::var(x, na.rm = TRUE)/2
  ## Undefined with fewer than two records observing every trait (#71)
  if (anyNA(halfvar)) {
    halfvar <- pairwise_halfvar(x, digits)
  } else if (!is_positive_definite(halfvar) &&
             all(apply(x, 2L, stats::var, na.rm = TRUE) > 0)) {
    ## Singular with 2 to k of them for k traits, or with a trait that is
    ## constant or a linear combination of others in them: no default is
    ## built from it (#297). A trait constant on all its records is reported
    ## below, as before.
    n <- sum(stats::complete.cases(x))
    stop('Could not build the default initial variances: the covariance ',
         'matrix of the ', n, ' records that observe all ', ncol(x),
         ' traits is singular (',
         if (n <= ncol(x)) paste('fewer than', ncol(x) + 1L, 'such records')
         else 'a trait is constant or a linear combination of others in them',
         '). Give var.ini (and the var.ini of each component) to start from ',
         'values of your own, or remove a trait if the records that observe ',
         'the others have a covariance matrix that is not singular.',
         call. = FALSE)
  }
  
  ## Check for degenerate variances
  if (any(idx <- which(diag(halfvar) == 0))) {
    stop(paste('Trait', idx, 'is constant.'))
  }
  
  ## User-explicit correlation across traits
  if (!is.null(cor.trait) && n.traits > 1) {
    D <- diag(sqrt(diag(halfvar)))
    C <- matrix(cor.trait, nrow(D), ncol(D)) +
      diag(1 - cor.trait, nrow(D), ncol(D))
    halfvar <- D %*% C %*% D
  }
  
  
  ## Matrix "expansion" for correlated effects within traits
  
  ## build exchangeable cov matrix of given dimension
  ## with constant variance
  exchangeable_covmat <- function(s2, rho, dim) {
    matrix(rho*s2, dim, dim) +
      diag((1-rho)*s2, dim, dim)
  }

  ## Effect-major, trait-inner: all the traits of the first effect, then all
  ## the traits of the next, as BLUPF90+ reads the (CO)VARIANCES of a group of
  ## effects (#252)
  sigma <- kronecker(exchangeable_covmat(1, cor.effect, dim), halfvar)
  
  ## Rounding each entry on its own can leave the matrix not positive
  ## definite, for strongly correlated traits: round to the fewest
  ## significant digits, from `digits` up to 15, that keep it so (#201), by
  ## the criterion of validate_variance(), which refuses a matrix that
  ## rounding made singular whatever the sign of its round-off (#289). A
  ## matrix that is not positive definite even then is rounded to `digits`
  ## as before, and refused by validate_variance(). One that is not positive
  ## definite before rounding, which now comes only from cor.trait (a
  ## singular covariance of the data stops above, #297, and a cor.effect in
  ## (0, 1) keeps it positive definite), is rounded to `digits` with no
  ## search, and validate_variance() judges it: rounding noise could make
  ## some number of digits pass (#289).
  if (!is.null(digits)) {
    rounded <- signif(sigma, digits)
    for (d in if (is_positive_definite(sigma))
               seq.int(digits, max(digits, 15))) {
      candidate <- signif(sigma, d)
      if (is_positive_definite(candidate)) {
        rounded <- candidate
        break
      }
    }
    sigma <- rounded
  }
  
  return(sigma)
}

## Half the covariance matrix of the traits in the columns of x, from the
## records observing each trait or pair of traits: the default initial variance
## when fewer than two records observe every trait (#71). Internal.
##
## Each variance is the trait's own sample variance, halved as in
## default_initial_variance(). Covariances are built in correlation form,
## D R D, with R the pairwise correlations: covariances and variances taken
## from different subsets of records could give correlations beyond +-1. A pair
## observed together on fewer than two records (or with a zero correlation)
## gets rho0, and the cells where the logical matrix `zero` is TRUE an exact 0.
## Then R is shrunk toward the identity, (1 - lambda) R + lambda I, just enough
## for a smallest eigenvalue of eps ("bending", Hayes and Hill, 1981): the
## variances and the zeros stay, and every correlation shrinks by the same
## factor. Positive definiteness is checked after rounding to `digits`, which
## can break it near the margin, and eps grows until it holds.
pairwise_halfvar <- function(x, digits = NULL, rho0 = 0.1, zero = NULL) {
  s2 <- apply(x, 2L, stats::var, na.rm = TRUE)/2
  if (anyNA(s2))
    stop(paste0('Trait ', paste(which(is.na(s2)), collapse = ', '),
                ' has fewer than two observations.'))
  ## A constant trait is reported by default_initial_variance()
  if (any(s2 == 0)) return(diag(s2, length(s2)))

  R <- unname(suppressWarnings(stats::cor(x, use = 'pairwise.complete.obs')))
  R[is.na(R) | R == 0] <- rho0
  if (!is.null(zero)) R[zero] <- 0
  diag(R) <- 1
  DD <- tcrossprod(unname(sqrt(s2)))
  mu <- min(eigen(R, symmetric = TRUE, only.values = TRUE)$values)
  for (eps in c(0.05, 0.1, 0.2, 0.4, 0.8)) {
    lambda <- if (mu >= eps) 0 else (eps - mu)/(1 - mu)
    S <- ((1 - lambda)*R + diag(lambda, nrow(R))) * DD
    if (!is.null(digits)) S <- signif(S, digits)
    if (is_positive_definite(S))
      return(S)
  }
  stop('Could not build a positive-definite default initial variance.')
}
