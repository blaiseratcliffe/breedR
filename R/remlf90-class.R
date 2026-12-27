#' Inference with REMLF90
#' 
#' Fits a Linear Mixed Model by Restricted Maximum Likelihood
#' 
#' @param fixed an object of class \link{formula} (or one that can be coerced to
#'   that class): a symbolic description of the fixed effects of the model to be
#'   fitted. The details of model specification are given under 'Details'.
#' @param random if not \code{NULL}, an object of class \link{formula} with the 
#'   unstructured random effects.
#' @param genetic if not \code{NULL}, a list with relevant parameters for an 
#'   additive genetic effect; see 'Details'.
#' @param spatial if not \code{NULL}, a list with relevant parameters for a 
#'   spatial random effect; see 'Details'.
#' @param generic if not \code{NULL}, a named list with an \code{incidence}
#'   matrix and either a \code{covariance} or a \code{precision} matrix; see
#'   'Details'.
#' @param genomic if not \code{NULL}, a list with genomic selection parameters
#'   for single-step GBLUP. Requires a \code{genetic} component. Elements:
#'   \describe{
#'     \item{snp_file}{(required) path to genotype file in PREGSF90 format
#'       (animal ID + fixed-width genotype string with 0/1/2/5). breedR
#'       derives the cross-reference file preGSf90 needs from the pedigree,
#'       unless a file named \code{<snp_file>_XrefID} sits next to it: that
#'       file is then used instead. preGSf90 pairs its rows with the genotype
#'       file's by position, so it must have one row per genotype row, in the
#'       same order, each giving breedR's code for the animal (its pedigree id,
#'       or \code{attr(pedigree, 'map')[id]} for a pedigree that
#'       \code{\link{build_pedigree}} recoded) and then its id as written in
#'       the genotype file. breedR stops at the first row that does not. With
#'       such a file the genotype file can name animals by other ids (lab or
#'       sample ids), provided none of them is also a pedigree id; the codes
#'       are then only checked to be codes of the pedigree.}
#'     \item{map_file}{path to SNP map file (header: SNP_ID, CHR, POS). It has
#'       one row per SNP, in the order of the genotype file's columns; SNP_ID
#'       is not used to match them.}
#'     \item{whichG}{G matrix method: 1 = VanRaden 2008 (default), 2 = Amin
#'       2007, 3 = Yang 2010}
#'     \item{tunedG}{G scaling: 0 = none, 1 = diag=1, 2 = match A22 (default),
#'       3 = mean(G)=mean(A22), 4 = Fst}
#'     \item{AlphaBeta}{numeric(2). Blending weights for G and A22
#'       (default c(0.95, 0.05))}
#'     \item{minfreq}{MAF threshold (default 0.05)}
#'     \item{callrate}{SNP call rate threshold (default 0.90)}
#'     \item{callrateAnim}{animal call rate threshold (default 0.90)}
#'     \item{verify_parentage}{0-3. Mendelian conflict handling (default 3)}
#'     \item{saveG}{logical. Save G matrix to file (default FALSE)}
#'     \item{saveA22}{logical. Save A22 matrix to file (default FALSE)}
#'     \item{saveAscii}{logical. Have preGSf90 write the matrices it saves
#'       (GimA22i, and G or A22 when saved) as text rather than binary (default
#'       FALSE); the backend is told to read GimA22i as text.
#'       \code{remlf90()} refuses it together with \code{save_ginverse}:
#'       postGSf90 reads the G-inverse in binary only}
#'     \item{save_ginverse}{logical. Save the genomic G-inverse (default
#'       FALSE). Required to run a later GWAS with \code{\link{postgsf90}};
#'       set \code{TRUE} at fit time to make the model GWAS-ready}
#'     \item{extra_options}{character vector of additional PREGSF90 OPTION
#'       lines passed through directly}
#'   }
#' @param data a data frame with variables and observations
#' @param var.ini if not \code{NULL}, a named list with one element for each
#'   term in \code{random} and one for the residual variance. See 'Details'.
#' @param method either 'ai' or 'em' for Average-Information or 
#'   Expectation-Maximization REML respectively
#' @param breedR.bin character. The local directory where the package binaries 
#'   are stored, or any of 'remote' or 'submit' for remote computing. See 
#'   'Details'.
#' @param progsf90.options character. Passed directly to OPTIONS field in 
#'   PROGSF90. See available options for 
#'   \href{http://nce.ads.uga.edu/wiki/doku.php?id=readme.reml#options}{REMLF90}
#'   and for 
#'   \href{http://nce.ads.uga.edu/wiki/doku.php?id=readme.aireml#options}{AIREMLF90}.
#'    Option \code{sol se} is passed always and cannot be removed. The only
#'   check performed is that class-based heterogeneous residual variances
#'   (\code{hetres_int}) are refused (see \code{\link{hetres_options}});
#'   otherwise, handle with care. Missing responses are best given as \code{NA}
#'   in \code{data}. With an option \code{missing} and an integer code, the
#'   responses equal to the code are missing too, and are \code{NA} in the fit.
#'   \code{NA} in the response is then written as that code.
#' @param weights numeric. A vector of weights for the residual variance.
#' @param parallel logical or integer. If \code{TRUE}, the AR rho grid search
#'   runs in parallel using all available cores. If an integer, uses that many
#'   cores. Requires the \code{parallel} package (default FALSE).
#' @param progress_file character. Path of a file where the backend's output is
#'   written as it is produced, so that a long fit can be followed with
#'   \code{tail -F} or inspected with \code{\link{reml_checkpoint}} from another
#'   R session. A relative path is resolved against the working directory at the
#'   time of the call. The backend's error stream goes to a companion file with
#'   the suffix \code{.err}. Local fits only. Default \code{NULL}, which keeps
#'   the output silent until the fit returns.
#' @param cont logical. Resume a previous fit, taking its initial variances from
#'   the last usable round of \code{progress_file}, and for a fit with
#'   heterogeneous residual variances its coefficients of log(var(e)) as well.
#'   Cannot be combined with an explicit \code{var.ini}, nor with the
#'   \code{initial} argument of \code{\link{hetres_options}}. The previous log
#'   is renamed with a timestamp
#'   before the new one is written. Default \code{FALSE}. The argument of the
#'   same name of \code{\link{gibbsf90}} does not resume a run: \code{TRUE} is
#'   an error there.
#' @param debug logical. If \code{TRUE}, the input files for blupf90 programs
#'   and their output are shown, but results are not parsed.
#' @param traits optional named list selecting response-column names for random
#'   effect groups, e.g. \code{list(rep = c("y1", "y3"))}. Unlisted groups
#'   apply to every response. Names are random formula terms, \code{genetic},
#'   \code{spatial}, \code{pec} when present, or final generic-group names.
#'   Selections must be nonempty and contain unique response names. Requires a
#'   multivariate response with unique column names. \code{NULL}, an empty
#'   list, or selecting every response preserves the existing model.
#'
#' @details If either \code{genetic} or \code{spatial} are not \code{NULL}, the 
#'   model residuals are assumed to have an additive genetic effects or a 
#'   spatially structured random effect, respectively. In those cases, 
#'   \code{genetic} and \code{spatial} must be lists with named relevant 
#'   parameters.
#'   
#'   The \code{generic} component implements random effects with custom 
#'   incidence and covariance (or precision) matrices. There can be any number 
#'   of them, stored in a named list with custom unique names that will be used 
#'   to identify and label the results. Each effect in the list must have an 
#'   \code{incidence} argument and either a \code{covariance} or a 
#'   \code{precision} matrix with conforming and suitable dimensions. 
#'   Optionally, an initial variance for the REML algorithm can be specified in 
#'   a third argument \code{var.ini}.
#'
#'   A fixed or random term cannot be called \code{genetic}, \code{spatial} or
#'   \code{pec}, whether or not the model has that component, nor
#'   \code{genetic_direct} or \code{genetic_competition} in a competition model,
#'   nor take the name of a generic element; a generic element cannot be called
#'   \code{pec} next to a \code{pec} effect, nor \code{genetic_direct} or
#'   \code{genetic_competition} in a competition model. \code{remlf90()} stops
#'   and asks to rename the variable or the element. Generic elements called
#'   \code{genetic} or \code{spatial} are stored as \code{generic_genetic} and
#'   \code{generic_spatial}, and two elements stored under one name are
#'   refused.
#'
#'   \subsection{Different random effects by trait}{
#'   \code{traits} omits a random-effect group from unselected responses.
#'   All members of a correlated group share one selection; for competition,
#'   \code{genetic} selects both direct and competition effects together.
#'   Fixed effects are still shared by all responses. Use \code{\link{renumf90}}
#'   for different fixed effects by trait. Genetic trait restrictions cannot
#'   currently be combined with \code{genomic}.
#'
#'   Initial covariance matrices retain their full dimensions and existing
#'   effect-major, trait-inner order. Numeric matrices (including \code{Matrix}
#'   objects) must be finite and symmetric; the selected principal submatrix
#'   must be positive definite. Unselected entries are ignored and written as
#'   zero. Compact matrices and \code{NA} starting values are not accepted.
#'   An active off-diagonal initialized at zero remains a fixed-zero covariance;
#'   it does not mean an absent effect. Matrix dimnames do not reorder values.
#'
#'   Absent variance components, coefficients and their standard errors are
#'   reported as \code{NA}, with all response dimensions retained. They make
#'   zero contribution to \code{fitted()} without discarding observations.
#'   \code{summary()} lists the omitted combinations. Checkpoints retain raw
#'   zero-padded matrices, which can be reused with the same \code{traits}
#'   selection or through \code{cont = TRUE}. Use \code{model = fit} when
#'   reading a restricted fit with \code{\link{reml_checkpoint}}.
#'   }
#'   
#'   \subsection{Genetic effect}{ The available models for the genetic effect 
#'   are \code{add_animal} and \code{competition}. \code{add_animal} stands for 
#'   an additive animal model with a given pedigree. \code{competition} includes
#'   the \emph{direct} additive genetic effect and also a \emph{competition} 
#'   additive genetic effect possibly correlated with the former (Muir, 2005;
#'   Cappa and Cantet, 2008).
#'   
#'   The minimum elements in the list of the \code{genetic} component are: 
#'   \itemize{\item \code{model} a string, either \code{add_animal} or 
#'   \code{competition} \item \code{pedigree} either an object of class 
#'   \code{pedigree} (see \code{\link{build_pedigree}}) or a \emph{data.frame} 
#'   with exactly three columns identifying the individual, his father and his 
#'   mother respectively \item \code{id} either a numeric vector of codes or
#'   the name of the variable with the individual identifier in the
#'   \code{data}. Whatever the type of that variable, its values must be the
#'   numeric codes used in the pedigree; a factor is read by its labels, not by
#'   its level codes}
#'   
#'   Optional common components are:
#'   
#'   \itemize{ \item \code{var.ini} the initial value of the variance
#'   component(s): a positive number for \code{add_animal}, and a
#'   \eqn{2 \times 2}{2 x 2} positive-definite matrix for \code{competition},
#'   for the direct and the competition effect in that order. With several
#'   traits, it is a matrix with one row and column for each trait, or for
#'   each effect and trait (see 'Different random effects by trait'). If it
#'   is missing, the default initial variance is used (see
#'   \code{\link{breedR.getOption}}): unless that option is changed, half the
#'   variance of the response for each effect, with a correlation of 0.1
#'   between the direct and the competition effect.}
#'   
#'   Finally, for model \code{competition} there are further mandatory and 
#'   optional elements:
#'   
#'   \itemize{ \item mandatory elements \itemize{ \item \code{coord} a matrix, 
#'   list or data.frame with two columns for the rows and columns of the 
#'   observations, respectively. This element is necessary even if duplicated in
#'   a \code{spatial} component. Coordinates are numbers: a factor is read by
#'   its labels, and a factor label or character value that is not a number is
#'   refused. Each position holds one individual: records of different
#'   individuals at the same position are refused, while an individual may
#'   have several records (e.g. repeated measures) at its own position. A
#'   record with a phenotype (in a multi-trait model, any trait observed)
#'   needs both coordinates. A record without a
#'   phenotype has both coordinates or neither: with neither, as the founders
#'   that \code{breedR.sample.phenotype()} returns, it has no position, so it
#'   has no neighbours and is nobody's neighbour. }
#'
#'   \item optional elements \itemize{ \item \code{competition_decay} a
#'   positive number, \eqn{1} by default. The intensity of competition is
#'   weighted by the distance according to \eqn{1/d^\alpha}. This element
#'   specifies the exponent \eqn{\alpha} to be used. Typically \eqn{1} or
#'   \eqn{2}. \item \code{pec} Permanent Environmental
#'   Competition effect. If present, this must be a named list with elements 
#'   \code{present} which is either \code{TRUE} or \code{FALSE} and (optionally) 
#'   \code{var.ini} specifying the initial variance for this effect. } }
#'   
#'   The Permanent Environmental Competition (\code{pec}) effect is actually 
#'   non-genetic in nature. However, it was included as an option to the 
#'   (genetic) competition effect as it is usually used in conjunction with it. 
#'   
#'   The competition model follows Cappa and Cantet (2008). The phenotype of an
#'   individual receives the competition effects of its nearest neighbours (up
#'   to eight, in the same row, in the same column or diagonally), each
#'   multiplied by an intensity of competition. The intensities are
#'   proportional to \eqn{1/d^\alpha} and scaled so that their squares add up
#'   to one for each individual, whatever its number of neighbours. With
#'   \code{competition_decay = 1} and the same spacing between rows and between
#'   columns, they are the intensities of competition of that paper. The
#'   \code{pec} effect is the permanent environmental effect of that model: an
#'   independent effect for each observation, which reaches the neighbours
#'   with the same intensities.
#'   }
#'   
#'   
#'   \subsection{Spatial effects}{ The available models for the spatial effect 
#'   are \code{splines} and \code{AR1}. \code{splines} uses a  two-dimensional 
#'   tensor product of B-splines to represent the smooth spatially structured 
#'   effect (Cappa and Cantet, 2007). \code{AR1} uses a kronecker product of 
#'   autoregressive models for the rows and columns (Dutkowski et al., 2002).
#'   
#'   In both cases, the minimum necessary components in the list are \itemize{ 
#'   \item \code{model} a string, either \code{splines} or \code{AR} \item 
#'   \code{coord} a matrix, list or data.frame with two columns for the rows and
#'   columns respectively. Coordinates are numbers: a factor is read by its
#'   labels, and a factor label or character value that is not a number is
#'   refused. }
#'   
#'   Optional common components are \itemize{ \item \code{var.ini} a positive 
#'   initial value for the variance component }
#'   
#'   Finally, optional model-dependent components are \itemize{ \item For model 
#'   \code{splines} \itemize{ \item \code{n.knots} a vector of two integers with
#'   the number of \emph{internal} knots for the rows and columns of the spline 
#'   design } \item For model \code{AR} \itemize{ \item \code{rho} a vector of 
#'   two numbers strictly between -1 and 1 with the autoregressive parameters 
#'   for the rows and columns respectively. Alternatively, a matrix or 
#'   data.frame with two columns where every row contain a combination of 
#'   autoregressive parameters to be tried. } \item For model \code{blocks}
#'   \itemize{ \item \code{id} the name of a variable in \code{data}, or a
#'   vector with one value per observation, giving the block of each
#'   observation. Its values may be numbers, which need not be whole,
#'   character labels or a factor. Each distinct value is one block and a value
#'   is never cut to a whole number; an observation whose \code{id} is
#'   \code{NA} is in no block. For a variable in \code{data}, a \code{NaN} code
#'   is missing as well, infinite codes are refused with an error, and unused
#'   levels of a factor are dropped. } }
#'   
#'   The \emph{internal} knots cover the region with observations at regular 
#'   intervals (in each dimension). For the splines design, three additional 
#'   knots are automatically added before the first internal knot, and other 
#'   tree after the last one, in each dimension. As a result, if \code{n.knots =
#'   c(n1, n2)}, then the final number of parameters of the splines model is 
#'   \eqn{(n1 + 2)(n2 + 2)}.
#'   
#'   If \code{n.knots} is omitted, a sensible number of knots for each dimension
#'   is computed based on the number of observations in the experiment. See the 
#'   internal function \code{\link{determine.n.knots}}. This is the default 
#'   function that computes the default number of knots, but you can provide an 
#'   alternative default function through \code{\link{breedR.setOption}}.
#'   
#'   Due to limitations of the REML backend, we can only fit models with 
#'   \emph{fixed} autoregressive parameters. \code{remlf90()} will fit as many 
#'   models as rows in \code{rho}, and return the results of the most likely. It
#'   will also return the list of log-likelihoods for each tried combination of 
#'   autoregressive parameters, in the component \code{rho} of the
#'   \code{remlf90} object. This is useful for visualization, and further
#'   refinement of the search for appropriate parameters.
#'   
#'   If any of the values in either column of \code{rho} is \code{NA}, then a 
#'   default set of values for the corresponding dimension will be set. See 
#'   \code{breedR.getOption('ar.eval')}, for the current defaults. You can set 
#'   your own defaults with \code{\link{breedR.setOption}}. Each will be 
#'   combined with every other value in the other column.
#'   
#'   Omitting the specification of \code{rho} is equivalent to \code{rho = c(NA,
#'   NA)}. }
#'   
#'   \subsection{Intercept}{ An intercept is automatically introduced in the 
#'   model provided the user doesn't explicitly prevents it by using \code{0} or
#'   \code{-1} in the \code{fixed} formula (as conventional in \code{R}), 
#'   \emph{and} there are no other categorical covariates in \code{fixed}. The 
#'   latter condition is actually a limitation of (ai)remlf90 backends, which 
#'   would in any case return an estimate for each level of the categorical 
#'   covariates while returning 0 for the intercept. It does not allow 
#'   alternative parameterizations. Character columns count as categorical
#'   covariates, as factors do, and so do columns of any other class that is
#'   neither numeric nor logical, such as \code{Date}: all of them are fitted
#'   as factors.
#'
#'   The log-likelihood that the backend reports, which \code{logLik()}
#'   returns and from which AIC and BIC are computed, depends on the redundant
#'   equations among the fixed effects, such as those of two factors in
#'   \code{fixed}, which are both coded with all their levels. The
#'   log-likelihood, AIC and BIC are therefore comparable only between models
#'   with the same fixed effects. }
#'   
#'   
#'   \subsection{Initial variances}{ Initial variance components can also be 
#'   specified through an additional argument \code{var.ini}. You can either use
#'   default initial values for the variance components (see 
#'   \code{?breedR.options}) or specify custom values for \emph{each} and 
#'   \emph{all} variance components in the model. In this case, \code{var.ini} 
#'   must be a named list with one element for each term in \code{random},
#'   named after the term, and one for the residual variance, named
#'   \code{residuals}, or \code{Residual} as \code{summary()} prints it. A name
#'   can be shortened to any start that identifies a single component
#'   (\code{bl} for \code{block}, \code{resid} for \code{residuals}); case
#'   matters, except in the name of the residual when it is not also the start
#'   of a term or of a \code{generic} component. The order of the elements
#'   does not matter, and a component cannot be given twice. In a model with no
#'   terms in \code{random}, a list of one unnamed element is the residual
#'   variance. Furthermore if there are \code{genetic} or
#'   \code{spatial} effects, they must as well include a numeric element 
#'   \code{var.ini} with the initial variance component specification for the 
#'   corresponding effect. Each matrix must be positive definite: one whose
#'   correlation matrix has a smallest eigenvalue of 1e-12 or less, such as a
#'   singular one, is refused. By default, the residual covariance between two
#'   traits that no record observes together (e.g. sites in a site-as-trait
#'   model) starts, and stays, at zero, since it cannot be estimated. A value
#'   for such a covariance given in \code{var.ini}, or set by a custom
#'   \code{default.initial.variance} function (see \code{?breedR.option}),
#'   is kept as given. The backend holds the covariance at zero all the same.
#'   Unless the value is 0, the backend counts the covariance as a parameter
#'   in its AIC, and so in \code{AIC()}, \code{BIC()}, \code{extractAIC()}
#'   and the \code{df} of \code{logLik()}, and \code{remlf90()} warns,
#'   naming the pairs of traits. Give it the value 0 to leave it out.
#'   Likewise, by default, the covariance of two traits in a term of
#'   \code{random} none of whose levels has records of both traits (e.g. a
#'   block nested in the sites of a site-as-trait model) starts at zero, and
#'   the backend holds it there: the likelihood does not depend on it, so any
#'   estimate of it would be arbitrary. A level has records of a trait if a
#'   record with that level has a value of the trait that is not missing; a
#'   record whose value of the term is missing has no level. A value for such a
#'   covariance given in \code{var.ini}, or set by a custom
#'   \code{default.initial.variance} function, is kept as given. Unless it is
#'   0, the backend estimates the covariance from no information and counts
#'   it as a parameter, and \code{remlf90()} warns, naming the term and the
#'   pairs of traits. Genetic, spatial and generic effects are not affected. }
#'   
#'   
#'   \subsection{Inference method}{ AI-REML is usually faster than EM-REML, and 
#'   it provides more results. Namely, standard errors of the variance 
#'   components estimates, and covariances as well. On the other hand, is less 
#'   robust than EM-REML and it usually gives extreme results when used with the
#'   splines spatial model (as in \code{spatial = list(model ='splines', ...)}).
#'   
#'   Even when an effect accounts for no variance at all, EM-REML will always 
#'   estimate a positive variance which will be determined by the starting 
#'   value. If AI-REML does not converge but EM-REML does with the same dataset 
#'   and model, re-run EM-REML with a small starting value for the effect. If 
#'   the estimate does not change, it is likely that there is no variance.
#'
#'   Two kinds of AI-REML fit return values that are not REML estimates, and
#'   \code{remlf90()} warns of both, keeping the values as the backend printed
#'   them. A residual variance (of any trait) or an inverse AI matrix of
#'   exactly 0 makes the fit void: its variance components, their standard
#'   errors and the functions of them are not estimates, and its solutions and
#'   likelihood may not be either. It happens when the model cannot separate
#'   the residual from a random effect, for instance an animal model of
#'   unrelated individuals. A run that ends with the AI matrix bent in its
#'   last round (BLUPF90+ prints \code{Corrections made} for it) was moving a
#'   variance towards 0 or, with several traits or with the direct and
#'   competition effects of a \code{competition} model, a (co)variance matrix
#'   to a bound of its parameter space (a variance at 0, or a correlation at 1
#'   or -1). The warning names that component: read it as on the bound, and its
#'   standard errors and those of the functions of it as meaningless. A fit
#'   stopped at its iteration cap is reported as such instead (see
#'   \code{cont}), and of an AR \code{rho} grid only the fit returned warns.
#'
#'   Some limits of BLUPF90+ do not follow the units of the response.
#'   \code{remlf90()} scales them for a trait with a variance over 1e5 (such as a
#'   yield in kg/ha), with the options \code{tol} and \code{set_eig}, and under
#'   AI-REML also for one with a variance below 0.01, with these and
#'   \code{conv_crit}. An option given in \code{progsf90.options} is left as it is.
#'
#'   It passes none of them, and warns, for a variance over 1e7 and, under AI-REML,
#'   for one below 1e-7 or for a trait outside 0.01 to 1e5 beside one whose
#'   variance is more than 100 times larger or smaller. It also warns after an
#'   AI-REML fit of several traits when it ended near a bound (see above) or at its
#'   limit of rounds with a trait of variance below 0.01, and when its largest
#'   variance component is more than 2e7 times the smallest residual variance, as
#'   when the fixed effects explain most of the variance of a small trait. The
#'   warnings give what to multiply each trait by.
#'
#'   A fit can still be wrong with no warning when the variance components of a
#'   trait are thousands of times smaller than its variance, or when traits with
#'   variances between 0.01 and 1e5 differ by a factor of 1000 or more. Two traits
#'   with variances of about 0.01 to 1 can be fitted wrong when the AI-REML run ends
#'   near a bound, with the warning of the bound only. Refit them with variances of 3
#'   to 300, and put the variances of the two fits on one scale. If these differ, use
#'   the refit; the -2logL of fits in different units cannot be compared.
#'
#'   A covariate in small units beside a response of large variance can be dropped
#'   (a coefficient of 0) without a warning. Rescaling the covariate avoids it. }
#'   
#'   \subsection{Heterogeneous residual variances}{
#'   BLUPF90+ supports heterogeneous residual variances modeled as a
#'   log-linear function of covariates: var(e) = exp(a0 + a1*X1 + a2*X2).
#'   Use the \code{\link{hetres_options}} helper to generate the correct
#'   option strings. For example, to model residual variance as a function
#'   of spatial coordinates x (col 4) and y (col 5):
#'   \code{progsf90.options = hetres_options(covariate_cols = c(4, 5),
#'   initial = c(log(10), 0.01, 0.01))}.
#'   The estimated coefficients are returned in the \code{hetres} element of
#'   the fit, which then has no \code{Residual} row in \code{var} (see Value).
#'   The default heritability is not requested for such a fit, because
#'   BLUPF90+ does not support it with heterogeneous residuals. BLUPF90+ fits
#'   these models by AI-REML only (\code{method = 'ai'}, the default).
#'   Class-based heterogeneous residual variances (a variance per level of a
#'   factor) are refused: BLUPF90+ does not estimate them by REML and would
#'   fit a homoscedastic model instead. Use \code{\link{gibbsf90}} for those.
#'   See \code{\link{hetres_options}} for details.}
#'
#'   \subsection{Remote computing}{ If \code{breedR.bin = 'remote'}, the REML 
#'   program will be run remotely and the results will be automatically 
#'   transferred back automatically. While if \code{breedR.bin = 'submit'} the 
#'   job will be submitted to the server, and the job-id and other relevant 
#'   information about the model will be returned instantly. The returned object
#'   can be used to retrieve the results or check the status of the job. Several
#'   jobs can be submitted in parallel. See \code{?remote} to learn how to
#'   configure breedR for remote computing, and how to manage submitted jobs.}
#'
#'   \subsection{Following and resuming a long fit}{ A REML fit returns
#'   everything or nothing: on a large model it can run for days, and a crash
#'   at the last round leaves no partial result and nothing to restart from.
#'   \code{progress_file} and \code{cont} address both halves of that.
#'
#'   The backend prints the current value of every variance parameter at
#'   \emph{every} round: the genetic (co)variance matrices, and the residual
#'   (co)variance matrix or, for a fit with heterogeneous residual variances,
#'   the coefficients of log(var(e)). A streamed log is therefore a per-round
#'   checkpoint, and resuming reads the last usable round back as initial
#'   values. It is a restart from those values, not a replay: (co)variances
#'   are printed to about five significant figures and the backend's
#'   convergence history starts afresh, so a fit resumed from round k takes
#'   about as many rounds as the uninterrupted fit had left.
#'   The recovered components are distributed to the right places
#'   automatically, so unlike \code{\link{reml_checkpoint}} there is nothing to
#'   assemble by hand.
#'
#'   Because \code{remlf90} blocks while the backend runs, watching a fit in
#'   progress means reading its log from a \emph{second} R session, with
#'   \code{tail -F} or \code{\link{reml_checkpoint}}. Note \code{-F} rather than
#'   \code{-f}: \code{cont = TRUE} renames the previous log with a timestamp
#'   before starting, so a follower attached by name would otherwise be left on
#'   the old file. Those backups are never cleaned up.
#'
#'   Interrupting a streamed fit stops the backend as well, immediately, and
#'   leaves the session able to fit again — the REML phase is run under
#'   \pkg{processx} so that it can be killed without waiting for it to finish.
#'   Note the fit really does stop: its log ends where the interrupt fell, and
#'   there is no result to collect. Resume from that log with \code{cont}. Under
#'   \code{genomic}, this covers the REML phase only; PREGSF90 pre-processing
#'   runs before it and is not interruptible in the same way.
#'
#'   Resuming uses the last \emph{usable} round, normally the last one printed
#'   but sometimes earlier, for three reasons. A block running to the end of the
#'   file is refused, because a log truncated by a crash ends mid-line and a
#'   number cut inside its exponent parses cleanly while being wrong by orders
#'   of magnitude. A round whose matrices are not positive definite is skipped
#'   in favour of an earlier one. And a run may not print every block in its
#'   final round — REMLF90 under EM omits the last \code{G} — in which case the
#'   round before it is used. The round actually used is reported and stored in
#'   \code{res$reml$resumed_from}.
#'
#'   The most valuable case is not a crash but a fit that exhausted its
#'   iterations (\code{OPTION maxrounds}, or BLUPF90+'s default of 10000
#'   rounds): that returns \code{NA} variance components, standard errors,
#'   \code{funvars} and \code{hetres} with a warning, keeping the fixed effects
#'   and BLUPs of its last round, while the log holds every round intact, so
#'   \code{cont = TRUE} picks up exactly where an otherwise useless result
#'   object left off.
#'
#'   One case cannot be told apart from this: a heterogeneous-residual fit that
#'   stops by another of the backend's stopping rules exactly on an explicit
#'   \code{OPTION maxrounds} round, with its convergence value still at or
#'   above the criterion, leaves a log of the same shape as a capped fit and
#'   is treated as one. Refit it with a larger \code{maxrounds}, or none; the
#'   backend's own rule then stops it before the cap, and the fit parses as
#'   converged. Alternatively, resume it with \code{cont = TRUE} and a larger
#'   \code{maxrounds}, or none.
#'
#'   Both arguments are for local fits. They are rejected for
#'   \code{breedR.bin = 'remote'} or \code{'submit'}, and for an AR \code{rho}
#'   grid search, which fits one model per \code{rho}. With \code{genomic},
#'   they cover the REML phase only: PREGSF90 runs first and is not streamed,
#'   nor is it skipped when resuming.}
#'
#' @return An object of class 'remlf90' that can be further questioned by
#'   \code{\link{fixef}}, \code{\link{ranef}}, \code{\link{fitted}}, etc.
#'   See \code{\link{extractors}} for the list of these functions and what
#'   each of them returns.
#'
#'   Printing it shows a description of the model, the formula, the data, the
#'   fit measures, the parameters of the spatial component and the variance
#'   components; \code{summary()} gives the rest.
#'
#'   Among its components, \code{funvars} holds the functions of (co)variances
#'   requested through \code{OPTION se_covar_function} (see
#'   \code{\link{var_functions}}), and is a matrix with one column per requested
#'   function and three rows:
#'
#'   \describe{
#'   \item{\code{mean}}{the plug-in value of the function evaluated at the REML
#'   solution. This is the estimate, and is consistent with the variance
#'   components reported in the same object.}
#'   \item{\code{sample mean}}{the mean of the draws AIREMLF90 takes from the
#'   asymptotic distribution of the variance components, evaluating the function
#'   at each draw.}
#'   \item{\code{sample sd}}{the standard deviation of those draws, used as the
#'   standard error of the estimate.}
#'   }
#'
#'   \code{summary()} prints all three. The draws are normal and are not kept
#'   inside the parameter space: a variance can be drawn negative, or a
#'   covariance too large for its variances, and a heritability or a
#'   correlation can then leave its range. A draw at which the function is
#'   undefined, such as a correlation when one of the two variances is
#'   negative, counts as 0 in the sample mean and the sample sd.
#'   A gap between the first two comes from the non-linearity of the function
#'   and from the draws at which it is undefined, and means that the variance
#'   components are poorly determined.
#'   A value the backend reports as not finite (for instance a function whose
#'   denominator is zero at the estimate) is kept as \code{NaN}, \code{Inf} or
#'   \code{-Inf}; reading the fit then warns, naming the function, and
#'   \code{summary()} prints a note. In a fit stopped at its iteration cap all
#'   three rows are \code{NA} instead (see \code{cont}).
#'   When no variance functions are requested (e.g. \code{method = 'em'}, or a
#'   model with no genetic effect), \code{funvars} is an empty list.
#'
#'   A fit with heterogeneous residual variances (see
#'   \code{\link{hetres_options}}) has no \code{Residual} row in \code{var}.
#'   Instead, \code{hetres} holds the coefficients of log(var(e)) = a0 + a1*X1
#'   + ... as a matrix with columns \code{Estimate} and \code{S.E.}, the latter
#'   taken from the inverse AI matrix. Its rows are \code{a0}, \code{a1}, ...,
#'   suffixed with the trait name in multi-trait models (\code{a0.y1},
#'   \code{a0.y2}, \code{a1.y1}, ...). Other fits have no \code{hetres}
#'   element.
#'
#'   \code{weights} holds the argument \code{weights} when it is given, and
#'   is \code{NULL} otherwise.
#'
#'   \code{res$reml$version} is the program that made the fit and its version,
#'   as the banner of the backend's output gives them (for instance
#'   \code{"BLUPF90+ ver. 2.73"}), or \code{NA} if the output has no banner.
#'
#'   \code{res$reml$dir} is the working directory of this particular fit, a
#'   fresh subdirectory of \code{tempdir()} holding its parameter file, data,
#'   structure files and solutions. Every fit gets its own, so a later fit in
#'   the same session cannot overwrite these; pass it to anything that needs to
#'   read them, such as \code{\link{postgsf90}}.
#'
#'   All of them are removed when the session ends, but a session that fits many
#'   models keeps one directory per fit until then. Use
#'   \code{\link{clean_workdir}} to reclaim one you are finished with. Genomic
#'   input files are not the reason to: they are staged once per session and
#'   linked into each fit, so fitting repeatedly against a large genotype file
#'   does not copy it repeatedly.
#'
#'   When \code{progress_file} is given, \code{res$reml$progress_file} records
#'   the path used; when \code{cont = TRUE}, \code{res$reml$resumed_from}
#'   records the round the initial variances were taken from.
#' @seealso \code{\link{reml_checkpoint}} to read the variance components of a
#'   log, including one still being written.
#'
#'   \code{\link[pedigreemm]{pedigree}}
#' @references progsf90 wiki page: \url{http://nce.ads.uga.edu/wiki/doku.php}
#'   
#'   E. P. Cappa and R. J. C. Cantet (2007). Bayesian estimation of a surface to
#'   account for a spatial trend using penalized splines in an individual-tree 
#'   mixed model. \href{http://dx.doi.org/10.1139/x07-116}{\emph{Canadian 
#'   Journal of Forest Research} \strong{37}(12):2677-2688}.
#'   
#'   E. P. Cappa and R. J. C. Cantet (2008). Direct and competition additive
#'   effects in tree breeding: Bayesian estimation from an individual tree mixed
#'   model. \href{https://doi.org/10.1515/sg-2008-0008}{\emph{Silvae Genetica}
#'   \strong{57}(2):45-56}.
#'   
#'   G. W. Dutkowski, J. Costa e Silva, A. R. Gilmour, G. A. López (2002). 
#'   Spatial analysis methods for forest genetic trials. 
#'   \href{http://dx.doi.org/10.1139/x02-111}{\emph{Canadian Journal of Forest 
#'   Research} \strong{32}(12):2201-2214}.
#'   
#'   W. M. Muir (2005). Incorporation of competitive effects in forest tree or
#'   animal breeding programs.
#'   \href{https://doi.org/10.1534/genetics.104.035956}{\emph{Genetics}
#'   \strong{170}(3):1247-1259}.
#'   
#' @examples
#' \dontrun{
#' ## These examples fit models with the BLUPF90+ backend, which is
#' ## downloaded at install time and unavailable during R CMD check.
#' ## Linear model
#' n <- 1e3
#' dat <- transform(data.frame(x = runif(n)),
#'                  y = 1 + 2*x + rnorm(n, sd = sqrt(3)))
#' res.lm <- remlf90(fixed = y ~ x, data = dat)
#' summary(res.lm)
#' 
#' ## Linear Mixed model
#' f3 = factor(sample(letters[1:3], n, replace = TRUE))
#' dat <- transform(dat,
#'                  f3 = f3,
#'                  y = y + (-1:1)[f3])
#' res.lmm <- remlf90(fixed  = y ~ x,
#'                    random = ~ f3,
#'                    data   = dat)
#' 
#' ## The group effect applies only to the first response
#' dat$y2 <- 2 + rnorm(n)
#' res.traits <- remlf90(cbind(y, y2) ~ x, random = ~ f3, data = dat,
#'                       traits = list(f3 = "y"))
#' ranef(res.traits)$f3             # y2 estimates are NA
#' fitted(res.traits)[, "y2"]       # fixed effects still contribute
#'
#' ## Following a long fit, and picking it up again
#' ## While this runs, `tail -F run.log` in a shell, or from a second R
#' ## session: reml_checkpoint("run.log")
#' res.slow <- remlf90(fixed  = y ~ x,
#'                     random = ~ f3,
#'                     data   = dat,
#'                     progress_file = "run.log")
#'
#' ## Had it crashed, or exhausted its iterations, resume from that log:
#' res.again <- remlf90(fixed  = y ~ x,
#'                      random = ~ f3,
#'                      data   = dat,
#'                      progress_file = "run.log",
#'                      cont   = TRUE)
#' res.again$reml$resumed_from
#'
#' ## Generic model (used to manually fit the previous model)
#' inc.mat <- model.matrix(~ 0 + f3, dat)
#' cov.mat <- diag(3)
#' res.lmm2 <- remlf90(fixed  = y ~ x,
#'                     generic = list(f3 = list(inc.mat,
#'                                              cov.mat)),
#'                     data   = dat)
#' all.equal(res.lmm, res.lmm2, check.attributes = FALSE)  # TRUE
#'                
#' ## Animal model
#' ped <- build_pedigree(c('self', 'dad', 'mum'),
#'                       data = as.data.frame(m1))
#' res.am <- remlf90(fixed   = phe_X ~ sex,
#'                   genetic = list(model    = 'add_animal',
#'                                  pedigree = ped,
#'                                  id       = 'self'),
#'                   data    = as.data.frame(m1))
#' }
#'
#' \dontrun{
#' ## Same model with specification of initial variances
#' res.am <- remlf90(fixed   = phe_X ~ sex,
#'                   genetic = list(model    = 'add_animal',
#'                                  pedigree = ped,
#'                                  id       = 'self',
#'                                  var.ini  = 1),
#'                   data    = as.data.frame(m1),
#'                   var.ini = list(resid = 1))
#'  
#' ## Animal-spatial models
#' gen.globulus <- list(model    = 'add_animal',
#'                      pedigree = globulus[, 1:3],
#'                      id       = 'self')
#' res.bm <- remlf90(fixed   = phe_X ~ gg,
#'                   genetic = gen.globulus,
#'                   spatial = list(model = 'blocks', 
#'                                  coord = globulus[, c('x','y')],
#'                                  id    = 'bl'),
#'                   data    = globulus)
#'                   
#' res.am <- remlf90(fixed   = phe_X ~ gg,
#'                   genetic = gen.globulus,
#'                   spatial = list(model = 'AR', 
#'                                  coord = globulus[, c('x','y')],
#'                                  rho   = c(.85, .8)),
#'                   data    = globulus)
#' 
#' res.sm <- remlf90(fixed   = phe_X ~ gg,
#'                   genetic = gen.globulus,
#'                   spatial = list(model = 'splines', 
#'                                  coord = globulus[, c('x','y')],
#'                                  n.knots = c(5, 5)),
#'                   data    = globulus,
#'                   method  = 'em')   # Necessary for splines models!!!
#' 
#' 
#' ## Competition models
#' 
#' # This may take some minutes...
#' # and need to be fitted with 'em'
#' res.cm <- remlf90(fixed   = phe_X ~ 1,
#'                  genetic = list(model = 'competition',
#'                                 pedigree = globulus[, 1:3],
#'                                 id = 'self',
#'                                 coord = globulus[, c('x','y')],
#'                                 competition_decay = 1,
#'                                 pec = list(present = TRUE)),
#'                  method = 'em',
#'                  data = globulus)
#' }
#' 
#' @export
#' @importFrom stats terms model.response logLik runif
remlf90 <- function(fixed,
                    random = NULL,
                    genetic = NULL,
                    spatial = NULL,
                    generic = NULL,
                    genomic = NULL,
                    data,
                    var.ini = NULL,
                    method = c('ai', 'em'),
                    breedR.bin = breedR.getOption("breedR.bin"),
                    progsf90.options = NULL,
                    weights = NULL,
                    parallel = FALSE,
                    progress_file = NULL,
                    cont = FALSE,
                    debug = FALSE,
                    traits = NULL) {
  
  ## Assumptions:
  ## Only 1 pedigree
  ## Solution file header: trait effect level solution
  ## No intercept
  ## (not generalized) Linear Mixed Model

  ## TODO: 
  # Allow for multiple responses
  # Allow for generalized mixed models


  ###  Call
  mc <- mcout <- match.call()

  # Builds model frame by joining the fixed and random terms
  # and translating the intercept (if appropriate) to a fake covariate
  # Add an additional 'term.types' attribute within 'terms'
  # indicating whether the term is 'fixed' or 'random'
  # progsf90 does not allow for custom model parameterizations
  # and they don't use intercepts
  mf <- build.mf(mc)
  mt <- attr(mf, 'terms')
  
  ### Checks
  if ( missing(fixed) | missing(data) ) { 
    stop("Usage: remlf90(fixed, data, ...); see ?remlf90\n")
  }
  if ( !inherits(fixed, "formula") ) { 
    stop("'fixed' should be a formula\n") 
  }
  if ( !inherits(data, "data.frame") ) { 
    stop("'data' should be a data.frame\n") 
  }
  if ( attr(terms(fixed), 'response') != 1L ) {
    stop("There is no response in the 'fixed' argument\n")
  }
  if ( !is.null(random) ) {
    check.random = TRUE
    if ( !inherits(random, "formula") )
      check.random = FALSE
    else if( attr(terms(random), 'response') != 0L )
      check.random = FALSE
    if( !check.random )
      stop("random should be a response-less formula\n")
  }
  ## Checked before the binaries so that these guards are reachable without
  ## the backend installed.
  progress_file <- check_progress_args(progress_file, cont, breedR.bin, debug)
  refuse_hetres_int(progsf90.options)

  ### Parse arguments
  method <- tolower(method)
  method <- match.arg(method)
  

  ### Number of traits
  # ntraits <- ncol(as.matrix(model.response(mf)))
  
  ### Response matrix (ntraits = ncols)
  responsem <- as.matrix(model.response(mf))
  ## NA for the responses that the user coded as missing, for the checks and
  ## the default initial variances below (#332). mf keeps them as given.
  user_code <- user_missing_code(progsf90.options)
  if (!is.null(user_code) && !is.na(user_code))
    responsem <- na_if_coded(responsem, user_code)
  trait_masks <- check_effect_traits(traits, responsem)
  
  ## Genetic specification
  if (!is.null(genetic)) {
    ## TODO: Ideally, I should pass the model frame only, containing the
    ## necessary variables (also for special effects and response)
    genetic <- do.call('check_genetic',
                       c(genetic, list(data = data, 
                                       response = responsem,
                                       trait.active = trait_masks[['genetic']],
                                       pec.trait.active = trait_masks[['pec']],
                                       from_checkpoint = cont)))
  }
  
  
  ## Spatial specification
  spatial_arg <- spatial
  if (!is.null(spatial)) {
    ## TODO: Ideally, I should pass the model frame only, containing the
    ## necessary variables (also for special effects and response)
    spatial <- do.call('check_spatial', 
                       c(spatial, list(data = data,
                                       response = responsem,
                                       trait.active = trait_masks[['spatial']],
                                       from_checkpoint = cont)))
  }

  ## An AR model with rho unspecified, or given as a grid, is fitted once per
  ## rho and the most likely fit returned (below). These refusals need the
  ## grid check_spatial() resolved, but not the binaries.
  if (!is.null(spatial) && spatial$model == 'AR' &&
      !is.null(nrow(spatial$rho))) {

    ## A grid is N fits, not one: a single log would be overwritten once
    ## per rho, and a single checkpoint would seed every rho alike. Keyed
    ## on the grid rather than on `parallel`, which is inert outside a grid.
    if (!is.null(progress_file) || isTRUE(cont))
      stop("'progress_file' and 'cont' are not supported for an AR rho ",
           "grid search, which fits one model per rho.\n",
           " Fix rho to a single pair and re-run.", call. = FALSE)

    ## A grid ranks its rhos by likelihood, and a submitted fit returns a
    ## job id rather than a likelihood, so there is nothing here to rank.
    ## The parallel path also builds the binary's path out of breedR.bin,
    ## which is the literal string "submit" in this case. Neither failure
    ## names its cause, so refuse the combination while it can still be
    ## explained.
    if (tolower(breedR.bin) %in% c("remote", "submit"))
      stop("An AR rho grid search requires a local fit; it is not ",
           "available with breedR.bin = '", breedR.bin, "'.\n",
           " Fix rho to a single pair and re-run.", call. = FALSE)
  }

  ## Validate the complete model before an AR grid can catch per-fit errors.
  ## Generic specification
  if (!is.null(generic)) {
    generic <- check_generic(generic, response = responsem, traits = trait_masks,
                             from_checkpoint = cont)
  }

  ## A term or a generic element named as another effect of the model (#204)
  refuse_effect_name_clashes(mf, genetic, spatial, generic)

  ## Genomic specification
  if (!is.null(genomic)) {
    if (is.null(genetic))
      stop("'genomic' requires a 'genetic' component (e.g. add_animal model).",
           call. = FALSE)
    genomic <- check_genomic(genomic)
    ## postgsf90(), the only use of save_ginverse, cannot read the text
    ## G-inverse that saveAscii makes preGSf90 write (#269)
    if (isTRUE(genomic$saveAscii) && isTRUE(genomic$save_ginverse))
      stop("'genomic$saveAscii' cannot be combined with 'save_ginverse': ",
           "postGSf90 reads the G-inverse in binary only.", call. = FALSE)
    if (!is.null(trait_masks[['genetic']]) && any(!trait_masks[['genetic']]))
      stop("Trait restrictions on 'genetic' are not supported with 'genomic'.",
           call. = FALSE)
  }

  ## Initial variances specification
  ## We check even the NULL case, where the function returns the
  ## default initial variances for all random effects + residuals
  trait_masks <- check_trait_groups(trait_masks, mf, genetic, spatial, generic)
  var.ini <- check_var.ini(var.ini, random, responsem, traits = trait_masks,
                           from_checkpoint = cont, mf = mf,
                           generic.names = names(generic))
  ## Not when resuming, whose residual is the previous run's, nor under
  ## heterogeneous residual variances, where the backend does not count the
  ## residual covariances
  if (!isTRUE(cont) && !any(grepl('^\\s*hetres_pos\\b', progsf90.options)))
    warn_unestimable_residual(var.ini$residuals, responsem)
  if (!isTRUE(cont)) warn_unestimable_covariance(var.ini, mf, responsem)
  response_var <- response_variances(responsem)
  scale_warned <- warn_response_scale(response_var, method)

  ## Whether the initial variances for each component are defaults
  has_var.ini <-
    function(x) {
      if (eval(call('is.null', as.symbol(x)))) return(NA)
      else eval(call('attr', as.symbol(x), 'var.ini.default'))
    }
  var.ini.checks <- vapply(c('genetic', 'spatial', 'generic', 'var.ini'),
                           has_var.ini,
                           TRUE)

  ## Either all initial variances specified, or no specification at all
  if (any(var.ini.checks, na.rm = TRUE) && any(!var.ini.checks, na.rm = TRUE))
    stop(paste('Some initial variances missing.\n',
               'Please specify either all or none.'))

  ## Resuming supplies every initial variance, so an explicit specification
  ## would be silently discarded. Say so instead of quietly ignoring it.
  if (isTRUE(cont) && any(!var.ini.checks, na.rm = TRUE))
    stop("'cont = TRUE' takes the initial variances from ", progress_file,
         ".\n Drop the explicit var.ini specifications, or set cont = FALSE.",
         call. = FALSE)

  ## The same holds for the initial coefficients of heterogeneous residual
  ## variances.
  if (isTRUE(cont) && any(grepl('^\\s*hetres_pol\\b', progsf90.options)))
    stop("'cont = TRUE' takes the initial hetres coefficients from ",
         progress_file, ".\n Drop 'initial' from hetres_options(), or set ",
         "cont = FALSE.", call. = FALSE)

  ## After every argument check above, so that they are reachable without the
  ## backend installed.
  if (!check_progsf90(quiet = debug | !interactive())) {
    stop('Binary dependencies missing. See ?install_progsf90')
  }

  if (!is.null(spatial)) {
    if( spatial$model == 'AR' ) {

      if (!is.null(nrow(spatial$rho))) {
        ## grid case
        ## Each rho combination is independent — fit with tryCatch so one
        ## failure doesn't kill the entire search.

        n_rho <- nrow(spatial$rho)

        # Determine number of cores for parallel execution
        n_cores <- 1L
        if (!identical(parallel, FALSE)) {
          if (isTRUE(parallel)) {
            n_cores <- max(1L,
              parallel::detectCores(logical = FALSE) - 1L)
          } else if (is.numeric(parallel) && parallel >= 2) {
            n_cores <- as.integer(parallel)
          }
          n_cores <- min(n_cores, n_rho)
        }

        if (n_cores > 1L && requireNamespace("parallel", quietly = TRUE)) {
          ## Parallel grid search (works on all platforms including Windows).
          ##
          ## Strategy:
          ##   1. Run each rho through the full R pipeline sequentially
          ##      (including binary) — but copy the generated files to
          ##      separate directories before the next rho overwrites them
          ##   2. Run BLUPF90+ binaries in parallel via parLapply
          ##      (workers only call system2(), no R packages needed)
          ##   3. Extract log-likelihoods from parallel binary output
          ##   4. Full fit of winning rho for complete R result
          ##
          ## The sequential file generation (Step 1) is dominated by the
          ## binary execution time. However, Step 1 also produces the
          ## correct files. We skip Step 1's binary results and re-run
          ## only the binaries in parallel in Step 2.
          ##
          ## Optimization: run Step 1 with each rho to get the files,
          ## but actually we only need the PARAMETER files, not the
          ## solutions. So we use eval(mc) which runs the binary too.
          ## Net cost: 16 sequential binary runs + 16/n_cores parallel
          ## binary runs + 1 final. This is WORSE unless we can skip
          ## the binary in Step 1.
          ##
          ## Better optimization: since all rhos share the same data,
          ## pedigree, and fixed effects, run the first rho fully to get
          ## the base files, then for subsequent rhos only regenerate
          ## the precision matrix file (which is the only thing that
          ## changes with rho).
          message("AR grid search: ", n_rho, " combinations on ",
                  n_cores, " cores")

          caller_env <- parent.frame()
          blupf90_bin <- file.path(breedR.bin,
                                    progsf90_files(breedR.os.type()))

          # Run the first rho fully to establish the base model files
          mc_first <- mc
          mc_first <- ar_rho_call(mc_first, spatial_arg,
                                  as.numeric(spatial$rho[1, ]))
          mc_first$parallel <- FALSE
          first_result <- tryCatch(
            suppressMessages(eval_rho_fit(mc_first, envir = caller_env)),
            error = function(e) NULL)

          ## Guard on the path, not on the object. first_result is NULL under
          ## debug, which parses nothing, and NULL again when the first rho
          ## failed outright and the tryCatch above swallowed it. Either way
          ## list.files(NULL) is an error rather than an empty answer, so an
          ## unguarded read fails opaquely here.
          ##
          ## Submit is not among the cases: it records a directory like any
          ## other fit, and is refused before the grid starts.
          base_dir <- first_result$reml$dir
          if (is.null(base_dir))
            stop("The first rho of the grid produced no fit directory; ",
                 "cannot seed the grid search.", call. = FALSE)

          ## Copy this fit's files -- not the whole of tempdir(), which also
          ## holds every other package's leavings and, now, the other fits'.
          base_files <- list.files(base_dir, full.names = TRUE)
          base_files <- base_files[!file.info(base_files)$isdir]

          rho_dirs <- character(n_rho)
          rho_valid <- logical(n_rho)

          for (i in seq_len(n_rho)) {
            rd <- file.path(base_dir, paste0("rho_", i))
            dir.create(rd, showWarnings = FALSE, recursive = TRUE)
            rho_dirs[i] <- rd

            # Copy all base files
            file.copy(base_files, rd, overwrite = TRUE)

            # Now regenerate ONLY the AR precision matrix for this rho
            rho_i <- as.numeric(spatial$rho[i, ])
            tryCatch({
              ar_obj <- breedr_ar(
                coordinates = spatial$coordinates,
                rho = rho_i,
                autofill = spatial$autofill)
              # Overwrite the seed fit's precision matrix file. It is
              # "ar_spatial", not renderpf90.ar()'s "ar":
              # renderpf90.breedr_modelframe() suffixes the group name, and
              # the copied parameter file reads that name.
              sm <- as.triplet(vcov(ar_obj))
              utils::write.table(sm, file = file.path(rd, "ar_spatial"),
                row.names = FALSE, col.names = FALSE, na = "0")
              rho_valid[i] <- TRUE
            }, error = function(e) {
              rho_valid[i] <<- FALSE
            })
          }

          n_valid <- sum(rho_valid)
          if (n_valid == 0)
            stop("Could not generate files for any rho.", call. = FALSE)

          # Run BLUPF90+ binaries in parallel.
          # Workers only call system2() — no R packages needed.
          cl <- parallel::makeCluster(min(n_cores, n_valid))
          # Guarantee cluster cleanup even if parLapply fails
          on.exit(parallel::stopCluster(cl), add = TRUE)

          binary_results <- tryCatch(
            parallel::parLapply(
              cl, rho_dirs[rho_valid], function(rho_dir) {
                bin_name <- basename(blupf90_bin)
                bin_local <- file.path(rho_dir, bin_name)
                file.copy(blupf90_bin, bin_local, overwrite = TRUE)
                cwd <- setwd(rho_dir)
                on.exit({
                  setwd(cwd)
                  unlink(bin_local)
                })
                system2(file.path(".", bin_name), input = "parameters",
                        stdout = TRUE, stderr = TRUE)
              }),
            error = function(e) {
              warning("Parallel binary execution failed: ",
                      conditionMessage(e),
                      ". Falling back to sequential.", call. = FALSE)
              NULL
            }
          )

          parallel::stopCluster(cl)
          on.exit(NULL)  # remove the on.exit since we stopped manually

          # If parallel failed, fall back to sequential
          if (is.null(binary_results)) {
            caller_env <- parent.frame()
            eval.rho.fallback <- function(rho, mc, envir) {
              mc <- ar_rho_call(mc, spatial_arg, rho)
              mc$parallel <- FALSE
              tryCatch(suppressMessages(eval_rho_fit(mc, envir = envir)),
                       error = function(e) NULL)
            }
            ans.rho <- lapply(seq_len(n_rho), function(i) {
              eval.rho.fallback(as.numeric(spatial$rho[i, ]),
                                mc, envir = caller_env)
            })
            succeeded <- !vapply(ans.rho, is.null, logical(1))
            if (!any(succeeded))
              stop("All rho combinations failed.", call. = FALSE)
            loglik.rho <- transform(spatial$rho,
              loglik = suppressWarnings(vapply(ans.rho, function(x) {
                if (is.null(x)) NA_real_ else as.numeric(logLik(x))
              }, numeric(1))))
            rho.idx <- select_best_rho(loglik.rho$loglik)
            ans <- ans.rho[[rho.idx]]
            unlink(rho_dirs, recursive = TRUE)
            unlink(base_dir, recursive = TRUE)
            ## Each rho is a full fit with its own directory now, and only the
            ## winner's is ever read again.
            unlink(rho_fit_dirs(ans.rho, rho.idx), recursive = TRUE)
            ## the fits of the grid held their warnings of #211 and of #344
            warn_degenerate_remlf90(ans)
            if (!scale_warned)
              warn_fit_scale(ans$reml$output, response_var, method)
            ans$rho <- loglik.rho
            return(ans)
          }

          # Extract log-likelihoods from binary output, exactly as
          # parse_results() reads them for the sequential search (a -2logL
          # can be negative: issue #73).
          loglik_vals <- rep(NA_real_, n_rho)
          j <- 1
          for (i in seq_len(n_rho)) {
            if (!rho_valid[i]) next
            bout <- binary_results[[j]]; j <- j + 1
            if (!is.null(attr(bout, 'status'))) next
            loglik_vals[i] <- -parse_logl(bout)[1] / 2
          }

          ## Clean up temp directories, including the seed fit's own -- the
          ## winning rho is refitted from scratch below, so nothing here is
          ## referenced again, and a grid is N fits' worth of files to leave
          ## behind rather than one.
          unlink(rho_dirs, recursive = TRUE)
          unlink(base_dir, recursive = TRUE)

          loglik.rho <- transform(spatial$rho, loglik = loglik_vals)

          if (all(is.na(loglik_vals)))
            stop("All rho combinations failed during AR grid search. ",
                 "Try specifying rho manually.", call. = FALSE)

          # Full fit of winning rho for complete R result object
          rho.idx <- which.max(loglik.rho$loglik)
          mc_best <- mc
          mc_best <- ar_rho_call(mc_best, spatial_arg,
                                 as.numeric(spatial$rho[rho.idx, ]))
          mc_best$parallel <- FALSE
          ans <- suppressMessages(eval_rho_fit(mc_best, envir = caller_env))

        } else {
          ## Sequential grid search (default)
          eval.rho <- function(rho, mc, envir) {
            mc <- ar_rho_call(mc, spatial_arg, rho)
            tryCatch(
              suppressMessages(eval_rho_fit(mc, envir = envir)),
              error = function(e) {
                warning("rho = (", paste(round(rho, 4), collapse = ", "),
                        ") failed: ", conditionMessage(e), call. = FALSE)
                NULL
              }
            )
          }
          caller_env <- parent.frame()
          ans.rho <- lapply(seq_len(n_rho), function(i) {
            eval.rho(as.numeric(spatial$rho[i, ]), mc, envir = caller_env)
          })

          # Check that at least one combination succeeded
          succeeded <- !vapply(ans.rho, is.null, logical(1))
          if (!any(succeeded)) {
            stop("All rho combinations failed during AR grid search. ",
                 "Try specifying rho manually.", call. = FALSE)
          }

          loglik.rho <- transform(spatial$rho,
                                  loglik = suppressWarnings(
                                    vapply(ans.rho, function(x) {
                                      if (is.null(x)) NA_real_
                                      else as.numeric(logLik(x))
                                    }, numeric(1))
                                  ))
          rho.idx <- select_best_rho(loglik.rho$loglik)
          ans <- ans.rho[[rho.idx]]
          ## A grid is N fits, and each now keeps its own working directory.
          ## Only the winner's is ever referenced again, so drop the rest
          ## rather than leaving N-1 sets of model files for the session.
          unlink(rho_fit_dirs(ans.rho, rho.idx), recursive = TRUE)
        }

        ## The fits of the grid held their warnings of #211 and of #344: those of
        ## the fit returned only
        warn_degenerate_remlf90(ans)
        if (!scale_warned)
          warn_fit_scale(ans$reml$output, response_var, method)

        # Include estimation information
        ans$rho <- loglik.rho

        return(ans)
      }
    }
  }

  ## Issue a warning in the case of no specification
  if (all(var.ini.checks, na.rm = TRUE) && !isTRUE(cont)) {
    message(paste0('Using default initial variances given by ',
                  breedR.getOption('default.initial.variance'), '()\n',
                  'See ?breedR.getOption.\n'))
  }
  
  
  # Build a list of parameters and information for each effect
  effects <- build.effects(mf, genetic, spatial, generic, var.ini, traits = trait_masks)

  ## Resume from a previous run's log.
  ##
  ## Done here rather than on the arguments, because the initial variances of
  ## the genetic, spatial and generic components live inside their own lists
  ## and have already been consumed by check_genetic()/check_spatial()/
  ## check_generic() further up. Only after build.effects() are the components
  ## named the way the log keys them -- the very same vector that
  ## parse_results() will use to label the results.
  resumed_round <- NULL
  if (isTRUE(cont)) {
    hetres_spec <- hetres_checkpoint_spec(progsf90.options, responsem)
    ckpt <- reml_checkpoint_var.ini(progress_file, effects,
                                    ntraits = ncol(responsem),
                                    hetres = hetres_spec)
    resumed_round <- ckpt$round
    message('Resuming from round ', resumed_round, ' of ', progress_file)

    ## Assigning cov.ini directly bypasses effect_group(), where the variance
    ## is validated; reml_checkpoint_var.ini() has already run those checks.
    if (is.null(hetres_spec)) {
      for (nm in setdiff(names(ckpt$var), 'residuals'))
        effects[[nm]]$cov.ini <- ckpt$var[[nm]]
      var.ini$residuals <- ckpt$var[['residuals']]
    } else {
      ## By position, so that a random effect named 'hetres' is not taken
      ## for the coefficients, which come last.
      k <- length(ckpt$var)
      for (i in seq_len(k - 1L))
        effects[[names(ckpt$var)[i]]]$cov.ini <- ckpt$var[[i]]
      ## The residual keeps its placeholder: under hetres_pos BLUPF90+ models
      ## var(e) from the coefficients, and the residual in the parameter file
      ## changes neither the starting -2logL nor the estimates (in BLUPF90+
      ## 2.73 it can change the path of a multi-trait fit). The coefficients
      ## go to OPTION
      ## hetres_pol in the order the backend printed them, which is the order
      ## it reads them in, next to hetres_pos as hetres_options() puts them.
      progsf90.options <-
        append(progsf90.options,
               paste('hetres_pol', paste(ckpt$var[[k]], collapse = ' ')),
               after = grep('^\\s*hetres_pos\\b', progsf90.options)[1])
    }
  }

  # Generate progsf90 parameters
  # TODO: Memory efficiency. At this point there are three copies of the 
  # dataset. One in data, one in mf (only needed variables)
  # and yet one more in pf90. This is a potential problem with large datasets.
  ## Build genomic OPTION lines if genomic analysis requested
  genomic_opts <- if (!is.null(genomic)) build_genomic_options(genomic) else NULL

  # Build the progsf90 object.
  # BLUPF90+ uses OPTION keywords to select between AI-REML and EM-REML.
  # PREGSF90 and BLUPF90+ need different OPTION sets:
  # - PREGSF90 needs SNP_file, QC options, G matrix options
  # - BLUPF90+ needs sol se, method VCE, heritability, readGimA22i
  method_opts <- 'method VCE'
  if (method == 'em') method_opts <- c(method_opts, 'EM-REML')

  pf90 <- progsf90(mf,
                   weights = weights,
                   effects,
                   opt = union(c('sol se', method_opts,
                                 reml_scale_options(response_var, method,
                                                    progsf90.options)),
                               progsf90.options),
                   res.var.ini = var.ini$residuals)

  ## Not under heterogeneous residual variances, where there is no single
  ## residual variance to divide by: BLUPF90+ aborts with 'se_covar_function
  ## not available for HETRES' and writes no solutions. A se_covar_function
  ## given by the user still reaches the backend, whose refusal then shows in
  ## the error.
  if (!is.null(genetic) && method == 'ai' &&
      !any(grepl('^\\s*hetres_pos\\b', progsf90.options))) {
    ## Compute default heritability if possible
    trait_names <- colnames(model.response(mf))  # NULL for 1 trait
    pf90$parameter$options <-
      c(pf90$parameter$options,
        pf90_default_heritability(pf90$parameter$rangroup, trait_names))
  }

  ## Working directory: one per fit, not one per session.
  ##
  ## Every fit writes the same fixed set of names -- parameters, data,
  ## solutions, reml.out, breedR_model.RData -- so a shared tempdir() means each
  ## fit overwrites the last one's files. The damage is not untidiness but
  ## diagnosis: a fit that produces no solutions is then parsed against whatever
  ## the *previous* one left behind, which is why a single broken model reports
  ## as three different errors depending on what ran earlier in the session.
  ## It also lets postgsf90() read a model other than the one it was handed.
  ##
  ## breedR_workdir() stops if it cannot create the directory: write.progsf90()
  ## does not create its own, so a silent failure here would surface much later
  ## as 'cannot open the connection' from writeLines -- exactly the misleading
  ## shape this change exists to remove.
  tmpdir <- breedR_workdir()

  ## --- Genomic pre-processing with PREGSF90 ---
  pregs_out <- NULL
  if (!is.null(genomic)) {
    ped_for_xref <- get_pedigree.breedr_modelframe(effects)
    pipeline <- run_pregsf90_pipeline(genomic, genomic_opts, pf90,
                                      tmpdir, breedR.bin,
                                      pedigree = ped_for_xref)
    pf90 <- pipeline$pf90
    pregs_out <- pipeline$pregs_out
  }

  # Write the REML parameter file (or overwrite the PREGSF90 one)
  write.progsf90(pf90, dir = tmpdir)

  # Change to temporal directory to avoid specification of long paths
  # Avoids Issue #1
  cdir <- setwd(tmpdir)
  on.exit(setwd(cdir))
  
  ## write breedR_model for recovery
  ## Under `cont` the saved `effects` carry the recovered variances rather than
  ## the ones the call asks for, so record where they came from; otherwise the
  ## bundle silently claims a starting point the user never chose. `mcout` is
  ## left as typed -- it is the call, and falsifying it to avoid a replay
  ## re-triggering the resume would be the worse trade.
  save(
    effects, mf, method, mcout, resumed_round,
    file = file.path("breedR_model.RData")
  )

  ## Determine the breedR program to use (either local or remote)
  remote = FALSE
  submit = FALSE
  submit.id = ""
  if ( tolower(breedR.bin) == "remote" || tolower(breedR.bin) == "submit" ) {
    remote = TRUE
    submit.id = paste(gsub("[ :]", "-", date()), "---", as.integer(runif(1,min=1E8,max=1E9-1)), sep="")
    remote.bin = breedR.getOption('remote.bin')
    if( remote.bin == "path_to/breedR/bin/linux" ) {
      stop('breedR is not configured for remote computing. See ?breedR.options')
    }
    
    if( breedR.os('windows') ) {
      if( !breedR.cygwin.check() ) {
        stop(paste("Cannot find the CYGWIN installation:", breedR.getOption("cygwin")))
      }
      
      # Make sure the binaries are accesible
      breedR.cygwin.setPATH()
    }
    
    breedR.call = file.path(remote.bin, progsf90_files(breedR.os.type()))

    # Run either breedR.remote or breedR.submit
    if ( tolower(breedR.bin) == "remote" ) {
      ## Retrieve into this fit's own directory. Without `dest` the results
      ## would land in bare tempdir() and the check below -- that the files
      ## came back where the rest of the fit's files are -- would fail.
      ldir <- breedR.remote(submit.id, breedR.call, dest = tmpdir)

      if( !identical(normalizePath(ldir), normalizePath(tmpdir)) ) stop('This should not happen')
      reml.out <- readLines(file.path(ldir, 'LOG'))
    }
    
    if ( tolower(breedR.bin) == "submit" ) {
      submit = TRUE
      reml.out <- breedR.submit(submit.id, breedR.call)
    }
  } else {
    breedR.call = file.path(breedR.bin, progsf90_files(breedR.os.type()))

    if (is.null(progress_file)) {
      reml.out <- system2(breedR.call,
                          input  = 'parameters',
                          stdout = ifelse(debug, '', TRUE))
    } else {
      ## Run the backend under processx and write the log ourselves.
      ##
      ## system2(stdout = <file>) would be the obvious way, but on Windows the
      ## redirect holds an exclusive lock: readLines(), file.copy() and even
      ## `type` fail with permission denied until the process exits. That would
      ## give a progress file that cannot be followed while it matters.
      ##
      ## A plain pipe() gets the streaming right but cannot be cleaned up: an
      ## interrupt leaves the child with a full, undrained buffer, where it
      ## blocks forever holding this session's tempdir files, so every later fit
      ## fails. close() on a pipe waits for the child, so it cannot be used to
      ## clear that up either. processx gives the missing piece, a kill that
      ## returns immediately.
      ##
      ## stderr is deliberately not merged. The plain call above leaves it at
      ## its default of "", so it reaches the console and never enters
      ## reml.out; folding it in would change what parse_results() sees, and a
      ## runtime message landing between two rows of a `new G` block breaks
      ## extract_block() outright. It goes to a companion file instead.
      ## Set the previous log aside, as late as possible. Everything that can
      ## reject the run -- the binaries check, the component checks, the AR-grid
      ## guard, the checkpoint parse, PREGSF90 -- has already happened, so a
      ## failed resume leaves the log where the user left it, under the name
      ## their retry will use.
      bak <- NULL
      if (isTRUE(cont)) {
        bak <- paste0(progress_file, '.', format(Sys.time(), '%Y%m%d-%H%M%S'))
        if (file.rename(progress_file, bak)) {
          message('Previous log kept as ', bak)
          ## Carry the error stream with it. That file usually holds the
          ## diagnostic that prompted the resume, so preserving the log while
          ## deleting it below would keep the wrong half. Guard on existence:
          ## most resumes have no stderr at all, and file.rename() on a missing
          ## source both returns FALSE and warns.
          if (file.exists(paste0(progress_file, '.err')))
            file.rename(paste0(progress_file, '.err'), paste0(bak, '.err'))
        } else {
          bak <- NULL
          warning('Could not preserve the previous log; it will be overwritten.',
                  call. = FALSE)
        }
      }

      ## Open the log *before* starting the backend. This is the one fallible
      ## step here, and doing it first means a failure leaves no child process
      ## to orphan -- an orphaned backend holds files in tempdir() and breaks
      ## the next fit in the same session.
      ##
      ## It is also the last thing that can fail after the rename above, so put
      ## the previous log back if it does; otherwise a resume that cannot open
      ## its log would consume the very file it was resuming from.
      lcon <- tryCatch(
        file(progress_file, 'w'),
        error = function(e) {
          if (!is.null(bak)) file.rename(bak, progress_file)
          stop(e)
        })
      ## Idempotent: the connection is closed as soon as the run ends, and
      ## this is only the safety net for an error part-way through.
      on.exit(try(close(lcon), silent = TRUE), add = TRUE)

      ## No shell, so no quoting: stdin and stderr are given directly. Their
      ## names stay relative to the working directory, which setwd() above has
      ## already made tmpdir -- processx resolves relative redirection names
      ## against *R's* directory, not any `wd` argument, so do not pass one.
      writeLines('parameters', 'pf90_stdin')
      px <- processx::process$new(breedR.call, stdin = 'pf90_stdin',
                                  stdout = '|', stderr = 'pf90_stderr')

      ## Prepended, so it fires before close(lcon): stop the child first, then
      ## release the log. This is what makes an interrupt safe -- kill returns
      ## at once, and is a no-op once the process has exited normally.
      ##
      ## Wrapped in try() because R abandons the remaining on-exit expressions
      ## once one signals: an error out of kill() would otherwise skip both
      ## setwd(cdir) and close(lcon), leaving the caller's session sitting in
      ## tempdir() with the log still open -- the same kind of damage this is
      ## here to prevent.
      on.exit(try(px$kill(), silent = TRUE), add = TRUE, after = FALSE)

      message('Streaming REML progress to ', progress_file)

      reml.out <- character(0)
      repeat {
        px$poll_io(1000)
        l <- px$read_output_lines()
        if (length(l)) {
          reml.out <- c(reml.out, l)
          writeLines(l, lcon)
          flush(lcon)
          if (debug) {
            cat(l, sep = '\n')
            cat('\n')
          }
        } else if (!px$is_alive()) break
      }

      ## read_output_lines() returns a final line with no newline only once it
      ## has seen EOF, and that can come after the loop has left on
      ## !is_alive() -- usually on Windows, occasionally on Unix. Draining
      ## after the loop costs nothing and avoids depending on either that
      ## timing or the backend always ending its output with a newline.
      ## Split on \r?\n, not \n: read_output_lines() translates CRLF but
      ## read_output() does not, so splitting on \n alone would leave a
      ## trailing \r on every drained line and make this path disagree with
      ## the one above.
      tail_out <- px$read_output()
      if (nzchar(tail_out)) {
        tail_out <- strsplit(tail_out, '\r?\n')[[1]]
        reml.out <- c(reml.out, tail_out)
        writeLines(tail_out, lcon)
      }

      status <- px$get_exit_status()
      close(lcon)

      ## Keep the error stream beside the log, but only when there is one.
      ## Under `cont` the previous .err has already been renamed alongside the
      ## previous log, so this only clears a stale companion of a fresh run.
      err_file <- paste0(progress_file, '.err')
      unlink(err_file)
      if (file.exists('pf90_stderr') && file.info('pf90_stderr')$size > 0)
        file.copy('pf90_stderr', err_file)

      ## Restore the contract of stdout = TRUE, which the code below relies on.
      if (!identical(as.integer(status), 0L))
        attr(reml.out, 'status') <- as.integer(status)
    }
  }
  
  
  
  ## A streamed run still reports a failing backend under debug, where the
  ## check below is skipped along with the parsing.
  if (debug && !is.null(attr(reml.out, 'status')))
    stop_progsf90_failure(reml.out, attr(reml.out, 'status'))

  if( !debug ) {
    # Check whether the PROGSF90 binary exited with an error.
    # Include the tail of the REML output so users can see the actual diagnostic.
    if (!is.null(attr(reml.out, 'status')))
      stop_progsf90_failure(reml.out, attr(reml.out, 'status'))

    if( !submit ) {
      ## Save reml.out for recovery
      writeLines(reml.out, file.path(tmpdir, "reml.out"))

      ## The backend exits 0 even on fatal input errors (#14), so a run that
      ## read a malformed structure file and gave up gets this far looking
      ## healthy, and the first sign of trouble is read.table() failing on a
      ## file that was never written. Say what actually happened instead, and
      ## quote the backend's own diagnostic -- for an empty structure file that
      ## is 'g_usr_inv: read 0 elements', which names the cause outright.
      ##
      ## This is only trustworthy because the directory belongs to this fit: on
      ## a shared one, a stale solutions from an earlier model would satisfy the
      ## check and be parsed as if it were ours.
      ##
      ## Name the directory: it is kept precisely so a failure can be picked
      ## apart, and its name is not one the user could guess.
      if (!file.exists(file.path(tmpdir, 'solutions')))
        stop("The REML backend produced no solutions.\n",
             "Model files are in ", tmpdir, "\nOutput:\n",
             paste(utils::tail(reml.out, 20), collapse = "\n"), call. = FALSE)

      # Parse solutions
      ans <- parse_results(file.path(tmpdir, 'solutions'), effects, mf, reml.out, method, mcout)
      if (!scale_warned) warn_fit_scale(reml.out, response_var, method)

      ## Recorded here rather than inside parse_results(), whose signature and
      ## output existing tests pin down. The cost is that these do not survive
      ## a breedR.qget() recovery, which rebuilds the object by calling
      ## parse_results() directly -- immaterial while remote fits are refused.
      ans$reml$dir <- tmpdir
      ## Kept for nobs(), which leaves out records of weight zero (#202)
      ans$weights <- weights
      if (!is.null(progress_file)) ans$reml$progress_file <- progress_file
      if (!is.null(resumed_round)) ans$reml$resumed_from <- resumed_round
    } else {
      # Submitted job (solutions are parsed later with breedR.qget)
      ans <- list(id = submit.id,
                  effects = effects,
                  mf = mf,
                  method = method,
                  mcout = mcout,
                  reml = list(dir = tmpdir))
    }
    
    class(ans) <- c('breedR', 'remlf90')  # Update to merMod in newest version of lme4 (?)

    ## Attach genomic QC results if PREGSF90 was run
    if (!is.null(genomic) && !is.null(pregs_out)) {
      ans$genomic <- parse_pregsf90_qc(tmpdir, pedigree = ped_for_xref)
      ans$genomic$pregsf90_output <- pregs_out
      # Record whether the plain G-inverse was saved, so postgsf90() can tell
      # whether this fit is GWAS-ready.
      ans$genomic$save_ginverse <- isTRUE(genomic$save_ginverse)
    }
  } else {
    file.show('parameters')
    ## debug returns NULL, so this is the only chance to say where the file
    ## shown above lives -- each fit now has its own directory, and the name
    ## is not one the user could guess.
    message('Model files written to ', tmpdir)
    ans = NULL
  }

  return(ans)
}

#%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Internal methods  ####
#%%%%%%%%%%%%%%%%%%%%%%%%%#

# Working directories of every fit in an AR rho grid except the winner.
#
# Each candidate is a full fit and keeps its own directory, but only the
# winner's is read again. Candidates that failed are NULL and ones that parsed
# no results (debug) record no directory, so both contribute nothing here:
# filter rather than index, or the positions stop lining up with `keep`.
rho_fit_dirs <- function(fits, keep) {
  dirs <- vapply(fits,
                 function(x) if (is.null(x$reml$dir)) NA_character_
                             else x$reml$dir,
                 character(1))
  dirs <- dirs[-keep]
  dirs[!is.na(dirs)]
}

# The call that fits one rho of an AR grid: the matched call `mc` with its
# spatial rho fixed to `rho`.
#
# When spatial was typed as list(...) in the call, its rho element is set in
# that expression, as it always was, so these calls are unchanged. Otherwise
# the expression is a symbol (a variable, or ..1 when forwarded through a
# wrapper's ...), which cannot be subset, or another call, which would get a
# stray rho argument: use the user's evaluated spatial list, `spatial_arg`,
# with its rho set (issue #5). It is taken before check_spatial(), whose
# result would pass on filled-in defaults such as var.ini as if user-given.
ar_rho_call <- function(mc, spatial_arg, rho) {
  if (is.call(mc$spatial) && identical(mc$spatial[[1]], as.name("list"))) {
    mc$spatial$rho <- rho
  } else {
    spatial_arg$rho <- rho
    mc$spatial <- spatial_arg
  }
  mc
}

# Evaluates `mc`, the call that fits one rho of an AR grid, in `envir`. The
# grid's own call has already warned of its residual covariances that cannot
# be estimated, and every rho shares its residual matrix, so the fit's copy of
# that warning is muffled: the user sees it once per grid (#214), as the one of
# the scale of its response (#344). A void fit or one that ended near a bound
# (#211) is muffled too: most rhos of a grid can end near one, and only the fit
# returned is the user's, which warn_degenerate_remlf90() warns of, and
# warn_fit_scale() when its units can have made it wrong (#344).
eval_rho_fit <- function(mc, envir) {
  withCallingHandlers(
    eval(mc, envir = envir),
    breedR_unestimable_residual = function(w) invokeRestart('muffleWarning'),
    breedR_unestimable_covariance = function(w) invokeRestart('muffleWarning'),
    breedR_response_scale = function(w) invokeRestart('muffleWarning'),
    breedR_degenerate_fit = function(w) invokeRestart('muffleWarning'))
}

# The warning of #211 for a fit already parsed: the fit an AR rho grid returns,
# whose own was muffled by eval_rho_fit(). From the output kept in the fit (none
# under debug).
warn_degenerate_remlf90 <- function(fit) {
  if (is.null(fit$reml$output)) return(invisible(NULL))
  warn_degenerate_fit(fit$reml$output,
                      if (is.null(rownames(fit$var))) names(fit$var)
                      else rownames(fit$var),
                      colnames(stats::model.response(fit$mf)),
                      fit$reml$rounds, fit$reml$convergence)
}

# Index of the rho with the highest log-likelihood, refusing to pick from an
# empty/all-NA column: which.max() on all-NA returns integer(0), and indexing
# a fit list with that throws an opaque "attempt to select less than one
# element in get1index" several frames away from the actual cause -- a rho
# grid where every candidate ran without error but produced no usable
# log-likelihood (issue #3).
select_best_rho <- function(loglik) {
  ok <- which(is.finite(loglik))
  if (!length(ok))
    stop("No rho value produced a usable log-likelihood; ",
         "all fits failed or did not converge.", call. = FALSE)
  ok[which.max(loglik[ok])]
}


#%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Interface methods ####
#%%%%%%%%%%%%%%%%%%%%%%%%%#

#' @rdname extractors
#' @export
coef.remlf90 <- function(object, ...) { 
  ans <- 
    rbind(
      splat(rbind)(lapply(object$fixed, splat(rbind))),
      splat(rbind)(lapply(object$ranef, splat(rbind)))
    )
  nm <- rownames(ans)

  ## The row names of the random effects are their rows in the solutions
  ## file, or 1, 2, ... in a fit with `traits`: for the genetic, pec, spatial
  ## and generic effects they read as codes of individuals and are not. Name
  ## each level as ranef() does instead, by effect, trait (if several) and
  ## level, in the order of the rows bound above. Unnamed levels (spatial)
  ## are numbered by position. A single level has no level label (#200)
  if (length(object$ranef)) {
    re <- ranef(object)
    rnm <- unlist(lapply(names(object$ranef), function(k) {
      sol  <- object$ranef[[k]]               # one data frame per trait
      nlev <- nrow(sol[[1]])
      lab  <- k
      if (!is.null(names(sol)))
        lab <- paste(lab, rep(names(sol), each = nlev), sep = '.')
      if (nlev > 1L) {
        lev <- if (is.matrix(re[[k]])) rownames(re[[k]]) else names(re[[k]])
        if (is.null(lev)) lev <- seq_len(nlev)
        stopifnot(length(lev) == nlev)
        lab <- paste(lab, rep(lev, length(sol)), sep = '.')
      }
      lab
    }), use.names = FALSE)
    stopifnot(length(rnm) <= length(nm))
    nm[length(nm) - length(rnm) + seq_along(rnm)] <- rnm
  }

  return(structure(ans[, "value"], names = nm))
}

#' @rdname extractors
#' @export
extractAIC.remlf90 <- function(fit, scale, k, ...) {
  return(fit$fit$AIC)
}
  
#' @rdname extractors
#' @method fitted remlf90
#' @export
fitted.remlf90 <- function (object, ...) {

  ef.types <- lapply(object$effects, effect_type)
  
  mml <- model.matrix(object)
  
  ## Zeroing the absent trait columns below needs two-dimensional indexing, so
  ## a restricted fit keeps single-level effects as one-row matrices here. The
  ## public accessors keep dropping them, so that fixef(fit)$x["y1"] still
  ## finds the estimate by name.
  restricted <- has_trait_restrictions(object$effects)
  vall <- if (restricted)
    c(get_estimates(object$fixed, drop = FALSE),
      get_estimates(object$ranef, drop = FALSE))
  else c(fixef(object), ranef(object))

  ## Match order
  stopifnot(setequal(names(mml), names(vall)))
  vall <- vall[names(mml)]
  if (restricted) {
    masks <- solution_trait_masks(object$effects,
                                  ncol(as.matrix(model.response(object$mf))))
    for (nm in names(vall)) {
      if (any(!masks[[nm]])) vall[[nm]][, !masks[[nm]]] <- 0
    }
  }
  
  silent.matmult.drop <- function(x, y) {
    suppressMessages(drop(as.matrix(x %*% y)))
  }

  ## Multiply component-wise
  ## dimensions: observation; trait (if ntraits > 1); effect
  comp.mat <- mapply(silent.matmult.drop, mml, vall, SIMPLIFY = 'array')
  
  
  # Linear Predictor / Fitted Values
  ndim <- length(dim(comp.mat))
  eta <- rowSums(comp.mat, dims = ndim - 1)
  ## The products above are named by position; name the values by the
  ## records of the data, as residuals() are (#198)
  response <- model.response(object$mf)
  if (is.matrix(eta))
    dimnames(eta) <- dimnames(as.matrix(response))
  else
    names(eta) <- names(response)

  return(eta)
}



#' Extract the fixed-effects estimates
#'
#' Extract the estimates of the fixed-effects parameters from a fitted model.
#' @name fixef
#' @title Extract fixed-effects estimates
#' @aliases fixef fixed.effects fixef.remlf90 fixef.breedR
#' @param object any fitted model object from which fixed effects estimates can
#' be extracted.
#' @param \dots not used
#' @return An object of class \code{breedR_estimates}: a named list with one
#'   element per fixed effect. Each element is a numeric vector with one
#'   estimate per level of the effect (one for a covariate or the intercept).
#'   In multi-trait models it is a matrix with one row per level and one
#'   column per trait or, for an effect with a single level, a vector with
#'   one estimate per trait. The attribute \code{"se"} of each element has
#'   the standard errors, in the same shape. The object prints as a list of
#'   data frames with the estimates and their standard errors.
#' @family extractors
#' @keywords models
#' @examples
#' \dontrun{
#'     res <- remlf90(phe_X ~ gg + bl, data = globulus)
#'     fixef(res)
#' }
#' @importFrom nlme fixef
#' @export fixef
#' @export
fixef.remlf90 <- function (object, ...) {
  ans <- get_estimates(object$fixed)
  class(ans) <- 'breedR_estimates'
  return(ans)
}


#' @rdname extractors
#' @method logLik remlf90
#' @export
logLik.remlf90 <- function (object, REML = TRUE, ...) {
  ## The backend computes the restricted log-likelihood only (#203)
  if (!isTRUE(REML))
    stop("Only the restricted (REML) log-likelihood is available: the ",
         "backend does not compute the maximum likelihood one.",
         call. = FALSE)
  reml.out <- object$reml$output

  ## Number of variances and covariances estimated, as the backend counts
  ## them for its own AIC: each covariance once. The line '# parameters='
  ## counts both triangles of each matrix (#199).
  npar.idx <- grep('# free parameters=', reml.out, fixed = TRUE)
  npar <- if (identical(length(npar.idx), 1L))
    first_number(sub('.*# free parameters=', '', reml.out[npar.idx]))
  else NA
  if (is.na(npar)) npar <- 'unknown'

  ## The restricted likelihood is that of n - p error contrasts, with p the
  ## rank of the design of the fixed effects (#203)
  N <- nobs(object)
  ans <- -object$fit[['-2logL']]/2
  attr(ans, 'nall') <- N
  attr(ans, 'nobs') <- N - fixed_rank(object)
  attr(ans, 'df') <- npar
  class(ans) <- 'logLik'
  ans
}

## Values of the response that enter the likelihood: a logical matrix with a
## row per record and a column per trait, FALSE for a missing response and
## for a record of weight zero (#202)
observed_values <- function(object) {
  ans <- !is.na(as.matrix(model.response(object$mf)))
  if (!is.null(w <- object$weights)) ans <- ans & (w != 0)
  ans
}

## Rank of the design of the fixed effects over the values that enter the
## likelihood. As the backend found it, if its output says (see
## backend_fixed_rank()); otherwise computed here. Every trait has its own
## levels of each fixed effect, so the ranks of the traits add up (#203).
fixed_rank <- function(object) {
  fix <- vapply(object$effects, effect_type, '') == 'fixed'
  if (!any(fix)) return(0L)
  x <- lapply(object$effects[fix], `[[`, 'incidence.matrix')
  ans <- backend_fixed_rank(object, x)
  if (!is.na(ans)) return(ans)
  sum(apply(observed_values(object), 2, function(o) design_rank(x, o)))
}

## The backend factorises the mixed model equations and prints, in the
## statistics of FSPAK, their number (DIMENSION OF MATRIX) and how many are
## not singular (RANK); the last of each is taken. The equations of the fixed
## effects are one per level and trait; the rest are those of the random
## effects, which are not singular when their covariance matrices are not,
## and then the rank of the fixed ones is RANK minus the random ones. That
## does not hold for an effect excluded from a trait, whose equations of that
## trait are empty, nor for a generic effect given by a precision matrix,
## which can be singular: NA for them, as for an output without the lines
## (e.g. OPTION use_yams) or a count out of range.
backend_fixed_rank <- function(object, x) {
  rnd <- object$effects[vapply(object$effects, effect_type, '') == 'random']
  singular <- vapply(rnd, function(g)
    !is.null(g$trait.active) ||
      any(vapply(g$effects, function(e)
        inherits(e, 'generic') && identical(e$structure.type, 'precision'),
        NA)), NA)
  if (any(singular)) return(NA_integer_)
  out <- object$reml$output
  last <- function(pattern) {
    i <- grep(pattern, out)
    if (length(i)) first_number(sub('.*=', '', out[i[length(i)]]))
    else NA_real_
  }
  nfixed <- NCOL(model.response(object$mf)) *
    sum(vapply(x, function(v) if (is.factor(v)) nlevels(v) else 1L, 1L))
  ans <- last('^ *RANK *=') - (last('DIMENSION OF MATRIX *=') - nfixed)
  if (is.na(ans) || ans < 0 || ans > nfixed) NA_integer_ else as.integer(ans)
}

## Rank, over the records o, of the columns that renderpf90.fixed() gives the
## backend for the fixed effects x: one per level of a factor, or the
## covariate. Not model.matrix(), which fails on a factor with a single level.
## When the column of ones is in their span (a factor, or a constant
## covariate such as the Intercept) the covariates are centred, which leaves
## the span as it is. The factor with the most levels adds its levels with
## records; the other columns add the rank of their cross-products once that
## factor is absorbed, by a pivoted Cholesky decomposition, each scaled by the
## norm of its column so that a pivot is the square of the part of a column
## outside the span of the others, relative to its norm. A dense matrix is
## built only for the columns that are not of the largest factor, one row
## and column per column (#203).
design_rank <- function(x, o) {
  if (!any(o)) return(0L)
  x <- lapply(x, function(v)
    if (is.factor(v)) droplevels(v[o]) else as.numeric(v)[o])
  isf <- vapply(x, is.factor, NA)
  const <- vapply(x, function(v)
    !is.factor(v) && all(v == v[1L]) && v[1L] != 0, NA)
  ans <- 0L
  if (any(isf) || any(const)) {
    x[!isf] <- lapply(x[!isf], function(v) v - mean(v))
    ## Without a factor the constant covariates span the column of ones, to
    ## which the centred covariates are orthogonal
    if (!any(isf)) ans <- 1L
    x <- x[!const]
    isf <- isf[!const]
  }
  m <- sum(o)
  g <- NULL
  if (any(isf)) {
    nl <- vapply(x, function(v) if (is.factor(v)) nlevels(v) else 0L, 0L)
    g <- as.integer(x[[big <- which.max(nl)]])
    ans <- ans + nl[[big]]
    x <- x[-big]
  }
  if (!length(x)) return(ans)
  X <- do.call(cbind, lapply(x, function(v)
    if (is.factor(v))
      Matrix::sparseMatrix(i = seq_len(m), j = as.integer(v), x = 1,
                           dims = c(m, nlevels(v)))
    else Matrix::Matrix(v, m, 1L, sparse = TRUE)))
  norm2 <- Matrix::colSums(X^2)
  X <- X[, norm2 > 0, drop = FALSE]
  norm2 <- norm2[norm2 > 0]
  if (!length(norm2)) return(ans)
  G <- as.matrix(Matrix::crossprod(X))
  if (!is.null(g)) {
    B <- Matrix::crossprod(
      Matrix::sparseMatrix(i = seq_len(m), j = g, x = 1), X)
    G <- G - as.matrix(Matrix::crossprod(
      B, Matrix::Diagonal(x = 1 / tabulate(g)) %*% B))
  }
  G <- G / sqrt(outer(norm2, norm2))
  tol <- 1e-12
  ## LAPACK's pivoted Cholesky takes its first pivot whatever the tolerance
  if (max(diag(G)) <= tol) return(ans)
  ans + attr(suppressWarnings(chol(G, pivot = TRUE, tol = tol)), 'rank')
}

#' @rdname extractors
#' @method model.frame remlf90
#' @export
model.frame.remlf90 <- function (formula, ...) {
  formula$mf
}



#' @rdname extractors
#' @importFrom stats nobs model.response
#' @method nobs remlf90
#' @export
nobs.remlf90 <- function (object, ...) {
  sum(observed_values(object))
}



#' Spatial plot of a model's fit components
#' 
#' Plots the predicted values of the component effects of the phenotype.
#' 
#' @param x A \code{breedR} object
#' @param type Character. Which component is to be represented in the map.
#' @param z Optional. A numeric vector to be plotted with respect to the spatial
#'   coordinates. Overrides \code{type}.
#' @param ... Further layers passed to \code{\link[ggplot2]{ggplot}}.
#'   
#' @family extractors
#' @method plot remlf90
#' @importFrom stats model.response fitted residuals
#' @export
plot.remlf90 <- function (x, type = c('phenotype', 'fitted', 'spatial', 'fullspatial', 'residuals'), z = NULL, ...) {
  
  type = match.arg(type)
  if (has_trait_restrictions(x$effects) && is.null(z))
    stop("Select one trait and supply its values through 'z', e.g. ",
         "plot(fit, z = fitted(fit)[, 'y1']).", call. = FALSE)
  
  if( length(coord <- coordinates(x)) == 0) {
    stop(paste('Missing spatial structure. Use coordinates(',
               deparse(substitute(x)),
               ') <- coord', sep = ''))
  }

  ## Otherwise, this should be a matrix of coordinates
  coord <- as.matrix(coord)

  # Argument z is used for plotting a custom spatial variable
  if( !is.null(z) ) {
    z <- as.vector(z)
    if( !is.numeric(z) | length(z) != nrow(coord) )
      stop(paste("'z' must be a vector of length", nrow(coord), ".\n"))
    
    # Determine the type of scale, depending on whether the vector includes 0
    if( min(z) < 0 & max(z) > 0 ) sc = 'div'
    else sc = 'seq'
    
    p <- spatial.plot(data.frame(coord, z = z), scale = sc)
    
  } else {
    
    if(type == 'phenotype') {
      
      resp <- model.response(x$mf)
      
      p <- spatial.plot(data.frame(coord, z = resp), scale = 'seq')
    }
    
    
    if(type == 'fitted') {
      
      p <- spatial.plot(data.frame(coord, z = fitted(x)), scale = 'seq')
    }
    
    
    if(type == 'spatial' | type == 'fullspatial'){
      if( x$components$spatial ) {
        
        if( type == 'spatial' ) {
          value <- as.vector(model.matrix(x)$spatial %*% ranef(x)$spatial)
        } else {
          ## fullspatial case
          ## assume only one spatial effect in the effect_group spatial
          inc.mat <- model.matrix(x$effects$spatial, fullgrid = TRUE)[[1]]
          coord <- attr(inc.mat, 'coordinates')
          stopifnot(!is.null(coord))
          value <- as.vector(inc.mat %*% ranef(x)$spatial)
        }
        ## The model, from the fitted effect and spelled as in remlf90(): the
        ## call holds the argument as it was written, e.g. a variable (#127)
        sp <- x$effects$spatial$effects[[1]]
        spdat <- data.frame(coord,
                            z     = value,
                            model = if (inherits(sp, 'ar')) 'AR' else class(sp)[1])
        
        
        p <- spatial.plot(spdat, scale = 'div') + facet_wrap(~ model)
      } else stop('This model has no spatial effect')
    }
    
    if(type == 'residuals') {
      p <- spatial.plot(data.frame(coord, z = residuals(x)), scale = 'div')
    }
  }
  
  # Further args
  if( !missing(...) ) {
    p <- p + ...
  }
  
  p
}



#' @method plot ranef.breedR
# @describeIn ranef.breedR
#' @export
plot.ranef.breedR <- function(x, y, ...) {
  if (any(vapply(x, function(e) !is.null(attr(e, 'trait.active')), TRUE)))
    stop('Select one trait from the random-effect estimates before plotting.',
         call. = FALSE)
  ## dotplot for each random effect
  ## only makes sense for random effects with a few levels
  ## thus we exclude from the plot genetic, spatial or other 
  ## random effects with many levels
  max.nl <- 30
  x <- x[sapply(x, length) < 30]
  
  ranef2df <- function(x) {
    if( is.null(nm <- names(x)) ) nm <- seq_along(x)
    data.frame(level= nm,
               BLUP = as.vector(x),
               ymin = as.vector(x) - 1.96*attr(x, 'se'),
               ymax = as.vector(x) + 1.96*attr(x, 'se'))
  }
  
  if( length(x) ) {
    pl <- lapply(seq.int(x), function(i) data.frame(effect = names(x)[i],
                                                    ranef2df(x[[i]])))
    pd <- do.call(rbind, pl)
    
    ggplot(pd, aes_string(x = "level", y = "BLUP", ymin = "ymin", ymax = "ymax")) + 
      geom_pointrange() + 
      coord_flip()
  } else message('No suitable random effects to plot')
}

#' @method print breedR_estimates
# @describeIn ranef
#' @export
print.breedR_estimates <- function(x, ...) {
  attr2df <- function(x) {
    data.frame(value = x, `s.e.` = attr(x, 'se'))
  }
  ans <- lapply(x, attr2df)
  print(ans, ...)
  invisible(x)
}


# predict.remlf90 <- function (object, ...) {
#   
# }
# 
# print.remlf90 <- function (object, ...) {
#   
# }


#' Extract the modes of the random effects
#' 
#' Extract the conditional modes of the random effects from a fitted model 
#' object.  For linear mixed models the conditional modes of the random effects
#' are also the conditional means.
#' 
#' This method is modeled a bit after \code{\link[lme4]{ranef}}. However, it is
#' independent and does not inherit from it. In particular, it always returns
#' the conditional variance (argument condVar in lme4).
#' 
#' @name ranef
#' @aliases ranef ranef.remlf90 ranef.breedR
#' @param object a fitted models with random effects of class 
#'   \code{\link{remlf90}}.
#' @param ... not used
#' @return An object of class \code{ranef.breedR} composed of a list of vectors 
#'   or matrices (multitrait case), one for each random effect. The length of
#'   the vectors are the number of levels of the corresponding random effect,
#'   except a multitrait effect with a single level, whose vector instead has
#'   one element per trait and is named by trait rather than by level.
#'   
#'   Each random effect has an attribute called \code{"se"} which is a vector
#'   with the standard errors.
#'   Genetic effects are named by the individuals' codes as given in the
#'   pedigree, also when \code{\link{build_pedigree}} had to recode it; their
#'   order is that of the internal codes (see
#'   \code{attr(get_pedigree(object), 'map')}).
#'   The permanent environmental competition effect (\code{pec}) has one level
#'   per record, in the order of the data, named by the code of the record's
#'   individual like the genetic effects. These names repeat where an
#'   individual has several records: there is one for each record. Indexing
#'   by a name gives the first record of that name only. To get all the
#'   records of an individual, compare the names, or the row names when
#'   there are several traits, with its code given as a character string; a
#'   number used as an index is a position, not a code.
#'   The levels of the spatial effect have no names: they are in the order of
#'   the columns of its incidence matrix,
#'   \code{model.matrix(object)$spatial}.
#'   For groups restricted by \code{traits}, absent columns contain \code{NA}
#'   values and standard errors, and a logical \code{trait.active} attribute
#'   identifies the selected responses. Select a response column explicitly
#'   before plotting these estimates.
#'   
#' @note To produce a (list of) \dQuote{caterpillar plots} of the random effects
#'   apply \code{\link{plot}} to the result of a call to \code{ranef}.
#' @family extractors
#' @examples
#' \dontrun{
#' res <- remlf90(phe_X ~ bl,
#'                genetic = list(model = 'add_animal',
#'                               pedigree = globulus[, 1:3],
#'                               id = 'self'),
#'                data = globulus)
#' str(rr <- ranef(res))
#' plot(rr)
#' }
#' @importFrom nlme ranef
#' @export ranef
#' @export
ranef.remlf90 <- function (object, ...) {

  ## ranef() will provide the model's random effects
  ## and further methods will let the user compute their 'projection'
  ## onto observed individuals (fit) or predict over unobserved individuals (pred)
  
  ans <- get_estimates(object$ranef)
  
  ## Additional attributes
  
  ## Label the levels of an effect, in its values and in their standard
  ## errors alike: names for one trait, row names for several (#60). ntraits
  ## (the number of per-trait solutions ldf2matrix()/drop() collapsed) tells
  ## a trait-collapsed vector (one level, several traits, already named by
  ## trait via drop()) apart from a level-collapsed one (one trait, any
  ## number of levels): only the latter is relabelled by nm, so a level/label
  ## length mismatch in the single-trait case still errors as before (#78)
  label_levels <- function(x, nm, ntraits) {
    set_nm <- function(y) {
      if (is.matrix(y)) rownames(y) <- nm
      else if (ntraits == 1L) names(y) <- nm
      else stopifnot(length(nm) == 1L)   # one level, already named by trait
      y
    }
    structure(set_nm(x), se = set_nm(attr(x, 'se')))
  }

  ## Genetic component: names of individuals. Its effects (direct and/or
  ## competition) are told by their class, as get_pedigree() does, not by
  ## their name: a generic effect or a random factor may be called e.g.
  ## genetic_dom (#231)
  is_gen <- vapply(object$effects, function(x)
    inherits(x, 'effect_group') &&
      any(vapply(x$effects, inherits, TRUE, 'genetic')), TRUE)
  gen.nm <- if (object$components$pedigree)
    get_efnames(object$effects[is_gen]) else character(0)
  if( object$components$pedigree ){
    
    nm <- pedigree_labels(get_pedigree(object))
    
    for (k in gen.nm)
      ans[[k]] <- label_levels(ans[[k]], nm, length(object$ranef[[k]]))

    ## Permanent environmental competition: one level per record, in the
    ## order of the data. Name each by its individual, as the genetic effects
    ## are (#177). The incidence matrix of the direct genetic effect has a
    ## single 1 in each row, in the column of the record's individual, so
    ## its product by the column numbers is that column for each record
    if (inherits(object$effects$pec$effects$pec,
                 'permanent_environmental_competition')) {
      Zd <- model.matrix(object$effects$genetic$effects$genetic_direct)
      ans$pec <- label_levels(
        ans$pec, nm[as.vector(Zd %*% seq_len(ncol(Zd)))],
        length(object$ranef$pec))
    }
    
  }
  
  ## Spatial component: its levels are the cells of the grid, the knots of
  ## the splines or the blocks, in the order of the columns of its incidence
  ## matrix. They have no codes, so drop the row numbers of the solutions
  ## file (#177). A single level with several traits is a vector named by
  ## trait, which stays (#78). The component is told by its class: any
  ## effect named 'spatial' sets components$spatial, also a random factor,
  ## whose levels have labels, or a fixed effect, which is not a group
  if (inherits(object$effects$spatial, 'effect_group') &&
      inherits(object$effects$spatial$effects[[1]], 'spatial') &&
      (is.matrix(ans$spatial) || length(object$ranef$spatial) == 1L))
    ans$spatial <- label_levels(ans$spatial, NULL,
                                length(object$ranef$spatial))

  ## Other random effects with no particular treatment. A generic effect is
  ## named by its structure matrix whatever its name (#231)
  idx <- setdiff(names(ans), gen.nm)
  
  for(x in idx) {
    if("effect_group" %in% class(object$effects[[x]])){
      if("generic" %in% class(object$effects[[x]]$effects[[1]]) &
         ! is.null(rownames(object$effects[[x]]$effects[[1]]$structure.matrix)))
        ans[[x]] <- label_levels(
          ans[[x]], rownames(object$effects[[x]]$effects[[1]]$structure.matrix),
          length(object$ranef[[x]]))
    } else
      attr(ans[[x]], 'names') <- 
        colnames(attr(model.matrix(object)$random[[x]], 'contrasts'))
  }
  
  if (has_trait_restrictions(object$effects)) {
    masks <- solution_trait_masks(object$effects,
                                  ncol(as.matrix(model.response(object$mf))))
    for (nm in names(ans)) {
      if (any(!masks[[nm]])) attr(ans[[nm]], 'trait.active') <- masks[[nm]]
    }
  }
  class(ans) <- c('ranef.breedR', 'breedR_estimates')
  return(ans)
}


#' Covariance matrix of a fitted remlf90 object
#' 
#' Returns the variance-covariance matrix of the specified random effect.
#' This method does not support fits with trait-restricted random effects.
#' Inspect the selected component in \code{object$var} instead.
#' 
#' @param object a fitted model of class \code{remlf90}
#' @param effect the structured random effect of interest
#' @param ... Not used.
#' 
#' @family extractors
#' @method vcov remlf90
#' @export
vcov.remlf90 <- function (object,
                          effect = c('spatial',
                                     'genetic',
                                     'genetic_direct',
                                     'genetic_competition',
                                     'pec'),
                          ...) {
  if (has_trait_restrictions(object$effects))
    stop('vcov() does not support trait-restricted fits; inspect object$var.',
         call. = FALSE)
  
  effect <- match.arg(effect)
  
  ## Check that the effect exists
  if (!effect %in% get_efnames(object$effects)) {
    stop(paste('There is no', effect, 'effect in this object.\n'))
  }


  efgroup <- vapply(object$effects, function(x) effect %in% names(x$effects), TRUE)
  if (sum(efgroup) == 1) {
    ef <- object$effects[[which(efgroup)]]$effects[[effect]]
  } else {
    ## genetic or spatial cases. TODO: Improve this.
      ef <- object$effects[[effect]]$effects[[1]]
  }
  ## TODO:
  ## Maybe there should be a method 'remlf90' for 'get_structure'
  ## with analogous behaviour as model.matrix or ranef
  ## So we can simply say:
  ## U <- get_structure(object)[[effect]]
  
  ## Underlying covariance matrix
  U <- get_structure(ef)

  ## need to invert?
  if(attr(U, 'type') == 'precision')
    U <- solve(U)
  
  ## Incidence matrix
  B <- model.matrix(object)[[effect]]
  
  ## Scaling parameter
  ## TODO: Fix this
  if (any(efgroup)) {
    sigma2 <- object$var[[names(which(efgroup))]][effect, effect]
  } else {
    sigma2 <- object$var[effect, 1]
  }
  
  V <- suppressMessages(sigma2 * B %*% U %*% Matrix::t(B))
  return(V)
}


#' @rdname extractors
#' @method residuals remlf90
#' @importFrom stats model.response
#' @export
residuals.remlf90 <- function (object, ...) {
  # TODO: to be used when na.action is included in remlf90
  #   naresid(object$na.action, res)
  # TODO: add a scale parameter to allow studentization
  #     first need to determine the right sigma for each residual
  model.response(object$mf) - fitted(object)
}

## One sentence that describes a fitted model: its random effects by their kind,
## read from the classes of the effects, its traits when there are several, the
## REML method, and the program that fit it when the fit holds it (#226)
model_description <- function(object) {
  ## a trait without a name (an expression in cbind()) goes by its number
  response <- as.matrix(model.response(object$mf))
  traits <- colnames(response)
  if (is.null(traits)) traits <- character(ncol(response))
  traits <- ifelse(nzchar(traits), traits, seq_along(traits))

  describe_group <- function(nm) {
    group <- object$effects[[nm]]
    is_a <- function(cl) any(vapply(group$effects, inherits, TRUE, cl))
    kind <-
      if (is_a('additive_genetic_competition'))
        'additive genetic direct and competition effects'
      else if (is_a('additive_genetic_animal')) 'additive genetic effect'
      else if (is_a('permanent_environmental_competition'))
        'permanent environmental competition effect'
      else if (is_a('ar')) 'spatial AR effect'
      else if (is_a('splines')) 'spatial splines effect'
      else if (is_a('blocks')) 'spatial blocks effect'
      else if (is_a('generic')) paste('generic effect', nm)
      else paste('random effect', nm)
    ## the traits the argument `traits` restricts the effect to
    active <- group$trait.active
    if (is.null(active) || all(active)) return(kind)
    paste(kind, 'on', paste(traits[active], collapse = ', '))
  }

  random <- names(object$effects)[
    vapply(object$effects, effect_type, '') == 'random']
  items <- c(if (length(random)) vapply(random, describe_group, '')
             else 'fixed effects only',
             if (!is.null(object$hetres)) 'heterogeneous residual variances')
  n <- length(items)
  if (n > 1L)
    items <- paste(paste(items[-n], collapse = ', '), 'and', items[n])

  version <- object$reml$version
  has_version <- length(version) == 1L && !is.na(version) && nzchar(version)
  how <- c(if (!is.null(object$method))
             paste('by', c(ai = 'AI-REML', em = 'EM-REML')[[object$method]]),
           if (has_version) paste('with', version))

  paste0(if (length(traits) > 1L)
           paste0('Multi-trait (', paste(traits, collapse = ', '), ') linear')
         else 'Linear',
         if (length(random)) ' mixed',
         ' model with ', items,
         if (length(how)) paste(c(', fit', how), collapse = ' '))
}


#' @rdname extractors
#' @method summary remlf90
#' @importFrom stats logLik AIC BIC
#' @export
summary.remlf90 <- function(object, ...) {
  
  # If this is a submitted job, return the corresponding qstat object
  # instead of a summary.remlf90 object
  if( exists('id', object) ) {
    # Submitted Job
    return(breedR.qstat(object))
  } 
  
  # Literal description of the model
  title <- model_description(object)
  
  # Formula
  fml.spec <- names(object$components)[unlist(object$components)]
  # deparse() breaks a long formula into several lines
  fml <- paste(trimws(deparse(attr(object$mf, 'terms'))), collapse = ' ')
  fml <- paste(c(fml, fml.spec), collapse = ' + ')
  
  # Coefficients
  # TODO: How to avoid showing the unused levels
  coef <- splat(rbind)(lapply(object$fixed, splat(rbind)))
#   colnames(coef) <- c('Estimate')
  
  # Model fit measures
  # AIC and BIC might fail if logLik fails to retrieve
  # appropriate df or nobs attributes
  llik <- logLik(object)
  AICframe <- data.frame(AIC = tryCatch(AIC(llik), 
                                        error = function(e) object$fit$AIC), 
                         BIC = tryCatch(BIC(llik),
                                        error = function(e) 'unknown'),
                         logLik = as.vector(llik),
#TODO                          deviance = dev[["ML"]],
#                          REMLdev = dev[["REML"]],
                         row.names = "")
  
  ## Variance components
  ## Either a numeric matrix (1 trait)  - !is.list
  ## or a matrix of matrices (>1 trait) - is.list && is.matrix
  ## or a list of matrices (>1 trait, em: no SE) - !is.matrix
  if (is.list(object$var) && is.matrix(object$var)) {
    ## multiple-trait case: a 2-col (est; SE) matrix of covariance matrices

    ## transform the list of est and se symmetric matrices into a data.frame
    ## with values from lower triangule only
    varnm_df <- function(x, nm) lmat2df(object$var[nm, ], nm)
    
    ## list of data-frames with variance estimates and SE
    var_ldf <- lapply(rownames(object$var), varnm_df, x = object$var)
    
    object$var <- splat(rbind)(var_ldf)
  }
  
  ans <- c(object, 
           model.description = title, 
           formula = fml,
           model.fit = list(AICframe),
           coefficients = list(coef)
           )
  class(ans) <- 'summary.remlf90'
  ans
}



## The variance components of a summary, with the notes needed to read them:
## printed by both print methods below
print_variance_components <- function(x, digits, ...) {
  cat("\nVariance components:\n")
  print(x$var, quote = FALSE, digits = digits, ...)
  if (has_trait_restrictions(x$effects)) {
    omitted <- vapply(names(x$effects), function(nm) {
      active <- x$effects[[nm]]$trait.active
      if (is.null(active)) return('')
      paste0(nm, ' on ', paste(names(active)[!active], collapse = ', '))
    }, '')
    cat('\nAbsent random effects: ', paste(omitted[nzchar(omitted)], collapse = '; '),
        '.\nNA for these combinations means not fitted.\n', sep = '')
  }
  
  ## heterogeneous residual variances replace the Residual row above
  if (!is.null(x$hetres)) {
    cat("\nResidual variance model: log(var(e)) = a0 + a1*X1 + ...\n")
    print(x$hetres, digits = digits, ...)
  }
}


## A short description of the fit; summary() gives the rest (#184)
#' @method print remlf90
#' @export
print.remlf90 <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  
  # If this is a submitted job, return the corresponding qstat object
  # instead of a summary.remlf90 object
  if( exists('id', x) ) {
    # Submitted Job
    return(print(breedR.qstat(x)))
  } 
  
  s <- summary(x)
  cat(s$model.description, '\n')
  cat("Formula:", s$formula,"\n")
  if(!is.null(x$call$data))
    cat("   Data:", deparse(x$call$data),"\n")
  if(!is.null(x$call$subset))
    cat(" Subset:", x$call$subset,"\n")
  print(s$model.fit, digits = digits)
  
  ## only the spatial component has parameters
  parl <- Filter(length, get_param.remlf90(x))
  if (length(parl)) {
    cat("\nParameters of special components:\n")
    for (comp.nm in names(parl))
      for (par.nm in names(parl[[comp.nm]]))
        cat(comp.nm, ': ', par.nm, ': ',
            paste(parl[[comp.nm]][[par.nm]], collapse = ' '), '\n', sep = '')
  }
  
  print_variance_components(s, digits = digits, ...)
  cat("\nFixed effects and further details: summary()\n")
  
  invisible(x)
}



## AIREMLF90 reports three numbers for each OPTION se_covar_function: the
## plug-in value of the function at the REML solution ('mean'), and the mean
## and standard deviation of the draws it takes from the asymptotic
## distribution of the variance components ('sample mean', 'sample sd').
## The plug-in value is the estimate; the sampling SD is its standard error.

## Divergence beyond this fraction of the sampling SD is worth flagging.
## The Monte Carlo standard error of the sample mean is sd/sqrt(5000), about
## 0.014 sd, so a tenth of a SD is well beyond mere sampling noise.
funvars_divergence_tol <- 0.1

## Reshape the 3 x n matrix of parsed functions into the printed table
funvars_table <- function(funvars) {
  ans <- t(funvars)
  colnames(ans) <- c("Estimate", "Sample Mean", "S.E.")
  ans
}

## Which functions have a sample mean far away from the plug-in estimate?
## Compare multiplicatively rather than scaling the gap by the SD, which
## would give NaN whenever the sampling SD is zero.
funvars_divergent <- function(funvars, tol = funvars_divergence_tol) {
  if (!length(funvars)) return(logical(0))
  ans <- abs(funvars['mean', ] - funvars['sample mean', ]) >
    tol * funvars['sample sd', ]
  ans[is.na(ans)] <- FALSE
  ## indexing a single-column matrix by row drops the column name
  stats::setNames(ans, colnames(funvars))
}

## Which functions has the backend reported as NaN, Inf or -Inf? NA (a capped
## fit, #40) is not a value the backend reported, so it does not count.
funvars_nonfinite <- function(funvars) {
  if (!length(funvars)) return(logical(0))
  colSums(is.nan(funvars) | is.infinite(funvars)) > 0
}


## This is modeled a bit after  print.summary.lm :
#' @method print summary.remlf90
#' @importFrom stats printCoefmat
#' @export
print.summary.remlf90 <- function(x, digits = max(3, getOption("digits") - 3),
                                  correlation = TRUE, symbolic.cor = FALSE,
                                  signif.stars = getOption("show.signif.stars"), ...) {
  
  cat(x$model.description, '\n')
  if(!is.null(x$formula))
    cat("Formula:", x$formula,"\n")
  if(!is.null(x$call$data))
    cat("   Data:", deparse(x$call$data),"\n")
  if(!is.null(x$call$subset))
    cat(" Subset:", x$call$subset,"\n")
  print(x$model.fit, digits = digits)

  parl <- get_param.remlf90(x)
  if (!is.null(parl)){
    cat("\nParameters of special components:\n")  
    for (i in seq_along(parl)) {
      for (j in seq_along(parl[[i]])) {
        comp.nm <- ifelse(j==1,
                          paste0(names(parl)[i], ':'),
                          paste(character(nchar(names(parl)[i]) + 1),
                                collapse = ''))
        model.nm <- paste0(names(parl[[i]])[j], ':')
        cat(comp.nm, model.nm, parl[[i]][[j]])
      }
    }
  }
  cat("\n")

  print_variance_components(x, digits = digits, ...)

  if (length(x$funvars)) {
    cat("\nFunctions of variance components:\n")
    print(funvars_table(x$funvars), quote = FALSE, digits = digits, ...)
    div <- funvars_divergent(x$funvars)
    if (any(div)) {
      cat("\nNote: for ", paste(names(div)[div], collapse = ", "),
          " the Sample Mean departs from the Estimate.\n",
          "  The S.E. is obtained by drawing the variance components from their\n",
          "  asymptotic distribution at the REML solution and evaluating the\n",
          "  function at each draw. When it is non-linear, the mean of those draws\n",
          "  need not equal the function of the means. A variance can be drawn\n",
          "  negative, and a draw where the function is undefined counts as 0.\n",
          "  Both tend to grow with the S.E., so a gap here means the variance\n",
          "  components are poorly determined: read the S.E. as indicative only.\n",
          sep = "")
    }
    nf <- funvars_nonfinite(x$funvars)
    if (any(nf)) {
      cat("\nNote: for ", paste(names(nf)[nf], collapse = ", "),
          " the backend reported a non-finite value (NaN, Inf or -Inf).\n",
          "  An Estimate of Inf or -Inf means the function is infinite at the REML\n",
          "  solution, e.g. its denominator is zero there; an Estimate of NaN means it\n",
          "  is undefined there. A Sample Mean or S.E. that is not finite means the\n",
          "  function was infinite at some draws of the variance components, so its\n",
          "  S.E. is not available. A draw where the function is undefined counts as 0.\n",
          "  Check the formula given to OPTION se_covar_function.\n", sep = "")
    }
  }

  cat('\nFixed effects:\n')
  printCoefmat(x$coefficients)
  invisible(x)
}
