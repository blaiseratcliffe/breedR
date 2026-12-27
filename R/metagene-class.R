#' Metagene Data Input
#' 
#' A basic interface to the \href{http://www.igv.fi.cnr.it/noveltree/}{metagene}
#' simulator.
#' 
#' Read the output file (the one with the pedigree. Usually: insim.002) of the 
#' Metagene program, and build an object of class metagene.
#' @param fname file name of the second metagene output file (usually: 
#'   insim.002)
#' @return the data in the file as an object of class \code{metagene}
#' @section The metagene class:
#' An object of class \code{metagene} holds one population simulated by
#' Metagene: the output file as it was read, and the table of individuals that
#' it contains as a data frame. It is a list with the following elements.
#' \describe{
#'   \item{\code{file.path}}{the name of the file that was read, as given in
#'     \code{fname}.}
#'   \item{\code{file}}{a character vector with the lines of that file: the
#'     header written by Metagene, followed by the pedigree table. The header
#'     has a first line that reads as the name of the program followed by its
#'     version, the number of generations \code{Tmax}, the counts
#'     \code{Nloci_sel} and \code{Nloci_neu}, which going by their labels are
#'     numbers of loci, and summaries by locus.}
#'   \item{\code{n.traits}}{the number of simulated traits, 1 or 2.}
#'   \item{\code{n.generations}}{the number of generations after the founders
#'     (\code{Tmax} in the file). In a subset, the highest generation number
#'     among its individuals.}
#'   \item{\code{n.individuals}}{the number of individuals, founders included.}
#'   \item{\code{Data}}{a data frame with one row per individual, founders
#'     (generation 0) included, and the columns of the pedigree table: the
#'     codes of the individual and of its parents (\code{self}, \code{dad},
#'     \code{mum}), the generation \code{gen} as an ordered factor, the
#'     \code{sex}, the true breeding value \code{BV_X}, the phenotype
#'     \code{phe_X} and other variables written by Metagene. With one trait,
#'     the columns of the second trait (\code{BV_Y}, \code{Dom_Y},
#'     \code{phe_Y}, \code{indx_Y}, \code{indx_XY}) are left out.
#'     \code{\link{sim.spatial}} adds the column \code{sp_X}.}
#'   \item{\code{spatial}}{present only after \code{\link{sim.spatial}}: a list
#'     with the positions of the individuals other than the founders
#'     (\code{spatial.points}, a \code{\link[sp]{SpatialPoints}} object,
#'     without points in a subset that has only founders), the
#'     mesh used for the simulation (\code{mesh}) and the values of the
#'     simulated field at its vertices (\code{sim.field}).}
#' }
#'
#' \code{read.metagene} builds such an object from a Metagene output file. The
#' datasets \code{\link{m1}} and \code{\link{m4}} are \code{metagene} objects
#' shipped with the package, to which a spatial structure has already been
#' added.
#'
#' Besides the methods documented on this page:
#' \itemize{
#'   \item \code{$} and \code{$<-} read and write the data. \code{x$name} is
#'     the element of the list with that name if there is one, and the column
#'     of \code{Data} with that name otherwise. \code{[} selects individuals
#'     and columns of the data. See \code{\link{Extract.metagene}}.
#'   \item \code{\link{get_pedigree}} gives the pedigree.
#'   \item \code{\link{b.values}} gives the true breeding values.
#'   \item \code{\link{sim.spatial}} places the individuals on a grid and adds
#'     a spatially structured effect to the phenotype. It needs the INLA
#'     package.
#'   \item \code{\link[=coordinates_breedR]{coordinates}} gives the positions
#'     of the individuals other than the founders. It needs an object with a
#'     spatial structure.
#' }
#'
#' An object as \code{read.metagene} returns it, before
#' \code{\link{sim.spatial}} has been used, has no spatial structure.
#' \code{coordinates} stops on it with a message that says so, and \code{plot}
#' with \code{type = 'spatial'} stops as well, there being no spatial component
#' to plot. The other methods on this page, \code{$}, \code{$<-}, \code{[},
#' \code{get_pedigree} and \code{b.values} work.
#'
#' A subset that has only founders, of an object with a spatial structure, keeps
#' that structure without positions: \code{coordinates} gives a matrix without
#' rows, and \code{plot} with \code{type = 'spatial'} stops, there being nothing
#' to plot.
#' @references \url{http://www.igv.fi.cnr.it/noveltree/}
#' @family metagene
#' @examples
#' ## m1 is a metagene object shipped with breedR
#' data(m1)
#' class(m1)
#' names(m1)
#'
#' ## Size of the simulated population
#' get_ntraits(m1)
#' ngenerations(m1)
#' nindividuals(m1)
#' nindividuals(m1, exclude.founders = TRUE)
#'
#' ## The columns of the data are read directly from the object
#' names(m1$Data)
#' table(m1$gen)
#'
#' ## True breeding values, pedigree and positions in the grid
#' ## (the positions are those of the individuals other than the founders)
#' head(b.values(m1))
#' ped <- get_pedigree(m1)
#' head(coordinates(m1))
#'
#' ## Data frame of the individuals other than the founders
#' str(as.data.frame(m1))
#' @importFrom utils read.table
#' @export
#' @aliases metagene
read.metagene <- function(fname) {
  file.path = fname
  file      = readLines(con = file.path)
  data_start.idx <- grep('pedigree', file) + 1
  Data <- read.table(file      = file.path,
                     quote     = "",
                     skip      = data_start.idx,
                     col.names = scan(file=file.path,
                                    what=character(),
                                    skip=data_start.idx - 1,
                                    nlines=1,
                                    sep=','))
  t.max = as.integer(strsplit(file[grep('Tmax:', file)], '^Tmax: *')[[1]][2])
  
  # generation as factor
  # functions like max() can operate on ordered factors
  Data$gen <- factor(Data$gen, ordered=TRUE)
  
  # Number of traits (metagene handles either 1 or 2)
  # Try to guess the name of the file .001 where it reads the input parameters
  # otherwise, we try to infer it from the Data
#   fname <- strsplit(file[grep('NAME_OF_THIS_RUN', file)], c(' +'))[[1]][2]
  file1.path <- gsub('002', '001', file.path)
  if(file.exists(file1.path)){
    file1 = readLines(con=file1.path)
    n.traits <- as.integer(strsplit(file1[grep('Total_#_traits:', file1)],
                                    c(' +'))[[1]][2])
  } else {
    n.traits <- ifelse(with(Data, 
                            all(BV_Y==0) &
                            all(Dom_Y==0) &
                            all(phe_Y==0) &
                            all(indx_Y==0) &
                            all(indx_XY==0)),
                       1, 2)
  }
  if(n.traits==1) 
    Data <- Data[,-match(c('BV_Y', 'Dom_Y', 'phe_Y',
                                   'indx_Y', 'indx_XY'),
                                 names(Data))]
  
  # Number of individuals
  n.ind = max(Data$self)
  
  # Build object
  meta <- list(file.path     = file.path,
               file          = file,
               n.traits      = n.traits,
               n.generations = t.max,
               n.individuals = n.ind,
               Data          = Data)
  attr(meta, 'data.starting.line') <- data_start.idx
  class(meta) <- 'metagene'  
  return(meta)
}


#' @method summary metagene
#' @param object a metagene object
#' @describeIn read.metagene summary of a metagene object: statistics of the
#'   breeding values and of the phenotypes of the first trait, for all the
#'   individuals, by generation if the highest is 2 or more, and by sex. The
#'   tables of phenotypes for all the individuals and by sex are without the
#'   founders. Missing breeding values and phenotypes are left out of the
#'   statistics, and a table with any has their number in the column
#'   \code{"NA's"}. Without individuals the tables have no rows.
#' @importFrom stats sd var
#' @export
summary.metagene <- function(object, ...) {
#   attach(x)
  # Statistics of the values that are not missing, taken by name: where some are
  # missing, summary() has one element more
  xsummary <- function(x) {
    # a column with missing values only can be logical
    if(is.logical(x)) x <- as.numeric(x)
    values <- c(summary(x),
                'SD'=stats::sd(x, na.rm=TRUE),
                'Var'=stats::var(x, na.rm=TRUE))
    c(values[c('Mean', 'SD', 'Var', 'Min.', '1st Qu.', 'Median', '3rd Qu.',
               'Max.')],
      "NA's"=sum(is.na(x)))
  }
  # A table with a row for each group, and without rows if there are no
  # individuals. The number of missing values is shown only in a table with any
  by.group <- function(x, group) {
    tab <- if(length(x) == 0 && length(group) == 0)
      rbind(xsummary(0))[0, , drop = FALSE]
    else
      do.call(rbind, tapply(x, group, xsummary))
    if(any(tab[, "NA's"] > 0)) tab
    else tab[, colnames(tab) != "NA's", drop = FALSE]
  }

  breeding.values <- list(
    global = by.group(object$BV_X, rep(1, object$n.individuals)),
    generation = by.group(object$BV_X, object$gen),
    sex = by.group(object$BV_X, object$sex)
  )

  # Exclude founders except for generation-specific results
  object.noF <- object[object$gen!=0,]
  phenotype <- list(
    'global (exc. founders)' = by.group(object.noF$phe_X,
                                        rep(1, object.noF$n.individuals)),
    generation = by.group(object$phe_X, object$gen),
    'sex (exc. founders)' = by.group(object.noF$phe_X, object.noF$sex)
  )

  # If only 1 generation, don't split by generation
  if(object$n.individuals == 0 || object$n.generations < 2) {
    breeding.values <-
      breeding.values[-which(names(breeding.values)=='generation')]
    phenotype <-
      phenotype[-which(names(phenotype)=='generation')]
  }
  
  # Has spatial structure?
  is.spatial <- exists('sp_X', where = as.environment(object$Data))
  
  summeta <- list(file.path       = object$file.path,
                  file            = object$file,
                  n.traits        = object$n.traits,
                  n.generations   = object$n.generations,
                  n.individuals   = object$n.individuals,
                  Data            = object$Data,
                  breeding.values = breeding.values,
                  phenotype       = phenotype,
                  is.spatial      = is.spatial)
  class(summeta) <- 'summary.metagene'  
  return(summeta)
}

#' @method print summary.metagene
#' @describeIn read.metagene print summary method. The heritabilities are the
#'   variance of the true breeding values over that of the phenotypes, both of the
#'   same individuals: those with a missing breeding value or phenotype are in
#'   neither. The founders are in the tables of breeding values and in neither
#'   variance of a heritability, as Metagene simulates no phenotype for them:
#'   generation 0, and a sex with founders only, give \code{NA}. The
#'   heritabilities of the whole population and of each sex take the generations
#'   together, so that their variances include the differences between the means
#'   of the generations.
#' @export
print.summary.metagene <- function(x, ...) {
  cat('Metagene simulated dataset\n===========================\n')
  cat('Number of individuals: ', format(x$n.individuals, width=4),  '\n')
  cat('Number of traits     : ', format(x$n.traits, width=4),       '\n')
  if(isTRUE(x$n.traits == 2))
    cat('Trait summarised     :  the first one (BV_X and phe_X)\n')
  cat('Number of generations: ', format(x$n.generations, width=4),  '\n')
  cat('Spatial structure    : ', ifelse(x$is.spatial, 'Yes', 'No'), '\n')
  cat('Selection strategy: (Warning: fixed info)\t
      diagonal; 10+10 descendants per mating; select best 80+80\n')
  if(x$n.individuals == 0) {
    cat('\nThere are no individuals to summarise.\n')
    return(invisible())
  }
  cat('\nBreeding values: ##########################\n')
  for(i in seq_along(x$breeding.values)){
    cat(names(x$breeding.values)[i], ':\n')
    print(x$breeding.values[[i]])
  }
  cat('\nPhenotypic values: ########################\n')
  for(i in seq_along(x$phenotype)){
    cat(names(x$phenotype)[i], ':\n')
    print(x$phenotype[[i]])
  }
  cat('\nHeritability: #############################\n')
  # Both variances of a ratio are those of the same individuals: the ones with a
  # breeding value and a phenotype, which Metagene does not simulate for the
  # founders
  offspring <- which(x$Data$gen != 0 &
                       !is.na(x$Data$BV_X) & !is.na(x$Data$phe_X))
  groups <- list(global     = rep(1, nrow(x$Data)),
                 generation = x$Data$gen,
                 sex        = x$Data$sex)[names(x$breeding.values)]
  for(i in seq_along(groups)){
    cat(names(x$phenotype)[i], ':\n')
    # NA for a group where no individual has a phenotype
    h2 <- tapply(offspring, factor(groups[[i]])[offspring], function(k)
      stats::var(x$Data$BV_X[k]) / stats::var(x$Data$phe_X[k]))
    print(if(names(groups)[i] == 'global') as.vector(h2) else h2)
  }
}

#' Plot method for metagene objects
#' 
#' 
#' @param type character. If 'default', the empirical density of the breeding
#'   and phenotypic values will be represented by generation. If 'spatial', the
#'   map of the spatial component will be plotted.
#' @method plot metagene
#' @import ggplot2
#' @describeIn read.metagene plots either genetic and phenotypic values, or the
#'   spatial component of the phenotype. Pass further
#'   \code{\link[ggplot2]{ggplot}} layers in ...
#' @export
plot.metagene <- function(x, type = c('default', 'spatial'), ...) {
#   dat <- data(x)
  type <- match.arg(type)
  
  if(type == 'spatial') {
    stopifnot('spatial' %in% names(x))
    if(nrow(coordinates(x)) == 0)
      stop("There is nothing to plot: the object has no individuals other than ",
           "founders, and founders have no position.", call. = FALSE)
    spdat <- with(as.data.frame(x),
                  data.frame(irow, icol, z = sp_X,
                             model = 'spatial'))
    p <- spatial.plot(spdat, scale = 'div') + 
      facet_wrap(~ model)
  }
  else {
    dat <- data.frame(label=rep(c('genotype', 'phenotype'),
                                each = nindividuals(x)),
                      generation = rep(factor(x$gen), 2),
                      sex = rep(x$sex, 2),
                      value = c(x$BV_X, x$phe_X))
    p <- ggplot(dat, aes_string(x = "value", fill = "label")) +
      geom_density(alpha=.3) +
      facet_grid(generation~.) +
      labs(x = "Value by generation")
  }
  
  if( !missing(...) ) {
    p <- p + ...
  }
  
  p
}

#### Interface functions ####

#' @describeIn read.metagene gets the number of traits
#' @export
get_ntraits.metagene <- function(x, ...) {
  return(x$n.traits)
}

#' @describeIn read.metagene gets the number of generations
#' @export
ngenerations.metagene <- function(x, ...) {
  return(x$n.generations)
}

#' @describeIn read.metagene gets the number of individuals
#' @export
nindividuals.metagene <- function(x, exclude.founders = FALSE, ...) {
  N <- x$n.individuals
  if(exclude.founders) N = N - sum(x$gen==0)
  return(N)
}


# Coordinates are stored in non-founder data order. Place the missing rows at
# the actual founder positions, which may have changed during subsetting.
# Without a spatial structure, or with founders only, all the rows are missing.
metagene_row_coordinates <- function(x) {
  offspring <- which(x$gen != 0)
  if (!length(offspring) || !('spatial' %in% names(x))) {
    return(matrix(NA_real_, nrow(x$Data), 2L,
                  dimnames = list(NULL, c("irow", "icol"))))
  }

  points <- coordinates(x)
  if (nrow(points) != length(offspring)) {
    stop("The metagene object holds ", nrow(points), " positions for ",
         length(offspring), " non-founders.", call. = FALSE)
  }
  coord <- matrix(NA_real_, nrow(x$Data), ncol(points),
                  dimnames = list(NULL, colnames(points)))
  coord[offspring, ] <- points
  coord
}

#' Coerce to a data.frame
#' 
#' This function returns the data frame with the pedigree and phenotypes of the
#' simulated individuals.
#' 
#' @method as.data.frame metagene
#' @param x a metagene object
#' @param ... not used
#' @param exclude.founders logical: should the data.frame contain the genetic
#'   values of the founders?
#'   
#' @return returns a data frame with one row per individual, with the spatial
#'   coordinates if applicable, the pedigree information, the generation, the
#'   true breeding value, the phenotype, the sex, the spatially structured
#'   component of the phenotype and other internal metagene variables.
#' @describeIn read.metagene Coerce to a data.frame
#' @export
as.data.frame.metagene <- function(x, ..., exclude.founders = TRUE) {
  # Exclude founders if appropriate
  if(exclude.founders) y <- x[x$gen!=0, ]
  else y <- x
  
  # If it has a spatial structure, add coordinates as columns
  if('spatial' %in% names(y))
    dat = data.frame(metagene_row_coordinates(y), y$Data)
  else dat = y$Data
  
  return(dat)
}


#' Extract or replace data in a metagene object
#' 
#' @details
#' \code{x[i, ]} selects individuals, \code{x[, j]} selects columns of the
#' dataset and \code{x[i, j]} does both. With a single index, \code{x[j]}
#' selects columns, as in a data frame. The result is always a metagene object.
#'
#' The positions of the individuals are not columns of the dataset. They follow
#' the selected individuals whatever the columns selected, and
#' \code{\link[=coordinates_breedR]{coordinates}} gives them.
#'
#' A selection of columns must keep \code{self}, \code{dad}, \code{mum} and
#' \code{gen}, and is an error otherwise. The methods that read other columns
#' need them too: \code{summary}, for example, reads \code{BV_X}, \code{phe_X}
#' and \code{sex}. For any other table, select the columns from \code{x$Data},
#' the dataset itself, with the same rows as \code{x}.
#' @name Extract.metagene
#' @param x a metagene object.
#' @param name character. A variable name.
#' @param value a vector.
#' @param i individuals: a vector of row numbers, row names or logical values.
#' @param j columns of the dataset: a vector of column numbers, names or logical
#'   values.
#' @param drop ignored: the result is a metagene object also for one individual.
#' @family metagene
#' @examples
#' data(m1)
#' ## The first five descendants, with their positions
#' s <- m1[161:165, c('self', 'dad', 'mum', 'gen', 'phe_X')]
#' s$phe_X
#' coordinates(s)
NULL

#' Extract columns directly from the dataframe
#' @rdname Extract.metagene
#' @export
"$.metagene" <- function(x, name) {
  # Decide wether we asked for an element of the list
  # or an element of the dataframe
  if(name %in% names(x)) x[[name]]
  else x[['Data']][[name]]
}

#' Write columns of the dataframe
#' @rdname Extract.metagene
#' @export
"$<-.metagene" <- function(x, name, value) {
  # Decide wether we asked for an element of the list
  # or an element of the dataframe
  if(name %in% names(x)) x[[name]] <- value
  else x[['Data']][[name]] <- value
  x
}

#' Subset data
#' @rdname Extract.metagene
#' @export
"[.metagene" <- function(x, i, j, drop = FALSE) {
  coord <- metagene_row_coordinates(x)
  Data.subset <- cbind(coord, x$Data)
  # As in a data frame, a single index selects columns: x[j]
  if((nargs() - !missing(drop)) < 3) {
    if(!missing(i)) j <- i
  } else Data.subset <- Data.subset[i, , drop = FALSE]
  # update items
  y <- x
  y$Data <- Data.subset[, -(1:2)]
  # Select among the columns of the data only: the coordinates go with the rows
  if(!missing(j)) {
    y$Data <- y$Data[, j, drop = FALSE]
    dropped <- setdiff(c('self', 'dad', 'mum', 'gen'), names(y$Data))
    if(length(dropped) > 0)
      stop("A metagene object needs the columns 'self', 'dad', 'mum' and 'gen'. ",
           "This selection drops ",
           paste0("'", dropped, "'", collapse = ", "),
           ". Select the columns from x$Data instead.", call. = FALSE)
  }
  # the highest generation, as a number (gen is an ordered factor)
  gen <- as.integer(as.character(y$gen))
  y$n.generations <- if(length(gen) > 0) max(gen) else NA_integer_
  y$n.individuals <- nrow(Data.subset)
  # drop unused levels of factors
  y.factors <- which(sapply(y$Data, is.factor))
  for(var in y.factors) {
    y$Data[[var]] <- factor(y$Data[[var]], 
                            ordered=is.ordered(y$Data[[var]]))
  }
  # Keep coordinates only for the subset
  # (coordinates exclude founders)
  if('spatial' %in% names(x)) {
    coord <- Data.subset[!apply(is.na(Data.subset[, 1:2]), 1, all), 1:2]
    # SpatialPoints() needs at least one point, but can be subset to none
    if(nrow(coord) > 0)
      y$spatial$spatial.points <- sp::SpatialPoints(coord)
    else y$spatial$spatial.points <- x$spatial$spatial.points[0]
  }
  return(y)
}

#' Breeding values
#'
#' Extracts the true breeding values of the individuals of a simulated
#' population, with the variables that identify them.
#'
#' @param x a metagene object.
#' @return A data frame with one row per individual, founders included, and the
#'   columns \code{self} (code of the individual), \code{gen} (generation, 0 for
#'   the founders), \code{sex} and \code{BV_X} (true breeding value for the
#'   first trait), taken from the data of the object.
#' @family metagene
#' @examples
#' data(m1)
#' head(b.values(m1))
#' @export
b.values <- function(x) {
  stopifnot(inherits(x, 'metagene'))
  dat <- x$Data[,c('self', 'gen', 'sex', 'BV_X')]
  return(dat)
}

# # Fixed and random effects
# # Metagene simulates genetic selection, which  induces a generation effect
# # The variable sex is there, but there is no sex effect.
# # Apart from that, you can model the effects however you like.
# effects <- function(x) UseMethod('effects')
# effects.metagene <- function(x) {
#   return(list(generation = list(type = 'fixed', symbol = 'beta_g'),
#               sex = list(type = 'fixed', symbol = 'beta_s'),
#               genetic = list(type = 'random', symbol = 'u'))
#   )
# }


#### Simulate spatial structure ####

#' @importFrom stats var
#' @export
sim.spatial.metagene <- function(meta, variance = 0.5, range = 0.5, ...) {
  
  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("Pakage INLA needed for this simulating the spatial structure. Please install.",
         call. = FALSE)
  }
  
  #### Distribute the individuals (except founders) randomly in space
#   meta <- meta[meta$gen!=0,]
  founders.idx <- which(meta$gen==0)
  N <- nindividuals(meta) - length(founders.idx)
  # Try to split N into nrxnc, as square as possible
  nr <- floor(sqrt(N)); nc <- ceiling(N/nr)
  
  # Randomize individuals
  spatial.order <- sample(meta$self[-founders.idx], N)
  spatial.coord <- head(as.data.frame(node2lattice_mapping(nr, nc)), N)
  SP <- sp::SpatialPoints(spatial.coord[order(spatial.order), ])
  
  #### Simulate spatial field
  
  # The spatial unit will be the distance between consecutive trees
  
  # Generate INLA mesh
  mesh <- fmesher::fm_mesh_2d_inla(
    loc = coordinates(SP),
    cutoff = floor(.04*nr),
    offset = floor(c(.05, .2)*nr),
    max.edge = floor(c(.05, .1)*nr)
  )

  # plot(mesh)
  
  # SPDE structure The variance of the spatial effect is a proportion of the 
  # phenotype's non-genetical variance (1-h) 
  BV.var <- var(meta$BV_X[meta$gen==1])
  ph.var <- var(meta$phe_X[meta$gen==1])
  h = BV.var/ph.var     # 1-h: proportion of phenotypical variance 
                        # due to non-genetical factors
  
  sigma0 = sqrt(variance * ph.var * (1-h))  ## field std.dev.
#   # Empirical correction: I know that the simulated field will have some
#   # border effect and that the variance in the area of interest will be lower.
#   sigma0 = 1.2 + sigma0
  range0 = range*nr    ## field range (a 'range' proportion of the region size)
  # Field parameters
  kappa0 = sqrt(8)/range0
  tau0 = 1/(sqrt(4*pi)*kappa0*sigma0)
  
  # SPDE object
  spde=INLA::inla.spde2.matern(mesh,
                         B.tau=cbind(log(tau0),1,0),
                         B.kappa=cbind(log(kappa0),0,1),
                         theta.prior.mean=c(0,0),
                         theta.prior.prec=1)
  
  # Precision matrix (using the prior means of the parameters)
  Q=suppressMessages(INLA::inla.spde2.precision(spde,theta=c(0,0)))
  
  # Sample
  x=suppressWarnings(as.vector(INLA::inla.qsample(n=1,Q)))
  # str(x)
  # The mesh vertices don't coincide with the observation locations
  # The A matrix provides a mapping such that y = Ax
#   A = INLA::inla.spde.make.A(mesh, loc = coordinates(SP))
  
#   # Visualize
#   plot(mesh, rgl=TRUE, col=x,
#        color.palette=function(n) grey.colors(n, 1, 0),
#        draw.edges=FALSE, draw.segments=TRUE, draw.vertices=FALSE)
#   
#   # Project into a 100x100 matrix (only inner area)
#   proj.mat = INLA::inla.mesh.projector(mesh, xlim=c(1, nr), ylim=c(1,nc))    
    # This contains the A matrix in proj$proj$A
#   ss.matrix <- INLA::inla.mesh.project(proj.mat, field = x)
#   image(ss.matrix)
  
  # Project into the observations locations
  proj.vec = INLA::inla.mesh.projector(mesh, loc=coordinates(SP))    
  ss.vec <- INLA::inla.mesh.project(proj.vec, field = x)
#   str(ss.vec)       # Value of the simulated spatial field in the obs locs
#   summary(ss.vec)
#   var(ss.vec)      # This should be similar  to BV.var
  
  #### Reduce variability from the phenotype and insert the spatial effect
  # to preserve the heritability
  spatial.var <- var(ss.vec)
  meta$sp_X <- c(NA[founders.idx], ss.vec)
  meta$phe_X[-founders.idx] <- 
    (meta$BV_X[-founders.idx] + ss.vec) + 
    sqrt((ph.var-BV.var-spatial.var)/(ph.var-BV.var))*
    (meta$phe_X - meta$BV_X)[-founders.idx]
  
  # # These two must be similar. i.e. kept total variance.
  # var(meta$phe_X)
  # var(meta$phe_sp_X)
  
  #### Return metagene object with spatial effect ####
  
  meta[['spatial']] <- list(spatial.points=SP, mesh=mesh, sim.field=x)
  return(meta)
}

#### Spatial interface functions ####

# sp::coordinates() is an S4 function
# Register the S3 class 'metagene' as an S4 class
setOldClass('metagene')
#' @export
#' @rdname coordinates_breedR
setMethod('coordinates', signature = 'metagene', 
          function(obj, ...) {
            if(!('spatial' %in% names(obj)))
              stop("This metagene object has no spatial structure. 
                   Use sim.spatial().")
            coordinates(obj$spatial$spatial.points, ...)
          }
)

#' @section Metagene objects:
#' The coordinates of a \code{\link{metagene}} object are those at which
#' \code{\link{sim.spatial}} simulated its spatial effect, and founders have
#' none. They can be read but not replaced: \code{coordinates(x) <- value} is an
#' error for such an object.
#' @export
#' @rdname coordinates_breedR
setMethod('coordinates<-', signature = 'metagene', 
          function(object, value) {
            stop("Replacing the coordinates of a metagene object is not supported.",
                 call. = FALSE)
          }
)

#' Define mapping between a lattice and nodes
#'
#' Borrowed from INLA.
#'
#' @param nrow integer. Number of rows in the lattice.
#' @param ncol integer. Number of columns in the lattice.
#' @keywords internal
node2lattice_mapping <- function (nrow, ncol)
{
  stopifnot(nrow > 0 && ncol > 0)
  return(inla.node2lattice(seq.int(nrow * ncol), nrow, ncol))
}
node2lattice <- function (node, nrow, ncol) 
{
  stopifnot(nrow > 0 && ncol > 0)
  icol <- (node - 1) %/% nrow
  irow <- (node - 1) %% nrow
  return(list(irow = irow + 1, icol = icol + 1))
}

