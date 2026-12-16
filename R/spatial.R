#' Build a spatial model
#' 
#' Check conformity of arguments and return a \code{spatial} object.
#' 
#' @inheritParams random
#' @inheritParams build_grid
#' @return A list with elements \code{coordinates}, \code{incidence.matrix},
#'   \code{structure.matrix} and \code{structure.type}, which is a string
#'   indicating either \code{covariance} or \code{precision}.
spatial <- function(coordinates, incidence, covariance, precision) {
  
  mc <- match.call()
  arg.list <- as.list(mc)[-1]
  
  ## check conformance
  if (nrow(coordinates) != nrow(incidence))
    stop('The incidence matrix should have as many rows as observations.')
  
  ## Build the random effect, and further specify the spatial class
  random.args <- lapply(arg.list[-1], eval, parent.frame())
  ans <- do.call('random', random.args)
  ans$coordinates <- coordinates
  class(ans) <- c('spatial', class(ans))

  return(ans)
}



#' Lattice of spatial locations
#' 
#' Returns a list row and column coordinates of observations
#' 
#' @inheritParams build_grid
#' @return list of row and column coordinates of spatial units
#'   
#'   This functions converts observational coordinates into spatial coordinates.
#'   While in a observational dataset there can possibly be many or missing 
#'   observations at one single location, this function returns the list of row
#'   and column coordinates of a grid which contains all the observations
loc_grid <- function (coordinates, autofill) {
  # Sorted coordinates of rows and columns where there are
  # at least one observation (or missing)
  pos <- lapply(as.data.frame(coordinates),
                function(x) sort(unique(as.numeric(x))))
  
  if( autofill ) {
    # Check wether there are full rows or columns missing
    pos <- mapply(fill_holes, pos, c('rows', 'columns'),
                  SIMPLIFY = FALSE)
  }
  # Otherwise, the positions are taken in order as if the 
  # spacing was regular
  
  return(pos)
}



#' Find and fill all the holes in a vector
#' 
#' @param x numeric. Vector of increasing coordinates.
#' @param label character. A name like 'rows' or 'x'.
#' @importFrom stats quantile median
fill_holes <- function(x, label) {
  
  if(length(x) > 1){
    # Distance between lines of individuals
    dif <- diff(x)
    
    # The grid as fine as the two closest positions must not be too large:
    # positions that differ by rounding error would make a spacing of that
    # size and ask for billions of lines (#209)
    n.lines <- diff(range(x)) / min(dif) + 1
    max.lines <- max(MAX_GRID_LINES, MAX_GRID_LINES_PER_POSITION * length(x))
    if (n.lines > max.lines) {
      i <- which.min(dif)
      stop('The two closest ', label, ', ', x[i], ' and ', x[i + 1], ', are ',
           format(dif[i], digits = 3), ' apart, so the grid would need ',
           format(n.lines, digits = 3), ' ', label, ' for ', length(x),
           ' different positions, more than the ',
           format(max.lines, scientific = FALSE), ' that breedR builds. ',
           'If positions differ only by rounding error, round the coordinates ',
           'first.', call. = FALSE)
    }
    
    # Check whether there is a "regular spacing"
    # defined as the spacing between at least 60% of the individuals
    if( !isTRUE(all.equal(diff(quantile(dif, probs = REGULAR_GRID_QUANTILE_RANGE)),
                          0, check.attributes = FALSE)) )
      stop("This does not seem to be a regular grid.\n",
           "The spacing between ", label, " should be the same for ",
           "at least the 60% of the cases.\n",
           "You can override this check with autofill = FALSE.\n")
    
    # Otherwise, the grid spacing can be defined as the median sepparation
    sep <- median(dif)
    
    # Every gap must be a whole number (at least one) of spacings (#190)
    k <- round(dif / sep)
    off <- which(k < 1 | abs(dif - k * sep) > sqrt(.Machine$double.eps) * dif)
    if (length(off)) {
      shown <- head(off, 5L)
      stop('Some ', label, ' are not a whole number of spacings (', format(sep),
           ') apart: ', paste(x[shown], 'and', x[shown + 1], collapse = ', '),
           if (length(off) > 5L) paste0(', and ', length(off) - 5L, ' more'),
           '. Correct these coordinates.', call. = FALSE)
    }
    
    # Check whether there are some "holes"
    if( !isTRUE(all.equal(min(dif), max(dif))) ) {
      holes <- which(k > 1)
      # Number of empty lines in each hole
      hole_sizes <- k[holes] - 1
      
      for( i in seq_along(holes) ) {
        x <- fill_hole(x, holes[i], hole_sizes[i] , sep, label)
        holes <- holes + hole_sizes[i]
      }
    }
  }
  
  return(x)
}


# Fill a hole in a given position
fill_hole <- function(x, idx, n, sep, label) {
  filling <- x[idx] + sep*(1:n)
  if( !isTRUE(all.equal(x[idx + 1], x[idx] + sep*(n+1))) )
    stop(paste('There is a hole in the', label,
               'which is not a multiple of the',
               'separation between individuals.\n',
               'Please introduce missing observations',
               'as needed and use autofill = FALSE\n'))
  return(c(head(x, idx), filling, tail(x, -idx)))
}


#' Build an encompassing grid
#' 
#' Build the minimal regularly-spaced grid containing a given set of points.
#' 
#' Note that \code{autofill = FALSE} virtually removes the empty lines,
#' considering the spacing as constant.
#' 
#' With \code{autofill = TRUE}, each coordinate must be a whole number of
#' spacings from the previous one, and the spacing is that of most positions; a
#' position that is not is refused. So are positions that differ only by
#' rounding error, as computed coordinates can: round them first.
#' 
#' @param coordinates two-column matrix-like set of row and column coordinates 
#'   of observational units
#' @param autofill logical. If TRUE (default) it will try to fill missing rows
#'   or columns with missing observations. Otherwise, will treat individuals as
#'   neighbours even if they are across an empty line.
#'   
#' @return The parameters defining the grid, and the index of the observed 
#'   coordinates in the grid seen as a vector. More specifically, \describe{ 
#'   \item{origin}{the coordinates of the \emph{first} (with smallest row and 
#'   column values) point in the grid} \item{step}{the separation between rows 
#'   and columns} \item{length}{the number of points in each dimension} 
#'   \item{idx}{the index of each observation in the vectorized grid} }
build_grid <- function (coordinates, autofill = TRUE) {
  
  stopifnot(ncol(coordinates) == 2)
  
  ## Original coordinates
  coord0 <- as.data.frame(coordinates)
  
  ## spatial locations by rows and columns
  ## possibly with automatic filling of empty rows or columns
  pos <- loc_grid(coord0, autofill)
  
  # The coordinates as factors allows to find easily the number of 
  # different x and y positions, and the ordering
  coord <- as.data.frame(mapply(factor,
                                coord0,
                                pos,
                                SIMPLIFY = FALSE))
  
  # Number of different locations in rows and cols
  pos.length <- vapply(pos, length, 1)
  
  # Spacing between trees in rows and columns
  # If autofill, then diff(x) is constant and equal to its min
  # If !autofill, then there might be some holes and the spacing
  # should be defined as the minimal separation.
  pos.step <- vapply(pos, function(x) min(diff(x)), 1)
  
  # Map data coordinates with corresponding index of the Q matrix
  # Vectorized 2D-to-1D index conversion using column-major arithmetic,
  # avoiding allocation of a full nx*ny matrix and row-wise apply() loop.
  # For a 100x100 grid this eliminates a 10,000-element matrix allocation
  # and 10,000 R function calls, replacing them with a single vectorized op.
  coord_int <- sapply(coord, as.integer)
  ord <- coord_int[, 1] + (coord_int[, 2] - 1L) * pos.length[1]
  
  ## Check for regular grid
  # if regular, n_x \times n_y ~ n_obs
  # if irregular, n_x \times n_y ~ n_obs^2
  # We assume it is regular if
  # n_x \times n_y < n_obs + (n_obs^2 - n_obs)/4
  looks.irregular <- prod(pos.length) > nrow(coordinates)*(nrow(coordinates) + 3)/4
  
  return(list(origin   = vapply(pos, head, 1, 1),
              step     = pos.step,
              length   = pos.length,
              idx      = ord,
              regular  = !looks.irregular,
              autofill = autofill))
}