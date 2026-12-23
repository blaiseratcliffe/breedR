# sp::coordinates() is an S4 function
# Register the S3 classes from breedR as S4 classes
setOldClass('breedR')
setOldClass('remlf90')
setOldClass('effect_group')
setOldClass(c('blocks', 'spatial'))
setOldClass(c('ar', 'spatial'))
setOldClass(c('splines', 'spatial'))
setOldClass(c('additive_genetic_competition',
              'additive_genetic', 'genetic',
              'competition', 'spatial'))
setOldClass(c("permanent_environmental_competition",
              "competition", "spatial"))

#' breedR coordinates methods
#' 
#' @param obj an object of the corresponding class
#' @param object an object of the corresponding class
#' @param value the coordinates to assign: a matrix or data frame with two
#'   columns, or another object that \code{\link[sp]{coordinates}} can read, with
#'   one row for each record of the fit, in the order of the data. In a matrix or
#'   data frame, a record without a location has \code{NA}.
#' @param ... not used.
#' @section Fitted models:
#' A model with a spatial or a competition effect has the coordinates that were
#' given for that effect. They are part of the fit: \code{coordinates(x) <- value}
#' leaves them as they are, with a message.
#'
#' Any other fit has no coordinates, and \code{coordinates(x) <- value} gives it
#' those of its records, for \code{\link[=plot.remlf90]{plot}()},
#' \code{\link{variogram}()} and \code{\link{neighbour_residuals}()}. The rows of
#' \code{value} are matched with the records by position, not by name. There must
#' be one for each record, in the order of the data: also for a record without a
#' phenotype, and only one, not one for each trait, in a multi-trait fit. Another
#' number of rows is an error, but rows in another order are not noticed.
#' Coordinates that were assigned are replaced by assigning others.
#'
#' In a matrix or data frame, a record without a location has \code{NA} in one or
#' both of its coordinates. If no record has a location, that is an error.
#' \code{plot()} does not draw such a record, and printing the plot warns that
#' rows were removed. \code{variogram()} leaves it out, with a message, and for
#' \code{neighbour_residuals()} it has no neighbours and is the neighbour of no
#' tree. Values given to these functions in \code{z} are still one for each
#' record, and \code{plot()} takes no \code{NA} in them.
#'
#' @name coordinates_breedR
#' @family metagene
#' @import sp
NULL

#' @importFrom methods setOldClass setMethod
#' @rdname coordinates_breedR
#' @export
setMethod('coordinates', signature = 'breedR', 
          function(obj, ...) {
            # if( !obj$components$spatial ) {
            ## Watch out. It can be not spatial, but have coordinates
            ## assigned with coordinates <- 
            
            ## effect_groups in the list of effects
            eg.idx <- which(lapply(obj$effects, effect_type) == 'random')
            
            ## Coordinates of each one (if any)
            ## But only those with some 
            coord.lst <- lapply(obj$effects[eg.idx], coordinates)
            coord.lst <- coord.lst[vapply(coord.lst, length, 0) > 1]
            
            if (length(coord.lst) == 0) {
              ## Check for an specific list item
              if ('coordinates' %in% names(obj)) {
                coord.lst <- list(obj$coordinates)
              } else {
                ## If none was found, give a message and return NULL
                message("This breedR object has no spatial structure.\n")
                return(invisible(NULL))
              }
            }
            
            ## If there are several sets of coordinates,
            ## check that they are the same
            if ((nc <- length(coord.lst)) > 1) {
              for (i in 2:nc){
                if (!isTRUE(all.equal(coord.lst[[1]], coord.lst[[i]])))
                  stop(paste('There are different coordinate sets in the model components.',
                             'I do not know which one to use.'))
              }
            }
            
            ## Take the first element as a representative
            coord.lst <- coord.lst[[1]]
            
            return(coord.lst)
          }
)

#' @rdname coordinates_breedR
#' @export
setMethod('coordinates<-', signature = 'breedR', 
          function(object, value) {
            ## A record without a location has NA, which sp::coordinates()
            ## refuses: it checks the other values, with 0 in place of the NA
            na <- NULL
            if (is.data.frame(value) || is.matrix(value)) {
              m <- as.matrix(value)
              ## The empty columns of a file are read as logical NA
              if ((is.numeric(m) || (is.logical(m) && all(is.na(m)))) &&
                  any(na <- is.na(m)))
                value <- replace(m, na, 0)
            }

            # sp::coordinates() performs some sanity checks
            # like coords to be positive integers, not NA, etc.
            cc <- as.data.frame(sp::coordinates(value))
            if (any(na)) cc[na] <- m[na]
            
            ## The coordinates of a spatial or a competition effect are part
            ## of the fit and stay. Those assigned here are an item of their
            ## own, which another assignment replaces
            own <- object
            own$coordinates <- NULL
            if (is.null(suppressMessages(coordinates(own)))) {
              ## The records are matched with their coordinates by position
              if (nrow(cc) != nrow(object$mf))
                stop('The coordinates must have one row for each record of ',
                     'the fit, in the same order: there are ', nrow(cc),
                     ' rows and ', nrow(object$mf), ' records.', call. = FALSE)
              if (any(na) && !any(complete.cases(cc)))
                stop('No record has a location: every row of the coordinates ',
                     'has a missing value.', call. = FALSE)
              object$coordinates <- cc
            } else {
              ## This object already has coordinates
              ## give message and do nothing
              message("This breedR object already has coordinates.\n")
            }
            return(object)
          }
)


#' @rdname coordinates_breedR
setMethod('coordinates', signature = 'effect_group',
          function(obj, ...) {
            
            ## Spatial effects within this group
            sp.idx <- vapply(obj$effects, inherits, TRUE, 'spatial')
            
            ## Coordinates of each one
            coord.lst <- lapply(obj$effects[sp.idx], coordinates)
            
            if (length(coord.lst) == 1)
              coord.lst <- coord.lst[[1]]
            
            return(coord.lst)
          }
)

#' @rdname coordinates_breedR
setMethod('coordinates', signature = 'spatial',
          function(obj, ...) {
            obj$coordinates
          }
)
