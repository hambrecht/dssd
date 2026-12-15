#' @include Line.Transect.R
#' @importFrom methods validObject callNextMethod

#' @title Class "Rosette.Transect" extends Class "Line.Transect"
#'
#' @description Class \code{"Rosette.Transect"} is an S4 class detailing a set
#' of transects generated from a rosette design. Each rosette is one sampler
#' (one row of the \code{samplers} slot), so rosettes are the sampling units
#' used to estimate encounter rate variance. The petals and flights making up
#' each rosette are stored in additional slots.
#' @name Rosette.Transect-class
#' @title S4 Class "Rosette.Transect"
#' @slot petal.lines an sf object with one row per petal giving the on-effort
#' lines of each petal with columns \code{transect} (the rosette ID),
#' \code{strata}, \code{petal} and \code{flight}.
#' @slot flights an sf object with one row per flight giving the full flight
#' path (from and back to the rosette centre, on and off effort) with columns
#' \code{transect}, \code{strata}, \code{flight}, \code{petals} and
#' \code{length}.
#' @slot centres an sf object with the rosette centres (launch sites).
#' @slot transit the total length of straight-line moves between consecutive
#' rosette centres, per stratum. These moves are not part of the trackline,
#' which for rosette designs is the distance flown: every flight starts and
#' ends at its rosette centre, so trackline and cyclic trackline are equal.
#' @slot cyclictransit the transit length plus the move from the last rosette
#' centre back to the first, per stratum.
#' @keywords classes
#' @seealso \code{\link{make.design}}
#' @export
setClass(Class = "Rosette.Transect",
         representation = representation(petal.lines = "ANY",
                                         flights = "ANY",
                                         centres = "ANY",
                                         transit = "numeric",
                                         cyclictransit = "numeric"),
         contains = "Line.Transect")

setMethod(
  f="initialize",
  signature="Rosette.Transect",
  definition=function(.Object, ..., petal.lines = NULL, flights = NULL, centres = NULL, transit = numeric(0), cyclictransit = numeric(0)){
    .Object <- callNextMethod(.Object, ...)
    .Object@transit <- transit
    .Object@cyclictransit <- cyclictransit
    .Object@petal.lines <- petal.lines
    .Object@flights <- flights
    .Object@centres <- centres
    return(.Object)
  }
)

#' @rdname show.Transect-methods
#' @exportMethod show
setMethod(
  f="show",
  signature="Rosette.Transect",
  definition=function(object){
    callNextMethod()
    if(inherits(object@flights, "sf") && nrow(object@flights) > 0){
      cat("\n   Rosette flights:", fill = TRUE)
      cat("   ________________", fill = TRUE)
      cat("Number of rosettes: ", nrow(object@centres), fill = TRUE)
      cat("Number of flights: ", nrow(object@flights), fill = TRUE)
      cat("Maximum flight length: ", max(object@flights$length), fill = TRUE)
      cat("Mean flight length: ", mean(object@flights$length), fill = TRUE)
      cat("Flown distance (trackline): ", sum(object@trackline, na.rm = TRUE), fill = TRUE)
      cat("Moves between rosette centres: ", sum(object@transit, na.rm = TRUE), fill = TRUE)
      cat("Moves between rosette centres (cyclic): ", sum(object@cyclictransit, na.rm = TRUE), fill = TRUE)
    }
    invisible(object)
  }
)

#' @rdname plot.Transect-methods
#' @exportMethod plot
setMethod(
  f="plot",
  signature="Rosette.Transect",
  definition=function(x, y, ...){
    callNextMethod()
    if(inherits(x@centres, "sf") && nrow(x@centres) > 0){
      plot(sf::st_geometry(x@centres), add = TRUE, pch = 20)
    }
    invisible(x)
  }
)
