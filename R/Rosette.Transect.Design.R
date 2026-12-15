#' @include generic.functions.R
#' @include Line.Transect.Design.R
#' @importFrom methods validObject

#' @title Class "Rosette.Transect.Design" extends Class "Line.Transect.Design"
#'
#' @description Class \code{"Rosette.Transect.Design"} is an S4 class detailing
#' a rosette line transect design, in which line transects are flown as petals
#' from a central launch site (e.g. by an unmanned aerial vehicle). See
#' \code{\link{make.design}} for details of the "rosette" and "rosettezigzag"
#' designs.
#' @name Rosette.Transect.Design-class
#' @title S4 Class "Rosette.Transect.Design"
#' @slot petals number of petals per rosette.
#' @slot petal.length length of the radial sides of each petal.
#' @slot petal.angle apex angle of each petal (degrees).
#' @slot petals.per.flight number of petals flown in a single flight.
#' @slot hub.exclusion radius around the rosette centre within which radial
#' lines are not surveyed ("rosette" designs only). Defaults to
#' truncation / tan(theta/2), theta being the smaller of the petal and gap
#' angles.
#' @slot centre.design how rosette centres are located: "systematic",
#' "random" or "sites".
#' @slot launch.sites candidate launch sites (sf points) for
#' \code{centre.design = "sites"}.
#' @slot min.spacing optional minimum distance between rosette centres for
#' \code{centre.design = "random"} or \code{"sites"}.
#' @slot zigzag.spacing distance along the petal axis between successive
#' zigzag turns ("rosettezigzag" designs only).
#' @slot zigzag.offset minimum distance between consecutive zigzag legs
#' ("rosettezigzag" designs only).
#' @slot zigzag.turns either "offset" or "shared" ("rosettezigzag" designs
#' only).
#' @slot seg.threshold minimum percentage of a rosette's footprint that must
#' fall inside the region for the rosette to be kept.
#' @section Methods:
#' \describe{
#'  \item{\code{generate.transects}}{\code{signature=(object = "Line.Transect.Design", quiet = FALSE, ...)}:
#'  generates a set of transects from the design.}
#' }
#' @keywords classes
#' @seealso \code{\link{make.design}}
#' @export
setClass(Class = "Rosette.Transect.Design",
         representation = representation(petals = "numeric",
                                         petal.length = "numeric",
                                         petal.angle = "numeric",
                                         petals.per.flight = "numeric",
                                         hub.exclusion = "numeric",
                                         centre.design = "character",
                                         launch.sites = "ANY",
                                         min.spacing = "numeric",
                                         zigzag.spacing = "numeric",
                                         zigzag.offset = "numeric",
                                         zigzag.turns = "character",
                                         seg.threshold = "numeric"),
         contains = "Line.Transect.Design"
)

setMethod(
  f="initialize",
  signature="Rosette.Transect.Design",
  definition=function(.Object, region, truncation, design, line.length, effort.allocation, spacing, samplers, design.angle, edge.protocol, seg.threshold, coverage.grid, petals, petal.length, petal.angle, petals.per.flight, hub.exclusion, centre.design, launch.sites, min.spacing, zigzag.spacing, zigzag.offset, zigzag.turns){
    #Set slots
    .Object@region        <- region
    .Object@truncation    <- truncation
    .Object@design        <- design
    .Object@line.length   <- line.length
    .Object@effort.allocation <- effort.allocation
    .Object@spacing       <- spacing
    .Object@samplers      <- samplers
    .Object@design.angle  <- design.angle
    .Object@edge.protocol <- edge.protocol
    .Object@seg.threshold <- seg.threshold
    .Object@bounding.shape <- character(0)
    .Object@coverage.grid <- coverage.grid
    .Object@coverage.scores <- numeric(0)
    .Object@design.statistics <- data.frame()
    .Object@petals        <- petals
    .Object@petal.length  <- petal.length
    .Object@petal.angle   <- petal.angle
    .Object@petals.per.flight <- petals.per.flight
    .Object@hub.exclusion <- hub.exclusion
    .Object@centre.design <- centre.design
    .Object@launch.sites  <- launch.sites
    .Object@min.spacing   <- min.spacing
    .Object@zigzag.spacing <- zigzag.spacing
    .Object@zigzag.offset <- zigzag.offset
    .Object@zigzag.turns  <- zigzag.turns
    #Check object is valid (testing now done in Class constructor)
    valid <- try(validObject(.Object), silent = TRUE)
    if(inherits(valid, "try-error")){
      stop(attr(valid, "condition")$message, call. = FALSE)
    }
    # return object
    return(.Object)
  }
)
