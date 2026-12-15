#' Petal length for a rosette design from the flight range
#'
#' @description Calculates the petal length (the length of the radial sides of
#' each triangular petal) of a \code{"rosette"} design so that each flight uses
#' the available flight distance. The flight range of the platform (e.g. an
#' unmanned aerial vehicle) only enters a rosette design through the petal
#' length, which is then passed to \code{\link{make.design}}.
#'
#' @details Each triangular petal is flown from the rosette centre out along one
#' radial side, across the tangential side and back along the other radial
#' side, so one petal has a flight path of
#' \eqn{L (2 + 2 \sin(\alpha/2))} where \eqn{L} is the petal length and
#' \eqn{\alpha} the petal angle. With \eqn{p} petals per flight and a flight
#' distance \eqn{D} the petal length is
#' \deqn{L = D / (p (2 + 2 \sin(\alpha/2))).}
#' With the values of Linchant et al. (2023), 40 km per flight, two petals per
#' flight and a 30 degree petal angle, this gives a petal length of about 8 km.
#'
#' The flight distance should be the distance available for the petals
#' themselves, i.e. excluding climb, landing and any reserve.
#'
#' @param flight.distance distance that can be flown in one flight (in the
#' units of the survey region).
#' @param petals.per.flight number of petals flown in a single flight.
#' @param petal.angle apex angle of each petal in degrees.
#' @return the petal length, in the units of \code{flight.distance}.
#' @references Linchant, J., Lejeune, P., Quevauvillers, S., Vermeulen, C.,
#' Brostaux, Y., Lhoest, S. & Michez, A. (2023). Evaluation of an innovative
#' rosette flight plan design for wildlife aerial surveys with UAS. Drones, 7,
#' 208. \doi{10.3390/drones7030208}
#' @seealso \code{\link{make.design}}
#' @export
#' @examples
#' # Linchant et al. (2023): 40 km flights, 2 petals per flight, 30 degrees
#' rosette.petal.length(40000, petals.per.flight = 2, petal.angle = 30)
rosette.petal.length <- function(flight.distance, petals.per.flight = 2, petal.angle = 30){
  if(!is.numeric(flight.distance) || any(flight.distance <= 0)){
    stop("flight.distance must be a positive number.", call. = FALSE)
  }
  if(!is.numeric(petals.per.flight) || any(petals.per.flight < 1)){
    stop("petals.per.flight must be at least 1.", call. = FALSE)
  }
  if(!is.numeric(petal.angle) || any(petal.angle <= 0) || any(petal.angle >= 180)){
    stop("petal.angle must be between 0 and 180 degrees.", call. = FALSE)
  }
  flight.distance/(petals.per.flight*(2 + 2*sin(petal.angle/2/180*pi)))
}
