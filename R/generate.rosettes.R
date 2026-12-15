# Rosette designs (Linchant et al. 2015, 2023; Fust & Loos 2023)
#
# A rosette is a set of petals flown from one central launch site. All
# geometry is built once per stratum as a template centred on (0, 0) and then
# translated to each rosette centre. Template coordinates use the dssd angle
# convention: bearings in degrees, 0 = north (up), increasing clockwise.

# Unit vector for a bearing in degrees
rosette.dir <- function(bearing){
  b <- bearing/180*pi
  c(sin(b), cos(b))
}

# Minimum distance between segments p1-p2 and q1-q2 (2D)
seg.dist <- function(p1, p2, q1, q2){
  pt.seg <- function(p, a, b){
    ab <- b - a
    len2 <- sum(ab^2)
    t <- if(len2 == 0) 0 else max(0, min(1, sum((p - a)*ab)/len2))
    sqrt(sum((p - (a + t*ab))^2))
  }
  cross <- function(a, b) a[1]*b[2] - a[2]*b[1]
  d1 <- cross(p2 - p1, q1 - p1); d2 <- cross(p2 - p1, q2 - p1)
  d3 <- cross(q2 - q1, p1 - q1); d4 <- cross(q2 - q1, p2 - q1)
  if(d1*d2 < 0 && d3*d4 < 0){
    return(0)
  }
  min(pt.seg(p1, q1, q2), pt.seg(p2, q1, q2), pt.seg(q1, p1, p2), pt.seg(q2, p1, p2))
}

# Default hub exclusion radius for triangular-petal rosettes: radial lines are
# clipped where the strips of two adjacent radial lines (separated by the
# smaller of the apex and gap angles) would overlap.
rosette.default.hub <- function(petals, petal.angle, truncation){
  theta.min <- min(petal.angle, 360/petals - petal.angle)
  truncation/sin(theta.min/2/180*pi)
}

# Groups petals into flights. Triangular petals start and end at the hub, so
# petals are spread around the rosette (with 6 petals and 2 per flight,
# opposite petals share a flight as in Linchant et al. 2023). Zigzag petals
# are flown out along one petal and back along the next, so adjacent petals
# share a flight (Fust & Loos 2023).
rosette.flights <- function(petals, petals.per.flight, type){
  n.flights <- ceiling(petals/petals.per.flight)
  flight <- integer(petals)
  if(type == "rosette"){
    for(f in seq_len(n.flights)){
      flight[seq(f, petals, by = n.flights)] <- f
    }
  }else{
    flight <- rep(seq_len(n.flights), each = petals.per.flight)[seq_len(petals)]
  }
  flight
}

# Builds one triangular petal: radial out, tangential, radial back.
# Returns the on-effort pieces (clipped at the hub and at the outer corners
# so their strips do not overlap) and the full flight path.
rosette.triangle.petal <- function(axis, petal.length, petal.angle, hub, truncation){
  a <- petal.angle/2
  u1 <- rosette.dir(axis - a)
  u2 <- rosette.dir(axis + a)
  O <- c(0, 0)
  A <- petal.length*u1
  B <- petal.length*u2
  # Corner angle between the radial and tangential sides
  beta <- 90 - a
  corner <- truncation/sin(beta/2/180*pi)
  chord <- sqrt(sum((B - A)^2))
  v <- (B - A)/chord
  pieces <- list(rbind(hub*u1, (petal.length - corner)*u1),
                 rbind(A + corner*v, B - corner*v),
                 rbind((petal.length - corner)*u2, hub*u2))
  list(on = pieces, path = rbind(O, A, B, O),
       ok = (petal.length - corner) > hub && chord > 2*corner)
}

# Builds one zigzag petal inside a wedge (apex at the hub). Turning points
# lie on the two long edges of the petal inset by the truncation distance,
# so the strips of neighbouring petals never overlap. With turns = "offset"
# consecutive legs do not share turning points: each leg stops early so it is
# at least `offset` away from the next leg, and a short off-effort connector
# along the inset edge joins them. With turns = "shared" legs are joined as in
# dssd's equal spaced zigzag.
rosette.zigzag.petal <- function(axis, petal.length, petal.angle, truncation, spacing, offset, turns){
  a <- petal.angle/2/180*pi
  w <- truncation
  x0 <- w/sin(a)
  x1 <- petal.length*cos(a) - w
  if(x1 <= x0 + spacing){
    return(list(on = list(), path = matrix(numeric(0), ncol = 2), ok = FALSE))
  }
  tk <- seq(x0, x1, by = spacing)
  if(x1 - tk[length(tk)] > spacing*1e-6){
    tk <- c(tk, x1)
  }
  hw <- function(x) (x - x0)*tan(a)
  n.legs <- length(tk) - 1
  side <- (-1)^(0:n.legs)
  starts <- cbind(tk[-length(tk)], side[-length(side)]*hw(tk[-length(tk)]))
  ends <- cbind(tk[-1], -side[-length(side)]*hw(tk[-1]))
  first <- 1
  if(turns == "offset"){
    shorten <- numeric(n.legs)
    feasible <- rep(TRUE, n.legs)
    for(k in seq_len(n.legs - 1)){
      leg.end <- function(d){
        x <- tk[k+1] - d
        c(x, -side[k]*hw(x))
      }
      gap <- function(d){
        seg.dist(starts[k,], leg.end(d), starts[k+1,], ends[k+1,]) - offset
      }
      d.max <- (tk[k+1] - tk[k])*0.999
      if(gap(d.max) < 0){
        feasible[k] <- FALSE
      }else{
        shorten[k] <- stats::uniroot(gap, c(0, d.max), tol = offset*1e-6)$root
      }
    }
    # Near the apex the wedge is too narrow to separate the legs; start the
    # zigzag after the last infeasible leg
    if(any(!feasible)){
      first <- max(which(!feasible)) + 1
    }
    if(first > n.legs){
      return(list(on = list(), path = matrix(numeric(0), ncol = 2), ok = FALSE))
    }
    for(k in first:n.legs){
      x <- tk[k+1] - shorten[k]
      ends[k,] <- c(x, -side[k]*hw(x))
    }
  }
  legs <- first:n.legs
  pieces <- lapply(legs, function(k) rbind(starts[k,], ends[k,]))
  # Path through all legs in order (offset connectors are off effort)
  path <- do.call(rbind, pieces)
  # Map local (x along axis, y across) into world coordinates
  ux <- rosette.dir(axis)
  uy <- rosette.dir(axis + 90)
  to.world <- function(m) cbind(m[,1]*ux[1] + m[,2]*uy[1], m[,1]*ux[2] + m[,2]*uy[2])
  list(on = lapply(pieces, to.world),
       path = rbind(c(0, 0), to.world(path)),
       ok = TRUE)
}

# Builds the template of a rosette centred on (0, 0): the petals (on-effort
# pieces and traversal paths) and the flights (petal membership and full
# flight path from and back to the hub).
rosette.template <- function(type, petals, petal.length, petal.angle,
                             petals.per.flight, hub, truncation, angle,
                             zigzag.spacing = NA, zigzag.offset = NA,
                             zigzag.turns = "offset"){
  axes <- angle + (seq_len(petals) - 1)*360/petals
  petal.list <- lapply(axes, function(ax){
    if(type == "rosette"){
      rosette.triangle.petal(ax, petal.length, petal.angle, hub, truncation)
    }else{
      rosette.zigzag.petal(ax, petal.length, petal.angle, truncation,
                           zigzag.spacing, zigzag.offset, zigzag.turns)
    }
  })
  flight <- rosette.flights(petals, petals.per.flight, type)
  list(type = type, petals = petal.list, flight = flight,
       ok = all(vapply(petal.list, function(p) p$ok, logical(1))))
}

# Full flight path for the given petals of one flight (template coordinates).
# Triangular petals all start and end at the hub. Zigzag petals alternate
# between being flown outwards and inwards.
rosette.flight.path <- function(template, petal.ids){
  parts <- list(c(0, 0))
  for(j in seq_along(petal.ids)){
    path <- template$petals[[petal.ids[j]]]$path
    if(template$type == "rosettezigzag"){
      path <- path[-1, , drop = FALSE]
      if(j %% 2 == 0){
        path <- path[nrow(path):1, , drop = FALSE]
      }
    }
    parts[[j+1]] <- path
  }
  parts[[length(parts)+1]] <- c(0, 0)
  path <- do.call(rbind, parts)
  # Drop repeated consecutive vertices
  keep <- c(TRUE, rowSums(abs(diff(path))) > 0)
  path[keep, , drop = FALSE]
}

# Line parts (coordinate matrices) of a clipped geometry, dropping any points
# or zero-length pieces GEOS returns at the region boundary
rosette.line.parts <- function(g){
  g <- sf::st_sfc(g)
  if(length(g) == 0 || sf::st_is_empty(g)){
    return(list())
  }
  if(inherits(g, "sfc_GEOMETRYCOLLECTION") || inherits(g, "sfc_GEOMETRY")){
    g <- sf::st_collection_extract(g, "LINESTRING")
  }
  if(!inherits(g, c("sfc_LINESTRING", "sfc_MULTILINESTRING")) || length(g) == 0){
    return(list())
  }
  parts <- lapply(sf::st_cast(g, "LINESTRING"), unclass)
  parts <- lapply(parts, function(m){ attr(m, "class") <- NULL; m })
  parts[vapply(parts, function(m) nrow(m) > 1 && sum(sqrt(rowSums(diff(m)^2))) > 0, logical(1))]
}

# On-effort geometry of one petal as a MULTILINESTRING (template coordinates)
rosette.petal.geom <- function(petal){
  sf::st_multilinestring(petal$on)
}

# Covered area of a (possibly clipped) set of lines: flat-ended strips
rosette.strips <- function(lines, truncation){
  sf::st_buffer(lines, truncation, endCapStyle = "FLAT")
}

# Checks whether the strips of a rosette template overlap each other.
# Returns the overlapping area as a proportion of the total strip area.
rosette.overlap <- function(template, truncation){
  pieces <- unlist(lapply(template$petals, function(p) p$on), recursive = FALSE)
  if(length(pieces) == 0){
    return(0)
  }
  strips <- lapply(pieces, function(m) rosette.strips(sf::st_linestring(m), truncation))
  total <- sum(vapply(strips, sf::st_area, numeric(1)))
  united <- sf::st_area(sf::st_union(sf::st_sfc(strips)))
  (total - united)/total
}

# Generates the rosettes for one stratum
generate.rosettes <- function(design, strata.id, samplers, line.length, spacing, by.spacing, quiet = FALSE){
  region <- design@region
  sf.column <- attr(region@region, "sf_column")
  strata <- region@region[[sf.column]][[strata.id]]
  truncation <- design@truncation
  type <- design@design[strata.id]
  centre.design <- design@centre.design[strata.id]
  angle <- design@design.angle[strata.id]
  # Region the transects are clipped to
  clip.region <- strata
  if(design@edge.protocol[strata.id] == "plus"){
    clip.region <- sf::st_buffer(strata, truncation)
  }
  template <- rosette.template(type = type,
                               petals = design@petals[strata.id],
                               petal.length = design@petal.length[strata.id],
                               petal.angle = design@petal.angle[strata.id],
                               petals.per.flight = design@petals.per.flight[strata.id],
                               hub = design@hub.exclusion[strata.id],
                               truncation = truncation,
                               angle = angle,
                               zigzag.spacing = design@zigzag.spacing[strata.id],
                               zigzag.offset = design@zigzag.offset[strata.id],
                               zigzag.turns = design@zigzag.turns[strata.id])
  all.pieces <- unlist(lapply(template$petals, function(p) p$on), recursive = FALSE)
  template.lines <- sf::st_multilinestring(all.pieces)
  footprint <- rosette.strips(template.lines, truncation)
  footprint.area <- sf::st_area(footprint)
  rosette.length <- sf::st_length(template.lines)
  radius <- max(vapply(all.pieces, function(m) max(sqrt(rowSums(m^2))), numeric(1)))
  # Number of rosettes / spacing
  if(!by.spacing){
    if(is.na(samplers)){
      samplers <- round(line.length/rosette.length)
    }
    if(samplers < 1){
      if(!quiet){
        warning(paste("Effort allocated to strata ", strata.id, " is less than one rosette. Cannot generate samplers in this strata.", sep = ""), call. = FALSE)
      }
      return(NULL)
    }
    if(centre.design == "systematic"){
      spacing <- (sf::st_area(strata)/samplers)^0.5
    }
  }
  # Keeps a candidate centre if enough of its footprint lies in the region
  threshold <- design@seg.threshold[strata.id]
  inside <- function(centre){
    fp <- footprint + centre
    sf::st_area(sf::st_intersection(fp, clip.region))/footprint.area*100 >= threshold
  }
  candidate.region <- sf::st_buffer(clip.region, radius)
  if(centre.design == "systematic" && spacing < 2*(radius + truncation) && !quiet){
    warning(paste("The spacing between rosette centres in strata ", strata.id, " (", round(spacing, 2), ") is less than the rosette diameter, neighbouring rosettes may overlap.", sep = ""), call. = FALSE)
  }
  if(centre.design == "systematic"){
    rot.angle.rad <- angle/180*pi
    theta <- ifelse(rot.angle.rad == 0, 0, 2*pi-rot.angle.rad)
    rot.mat <- matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), ncol = 2, byrow = FALSE)
    rot.region <- mat.mult(candidate.region, rot.mat)
    bbox <- sf::st_bbox(rot.region)
    x.vals <- seq(bbox[["xmin"]] + runif(1, 0, spacing), bbox[["xmax"]], by = spacing)
    y.vals <- seq(bbox[["ymin"]] + runif(1, 0, spacing), bbox[["ymax"]], by = spacing)
    grid <- as.matrix(expand.grid(x.vals, y.vals))
    rot.mat.rev <- matrix(c(cos(rot.angle.rad), sin(rot.angle.rad), -sin(rot.angle.rad), cos(rot.angle.rad)), ncol = 2, byrow = FALSE)
    grid <- grid %*% rot.mat.rev
    centres <- grid[vapply(seq_len(nrow(grid)), function(i) inside(grid[i,]), logical(1)), , drop = FALSE]
  }else{
    if(centre.design == "random"){
      centres <- matrix(numeric(0), ncol = 2)
      attempts <- 0
      while(nrow(centres) < samplers && attempts < 100){
        attempts <- attempts + 1
        pts <- sf::st_coordinates(sf::st_sample(candidate.region, size = samplers, type = "random"))
        ok <- vapply(seq_len(nrow(pts)), function(i) inside(pts[i,1:2]), logical(1))
        centres <- rbind(centres, pts[ok, 1:2, drop = FALSE])
      }
    }else{
      sites <- sf::st_coordinates(sf::st_geometry(design@launch.sites))[, 1:2, drop = FALSE]
      ok <- vapply(seq_len(nrow(sites)), function(i) inside(sites[i,]), logical(1))
      sites <- sites[ok, , drop = FALSE]
      if(nrow(sites) < samplers && !quiet){
        warning(paste("Only ", nrow(sites), " launch sites are suitable in strata ", strata.id, " but ", samplers, " rosettes were requested. Using all suitable sites.", sep = ""), call. = FALSE)
      }
      centres <- sites[sample.int(nrow(sites), min(samplers, nrow(sites))), , drop = FALSE]
    }
    if(nrow(centres) > samplers){
      centres <- centres[seq_len(samplers), , drop = FALSE]
    }
    if(centre.design == "random" && nrow(centres) < samplers && !quiet){
      warning(paste("Could only place ", nrow(centres), " of ", samplers, " rosettes in strata ", strata.id, " that meet the seg.threshold.", sep = ""), call. = FALSE)
    }
  }
  if(nrow(centres) == 0){
    if(!quiet){
      warning(paste("No rosettes generated in strata ", strata.id, ".", sep = ""), call. = FALSE)
    }
    return(NULL)
  }
  # Build each rosette
  petal.geoms <- lapply(template$petals, rosette.petal.geom)
  transects <- cover.polys <- petal.rows <- flight.rows <- list()
  trackline <- 0
  kept.centres <- matrix(numeric(0), ncol = 2)
  for(r in seq_len(nrow(centres))){
    centre <- centres[r,]
    clipped <- lapply(petal.geoms, function(g){
      rosette.line.parts(sf::st_intersection(g + centre, clip.region))
    })
    flown <- which(lengths(clipped) > 0)
    if(length(flown) == 0){
      next
    }
    parts <- unlist(clipped[flown], recursive = FALSE)
    rosette.lines <- sf::st_multilinestring(parts)
    idx <- length(transects) + 1
    kept.centres <- rbind(kept.centres, centre)
    transects[[idx]] <- rosette.lines
    cover.polys[[idx]] <- sf::st_intersection(rosette.strips(rosette.lines, truncation), clip.region)
    petal.rows[[idx]] <- list(petal = flown,
                              flight = template$flight[flown],
                              geom = lapply(clipped[flown], sf::st_multilinestring))
    # Only petals with some on-effort line in the region are flown
    flights <- unique(template$flight[flown])
    paths <- lapply(flights, function(f){
      ids <- flown[template$flight[flown] == f]
      sf::st_linestring(rosette.flight.path(template, ids)) + centre
    })
    flight.rows[[idx]] <- list(flight = flights,
                               petals = vapply(flights, function(f) paste(flown[template$flight[flown] == f], collapse = ","), character(1)),
                               geom = paths)
    trackline <- trackline + sum(vapply(paths, sf::st_length, numeric(1)))
  }
  if(length(transects) == 0){
    if(!quiet){
      warning(paste("No rosettes generated in strata ", strata.id, ".", sep = ""), call. = FALSE)
    }
    return(NULL)
  }
  # Trackline: all flights plus straight-line transit between consecutive
  # rosette centres. The cyclic trackline adds the return to the first centre.
  transit <- 0
  if(nrow(kept.centres) > 1){
    transit <- sum(sqrt(rowSums(diff(kept.centres)^2)))
  }
  closing <- sqrt(sum((kept.centres[nrow(kept.centres),] - kept.centres[1,])^2))
  list(transects = transects,
       cover.polys = cover.polys,
       spacing = ifelse(centre.design == "systematic", spacing, NA),
       petal.rows = petal.rows,
       flight.rows = flight.rows,
       centres = kept.centres,
       trackline = trackline + transit,
       cyclictrackline = trackline + transit + closing,
       rosette.length = rosette.length)
}
