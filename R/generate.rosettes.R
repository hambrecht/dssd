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

# Distance from a vertex at which two lines meeting at `angle` degrees must
# start so that their flat-ended strips (half width = truncation) do not
# overlap: the inner strip edges cross on the bisector at
# truncation / sin(angle/2) from the vertex, which projects onto each line at
# truncation / tan(angle/2).
rosette.clip.distance <- function(angle, truncation){
  truncation/tan(angle/2/180*pi)
}

# Default hub exclusion radius for triangular-petal rosettes: radial lines are
# clipped where the strips of two adjacent radial lines (separated by the
# smaller of the apex and gap angles) would overlap.
rosette.default.hub <- function(petals, petal.angle, truncation){
  theta.min <- min(petal.angle, 360/petals - petal.angle)
  rosette.clip.distance(theta.min, truncation)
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
  corner <- rosette.clip.distance(beta, truncation)
  chord <- sqrt(sum((B - A)^2))
  v <- (B - A)/chord
  pieces <- list(rbind(hub*u1, (petal.length - corner)*u1),
                 rbind(A + corner*v, B - corner*v),
                 rbind((petal.length - corner)*u2, hub*u2))
  list(on = pieces, path = rbind(O, A, B, O),
       ok = (petal.length - corner) > hub && chord > 2*corner)
}

# Builds one zigzag petal inside a wedge (apex at the hub). Strips have flat
# ends: a leg ending at distance d from a petal edge keeps its strip inside
# the petal when d >= truncation * cos(psi), psi being the angle between the
# leg and the edge. Each turning point is placed at exactly that distance
# from its edge (found by iteration, as psi depends on where the turning
# points are), so the strips of neighbouring petals touch but never overlap.
# For a leg along the petal axis this distance is truncation * cos(a)
# (a = half the petal angle), and the edges moved in by that much meet on the
# axis at truncation / tan(a) from the hub, where the zigzag starts. Legs
# near the apex that cannot clear both edges are not flown.
# With turns = "offset" consecutive legs do not share turning points: each leg
# stops early so it is at least `offset` away from the next leg, and a short
# off-effort connector along the edge joins them. With turns = "shared" legs
# are joined as in dssd's equal spaced zigzag. The outer edge is inset by the
# full truncation distance.
rosette.zigzag.petal <- function(axis, petal.length, petal.angle, truncation, spacing, offset, turns){
  a <- petal.angle/2/180*pi
  w <- truncation
  fail <- list(on = list(), path = matrix(numeric(0), ncol = 2), ok = FALSE,
               legs.planned = 0, legs.kept = 0)
  x0 <- w/tan(a)
  x1 <- petal.length*cos(a) - w
  if(x1 <= x0 + spacing){
    return(fail)
  }
  tk <- seq(x0, x1, by = spacing)
  if(x1 - tk[length(tk)] > spacing*1e-6){
    tk <- c(tk, x1)
  }
  n.legs <- length(tk) - 1
  side <- (-1)^(0:(n.legs - 1))      # side of each leg's start; ends on -side
  # Point at axial position x on side s, at distance d from that edge
  pos <- function(x, s, d) c(x, s*(x*tan(a) - d/cos(a)))
  edge <- function(s) c(cos(a), s*sin(a))
  # Inset needed at an endpoint on side s for the leg p-q
  need <- function(p, q, s){
    u <- (q - p)/sqrt(sum((q - p)^2))
    w*abs(sum(u*edge(s)))
  }
  # Does the flat-ended strip of leg p-q stay inside both petal edges?
  clears <- function(p, q){
    u <- (q - p)/sqrt(sum((q - p)^2))
    for(e in list(edge(1), edge(-1))){
      cpsi <- abs(sum(u*e))
      for(pt in list(p, q)){
        if(abs(e[1]*pt[2] - e[2]*pt[1]) < w*cpsi - w*1e-9){
          return(FALSE)
        }
      }
    }
    TRUE
  }
  dS <- dE <- rep(w*cos(a), n.legs)
  delta <- rep(0, n.legs)
  blocked <- 0
  for(iter in 1:50){
    starts <- t(vapply(seq_len(n.legs), function(k) pos(tk[k], side[k], dS[k]), numeric(2)))
    ends <- t(vapply(seq_len(n.legs), function(k) pos(tk[k+1] - delta[k], -side[k], dE[k]), numeric(2)))
    blocked <- 0
    if(turns == "offset" && n.legs > 1){
      # Work inwards from the outer end so each leg is shortened against the
      # final (already shortened) next leg
      for(k in (n.legs - 1):1){
        leg.end <- function(d) pos(tk[k+1] - d, -side[k], dE[k])
        gap <- function(d){
          seg.dist(starts[k,], leg.end(d), starts[k+1,], ends[k+1,]) - offset
        }
        d.max <- (tk[k+1] - tk[k])*0.999
        if(gap(d.max) < 0){
          blocked <- k
          break
        }
        delta[k] <- if(gap(0) < 0) stats::uniroot(function(d) gap(d) - offset*1e-9, c(0, d.max), tol = offset*1e-10)$root else 0
        ends[k,] <- leg.end(delta[k])
      }
    }
    new.dS <- vapply(seq_len(n.legs), function(k) need(starts[k,], ends[k,], side[k]), numeric(1))
    new.dE <- vapply(seq_len(n.legs), function(k) need(starts[k,], ends[k,], -side[k]), numeric(1))
    if(turns == "shared" && n.legs > 1){
      # a shared turning point must suit both legs
      joint <- pmax(new.dE[-n.legs], new.dS[-1])
      new.dE[-n.legs] <- joint
      new.dS[-1] <- joint
    }
    change <- max(abs(c(new.dS - dS, new.dE - dE)))
    dS <- new.dS
    dE <- new.dE
    if(change < w*1e-10){
      break
    }
  }
  starts <- t(vapply(seq_len(n.legs), function(k) pos(tk[k], side[k], dS[k]), numeric(2)))
  ends <- t(vapply(seq_len(n.legs), function(k) pos(tk[k+1] - delta[k], -side[k], dE[k]), numeric(2)))
  ok <- vapply(seq_len(n.legs), function(k){
    k > blocked &&
      starts[k,2]*side[k] >= 0 && ends[k,2]*(-side[k]) >= 0 &&
      clears(starts[k,], ends[k,])
  }, logical(1))
  # Near the apex the wedge is too narrow; start after the last failing leg
  first <- if(any(!ok)) max(which(!ok)) + 1 else 1
  if(first > n.legs){
    fail$legs.planned <- n.legs
    return(fail)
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
       ok = TRUE,
       legs.planned = n.legs,
       legs.kept = length(legs))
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

# Covered area of a (possibly clipped) set of lines: flat-ended strips.
# Each line is buffered on its own and the strips are then unioned: a single
# flat-capped buffer of a MULTILINESTRING can lose area when lines clipped at
# the region boundary end on each other.
rosette.strips <- function(lines, truncation){
  parts <- sf::st_cast(sf::st_sfc(lines), "LINESTRING")
  strips <- sf::st_buffer(parts, truncation, endCapStyle = "FLAT")
  sf::st_union(strips)[[1]]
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
    # Optional minimum distance between rosette centres: candidates are
    # accepted in random order only if they are far enough from those
    # already accepted (sequential inhibition)
    min.spacing <- design@min.spacing[strata.id]
    if(is.na(min.spacing)) min.spacing <- 0
    centres <- matrix(numeric(0), ncol = 2)
    accept <- function(pt){
      if(min.spacing > 0 && nrow(centres) > 0 &&
         min((centres[,1] - pt[1])^2 + (centres[,2] - pt[2])^2) < min.spacing^2){
        return(FALSE)
      }
      inside(pt)
    }
    if(centre.design == "random"){
      attempts <- 0
      while(nrow(centres) < samplers && attempts < 100){
        attempts <- attempts + 1
        pts <- sf::st_coordinates(sf::st_sample(candidate.region, size = samplers, type = "random"))[, 1:2, drop = FALSE]
        for(i in seq_len(nrow(pts))){
          if(nrow(centres) >= samplers) break
          if(accept(pts[i,])) centres <- rbind(centres, pts[i,])
        }
      }
      if(nrow(centres) < samplers && !quiet){
        warning(paste("Could only place ", nrow(centres), " of ", samplers, " rosettes in strata ", strata.id, " that meet the seg.threshold", ifelse(min.spacing > 0, " and min.spacing", ""), ".", sep = ""), call. = FALSE)
      }
    }else{
      sites <- sf::st_coordinates(sf::st_geometry(design@launch.sites))[, 1:2, drop = FALSE]
      for(i in sample.int(nrow(sites))){
        if(nrow(centres) >= samplers) break
        if(accept(sites[i,])) centres <- rbind(centres, sites[i,])
      }
      if(nrow(centres) < samplers && !quiet){
        warning(paste("Only ", nrow(centres), " of the ", samplers, " requested rosettes could be placed on suitable launch sites in strata ", strata.id, ifelse(min.spacing > 0, " with this min.spacing", ""), ". Using all of them.", sep = ""), call. = FALSE)
      }
    }
    dimnames(centres) <- NULL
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
  # Flown distance: all flights (each starts and ends at its rosette centre).
  # Transit: straight-line moves between consecutive rosette centres; the
  # cyclic transit adds the move back to the first centre.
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
       flown = trackline,
       transit = transit,
       cyclictransit = transit + closing,
       rosette.length = rosette.length)
}
