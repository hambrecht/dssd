check.rosette.design <- function(object){
  # Checks the rosette specific arguments of a Rosette.Transect.Design and
  # fills in defaults. Rosette arguments take either one global value or one
  # value per stratum; values for strata without a rosette design are set to
  # NA.
  # Return:
  #    either the modified object or a character error message
  strata.count <- length(object@region@strata.name)
  design <- object@design
  is.rs <- design == "rosette"
  is.zz <- design == "rosettezigzag"
  is.any <- is.rs | is.zz
  # Repeat global values and check the number of values
  per.stratum <- function(x, name){
    if(length(x) == 1){
      x <- rep(x, strata.count)
    }
    if(length(x) != strata.count){
      return(paste("The ", name, " argument has a different number of values than there are strata, please supply a single global value or one value per stratum.", sep = ""))
    }
    x[!is.any] <- NA
    x
  }

  # PETALS
  petals <- per.stratum(object@petals, "petals")
  if(is.character(petals)) return(petals)
  if(any(is.na(petals[is.any])) || any(petals[is.any] < 2) || any(petals[is.any] %% 1 != 0)){
    return("The number of petals must be a whole number of at least 2.")
  }
  object@petals <- petals

  # PETAL LENGTH
  if(length(object@petal.length) == 0){
    return("Please supply a petal.length for rosette designs (see ?rosette.petal.length to calculate it from the flight range).")
  }
  petal.length <- per.stratum(object@petal.length, "petal.length")
  if(is.character(petal.length)) return(petal.length)
  if(any(is.na(petal.length[is.any])) || any(petal.length[is.any] <= 0)){
    return("All petal.length values must be greater than zero.")
  }
  object@petal.length <- petal.length

  # PETAL ANGLE (default: petals and gaps equal for "rosette", petals filling
  # the circle for "rosettezigzag")
  if(length(object@petal.angle) == 0){
    petal.angle <- ifelse(is.rs, 180/petals, 360/petals)
  }else{
    petal.angle <- per.stratum(object@petal.angle, "petal.angle")
    if(is.character(petal.angle)) return(petal.angle)
    petal.angle[is.rs & is.na(petal.angle)] <- 180/petals[is.rs & is.na(petal.angle)]
    petal.angle[is.zz & is.na(petal.angle)] <- 360/petals[is.zz & is.na(petal.angle)]
  }
  petal.angle[!is.any] <- NA
  if(any(petal.angle[is.any] <= 0)){
    return("All petal.angle values must be greater than zero.")
  }
  if(any(petals[is.rs]*petal.angle[is.rs] >= 360)){
    return("For rosette designs petals * petal.angle must be less than 360 so that there is a gap between neighbouring petals.")
  }
  if(any(petals[is.zz]*petal.angle[is.zz] > 360 + 1e-9)){
    return("For rosettezigzag designs petals * petal.angle must not exceed 360.")
  }
  object@petal.angle <- petal.angle

  # PETALS PER FLIGHT
  ppf <- per.stratum(object@petals.per.flight, "petals.per.flight")
  if(is.character(ppf)) return(ppf)
  if(any(is.na(ppf[is.any])) || any(ppf[is.any] < 1) || any(ppf[is.any] %% 1 != 0) || any(ppf[is.any] > petals[is.any])){
    return("petals.per.flight must be a whole number between 1 and the number of petals.")
  }
  object@petals.per.flight <- ppf

  # HUB EXCLUSION (rosette only)
  hub <- rep(NA_real_, strata.count)
  if(length(object@hub.exclusion) > 0){
    hub <- per.stratum(object@hub.exclusion, "hub.exclusion")
    if(is.character(hub)) return(hub)
    if(any(!is.na(hub[is.zz]))){
      warning("hub.exclusion is not used by rosettezigzag designs, the zigzags start where the petal is wide enough to separate the legs. These values will be ignored.", call. = FALSE)
      hub[is.zz] <- NA
    }
    if(any(na.omit(hub) < 0)){
      return("hub.exclusion values must be zero or greater.")
    }
  }
  for(i in which(is.rs & is.na(hub))){
    hub[i] <- rosette.default.hub(petals[i], petal.angle[i], object@truncation)
  }
  object@hub.exclusion <- hub

  # CENTRE DESIGN
  centre.design <- per.stratum(object@centre.design, "centre.design")
  if(any(grepl("different number", centre.design))) return(centre.design[1])
  if(any(!centre.design[is.any] %in% c("systematic", "random", "sites"))){
    return("centre.design values must be 'systematic', 'random' or 'sites'.")
  }
  object@centre.design <- centre.design
  spacing <- object@spacing
  if(length(spacing) == 1) spacing <- rep(spacing, strata.count)
  if(length(spacing) == strata.count && any(!is.na(spacing[is.any & centre.design != "systematic"]))){
    return("Spacing is not a valid effort argument when centre.design is 'random' or 'sites', please supply samplers (number of rosettes) or line.length.")
  }
  if(any(centre.design[is.any] == "sites")){
    sites <- object@launch.sites
    if(is.null(sites) || !(inherits(sites, "sf") || inherits(sites, "sfc"))){
      return("Please supply launch.sites as an sf or sfc object of points when centre.design is 'sites'.")
    }
    if(!all(sf::st_geometry_type(sites) == "POINT")){
      return("launch.sites must contain POINT geometries only.")
    }
  }

  # MINIMUM SPACING (random and sites placement only)
  min.spacing <- rep(NA_real_, strata.count)
  if(length(object@min.spacing) > 0){
    min.spacing <- per.stratum(object@min.spacing, "min.spacing")
    if(is.character(min.spacing)) return(min.spacing)
    if(any(na.omit(min.spacing) < 0)){
      return("min.spacing values must be zero or greater.")
    }
    if(any(!is.na(min.spacing[is.any & centre.design == "systematic"]))){
      warning("min.spacing only applies when centre.design is 'random' or 'sites'; it is ignored for systematically placed rosettes, which are set by spacing.", call. = FALSE)
      min.spacing[centre.design == "systematic"] <- NA
    }
  }
  object@min.spacing <- min.spacing

  # ZIGZAG ARGUMENTS
  zz.spacing <- rep(NA_real_, strata.count)
  zz.offset <- rep(NA_real_, strata.count)
  zz.turns <- rep(NA_character_, strata.count)
  if(any(is.zz)){
    if(length(object@zigzag.spacing) == 0){
      return("Please supply zigzag.spacing (the distance along the petal axis between successive zigzag turns) for rosettezigzag designs.")
    }
    zz.spacing <- per.stratum(object@zigzag.spacing, "zigzag.spacing")
    if(is.character(zz.spacing)) return(zz.spacing)
    if(any(is.na(zz.spacing[is.zz])) || any(zz.spacing[is.zz] <= 0)){
      return("All zigzag.spacing values must be greater than zero.")
    }
    if(length(object@zigzag.offset) == 0){
      zz.offset <- rep(2*object@truncation, strata.count)
    }else{
      zz.offset <- per.stratum(object@zigzag.offset, "zigzag.offset")
      if(is.character(zz.offset)) return(zz.offset)
    }
    if(any(is.na(zz.offset[is.zz])) || any(zz.offset[is.zz] < 0)){
      return("All zigzag.offset values must be zero or greater.")
    }
    zz.turns <- per.stratum(object@zigzag.turns, "zigzag.turns")
    if(any(grepl("different number", zz.turns))) return(zz.turns[1])
    if(any(!zz.turns[is.zz] %in% c("offset", "shared"))){
      return("zigzag.turns values must be 'offset' or 'shared'.")
    }
    zz.spacing[!is.zz] <- NA
    zz.offset[!is.zz] <- NA
    zz.turns[!is.zz] <- NA
  }else if(length(object@zigzag.spacing) > 0){
    warning("zigzag.spacing is only used by rosettezigzag designs and will be ignored.", call. = FALSE)
  }
  object@zigzag.spacing <- zz.spacing
  object@zigzag.offset <- zz.offset
  object@zigzag.turns <- zz.turns

  # SEGMENT THRESHOLD (share of a rosette's footprint inside the region)
  seg.threshold <- per.stratum(object@seg.threshold, "seg.threshold")
  if(is.character(seg.threshold)) return(seg.threshold)
  if(any(seg.threshold[is.any] < 0) || any(seg.threshold[is.any] > 100)){
    return("seg.threshold values must be between 0 and 100.")
  }
  object@seg.threshold <- seg.threshold

  # GEOMETRY: check every petal can be built and strips do not overlap
  for(i in which(is.any)){
    template <- rosette.template(type = design[i],
                                 petals = petals[i],
                                 petal.length = petal.length[i],
                                 petal.angle = petal.angle[i],
                                 petals.per.flight = ppf[i],
                                 hub = hub[i],
                                 truncation = object@truncation,
                                 angle = 0,
                                 zigzag.spacing = zz.spacing[i],
                                 zigzag.offset = zz.offset[i],
                                 zigzag.turns = zz.turns[i])
    if(!template$ok){
      if(is.rs[i]){
        return(paste("The petals in stratum ", i, " are too small for the truncation distance: once the hub and petal corners are excluded no line remains. Increase petal.length or reduce hub.exclusion.", sep = ""))
      }else{
        return(paste("The petals in stratum ", i, " are too small for zigzags with this truncation, zigzag.spacing and zigzag.offset. Increase petal.length or petal.angle, or reduce zigzag.spacing.", sep = ""))
      }
    }
    if(is.zz[i]){
      planned <- template$petals[[1]]$legs.planned
      kept <- template$petals[[1]]$legs.kept
      if(kept < planned/2){
        warning(paste("Only ", kept, " of ", planned, " zigzag legs per petal can be flown in stratum ", i,
                      ": near the centre the petal is too narrow for the strips", ifelse(zz.turns[i] == "offset", " and the leg offset", ""),
                      ". Consider fewer, wider petals", ifelse(zz.turns[i] == "offset", " or a zigzag.spacing well above zigzag.offset", ""), ".", sep = ""), call. = FALSE)
      }
    }
    if(is.rs[i] || zz.turns[i] == "offset"){
      overlap <- rosette.overlap(template, object@truncation)
      if(overlap > 1e-6){
        warning(paste("The strips of the lines within each rosette in stratum ", i, " overlap (", round(overlap*100, 2), "% of the strip area). ",
                      ifelse(is.rs[i], "Increase hub.exclusion or the gap between petals.", "Increase zigzag.spacing or zigzag.offset."), sep = ""), call. = FALSE)
      }
    }
  }
  # FEW ROSETTES: encounter rate variance is estimated between rosettes, so
  # warn when only a few are expected (allowing for clipping at the boundary)
  areas <- object@region@area
  alloc <- if(length(object@effort.allocation) == strata.count) object@effort.allocation else areas/sum(areas)
  stratum.value <- function(x){
    if(length(x) == 0) return(rep(NA_real_, strata.count))
    if(length(x) == 1 && strata.count > 1) return(x*alloc)
    rep_len(x, strata.count)
  }
  samplers <- stratum.value(object@samplers)
  line.length <- if(all(is.na(samplers))) stratum.value(object@line.length) else rep(NA_real_, strata.count)
  spacing <- if(length(object@spacing) > 0) rep_len(object@spacing, strata.count) else rep(NA_real_, strata.count)
  check.obj <- object
  check.obj@design.angle <- rep_len(object@design.angle, strata.count)
  check.obj@edge.protocol <- rep_len(object@edge.protocol, strata.count)
  for(i in which(is.any)){
    random.angle <- check.obj@design.angle[i] == -1
    n <- if(!is.na(spacing[i])){
      rosette.expected.count(check.obj, i, NA, NA, spacing[i], random.angle)
    }else{
      rosette.expected.count(check.obj, i, samplers[i], line.length[i], NA, random.angle)
    }
    if(!is.na(n) && n < 10){
      warning(paste("Only about ", round(n, 1), " rosettes are expected in stratum ", i,
                    ". Encounter rate variance is estimated between rosettes, so with fewer than about 10 rosettes the variance (and confidence intervals) will be poorly estimated, and the number of rosettes, which is rounded, may give an on-effort line length well away from the one requested.", sep = ""), call. = FALSE)
    }
  }
  return(object)
}
