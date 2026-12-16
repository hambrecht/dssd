library(dssd)
library(testthat)
library(sf)

context("Rosette Design Checks")

# Most test designs have only a few rosettes: mute that warning here (it is
# tested on its own below)
make.design <- function(...){
  withCallingHandlers(dssd::make.design(...), warning = function(w){
    if(grepl("rosettes are expected", conditionMessage(w))) invokeRestart("muffleWarning")
  })
}

# 60 x 40 km study region in metres
rect.region <- function(xmax = 60000, ymax = 40000){
  make.region(shape = st_sfc(st_polygon(list(matrix(c(0,0, xmax,0, xmax,ymax, 0,ymax, 0,0),
                                                    ncol = 2, byrow = TRUE)))))
}

test_that("Petal length helper reproduces Linchant et al. (2023)", {
  # 40 km flights, 2 petals per flight, 30 degree petals: about 8 km
  L <- rosette.petal.length(40000, petals.per.flight = 2, petal.angle = 30)
  expect_equal(L, 40000/(2*(2 + 2*sin(15/180*pi))))
  expect_equal(round(L/1000), 8)
  expect_error(rosette.petal.length(-1), "positive")
  expect_error(rosette.petal.length(1000, petal.angle = 180), "between 0 and 180")
})

test_that("Rosette design reproduces Linchant's layout", {
  set.seed(101)
  region <- rect.region()
  L <- rosette.petal.length(40000, 2, 30)
  design <- make.design(region, design = "rosette", samplers = 1,
                        petal.length = L, truncation = 60,
                        centre.design = "sites",
                        launch.sites = st_sfc(st_point(c(30000, 20000))))
  # Defaults: petals and gaps equal, hub from truncation
  expect_equal(design@petal.angle, 30)
  expect_equal(design@hub.exclusion, 60/tan(15/180*pi))
  survey <- generate.transects(design)
  expect_true(inherits(survey, "Rosette.Transect"))
  expect_true(inherits(survey, "Line.Transect"))
  # One sampler per rosette, made of the lines of all petals
  expect_equal(nrow(survey@samplers), 1)
  expect_equal(nrow(survey@petal.lines), 6)
  expect_equal(survey@petal.lines$transect, rep(1, 6))
  # Opposite petals share a flight, each flight uses the full flight distance
  expect_equal(nrow(survey@flights), 3)
  expect_equal(survey@flights$petals, c("1,4", "2,5", "3,6"))
  expect_equal(survey@flights$length, rep(40000, 3))
  # Lines are clipped so strips never overlap: covered area = 2w x length
  expect_equal(survey@cov.area, survey@line.length*2*60, tolerance = 1e-6)
  # Centre is the launch site
  expect_equal(as.numeric(st_coordinates(survey@centres)), c(30000, 20000))
  # Trackline is the flown distance: three 40 km flights; one rosette, no moves
  expect_equal(survey@trackline, 120000, tolerance = 1e-6)
  expect_equal(survey@cyclictrackline, 120000, tolerance = 1e-6)
  expect_equal(survey@transit, 0)
})

test_that("Linchant's 8 km petals at 30 degrees give 40.28 km flights", {
  region <- rect.region()
  design <- make.design(region, design = "rosette", samplers = 1,
                        petal.length = 8000, truncation = 60,
                        centre.design = "sites",
                        launch.sites = st_sfc(st_point(c(30000, 20000))))
  survey <- generate.transects(design)
  expect_equal(survey@flights$length, rep(2*8000*(2 + 2*sin(15/180*pi)), 3))
  expect_equal(round(survey@flights$length[1]), 40282)
})

test_that("Flown trackline and moves between centres are reported apart", {
  region <- rect.region()
  sites <- st_sfc(st_point(c(15000, 20000)), st_point(c(45000, 20000)))
  design <- make.design(region, design = "rosette", samplers = 2,
                        petal.length = rosette.petal.length(40000, 2, 30),
                        truncation = 60, centre.design = "sites",
                        launch.sites = sites)
  survey <- generate.transects(design)
  expect_equal(survey@trackline, 6*40000, tolerance = 1e-6)
  expect_equal(survey@transit, 30000)
  expect_equal(survey@cyclictransit, 60000)
  cover <- make.coverage(region, n.grid.points = 50)
  design@coverage.grid <- cover
  design <- run.coverage(design, reps = 2, quiet = TRUE)
  expect_equal(unname(design@design.statistics$transit["Mean", 1]), 30000)
  expect_equal(unname(design@design.statistics$trackline["Mean", 1]), 240000)
})

test_that("Minimum spacing between random and site-based rosettes", {
  set.seed(106)
  region <- rect.region()
  design <- make.design(region, design = "rosette", samplers = 4,
                        petal.length = 8000, truncation = 60,
                        centre.design = "random", min.spacing = 17000)
  for(i in 1:5){
    survey <- generate.transects(design)
    expect_gte(min(dist(st_coordinates(survey@centres))), 17000)
  }
  # Sites closer than min.spacing are never used together
  sites <- st_sfc(st_point(c(20000, 20000)), st_point(c(21000, 20000)),
                  st_point(c(40000, 20000)))
  design <- make.design(region, design = "rosette", samplers = 3,
                        petal.length = 8000, truncation = 60,
                        centre.design = "sites", launch.sites = sites,
                        min.spacing = 5000)
  expect_warning(survey <- generate.transects(design), "Only 2 of the 3")
  expect_equal(nrow(survey@centres), 2)
  expect_warning(make.design(region, design = "rosette", spacing = 20000,
                             petal.length = 8000, truncation = 60,
                             min.spacing = 5000),
                 "min.spacing only applies")
  expect_error(make.design(region, design = "rosette", samplers = 2,
                           petal.length = 8000, truncation = 60,
                           centre.design = "random", min.spacing = -1),
               "min.spacing")
})

test_that("Rosette zigzag design behaves as expected", {
  set.seed(102)
  region <- rect.region()
  site <- st_sfc(st_point(c(30000, 20000)))
  design <- make.design(region, design = "rosettezigzag", samplers = 1,
                        petals = 12, petal.length = 8000, truncation = 60,
                        zigzag.spacing = 600, centre.design = "sites",
                        launch.sites = site)
  # Petals fill the circle and the leg offset defaults to 2 x truncation
  expect_equal(design@petal.angle, 30)
  expect_equal(design@zigzag.offset, 120)
  survey <- generate.transects(design)
  expect_equal(nrow(survey@petal.lines), 12)
  # Adjacent petals share a flight
  expect_equal(survey@flights$petals, c("1,2", "3,4", "5,6", "7,8", "9,10", "11,12"))
  # Offset turns: no strips overlap
  expect_equal(survey@cov.area, survey@line.length*2*60, tolerance = 1e-6)
  # Shared turns: strips overlap at each turn
  design.shared <- make.design(region, design = "rosettezigzag", samplers = 1,
                               petals = 12, petal.length = 8000, truncation = 60,
                               zigzag.spacing = 600, zigzag.turns = "shared",
                               centre.design = "sites", launch.sites = site)
  survey.shared <- generate.transects(design.shared)
  expect_lt(survey.shared@cov.area, survey.shared@line.length*2*60)
  expect_gt(survey.shared@line.length, survey@line.length)
})

test_that("Rosette effort and centre designs", {
  set.seed(103)
  region <- rect.region()
  # Systematic by spacing
  design <- make.design(region, design = "rosette", spacing = 20000,
                        petal.length = 8000, truncation = 60)
  survey <- generate.transects(design)
  expect_equal(survey@spacing, 20000)
  expect_equal(nrow(survey@samplers), nrow(survey@centres))
  # Systematic by line length: rosettes cut by the boundary are allowed
  # for, so centres are closer than for 6 complete rosettes
  design <- make.design(region, design = "rosette", line.length = 6*115000,
                        petal.length = 8000, truncation = 60)
  survey <- generate.transects(design, quiet = TRUE)
  expect_lt(survey@spacing, sqrt(60000*40000/6))
  # Random by samplers, ids consistent across slots
  design <- make.design(region, design = "rosette", samplers = 4,
                        petal.length = 8000, truncation = 60,
                        centre.design = "random", design.angle = -1)
  survey <- generate.transects(design)
  expect_equal(nrow(survey@samplers), 4)
  expect_equal(sort(unique(survey@petal.lines$transect)), 1:4)
  expect_equal(sort(unique(survey@flights$transect)), 1:4)
  expect_equal(survey@centres$transect, 1:4)
})

test_that("Rosette designs in multi-strata regions", {
  set.seed(104)
  shp <- st_sfc(st_polygon(list(matrix(c(0,0, 30000,0, 30000,40000, 0,40000, 0,0), ncol = 2, byrow = TRUE))),
                st_polygon(list(matrix(c(30000,0, 60000,0, 60000,40000, 30000,40000, 30000,0), ncol = 2, byrow = TRUE))))
  region <- make.region(shape = shp, strata.name = c("A", "B"))
  # Rosettes in the second stratum get ids following the first stratum
  design <- make.design(region, design = c("systematic", "rosette"),
                        samplers = c(10, 3), petal.length = 8000,
                        truncation = 60, centre.design = "random")
  survey <- generate.transects(design)
  expect_equal(survey@samp.count, c(10, 3))
  expect_equal(sort(unique(survey@petal.lines$transect)), 11:13)
  expect_true(all(survey@petal.lines$strata == "B"))
  expect_true(is.na(design@petals[1]))
})

test_that("Rosette design argument checks", {
  region <- rect.region()
  expect_error(make.design(region, design = "rosette", samplers = 2, truncation = 60),
               "petal.length")
  expect_error(make.design(region, design = "rosette", samplers = 2, petal.length = 8000,
                           petal.angle = 60, truncation = 60),
               "gap between neighbouring petals")
  expect_error(make.design(region, design = "rosette", samplers = 2, petal.length = 8000,
                           petals.per.flight = 7, truncation = 60),
               "petals.per.flight")
  expect_error(make.design(region, design = "rosette", spacing = 20000, petal.length = 8000,
                           centre.design = "random", truncation = 60),
               "Spacing is not a valid effort argument")
  expect_error(make.design(region, design = "rosette", samplers = 2, petal.length = 8000,
                           centre.design = "sites", truncation = 60),
               "launch.sites")
  expect_error(make.design(region, design = "rosette", samplers = 2, petal.length = 300,
                           truncation = 60),
               "too small")
  expect_error(make.design(region, design = "rosettezigzag", samplers = 2, petal.length = 8000,
                           truncation = 60),
               "zigzag.spacing")
  expect_error(make.design(region, design = "rosettezigzag", samplers = 2, petal.length = 8000,
                           zigzag.spacing = 500, zigzag.turns = "joined", truncation = 60),
               "zigzag.turns")
  expect_error(make.design(region, design = c("rosette"), samplers = 2, petal.length = c(8000, 6000),
                           truncation = 60),
               "different number of values")
  # Zigzag legs lost when the spacing is no larger than the leg offset
  expect_warning(make.design(region, design = "rosettezigzag", samplers = 2, petal.length = 8000,
                             petals = 12, zigzag.spacing = 120, truncation = 60),
                 "zigzag legs per petal can be flown")
  # Strips overlap when the hub exclusion is too small
  expect_warning(make.design(region, design = "rosette", samplers = 2, petal.length = 8000,
                             hub.exclusion = 0, truncation = 60),
                 "overlap")
})

test_that("Rosette coverage runs", {
  set.seed(105)
  region <- rect.region()
  cover <- make.coverage(region, n.grid.points = 100)
  design <- make.design(region, design = "rosette", spacing = 20000,
                        petal.length = 8000, truncation = 60,
                        coverage.grid = cover)
  design <- run.coverage(design, reps = 3, quiet = TRUE)
  expect_equal(length(design@coverage.scores), length(cover@grid$geometry))
  expect_true(all(design@design.statistics$trackline["Mean", ] > 0))
})

test_that("Flat-end defaults: hub at truncation / tan(angle/2)", {
  region <- rect.region()
  design <- make.design(region, design = "rosette", samplers = 1,
                        petal.length = 8000, truncation = 60)
  # 60 / tan(15 degrees) = 223.9 m
  expect_equal(round(design@hub.exclusion), 224)
})

test_that("Petals are regrouped into flights after edge clipping", {
  regroup <- dssd:::rosette.regroup
  # All petals flown: template grouping
  expect_equal(as.vector(regroup(1:6, 6, 2, "rosette")), c(1, 2, 3, 1, 2, 3))
  expect_equal(as.vector(regroup(1:6, 6, 2, "rosettezigzag")), c(1, 1, 2, 2, 3, 3))
  # Triangular petals: 3 petals left need only 2 flights
  expect_equal(as.vector(regroup(c(3, 4, 5), 6, 2, "rosette")), c(1, 2, 1))
  # Zigzag petals: only neighbours share a flight, runs wrap around
  f <- regroup(c(1, 2, 5, 6), 6, 2, "rosettezigzag")
  expect_equal(attr(f, "sequence"), c(5, 6, 1, 2))
  expect_equal(as.vector(f), c(2, 2, 1, 1))
  f <- regroup(c(1, 3, 4), 6, 2, "rosettezigzag")
  expect_equal(length(unique(f)), 2)
  expect_equal(f[2], f[3])
})

test_that("Rosettes at the region edge: petals outside are skipped", {
  set.seed(110)
  region <- rect.region()
  w <- 60
  # Centre 50 m from the corner, petal 4 pointing into the corner:
  # petals 3, 4 and 5 lie entirely outside the region
  design <- make.design(region, design = "rosette", samplers = 1,
                        petal.length = 8000, truncation = w, seg.threshold = 0,
                        design.angle = 45, centre.design = "sites",
                        launch.sites = st_sfc(st_point(c(50, 50))))
  survey <- generate.transects(design, quiet = TRUE)
  expect_equal(survey@petal.lines$petal, c(1, 2, 6))
  # Regrouped into 2 flights of at most 2 petals, none longer than 40.3 km
  expect_equal(survey@flights$petals, c("1,6", "2"))
  full.flight <- 2*8000*(2 + 2*sin(15/180*pi))
  expect_true(all(survey@flights$length <= full.flight + 1e-6))
  expect_equal(survey@trackline, sum(survey@flights$length), tolerance = 1e-9)
  expect_equal(survey@cyclictrackline, survey@trackline)
  # Lines are clipped to the region and their strips still do not overlap
  lines <- st_geometry(survey@samplers)
  expect_true(all(st_covered_by(lines, st_buffer(region@region, 1e-6), sparse = FALSE)))
  strips <- dssd:::rosette.strips(lines[[1]], w)
  expect_equal(as.numeric(st_area(strips)), survey@line.length*2*w, tolerance = 1e-6)
})

test_that("Edge rosettes: centres inside, flights within limits", {
  set.seed(111)
  region <- rect.region(30000, 20000)
  reg.geom <- st_geometry(region@region)
  w <- 60
  for(type in c("rosette", "rosettezigzag")){
    args <- list(region, design = type, samplers = 6, centre.design = "random",
                 petal.length = 6000, truncation = w, seg.threshold = 0,
                 design.angle = -1, petals.per.flight = 2)
    if(type == "rosettezigzag") args$zigzag.spacing <- 400
    design <- do.call(make.design, args)
    template.max <- NULL
    for(i in 1:10){
      survey <- generate.transects(design, quiet = TRUE)
      # Centres inside the region
      expect_true(all(st_intersects(st_geometry(survey@centres), reg.geom, sparse = FALSE)))
      # Every petal kept has a line in the region
      expect_true(all(as.numeric(st_length(survey@petal.lines)) > 0))
      # At most petals.per.flight petals per flight, every kept petal flown once
      ids <- strsplit(survey@flights$petals, ",")
      expect_true(all(lengths(ids) <= 2))
      for(r in unique(survey@petal.lines$transect)){
        flown <- unlist(ids[survey@flights$transect == r])
        expect_setequal(as.numeric(flown), survey@petal.lines$petal[survey@petal.lines$transect == r])
        expect_equal(length(flown), length(unique(flown)))
        # As few flights as possible for triangular petals
        if(type == "rosette"){
          expect_equal(sum(survey@flights$transect == r), ceiling(length(flown)/2))
        }
      }
      if(type == "rosettezigzag"){
        # Zigzag flights only join neighbouring petals
        pairs <- ids[lengths(ids) == 2]
        expect_true(all(vapply(pairs, function(p){
          d <- abs(diff(as.numeric(p))); d == 1 || d == 5
        }, logical(1))))
      }
      # No flight is longer than a full flight of the template
      template.max <- max(c(template.max, survey@flights$length))
      expect_equal(survey@trackline, sum(survey@flights$length), tolerance = 1e-9)
      # Strips of one rosette do not overlap: strip area = 2w x length
      for(r in seq_len(nrow(survey@samplers))){
        g <- st_geometry(survey@samplers)[[r]]
        expect_equal(as.numeric(st_area(dssd:::rosette.strips(g, w))),
                     as.numeric(st_length(g))*2*w, tolerance = 1e-6)
      }
    }
    full <- if(type == "rosette") 2*6000*(2 + 2*sin(15/180*pi)) else NA
    if(type == "rosette") expect_true(template.max <= full + 1e-6)
  }
})

test_that("Rosette effort from line.length allows for clipping at the boundary", {
  region <- rect.region(40000, 30000)
  target <- 400000
  for(th in c(0, 50)){
    design <- make.design(region, design = "rosette", line.length = target,
                          petal.length = 6000, truncation = 60, seg.threshold = th,
                          design.angle = -1)
    set.seed(120 + th)
    achieved <- replicate(30, generate.transects(design, quiet = TRUE)@line.length)
    # Complete rosettes would give much less: the expected length is matched
    expect_lt(abs(mean(achieved)/target - 1), 0.08)
  }
  # The calculation uses no random numbers: a cached and an uncached
  # calculation give the same survey
  rm(list = ls(dssd:::rosette.cache), envir = dssd:::rosette.cache)
  set.seed(130)
  s1 <- generate.transects(design, quiet = TRUE)
  set.seed(130)
  s2 <- generate.transects(design, quiet = TRUE)
  expect_equal(st_geometry(s1@samplers), st_geometry(s2@samplers))
})

test_that("A warning is given when few rosettes are expected", {
  region <- rect.region()
  expect_warning(dssd::make.design(region, design = "rosette", line.length = 400000,
                                   petal.length = 8000, truncation = 60),
                 "rosettes are expected")
  expect_warning(dssd::make.design(region, design = "rosette", samplers = 4,
                                   centre.design = "random",
                                   petal.length = 8000, truncation = 60),
                 "Only about 4 rosettes")
  expect_no_warning(dssd::make.design(rect.region(200000, 200000), design = "rosette",
                                      spacing = 30000, petal.length = 8000, truncation = 60))
})

test_that("Covered area of a clipped rosette is the union of its line strips", {
  w <- 60
  # Lines that end on each other, as rosette lines clipped at a boundary can
  lines <- st_multilinestring(list(rbind(c(0, 0), c(1000, 0)), rbind(c(0, 0), c(0, 1000)),
                                   rbind(c(500, 500), c(900, 900))))
  strips <- dssd:::rosette.strips(lines, w)
  parts <- st_buffer(st_cast(st_sfc(lines), "LINESTRING"), w, endCapStyle = "FLAT")
  expect_equal(as.numeric(st_area(strips)), as.numeric(st_area(st_union(parts))))
})
