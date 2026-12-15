#' @title run.coverage
#' @description This function can be used to assess the coverage of
#' a design and also assess design statistics, such as how the number
#' of samplers, the line length, trackline length or percentage
#' coverage varies between surveys generated from the same design.
#' It generates the specified number of surveys from the
#' design and looks to see which of the coverage grid points, a
#' systematic grid of points across the survey region, are included
#' in each survey. When calculating coverage scores if more than
#' one sampler falls on a grid point then that grid point gets
#' allocated the appropriate count. These counts are then averaged
#' over the number of surveys which have been generated. At the same
#' time it records the relevant statistics for the design. While 100
#' repetitions may be sufficient to get an idea of design statistics
#' 1000 or even more repetitions may be needed to gain a good
#' representation of the coverage scores across the study region.
#' @details See ?make.design for example code.
#'
#' The coverage scores and design statistics (e.g. covered area) depend on
#' the design truncation distance. The truncation used is recorded, and if
#' the truncation of the design is changed afterwards (e.g.
#' \code{design@truncation <- 100}) printing, plotting or extracting the
#' coverage will give a warning. In that case run.coverage should be re-run
#' on the modified design.
#' @param design an object which inherits from the Survey.Design
#' class.
#' @param reps the number of times you wish the coverage simulation
#' to be carried out.
#' @param save.transects a directory where the shapefiles for the
#' transects can be saved. The shapefile names will be S1, S2, ...
#' existing files in the directory will not be overwritten.
#' @param run.parallel logical option to use multiple processors.
#' @param max.cores integer maximum number of cores to use, if not
#' specified then one less than the number available will be used.
#' @param quiet when TRUE no progress counter is displayed.
#' @return this function returns the survey design object passed in
#' and it will now include the coverage and design statistics.
#' @seealso \link{make.design}
#' @export
#' @importFrom stats median sd
run.coverage <- function(design, reps = 10, save.transects = "", run.parallel = FALSE,
                         max.cores = NA, quiet = FALSE){
#Calculates the coverage scores for the design supplied
#Also stores summary statistics
#All values are returned within the design object
  inout <- function(poly, pts){
    inside <- sf::st_intersects(pts, poly, sparse = FALSE)
    inside <- ifelse(inside, 1, 0)
    return(inside)
  }
  #Check that the coverage grid has a grid!
  if(length(design@coverage.grid@grid) == 0){
    warning("No coverage grid, generating a default grid with 1000 points.", call. = FALSE)
    design@coverage.grid <- make.coverage(region = design@region)
  }
  coverage <- design@coverage.grid
  #Get region
  region <- design@region
  if(length(region@strata.name) > 0){
    strata.names <- region@strata.name
    strata.count <- length(region@strata.name)
  }else{
    strata.names <- region@region.name
    strata.count <- 1
  }
  #Get coverage grid points and a count
  pts <- coverage@grid$geometry
  grid.count <- length(coverage@grid$geometry)
  #Store values
  cov.area <- transect.count <- line.length <- trackline <- cyclictrackline <- transit <- cyclictransit <- matrix(rep(NA, reps*strata.count), ncol = strata.count, dimnames = list(1:reps, strata.names))
  is.rosette <- inherits(design, "Rosette.Transect.Design")
  total.hits <- rep(0, grid.count)
  run.single.coverage.rep <- function(rep.id, design, pts, grid.count, save.transects){
    transects <- generate.transects(design, quiet = TRUE)
    if(is.null(transects)){
      return(list(success = FALSE))
    }
    if(save.transects != ""){
      suppressMessages(write.transects(transects, paste(save.transects, "/S", rep.id, ".shp", sep = "")))
    }
    polys <- transects@cov.area.polys$geometry
    hits <- lapply(polys, FUN = inout, pts = pts)
    hits <- matrix(unlist(hits), nrow = grid.count)
    hits <- apply(hits, FUN = sum, MARGIN = 1)
    out <- list(success = TRUE,
                hits = hits,
                cov.area = transects@cov.area,
                transect.count = transects@samp.count)
    if(inherits(design, "Line.Transect.Design")){
      out$line.length <- transects@line.length
      out$trackline <- transects@trackline
      out$cyclictrackline <- transects@cyclictrackline
    }
    if(inherits(transects, "Rosette.Transect")){
      out$transit <- transects@transit
      out$cyclictransit <- transects@cyclictransit
    }
    return(out)
  }

  n.cores <- 1
  if(run.parallel){
    available.cores <- parallel::detectCores()
    if(is.na(available.cores)){
      warning("Could not detect number of cores. Running coverage in serial mode.", call. = FALSE)
      run.parallel <- FALSE
    }else{
      if(is.na(max.cores)){
        n.cores <- max(1, available.cores - 1)
      }else{
        n.cores <- min(max.cores, available.cores)
      }
      if(n.cores <= 1){
        warning("Only one core available/requested. Running coverage in serial mode.", call. = FALSE)
        run.parallel <- FALSE
      }
    }
  }

  rep.results <- vector("list", reps)
  if(run.parallel){
    if(!quiet){
      message("Running coverage in parallel with ", n.cores, " cores; progress bar is disabled.")
    }
    my.cluster <- parallel::makeCluster(n.cores)
    on.exit(parallel::stopCluster(my.cluster), add = TRUE)
    # One independent L'Ecuyer-CMRG stream per repetition, seeded from the
    # caller's RNG, so results are reproducible after set.seed() regardless of
    # the number of cores or the order in which repetitions are scheduled
    rep.seeds <- vector("list", reps)
    rep.seeds[[1]] <- c(10407L, sample.int(.Machine$integer.max - 1L, 6, replace = TRUE))
    if(reps > 1){
      for(i in 2:reps){
        rep.seeds[[i]] <- parallel::nextRNGStream(rep.seeds[[i-1]])
      }
    }
    # Workers start with the default library paths; give them this session's
    # paths so they load the same dssd (as dsims does for its daemons). The
    # paths are set and dssd is loaded in one call, as a project library
    # manager (e.g. renv) may reset the library paths between calls.
    worker.versions <- parallel::clusterCall(my.cluster, function(lib.paths){
      .libPaths(lib.paths)
      suppressPackageStartupMessages(library(dssd))
      as.character(utils::packageVersion("dssd"))
    }, .libPaths())
    if(any(unlist(worker.versions) != as.character(utils::packageVersion("dssd")))){
      stop("The parallel workers loaded dssd version ", unlist(worker.versions)[1],
           " but this session uses version ", utils::packageVersion("dssd"),
           ". Install the same version in all libraries or run without run.parallel.",
           call. = FALSE)
    }
    worker.state <- list(design = design,
                         pts = pts,
                         grid.count = grid.count,
                         save.transects = save.transects)
    parallel::clusterExport(my.cluster,
                            varlist = c("worker.state", "rep.seeds", "run.single.coverage.rep", "inout"),
                            envir = environment())
    worker.fun <- function(i){
      RNGkind("L'Ecuyer-CMRG")
      assign(".Random.seed", rep.seeds[[i]], envir = globalenv())
      run.single.coverage.rep(rep.id = i,
                              design = worker.state$design,
                              pts = worker.state$pts,
                              grid.count = worker.state$grid.count,
                              save.transects = worker.state$save.transects)
    }
    parallel::clusterExport(my.cluster, varlist = "worker.fun", envir = environment())
    rep.results <- parallel::parLapplyLB(my.cluster, X = as.list(1:reps), fun = worker.fun)
  }else{
    for(rep in 1:reps){
      rep.results[[rep]] <- run.single.coverage.rep(rep.id = rep,
                                                    design = design,
                                                    pts = pts,
                                                    grid.count = grid.count,
                                                    save.transects = save.transects)
      if(!quiet){
        percent.complete <- round((rep/reps)*100, 1)
        message("\r  ", percent.complete, "% complete      \r", appendLF = FALSE)
      }
    }
  }

  for(rep in 1:reps){
    rep.result <- rep.results[[rep]]
    if(is.null(rep.result) || !isTRUE(rep.result$success)){
      warning("No transects generated, coverage run cancelled. Please check your design.", call. = FALSE)
      return(design)
    }
    total.hits <- total.hits + rep.result$hits
    cov.area[rep,] <- rep.result$cov.area
    transect.count[rep,] <- rep.result$transect.count
    if(inherits(design, "Line.Transect.Design")){
      line.length[rep,] <- rep.result$line.length
      trackline[rep,] <- rep.result$trackline
      cyclictrackline[rep,] <- rep.result$cyclictrackline
    }
    if(is.rosette){
      transit[rep,] <- rep.result$transit
      cyclictransit[rep,] <- rep.result$cyclictransit
    }
  }
  #Calculate summary statistics
  sampler.summary <- matrix(rep(NA, 5*(strata.count+1)), ncol = (strata.count+1), dimnames = list(c("Minimum", "Mean", "Median", "Maximum", "sd"), c(strata.names, "Total")))
  sampler.summary[1,1:strata.count] <- apply(transect.count, 2, min)
  sampler.summary[2,1:strata.count] <- apply(transect.count, 2, mean)
  sampler.summary[3,1:strata.count] <- apply(transect.count, 2, median)
  sampler.summary[4,1:strata.count] <- apply(transect.count, 2, max)
  sampler.summary[5,1:strata.count] <- apply(transect.count, 2, sd)
  sampler.totals <- apply(transect.count, 1, FUN = sum, na.rm = TRUE)
  sampler.summary[1,(strata.count+1)] <- min(sampler.totals)
  sampler.summary[2,(strata.count+1)] <- mean(sampler.totals)
  sampler.summary[3,(strata.count+1)] <- median(sampler.totals)
  sampler.summary[4,(strata.count+1)] <- max(sampler.totals)
  sampler.summary[5,(strata.count+1)] <- sd(sampler.totals)
  sampler.summary <- round(sampler.summary, 1)


  cov.area.summary <- matrix(rep(NA, 5*(strata.count+1)), ncol = (strata.count+1), dimnames = list(c("Minimum", "Mean", "Median", "Maximum", "sd"), c(strata.names, "Total")))
  cov.area.summary[1,1:strata.count] <- apply(cov.area, 2, min)
  cov.area.summary[2,1:strata.count] <- apply(cov.area, 2, mean)
  cov.area.summary[3,1:strata.count] <- apply(cov.area, 2, median)
  cov.area.summary[4,1:strata.count] <- apply(cov.area, 2, max)
  cov.area.summary[5,1:strata.count] <- apply(cov.area, 2, sd)
  cov.area.totals <- apply(cov.area, 1, FUN = sum, na.rm = TRUE)
  cov.area.summary[1,(strata.count+1)] <- min(cov.area.totals)
  cov.area.summary[2,(strata.count+1)] <- mean(cov.area.totals)
  cov.area.summary[3,(strata.count+1)] <- median(cov.area.totals)
  cov.area.summary[4,(strata.count+1)] <- max(cov.area.totals)
  cov.area.summary[5,(strata.count+1)] <- sd(cov.area.totals)
  cov.area.summary <- round(cov.area.summary, 2)

  areas <- region@area
  cov.area.percent <- matrix(rep(NA, 5*(strata.count+1)), ncol = (strata.count+1), dimnames = list(c("Minimum", "Mean", "Median", "Maximum", "sd"), c(strata.names, "Total")))
  cov.area.percent[1,1:strata.count] <- (apply(cov.area, 2, min)/areas)*100
  cov.area.percent[2,1:strata.count] <- (apply(cov.area, 2, mean)/areas)*100
  cov.area.percent[3,1:strata.count] <- (apply(cov.area, 2, median)/areas)*100
  cov.area.percent[4,1:strata.count] <- (apply(cov.area, 2, max)/areas)*100
  cov.area.percent[5,1:strata.count] <- (apply(cov.area, 2, sd)/areas)*100
  cov.area.totals <- apply(cov.area, 1, FUN = sum, na.rm = TRUE)/sum(areas)*100
  cov.area.percent[1,(strata.count+1)] <- min(cov.area.totals)
  cov.area.percent[2,(strata.count+1)] <- mean(cov.area.totals)
  cov.area.percent[3,(strata.count+1)] <- median(cov.area.totals)
  cov.area.percent[4,(strata.count+1)] <- max(cov.area.totals)
  cov.area.percent[5,(strata.count+1)] <- sd(cov.area.totals)
  cov.area.percent <- round(cov.area.percent, 2)

  summary.stats <- list(sampler.count = sampler.summary,
                        cov.area = cov.area.summary,
                        p.cov.area = cov.area.percent)

  if(inherits(design, "Line.Transect.Design")){
    line.len.summary <- matrix(rep(NA, 5*(strata.count+1)), ncol = (strata.count+1), dimnames = list(c("Minimum", "Mean", "Median", "Maximum", "sd"), c(strata.names, "Total")))
    line.len.summary[1,1:strata.count] <- apply(line.length, 2, min)
    line.len.summary[2,1:strata.count] <- apply(line.length, 2, mean)
    line.len.summary[3,1:strata.count] <- apply(line.length, 2, median)
    line.len.summary[4,1:strata.count] <- apply(line.length, 2, max)
    line.len.summary[5,1:strata.count] <- apply(line.length, 2, sd)
    line.len.totals <- apply(line.length, 1, FUN = sum, na.rm = TRUE)
    line.len.summary[1,(strata.count+1)] <- min(line.len.totals)
    line.len.summary[2,(strata.count+1)] <- mean(line.len.totals)
    line.len.summary[3,(strata.count+1)] <- median(line.len.totals)
    line.len.summary[4,(strata.count+1)] <- max(line.len.totals)
    line.len.summary[5,(strata.count+1)] <- sd(line.len.totals)
    line.len.summary <- round(line.len.summary, 2)
    summary.stats$line.length <- line.len.summary

    trackline.summary <- matrix(rep(NA, 5*(strata.count+1)), ncol = (strata.count+1), dimnames = list(c("Minimum", "Mean", "Median", "Maximum", "sd"), c(strata.names, "Total")))
    trackline.summary[1,1:strata.count] <- apply(trackline, 2, min)
    trackline.summary[2,1:strata.count] <- apply(trackline, 2, mean)
    trackline.summary[3,1:strata.count] <- apply(trackline, 2, median)
    trackline.summary[4,1:strata.count] <- apply(trackline, 2, max)
    trackline.summary[5,1:strata.count] <- apply(trackline, 2, sd)
    trackline.totals <- apply(trackline, 1, FUN = sum, na.rm = TRUE)
    trackline.summary[1,(strata.count+1)] <- min(trackline.totals)
    trackline.summary[2,(strata.count+1)] <- mean(trackline.totals)
    trackline.summary[3,(strata.count+1)] <- median(trackline.totals)
    trackline.summary[4,(strata.count+1)] <- max(trackline.totals)
    trackline.summary[5,(strata.count+1)] <- sd(trackline.totals)
    trackline.summary <- round(trackline.summary, 2)
    summary.stats$trackline <- trackline.summary

    cyclictrackline.summary <- matrix(rep(NA, 5*(strata.count+1)), ncol = (strata.count+1), dimnames = list(c("Minimum", "Mean", "Median", "Maximum", "sd"), c(strata.names, "Total")))
    cyclictrackline.summary[1,1:strata.count] <- apply(cyclictrackline, 2, min)
    cyclictrackline.summary[2,1:strata.count] <- apply(cyclictrackline, 2, mean)
    cyclictrackline.summary[3,1:strata.count] <- apply(cyclictrackline, 2, median)
    cyclictrackline.summary[4,1:strata.count] <- apply(cyclictrackline, 2, max)
    cyclictrackline.summary[5,1:strata.count] <- apply(cyclictrackline, 2, sd)
    cyclictrackline.totals <- apply(cyclictrackline, 1, FUN = sum, na.rm = TRUE)
    cyclictrackline.summary[1,(strata.count+1)] <- min(cyclictrackline.totals)
    cyclictrackline.summary[2,(strata.count+1)] <- mean(cyclictrackline.totals)
    cyclictrackline.summary[3,(strata.count+1)] <- median(cyclictrackline.totals)
    cyclictrackline.summary[4,(strata.count+1)] <- max(cyclictrackline.totals)
    cyclictrackline.summary[5,(strata.count+1)] <- sd(cyclictrackline.totals)
    cyclictrackline.summary <- round(cyclictrackline.summary, 2)
    summary.stats$cyclictrackline <- cyclictrackline.summary
  }
  if(is.rosette){
    # Moves between rosette centres, reported apart from the flown trackline
    summarise.reps <- function(values){
      out <- matrix(rep(NA, 5*(strata.count+1)), ncol = (strata.count+1), dimnames = list(c("Minimum", "Mean", "Median", "Maximum", "sd"), c(strata.names, "Total")))
      stat.funs <- list(min, mean, median, max, sd)
      totals <- apply(values, 1, FUN = sum, na.rm = TRUE)
      for(i in seq_along(stat.funs)){
        out[i, 1:strata.count] <- apply(values, 2, stat.funs[[i]])
        out[i, strata.count+1] <- stat.funs[[i]](totals)
      }
      round(out, 2)
    }
    summary.stats$transit <- summarise.reps(transit)
    summary.stats$cyclictransit <- summarise.reps(cyclictransit)
  }
  design@coverage.scores <- total.hits/reps
  # Record the truncation used so later changes to the design can be detected
  attr(summary.stats, "truncation") <- design@truncation
  design@design.statistics <- summary.stats
  design@coverage.reps <- reps
  return(design)
}


