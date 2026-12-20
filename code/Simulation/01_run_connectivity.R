source("code/01_config.R")
local({
  library(terra)
  library(dplyr)
  out <- sim_out
  MASTER_SEED <- 202612L
  df100 <- readRDS(file.path(issf_out,"data","FINAL_iSSF_data_100m_filtered.RDS"))
  sc_params <- readRDS(file.path(issf_out,"data","FINAL_scaling_parameters_reference_10m.RDS"))
  beta_list <- readRDS(file.path(issf_out,"FINAL_iSSF_simulation_beta_100m.RDS"))
  groups <- c("Female__Mating","Female__Hyperphagia","Male__Mating","Male__Hyperphagia")
  movement_pool <- df100[df100$case_==1 & is.finite(df100$sl_) & df100$sl_>0 & is.finite(df100$ta_),]
  stopifnot(nrow(movement_pool)==18824L)
  names_expected <- c("ELE","VRM","PBUD","PDBF","DistMainR","DistMinorR","DistEdgeAbs")
  whole_files <- setNames(as.list(predictor_path("Simulation",paste0(names_expected,".tif"))),names_expected)
  require_files(unlist(whole_files))
  r_env_master <- lapply(whole_files,terra::rast)
  template100 <- r_env_master$ELE
  for(r in r_env_master) stopifnot(compareGeom(template100,r,stopOnError=FALSE),nlyr(r)==1L)
  rstart <- rast(file.path(rsf_out,"start_domain.tif"))
  rtarget <- rast(file.path(rsf_out,"target_ID.tif"))
  align <- function(r) {
    if(!same.crs(r,template100)) return(project(r,template100,method="near"))
    if(compareGeom(r,template100,stopOnError=FALSE)) return(r)
    resample(r,template100,method="near")
  }
  rstart <- align(rstart)
  rtarget <- align(rtarget)
  complete_cells <- Reduce("&",lapply(r_env_master,function(r) is.finite(values(r,mat=FALSE))))
  start_cells <- which(is.finite(values(rstart,mat=FALSE)) & values(rstart,mat=FALSE)>0 & complete_cells)
  start_xy <- xyFromCell(template100,start_cells)
  revised_ids <- sort(unique(na.omit(as.integer(values(rtarget,mat=FALSE)))))
  stopifnot(length(start_cells)==76484L,length(revised_ids)==4L)
  build_fast_cache <- function(raster_list) {
      out <- list(rasters = raster_list, values = list())
      for (nm in names(raster_list)) {
          out$values[[nm]] <- as.vector(terra::values(raster_list[[nm]]))
      }
      out
  }
  fast_extract_one <- function(cache, name, x, y) {
      n <- length(x)
      out <- rep(NA_real_, n)
      valid_xy <- is.finite(x) & is.finite(y)
      if (!any(valid_xy)) {
          return(out)
      }
      r <- cache$rasters[[name]]
      vals <- cache$values[[name]]
      cells <- terra::cellFromXY(r, cbind(x[valid_xy], y[valid_xy]))
      valid_cell <- !is.na(cells) & cells >= 1L & cells <= length(vals)
      if (any(valid_cell)) {
          destination <- which(valid_xy)[valid_cell]
          out[destination] <- vals[cells[valid_cell]]
      }
      out
  }
  extract_env_complete <- function(cache, x, y) {
      values_now <- data.frame(ELE = fast_extract_one(cache, "ELE", x, y), VRM = fast_extract_one(cache, "VRM", x, y), PBUD = fast_extract_one(cache, 
          "PBUD", x, y), PDBF = fast_extract_one(cache, "PDBF", x, y), DistMainR = fast_extract_one(cache, "DistMainR", x, 
          y), DistMinorR = fast_extract_one(cache, "DistMinorR", x, y), DistEdgeAbs = fast_extract_one(cache, "DistEdgeAbs", 
          x, y))
      apply(values_now, 1L, function(z) {
          all(is.finite(z))
      })
  }
  safe_log_pos <- function(x) {
      log(pmax(x, 1e-04))
  }
  z_ref <- function(x, key) {
      if (!key %in% names(sc_params)) {
          stop("Scaling parameter not found: ", key)
      }
      mu <- as.numeric(sc_params[[key]][["mean"]])
      sigma <- as.numeric(sc_params[[key]][["sd"]])
      if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0) {
          stop("Invalid scaling parameter: ", key)
      }
      (x - mu)/sigma
  }
  extract_start_env_sim <- function(cache, x, y) {
      VRM <- fast_extract_one(cache, "VRM", x, y)
      PDBF <- fast_extract_one(cache, "PDBF", x, y)
      DistMinorR <- fast_extract_one(cache, "DistMinorR", x, y)
      data.frame(z_start_VRM = z_ref(VRM, "start_VRM"), z_start_PDBF = z_ref(PDBF, "start_PDBF"), z_log_start_DistMinorR = z_ref(safe_log_pos(DistMinorR), 
          "log_start_DistMinorR"))
  }
  extract_end_env_sim <- function(cache, x, y) {
      ELE <- fast_extract_one(cache, "ELE", x, y)
      VRM <- fast_extract_one(cache, "VRM", x, y)
      PBUD <- fast_extract_one(cache, "PBUD", x, y)
      PDBF <- fast_extract_one(cache, "PDBF", x, y)
      DistMainR <- fast_extract_one(cache, "DistMainR", x, y)
      DistMinorR <- fast_extract_one(cache, "DistMinorR", x, y)
      DistEdgeAbs <- fast_extract_one(cache, "DistEdgeAbs", x, y)
      zELE <- z_ref(ELE, "end_ELE")
      zVRM <- z_ref(VRM, "end_VRM")
      zPDBF <- z_ref(PDBF, "end_PDBF")
      data.frame(z_end_ELE = zELE, z_end_ELE2 = zELE^2, z_end_VRM = zVRM, z_end_VRM2 = zVRM^2, z_end_PBUD = z_ref(PBUD, "end_PBUD"), 
          z_end_PDBF = zPDBF, z_end_PDBF2 = zPDBF^2, z_log_end_DistMainR = z_ref(safe_log_pos(DistMainR), "log_end_DistMainR"), 
          z_log_end_DistMinorR = z_ref(safe_log_pos(DistMinorR), "log_end_DistMinorR"), z_log_end_DistEdgeAbs = z_ref(safe_log_pos(DistEdgeAbs), 
              "log_end_DistEdgeAbs"))
  }
  generate_candidate_steps <- function(current_x, current_y, previous_heading, sl_pool, ta_pool, n_cand) {
      sl <- sample(sl_pool, size = n_cand, replace = TRUE)
      ta <- sample(ta_pool, size = n_cand, replace = TRUE)
      new_heading <- previous_heading + ta
      new_heading <- atan2(sin(new_heading), cos(new_heading))
      data.frame(cand_x = current_x + sl * cos(new_heading), cand_y = current_y + sl * sin(new_heading), sl_ = sl, log_sl_ = log(sl), 
          ta_ = ta, cos_ta_ = cos(ta), new_heading = new_heading, stringsAsFactors = FALSE)
  }
  calc_eta_sim <- function(beta, dat) {
      eta <- beta[["sl_"]] * dat$sl_ + beta[["log_sl_"]] * dat$log_sl_ + beta[["cos_ta_"]] * dat$cos_ta_ + beta[["log_sl_:cos_ta_"]] * 
          dat$log_sl_ * dat$cos_ta_ + beta[["z_end_ELE"]] * dat$z_end_ELE + beta[["z_end_ELE2"]] * dat$z_end_ELE2 + beta[["z_end_VRM"]] * 
          dat$z_end_VRM + beta[["z_end_VRM2"]] * dat$z_end_VRM2 + beta[["z_end_PBUD"]] * dat$z_end_PBUD + beta[["z_end_PDBF"]] * 
          dat$z_end_PDBF + beta[["z_end_PDBF2"]] * dat$z_end_PDBF2 + beta[["z_log_end_DistMainR"]] * dat$z_log_end_DistMainR + 
          beta[["z_log_end_DistMinorR"]] * dat$z_log_end_DistMinorR + beta[["z_log_end_DistEdgeAbs"]] * dat$z_log_end_DistEdgeAbs + 
          beta[["log_sl_:z_start_VRM"]] * dat$log_sl_ * dat$z_start_VRM + beta[["log_sl_:z_start_PDBF"]] * dat$log_sl_ * 
          dat$z_start_PDBF + beta[["log_sl_:z_log_start_DistMinorR"]] * dat$log_sl_ * dat$z_log_start_DistMinorR
      as.numeric(eta)
  }
  simulate_connectivity_trajectory <- function(sex_i, season_i, simulation_id, beta, sl_pool, ta_pool, fixed_start_x, fixed_start_y, 
      cache_env, cache_target, horizons_i, target_patch_ids_local, n_cand = 11L, max_try = 10L, rng_state) {
      stopifnot(is.integer(rng_state),length(rng_state)==7L)
      assign(".Random.seed",rng_state,envir=.GlobalEnv)
      max_steps <- max(horizons_i)
      start_x <- fixed_start_x
      start_y <- fixed_start_y
      current_x <- start_x
      current_y <- start_y
      previous_heading <- runif(1L, -pi, pi)
      x_vector <- rep(NA_real_, max_steps + 1L)
      y_vector <- rep(NA_real_, max_steps + 1L)
      target_vector <- rep(NA_integer_, max_steps + 1L)
      x_vector[1] <- start_x
      y_vector[1] <- start_y
      n_completed <- 0L
      for (step_i in seq_len(max_steps)) {
          start_env <- extract_start_env_sim(cache_env, current_x, current_y)
          if (!all(is.finite(as.numeric(start_env[1, , drop = TRUE])))) {
              break
          }
          candidate_valid <- NULL
          for (attempt_i in seq_len(max_try)) {
              candidate <- generate_candidate_steps(current_x = current_x, current_y = current_y, previous_heading = previous_heading, 
                  sl_pool = sl_pool, ta_pool = ta_pool, n_cand = n_cand)
              end_env <- extract_end_env_sim(cache_env, candidate$cand_x, candidate$cand_y)
              valid <- complete.cases(end_env) & is.finite(candidate$sl_) & candidate$sl_ > 0 & is.finite(candidate$log_sl_) & 
                  is.finite(candidate$cos_ta_)
              if (!any(valid)) {
                  next
              }
              candidate_valid <- dplyr::bind_cols(candidate[valid, , drop = FALSE], end_env[valid, , drop = FALSE])
              candidate_valid$z_start_VRM <- start_env$z_start_VRM[1]
              candidate_valid$z_start_PDBF <- start_env$z_start_PDBF[1]
              candidate_valid$z_log_start_DistMinorR <- start_env$z_log_start_DistMinorR[1]
              break
          }
          if (is.null(candidate_valid) || nrow(candidate_valid) == 0L) {
              break
          }
          eta <- calc_eta_sim(beta, candidate_valid)
          finite_eta <- is.finite(eta)
          if (!any(finite_eta)) {
              break
          }
          eta[!finite_eta] <- -Inf
          eta <- eta - max(eta[finite_eta])
          weights <- exp(eta)
          weights[!is.finite(weights)] <- 0
          if (sum(weights) <= 0) {
              break
          }
          chosen <- sample(seq_len(nrow(candidate_valid)), size = 1L, prob = weights/sum(weights))
          current_x <- candidate_valid$cand_x[chosen]
          current_y <- candidate_valid$cand_y[chosen]
          previous_heading <- candidate_valid$new_heading[chosen]
          n_completed <- step_i
          x_vector[step_i + 1L] <- current_x
          y_vector[step_i + 1L] <- current_y
          target_now <- fast_extract_one(cache_target, "target_patch_id", current_x, current_y)
          if (length(target_now) == 1L && is.finite(target_now)) {
              target_now_integer <- as.integer(round(target_now))
              if (target_now_integer %in% target_patch_ids_local) {
                  target_vector[step_i + 1L] <- target_now_integer
              }
          }
      }
      x_vector <- x_vector[seq_len(n_completed + 1L)]
      y_vector <- y_vector[seq_len(n_completed + 1L)]
      target_vector <- target_vector[seq_len(n_completed + 1L)]
      displacement <- sqrt((x_vector - start_x)^2 + (y_vector - start_y)^2)
      points <- data.frame(step = 0:n_completed, x = x_vector, y = y_vector, target_patch_id = target_vector, stringsAsFactors = FALSE)
      list(Sex = sex_i, Season = season_i, simulation_id = simulation_id, source_type = "seed202612", start_x = start_x, 
          start_y = start_y, max_horizon = max_steps, n_completed = n_completed, complete = n_completed == max_steps, maximum_displacement = max(displacement, 
              na.rm = TRUE), points = points)
  }
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
  set.seed(MASTER_SEED)
  master_state <- .Random.seed
  n_sim <- 1000L
  jobs <- do.call(rbind,lapply(groups,function(k) {
    parts <- strsplit(k,"__",fixed=TRUE)[[1]]
    j <- sample.int(nrow(start_xy),n_sim,replace=TRUE)
    data.frame(batch="seed202612",group=k,Sex=parts[1],Season=parts[2],simulation_id=seq_len(n_sim),
               start_cell=start_cells[j],start_x=start_xy[j,1],start_y=start_xy[j,2],stringsAsFactors=FALSE)
  }))
  jobs$master_seed <- MASTER_SEED
  jobs$stream_index <- seq_len(nrow(jobs))
  states <- vector("list",nrow(jobs))
  state <- master_state
  for(i in seq_along(states)) {
    state <- parallel::nextRNGStream(state)
    states[[i]] <- state
  }
  jobs$rng_state <- I(states)
  jobs$horizon <- ifelse(jobs$Season=="Mating",1512L,1420L)

  stopifnot(nrow(jobs)==4000L)
  cache_env <- build_fast_cache(r_env_master)
  cache_target <- build_fast_cache(list(target_patch_id=rtarget))
  pools <- setNames(lapply(groups,function(k) {
    a <- movement_pool[paste(movement_pool$Sex,movement_pool$Season,sep="__")==k,]
    list(sl=a$sl_,ta=a$ta_)
  }),groups)
  run <- function(i) {
    j <- jobs[i,]
    k <- j$group
    z <- simulate_connectivity_trajectory(j$Sex,j$Season,j$simulation_id,beta_list[[k]],pools[[k]]$sl,pools[[k]]$ta,
      j$start_x,j$start_y,cache_env,cache_target,j$horizon,revised_ids,rng_state=jobs$rng_state[[i]])
    if(!z$complete) stop("Incomplete trajectory: ",i)
    z
  }
  # First actual run is a sequential smoke test; do not replace incomplete trajectories.
  first <- run(1L)
  stopifnot(first$complete)
  valid <- is.finite(values(template100,mat=FALSE))
  visits <- setNames(lapply(groups,function(k) lapply(1:3,function(i) ifelse(valid,0L,NA_integer_))),groups)
  target_values <- values(rtarget,mat=FALSE)
  dist <- setNames(lapply(revised_ids,function(id) {
    mask <- setValues(rast(template100),ifelse(is.finite(target_values)&target_values==id,1,NA))
    values(terra::distance(mask),mat=FALSE)
  }),as.character(revised_ids))
  ans <- target_ans <- vector("list",nrow(jobs))
  for(i in seq_len(nrow(jobs))) {
    z <- if(i==1L) first else run(i)
    h <- if(z$Season=="Mating") 378L else 355L
    k <- jobs$group[i]
    cs <- cellFromXY(template100,cbind(z$points$x,z$points$y))
    for(t in 1:3) visits[[k]][[t]] <- visits[[k]][[t]] + tabulate(cs[z$points$step>0 & z$points$step<=h*c(1L,2L,4L)[t]],nbins=ncell(template100))
    ans[[i]] <- data.frame(Sex=z$Sex,Season=z$Season,simulation_id=z$simulation_id,horizon=h*c(1L,2L,4L),
      reached=vapply(h*c(1L,2L,4L),function(t) any(z$points$target_patch_id[z$points$step<=t] %in% revised_ids),logical(1)))
    if(i%%100L==0L) cat(i,"/ 4000 complete
")
  }
  tab <- do.call(rbind,ans)
  bygroup <- aggregate(reached~Sex+Season+horizon,tab,function(x) sum(x))
  bygroup$n_trajectories <- 1000L
  write.csv(bygroup,file.path(out,"arrivals.csv"),row.names=FALSE)
  write.csv(do.call(rbind,target_ans),file.path(out,"target_arrivals_distances.csv"),row.names=FALSE)
  for(k in groups) for(t in 1:3) {
    count <- visits[[k]][[t]]
    h <- if(grepl("Mating$",k)) 378L else 355L
    h <- h*c(1L,2L,4L)[t]
    stopifnot(sum(count,na.rm=TRUE)==1000L*h)
    bins <- rep(NA_integer_,length(count))
    bins[is.finite(count)&count==0] <- 0L
    pos <- which(is.finite(count)&count>0)
    if(length(pos)) bins[pos] <- as.integer(pmax(1,pmin(10,ceiling(rank(count[pos],ties.method="first")/length(pos)*10))))
    writeRaster(setValues(rast(template100),count),file.path(out,paste0(k,"_H",h,"_visits.tif")),overwrite=TRUE)
    writeRaster(setValues(rast(template100),bins),file.path(out,paste0(k,"_H",h,"_bins.tif")),overwrite=TRUE)
  }
})
