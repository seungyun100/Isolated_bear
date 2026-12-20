source("code/01_config.R")
local({
  library(terra)
  out <- file.path(issf_out,"validation")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  n_full_sim <- 200L; n_cand_per_step <- 11L; max_resample_try <- 10L
  n_boot <- 999L; cv_bins <- 10L
  rng <- Sys.getenv("LOIO_RNG",unset="")
  if(!rng %in% c("L'Ecuyer-CMRG","Mersenne-Twister")) stop("Set LOIO_RNG to the previously verified RNG kind.")
  df <- readRDS(file.path(issf_out,"data","FINAL_iSSF_data_100m_filtered.RDS"))
  sc_params <- readRDS(file.path(issf_out,"data","FINAL_scaling_parameters_reference_10m.RDS"))
  model_terms <- readRDS(file.path(issf_out,"data","FINAL_iSSF_model_definition.RDS"))$final_model_terms
  coef_tab <- readRDS(file.path(issf_out,"02_track_coefficients_100m.RDS"))
  used <- df[df$case_==1L,,drop=FALSE]
  rm(df)
  stopifnot(nrow(used)==18824L,length(unique(used$id_season))==41L)
  key <- function(d,cols) do.call(paste,c(as.list(d[cols]),sep="|"))
  trackkey <- c("Sex","Season","held_real_id","id_season")
  groupkey <- c("Sex","Season")
  rnames <- c("ELE","VRM","PBUD_E","PBUD_L","PDBF_E","PDBF_L","DistMainR","DistMinorR","DistEdgeAbs_E","DistEdgeAbs_L")
  raster_files <- setNames(as.list(predictor_path("iSSF",paste0(rnames,"_100m.tif"))),rnames)
  require_files(unlist(raster_files))
  groups <- expand.grid(Season=c("Mating","Hyperphagia"),Sex=c("Female","Male"),stringsAsFactors=FALSE)
  schedule_list <- list()
  for(gg in seq_len(nrow(groups))) {
    a <- used[used$Sex==groups$Sex[gg] & used$Season==groups$Season[gg],,drop=FALSE]
    ids <- sort(unique(as.character(a$real_id)),method="radix")
    for(jj in seq_along(ids)) {
      ts <- sort(unique(as.character(a$id_season[a$real_id==ids[jj]])),method="radix")
      for(kk in seq_along(ts)) {
        full_seed <- 520000L+gg*1000L+jj+kk*10000L
        boot_seed <- 400000000L+gg*1000000L+jj*10000L+kk*100L
        schedule_list[[length(schedule_list)+1L]] <- data.frame(Sex=groups$Sex[gg],Season=groups$Season[gg],
          held_real_id=ids[jj],id_season=ts[kk],group_index=gg,individual_index=jj,track_index=kk,
          n_steps=sum(a$id_season==ts[kk]),full_seed=full_seed,bin_seed=full_seed+100000L,boot_seed=boot_seed)
      }
    }
  }
  jobs <- do.call(rbind,schedule_list)
  z_ref <- function(x, key) {
      if (!key %in% names(sc_params)) {
          stop("Scaling parameter not found: ", key)
      }
      mu <- as.numeric(sc_params[[key]]["mean"])
      sigma <- as.numeric(sc_params[[key]]["sd"])
      if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0) {
          stop("Invalid scaling parameter: ", key)
      }
      (x - mu)/sigma
  }

  safe_log_pos <- function(x) {
      log(pmax(x, 1e-04))
  }

  pool_ivw <- function(fits) {
      fits <- Filter(Negate(is.null), fits)
      if (length(fits) == 0) {
          return(NULL)
      }
      all_names <- unique(unlist(lapply(fits, function(f) names(f$beta))))
      beta_pool <- setNames(rep(NA_real_, length(all_names)), all_names)
      se_pool <- setNames(rep(NA_real_, length(all_names)), all_names)
      for (nm in all_names) {
          bs <- numeric(0)
          s2s <- numeric(0)
          for (f in fits) {
              if (nm %in% names(f$beta) && nm %in% names(f$se)) {
                  b <- f$beta[[nm]]
                  s <- f$se[[nm]]
                  if (is.finite(b) && is.finite(s) && s > 0) {
                    bs <- c(bs, b)
                    s2s <- c(s2s, s^2)
                  }
              }
          }
          if (length(bs) > 0) {
              w <- 1/s2s
              beta_pool[[nm]] <- sum(bs * w)/sum(w)
              se_pool[[nm]] <- sqrt(1/sum(w))
          }
      }
      list(beta = beta_pool, se = se_pool)
  }

  build_raster_cache <- function() {
      rasters <- lapply(raster_files, terra::rast)
      values <- lapply(rasters, function(r) as.vector(terra::values(r)))
      list(rasters = rasters, values = values)
  }

  fast_extract_one <- function(cache, name, x, y) {
      out <- rep(NA_real_, length(x))
      ok <- is.finite(x) & is.finite(y)
      if (!any(ok)) {
          return(out)
      }
      cells <- terra::cellFromXY(cache$rasters[[name]], cbind(x[ok], y[ok]))
      vals <- cache$values[[name]]
      good <- !is.na(cells) & cells >= 1 & cells <= length(vals)
      if (any(good)) {
          dest <- which(ok)[good]
          out[dest] <- vals[cells[good]]
      }
      out
  }

  extract_start_env_fast <- function(cache, x, y, period_now) {
      pdbf_name <- if (period_now == "E") 
          "PDBF_E"
      else "PDBF_L"
      vrm <- fast_extract_one(cache, "VRM", x, y)
      pdbf <- fast_extract_one(cache, pdbf_name, x, y)
      minor <- fast_extract_one(cache, "DistMinorR", x, y)
      data.frame(z_start_VRM = z_ref(vrm, "start_VRM"), z_start_PDBF = z_ref(pdbf, "start_PDBF"), z_log_start_DistMinorR = z_ref(safe_log_pos(minor), 
          "log_start_DistMinorR"))
  }

  extract_end_env_fast <- function(cache, x, y, period_now) {
      if (period_now == "E") {
          pbud_name <- "PBUD_E"
          pdbf_name <- "PDBF_E"
          edge_name <- "DistEdgeAbs_E"
      }
      else if (period_now == "L") {
          pbud_name <- "PBUD_L"
          pdbf_name <- "PDBF_L"
          edge_name <- "DistEdgeAbs_L"
      }
      else {
          stop("Invalid period: ", period_now)
      }
      ele <- fast_extract_one(cache, "ELE", x, y)
      vrm <- fast_extract_one(cache, "VRM", x, y)
      pbud <- fast_extract_one(cache, pbud_name, x, y)
      pdbf <- fast_extract_one(cache, pdbf_name, x, y)
      mainr <- fast_extract_one(cache, "DistMainR", x, y)
      minorr <- fast_extract_one(cache, "DistMinorR", x, y)
      edge <- fast_extract_one(cache, edge_name, x, y)
      z_ele <- z_ref(ele, "end_ELE")
      z_vrm <- z_ref(vrm, "end_VRM")
      z_pdbf <- z_ref(pdbf, "end_PDBF")
      data.frame(z_end_ELE = z_ele, z_end_ELE2 = z_ele^2, z_end_VRM = z_vrm, z_end_VRM2 = z_vrm^2, z_end_PBUD = z_ref(pbud, 
          "end_PBUD"), z_end_PDBF = z_pdbf, z_end_PDBF2 = z_pdbf^2, z_log_end_DistMainR = z_ref(safe_log_pos(mainr), "log_end_DistMainR"), 
          z_log_end_DistMinorR = z_ref(safe_log_pos(minorr), "log_end_DistMinorR"), z_log_end_DistEdgeAbs = z_ref(safe_log_pos(edge), 
              "log_end_DistEdgeAbs"))
  }

  calc_eta_from_beta <- function(beta_vec, newdata) {
      beta_vec <- beta_vec[is.finite(beta_vec)]
      eta <- numeric(nrow(newdata))
      for (term_name in names(beta_vec)) {
          parts <- strsplit(term_name, ":", fixed = TRUE)[[1]]
          val <- rep(1, nrow(newdata))
          ok <- TRUE
          for (p in parts) {
              if (!p %in% names(newdata)) {
                  ok <- FALSE
                  break
              }
              val <- val * as.numeric(newdata[[p]])
          }
          if (ok) {
              eta <- eta + beta_vec[[term_name]] * val
          }
      }
      eta
  }

  generate_candidate_steps <- function(current_x, current_y, prev_heading, sl_pool, ta_pool, n_cand) {
      sl <- sample(sl_pool, size = n_cand, replace = TRUE)
      ta <- sample(ta_pool, size = n_cand, replace = TRUE)
      heading <- prev_heading + ta
      data.frame(sl_ = sl, log_sl_ = log(pmax(sl, 1e-08)), cos_ta_ = cos(ta), ta_ = ta, cand_x = current_x + sl * cos(heading), 
          cand_y = current_y + sl * sin(heading), new_heading = heading)
  }

  simulate_full_ud <- function(beta_vec, test_track, train_used, cache, seed, keep_trajectories = FALSE) {
      set.seed(seed)
      template <- cache$rasters$ELE
      ud_vals <- ifelse(is.na(cache$values$ELE), NA_real_, 0)
      sl_pool <- train_used$sl_
      sl_pool <- sl_pool[is.finite(sl_pool) & sl_pool > 0]
      ta_pool <- train_used$ta_
      ta_pool <- ta_pool[is.finite(ta_pool)]
      if (length(sl_pool) < 10L || length(ta_pool) < 10L) {
          stop("Movement proposal pool too small.")
      }
      n_steps <- nrow(test_track)
      start_x <- test_track$x1_[1]
      start_y <- test_track$y1_[1]
      period_sequence <- as.character(test_track$period)
      cell_record <- integer(n_full_sim * n_steps)
      n_record <- 0L
      completion <- numeric(n_full_sim)
      trajectory_list <- if (keep_trajectories) {
          vector("list", n_full_sim)
      }
      else {
          NULL
      }
      for (sim_i in seq_len(n_full_sim)) {
          current_x <- start_x
          current_y <- start_y
          prev_heading <- runif(1, -pi, pi)
          n_completed <- 0L
          if (keep_trajectories) {
              trajectory_i <- data.frame(sim_id = sim_i, step = 0L, x = current_x, y = current_y)
          }
          for (step_i in seq_len(n_steps)) {
              period_now <- period_sequence[step_i]
              start_vals <- extract_start_env_fast(cache, current_x, current_y, period_now)
              if (any(!is.finite(as.numeric(start_vals[1, ])))) {
                  break
              }
              cand_valid <- NULL
              for (try_i in seq_len(max_resample_try)) {
                  cand <- generate_candidate_steps(current_x = current_x, current_y = current_y, prev_heading = prev_heading, 
                    sl_pool = sl_pool, ta_pool = ta_pool, n_cand = n_cand_per_step)
                  end_vals <- extract_end_env_fast(cache, cand$cand_x, cand$cand_y, period_now)
                  valid <- complete.cases(end_vals) & is.finite(cand$sl_) & is.finite(cand$log_sl_) & is.finite(cand$cos_ta_)
                  if (!any(valid)) {
                    next
                  }
                  cand_valid <- cbind(cand[valid, , drop = FALSE], end_vals[valid, , drop = FALSE])
                  cand_valid$z_start_VRM <- start_vals$z_start_VRM[1]
                  cand_valid$z_start_PDBF <- start_vals$z_start_PDBF[1]
                  cand_valid$z_log_start_DistMinorR <- start_vals$z_log_start_DistMinorR[1]
                  break
              }
              if (is.null(cand_valid) || nrow(cand_valid) == 0) {
                  break
              }
              eta <- calc_eta_from_beta(beta_vec, cand_valid)
              if (all(!is.finite(eta))) {
                  break
              }
              eta <- eta - max(eta, na.rm = TRUE)
              w <- exp(eta)
              if (any(!is.finite(w)) || sum(w) <= 0) {
                  break
              }
              chosen <- sample(seq_len(nrow(cand_valid)), size = 1L, prob = w/sum(w))
              current_x <- cand_valid$cand_x[chosen]
              current_y <- cand_valid$cand_y[chosen]
              prev_heading <- cand_valid$new_heading[chosen]
              cell_i <- terra::cellFromXY(template, cbind(current_x, current_y))
              if (!is.na(cell_i)) {
                  n_record <- n_record + 1L
                  cell_record[n_record] <- cell_i
              }
              n_completed <- n_completed + 1L
              if (keep_trajectories) {
                  trajectory_i <- rbind(trajectory_i, data.frame(sim_id = sim_i, step = step_i, x = current_x, y = current_y))
              }
          }
          completion[sim_i] <- n_completed/n_steps
          if (keep_trajectories) {
              trajectory_list[[sim_i]] <- trajectory_i
          }
      }
      if (n_record == 0L) {
          stop("Full iSSF simulation generated no valid locations.")
      }
      tab <- table(cell_record[seq_len(n_record)])
      idx <- as.integer(names(tab))
      ud_vals[idx] <- as.numeric(tab)
      total_visits <- sum(ud_vals, na.rm = TRUE)
      if (!is.finite(total_visits) || total_visits <= 0) {
          stop("Invalid simulated visit total.")
      }
      ud_vals <- ud_vals/total_visits
      ud <- template
      terra::values(ud) <- ud_vals
      names(ud) <- "predicted_UD"
      attr(ud, "mean_completion") <- mean(completion)
      attr(ud, "min_completion") <- min(completion)
      trajectories <- if (keep_trajectories) {
          do.call(rbind, trajectory_list)
      }
      else {
          NULL
      }
      list(ud = ud, trajectories = trajectories)
  }

  get_complete_case_cells <- function(cache, period_now) {
      if (period_now == "E") {
          names_now <- c("ELE", "VRM", "PBUD_E", "PDBF_E", "DistMainR", "DistMinorR", "DistEdgeAbs_E")
      }
      else if (period_now == "L") {
          names_now <- c("ELE", "VRM", "PBUD_L", "PDBF_L", "DistMainR", "DistMinorR", "DistEdgeAbs_L")
      }
      else {
          stop("Invalid landscape period: ", period_now)
      }
      n_cells <- length(cache$values$ELE)
      valid <- rep(TRUE, n_cells)
      for (nm in names_now) {
          vals <- cache$values[[nm]]
          if (length(vals) != n_cells) {
              stop("Raster geometry mismatch: ", nm)
          }
          valid <- valid & is.finite(vals)
      }
      which(valid)
  }

  make_observed_domain <- function(cache, test_track) {
      start_x <- test_track$x1_[1]
      start_y <- test_track$y1_[1]
      periods <- unique(as.character(test_track$period))
      if (length(periods) != 1L) {
          stop("A held-out ID-year-season spans more than one landscape period.")
      }
      period_now <- periods[1]
      observed_dist <- sqrt((test_track$x2_ - start_x)^2 + (test_track$y2_ - start_y)^2)
      observed_max_displacement <- max(observed_dist, na.rm = TRUE)
      if (!is.finite(observed_max_displacement) || observed_max_displacement <= 0) {
          stop("Invalid observed maximum displacement.")
      }
      template <- cache$rasters$ELE
      res_xy <- terra::res(template)
      half_cell_diagonal <- sqrt((res_xy[1]/2)^2 + (res_xy[2]/2)^2)
      domain_radius <- observed_max_displacement + half_cell_diagonal
      complete_cells <- get_complete_case_cells(cache, period_now)
      xy <- terra::xyFromCell(template, complete_cells)
      d2 <- (xy[, 1] - start_x)^2 + (xy[, 2] - start_y)^2
      domain_cells <- complete_cells[d2 <= domain_radius^2]
      if (length(domain_cells) < 100L) {
          stop("Observed-accessible domain contains only ", length(domain_cells), " valid cells.")
      }
      list(observed_max_displacement_m = observed_max_displacement, half_cell_diagonal_m = half_cell_diagonal, domain_radius_m = domain_radius, 
          domain_cells = domain_cells, period = period_now, start_x = start_x, start_y = start_y)
  }

  make_domain_ud_bins <- function(ud, domain_cells, seed) {
      set.seed(seed)
      ud_values <- as.vector(terra::values(ud))
      out <- rep(NA_integer_, length(ud_values))
      domain_values <- ud_values[domain_cells]
      if (any(!is.finite(domain_values))) {
          stop("Non-finite UD value detected inside random domain.")
      }
      zero <- domain_values <= 0
      pos <- domain_values > 0
      domain_bins <- rep(NA_integer_, length(domain_cells))
      domain_bins[zero] <- 0L
      if (sum(pos) > 0) {
          vals_pos <- domain_values[pos] + runif(sum(pos), 0, 1e-12)
          ranks <- rank(vals_pos, ties.method = "first")
          bins <- ceiling(ranks/max(ranks) * cv_bins)
          bins <- pmax(1L, pmin(as.integer(bins), cv_bins))
          domain_bins[pos] <- bins
      }
      out[domain_cells] <- domain_bins
      r_bin <- ud
      terra::values(r_bin) <- out
      names(r_bin) <- "UD_bin"
      r_bin
  }

  rho_from_counts <- function(point_counts, area_prop, classes) {
      if (length(point_counts) != length(area_prop) || length(area_prop) != length(classes)) {
          stop("Length mismatch in rho_from_counts().")
      }
      if (sum(point_counts, na.rm = TRUE) <= 0) {
          return(NA_real_)
      }
      point_prop <- point_counts/sum(point_counts)
      valid <- is.finite(area_prop) & area_prop > 0
      if (sum(valid) < 3L) {
          return(NA_real_)
      }
      adj_use <- point_prop[valid]/area_prop[valid]
      if (length(unique(adj_use)) < 2L) {
          return(NA_real_)
      }
      suppressWarnings(cor(classes[valid], adj_use, method = "spearman"))
  }

  prepare_track_object <- function(ud, domain_info, test_track, bin_seed) {
      ud_bin <- make_domain_ud_bins(ud = ud, domain_cells = domain_info$domain_cells, seed = bin_seed)
      all_bins <- as.vector(terra::values(ud_bin))
      used_xy <- as.matrix(test_track[, c("x2_", "y2_")])
      used_cells <- terra::cellFromXY(ud_bin, used_xy)
      if (any(is.na(used_cells))) {
          stop("Observed held-out location falls outside raster extent.")
      }
      in_domain <- used_cells %in% domain_info$domain_cells
      if (any(!in_domain)) {
          stop("Observed-max-displacement domain failed to include all observations. ", "Outside=", sum(!in_domain))
      }
      used_bins <- all_bins[used_cells]
      domain_bins <- all_bins[domain_info$domain_cells]
      if (any(is.na(used_bins)) || any(is.na(domain_bins))) {
          stop("NA UD class detected.")
      }
      classes <- 0:cv_bins
      area_counts <- as.numeric(table(factor(domain_bins, levels = classes)))
      area_prop <- area_counts/sum(area_counts)
      used_counts <- as.numeric(table(factor(used_bins, levels = classes)))
      observed_rho <- rho_from_counts(point_counts = used_counts, area_prop = area_prop, classes = classes)
      positive_cells <- sum(domain_bins > 0)
      cell_area_km2 <- prod(terra::res(ud))/1e+06
      list(classes = classes, domain_cells = domain_info$domain_cells, domain_bins = domain_bins, used_bins = as.integer(used_bins), 
          area_counts = area_counts, area_prop = area_prop, n_eval = length(used_bins), observed_rho = observed_rho, observed_max_displacement_m = domain_info$observed_max_displacement_m, 
          domain_radius_m = domain_info$domain_radius_m, half_cell_diagonal_m = domain_info$half_cell_diagonal_m, n_domain_cells = length(domain_info$domain_cells), 
          domain_area_km2 = length(domain_info$domain_cells) * cell_area_km2, positive_ud_cells = positive_cells, positive_ud_area_km2 = positive_cells * 
              cell_area_km2, positive_ud_fraction = positive_cells/length(domain_info$domain_cells), class0_area_prop = area_prop[classes == 
              0], full_mean_completion = attr(ud, "mean_completion"), full_min_completion = attr(ud, "min_completion"), 
          ud_bin = ud_bin)
  }

  bootstrap_track <- function(obj, seed) {
      set.seed(seed)
      full_rho <- rep(NA_real_, n_boot)
      null_rho <- rep(NA_real_, n_boot)
      null_class0_prop <- rep(NA_real_, n_boot)
      classes <- obj$classes
      for (b in seq_len(n_boot)) {
          boot_bins <- sample(obj$used_bins, size = obj$n_eval, replace = TRUE)
          full_counts <- as.numeric(table(factor(boot_bins, levels = classes)))
          full_rho[b] <- rho_from_counts(point_counts = full_counts, area_prop = obj$area_prop, classes = classes)
          random_index <- sample(seq_along(obj$domain_bins), size = obj$n_eval, replace = TRUE)
          random_bins <- obj$domain_bins[random_index]
          random_counts <- as.numeric(table(factor(random_bins, levels = classes)))
          null_rho[b] <- rho_from_counts(point_counts = random_counts, area_prop = obj$area_prop, classes = classes)
          null_class0_prop[b] <- mean(random_bins == 0)
      }
      data.frame(bootstrap = seq_len(n_boot), full_rho = full_rho, null_rho = null_rho, delta_rho = full_rho - null_rho, 
          null_class0_prop = null_class0_prop)
  }

  # Use the Stage-02 independent track fits, pooled in the same order as the archived code.
  # Re-estimating the same independent track likelihood in every fold is redundant.
  fit_one <- function(track) {
    z <- coef_tab[coef_tab$id_season==track,,drop=FALSE]
    stopifnot(nrow(z)==17L,setequal(z$term,model_terms),all(is.finite(z$estimate)),
              all(is.finite(z$std_error)),all(z$std_error>0))
    list(beta=setNames(z$estimate,z$term)[model_terms],se=setNames(z$std_error,z$term)[model_terms])
  }
  track_fits <- setNames(lapply(unique(as.character(used$id_season)),fit_one),unique(as.character(used$id_season)))
  get_beta <- function(train_used) {
    ids <- unique(as.character(train_used$real_id))
    stopifnot(length(ids)>0L)
    fits <- lapply(ids,function(id) {
      ts <- unique(as.character(train_used$id_season[train_used$real_id==id]))
      pool_ivw(track_fits[ts])
    })
    p <- pool_ivw(fits)
    stopifnot(identical(names(p$beta),model_terms),all(is.finite(p$beta)),all(is.finite(p$se)),all(p$se>0))
    p
  }
  compute_fold <- function(i,rng) {
    RNGkind(rng,"Inversion","Rejection")
    j <- jobs[i,,drop=FALSE]
    g <- used[used$Sex==j$Sex & used$Season==j$Season,,drop=FALSE]
    train <- g[g$real_id!=j$held_real_id,,drop=FALSE]
    test <- g[g$real_id==j$held_real_id & g$id_season==j$id_season,,drop=FALSE]
    test <- test[order(test$t1_),,drop=FALSE]
    stopifnot(nrow(test)==j$n_steps,!j$held_real_id %in% train$real_id,
              length(unique(train$real_id))==length(unique(g$real_id))-1L,
              length(unique(test$period))==1L)
    p <- get_beta(train)
    domain <- make_observed_domain(cache,test)
    # Historical trajectories are not forced to stay inside the evaluation circle.
    # The circle limits UD classes, observed evaluation, and random-location controls only.
    sim <- simulate_full_ud(p$beta,test,train,cache,j$full_seed,keep_trajectories=FALSE)
    obj <- prepare_track_object(sim$ud,domain,test,j$bin_seed)
    stopifnot(obj$n_eval==j$n_steps,is.finite(obj$observed_rho),is.finite(obj$full_mean_completion),
              is.finite(obj$full_min_completion),obj$full_mean_completion>0)
    boot <- bootstrap_track(obj,j$boot_seed)
    stopifnot(nrow(boot)==n_boot,all(is.finite(boot$full_rho)),all(is.finite(boot$null_rho)))
    meta <- j[trackkey]
    boot <- cbind(meta[rep(1,n_boot),,drop=FALSE],boot)
    detail <- data.frame(meta,n_steps=nrow(test),n_eval=obj$n_eval,
      observed_max_displacement_m=obj$observed_max_displacement_m,
      observed_max_displacement_km=obj$observed_max_displacement_m/1000,
      raster_domain_radius_m=obj$domain_radius_m,domain_cells=obj$n_domain_cells,domain_area_km2=obj$domain_area_km2,
      positive_ud_cells=obj$positive_ud_cells,positive_ud_area_km2=obj$positive_ud_area_km2,
      positive_ud_fraction=obj$positive_ud_fraction,class0_area_prop=obj$class0_area_prop,
      observed_rho=obj$observed_rho,full_mean_completion=obj$full_mean_completion,full_min_completion=obj$full_min_completion,
      stringsAsFactors=FALSE)
    list(index=i,rng=rng,detail=detail,boot=boot,beta=p$beta,se=p$se,
         n_training_individuals=length(unique(train$real_id)),n_training_steps=nrow(train))
  }

  stopifnot(nrow(jobs)==41L)
  cache <- build_raster_cache()
  all_folds <- lapply(seq_len(nrow(jobs)),function(i) {
    z <- compute_fold(i,rng)
    cat("Track",i,"of",nrow(jobs),"complete
")
    z
  })
  detail <- do.call(rbind,lapply(all_folds,"[[","detail"))
  boot <- do.call(rbind,lapply(all_folds,"[[","boot"))
  # Original individual-weighted calculation: average tracks within animals, then animals within sex-season.
  bycols <- function(d,cols) split(d,key(d,cols))
  idcols <- c("Sex","Season","held_real_id")
  indiv_observed <- do.call(rbind,lapply(bycols(detail,idcols),function(x) {
    data.frame(x[1,idcols],n_tracks=nrow(x),observed_rho=mean(x$observed_rho),
      mean_max_displacement_km=mean(x$observed_max_displacement_km),mean_domain_km2=mean(x$domain_area_km2),
      mean_positive_fraction=mean(x$positive_ud_fraction),mean_class0_area_prop=mean(x$class0_area_prop))
  }))
  indiv_boot <- do.call(rbind,lapply(bycols(boot,c(idcols,"bootstrap")),function(x) {
    data.frame(x[1,c(idcols,"bootstrap")],n_tracks=nrow(x),full_rho=mean(x$full_rho),null_rho=mean(x$null_rho),
      mean_null_class0_prop=mean(x$null_class0_prop),delta_rho=mean(x$full_rho)-mean(x$null_rho))
  }))
  group_boot <- do.call(rbind,lapply(bycols(indiv_boot,c(groupkey,"bootstrap")),function(x) {
    data.frame(x[1,c(groupkey,"bootstrap")],n_individuals=nrow(x),full_rho=mean(x$full_rho),null_rho=mean(x$null_rho),
      delta_rho=mean(x$full_rho)-mean(x$null_rho))
  }))
  stopifnot(nrow(indiv_observed)==21L,nrow(indiv_boot)==21L*n_boot,nrow(group_boot)==4L*n_boot)
  stats_boot <- function(x) {
    mk <- function(v,prefix) setNames(c(mean(v),median(v),quantile(v,c(.025,.975),names=FALSE)),
                                     paste0(prefix,c("_mean","_median","_LCL","_UCL")))
    as.data.frame(as.list(c(mk(x$full_rho,"full"),mk(x$null_rho,"null"),mk(x$delta_rho,"delta"),
                          prob_full_gt_null=mean(x$delta_rho>0))))
  }
  ind_summary <- do.call(rbind,lapply(bycols(indiv_boot,idcols),function(x) {
    y <- indiv_observed[key(indiv_observed,idcols)==key(x[1,,drop=FALSE],idcols),,drop=FALSE]
    stopifnot(nrow(y)==1L,nrow(x)==n_boot)
    data.frame(y,stats_boot(x),n_boot=nrow(x),mean_random_class0_prop=mean(x$mean_null_class0_prop),
      p_random=(1+sum(x$null_rho>=y$observed_rho))/(1+nrow(x)),percentile_vs_random=100*mean(x$null_rho<=y$observed_rho))
  }))
  group_summary <- do.call(rbind,lapply(bycols(group_boot,groupkey),function(x) {
    y <- indiv_observed[key(indiv_observed,groupkey)==key(x[1,,drop=FALSE],groupkey),,drop=FALSE]
    obs <- mean(y$observed_rho)
    stopifnot(nrow(x)==n_boot,all(is.finite(x$full_rho)),all(is.finite(x$null_rho)),all(x$n_individuals==nrow(y)))
    data.frame(x[1,groupkey],n_individuals=nrow(y),stats_boot(x),
      observed_group_mean_rho=obs,observed_group_median_rho=median(y$observed_rho),
      p_random=(1+sum(x$null_rho>=obs))/(1+nrow(x)),percentile_vs_random=100*mean(x$null_rho<=obs))
  }))
  rownames(group_summary) <- NULL

  write.csv(group_summary,file.path(out,"LOIO_GROUP_summary.csv"),row.names=FALSE)
  write.csv(group_boot,file.path(out,"LOIO_GROUP_bootstrap_distribution.csv"),row.names=FALSE)
})
