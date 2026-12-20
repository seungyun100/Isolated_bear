source("code/01_config.R")
# Figure 6. Original Ver2 log-RSS contrasts, IVW covariance and seasonal layout.
local({
  required_pkgs <- c("dplyr", "tibble", "ggplot2", "cowplot", "amt", "survival")
  missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0L) {
      stop("Install required package(s): ", paste(missing_pkgs, collapse = ", "))
  }
  suppressPackageStartupMessages({
      library(dplyr)
      library(tibble)
      library(ggplot2)
      library(cowplot)
      library(amt)
      library(survival)
  })
  SEASON_FIG_WIDTH_IN <- 20
  SEASON_FIG_HEIGHT_IN <- 8
  FIG_DPI <- 400
  COLUMN_WIDTHS <- c(1, 1, 1, 1)
  ROW_HEIGHTS <- c(1, 1)
  COMMON_Y_LEFT_SPACE <- 0.02
  BASE_FONT_SIZE <- 16
  AXIS_TITLE_SIZE <- 20
  AXIS_TEXT_SIZE <- 16
  COMMON_Y_TITLE_SIZE <- 16
  LEGEND_TITLE_SIZE <- 16
  LEGEND_TEXT_SIZE <- 16
  PANEL_MARGIN <- 5
  MAIN_LINE_WIDTH <- 1
  CI_ALPHA <- 0.15
  REFERENCE_LINE_WIDTH <- 0.6
  ZERO_LINE_WIDTH <- 0.4
  data_dir <- file.path(issf_out,"data")
  result_dir <- issf_out
  output_dir <- file.path(issf_out,"figures")
  dir.create(output_dir,showWarnings=FALSE)
  cat("Output:", output_dir, "\n")
  season_figure_dir <- output_dir
  data_path <- file.path(data_dir, "FINAL_iSSF_data_100m_filtered.RDS")
  scaling_path <- file.path(data_dir, "FINAL_scaling_parameters_reference_10m.RDS")
  model_definition_path <- file.path(data_dir, "FINAL_iSSF_model_definition.RDS")
  population_coef_path <- file.path(result_dir, "FINAL_population_coefficients_100m.RDS")
  beta_path <- file.path(result_dir, "FINAL_iSSF_simulation_beta_100m.RDS")
  required_files <- c(data_path, scaling_path, model_definition_path, population_coef_path, beta_path)
  missing_files <- required_files[!file.exists(required_files)]
  if (length(missing_files) > 0L) {
      stop("Missing required file(s):\n", paste(missing_files, collapse = "\n"))
  }
  df100 <- readRDS(data_path)
  sc_params <- readRDS(scaling_path)
  model_definition <- readRDS(model_definition_path)
  saved_population_coef <- readRDS(population_coef_path)
  saved_beta_list <- readRDS(beta_path)
  model_terms <- model_definition$final_model_terms
  if (length(model_terms) != 17L) {
      stop("Expected 17 final iSSF terms.")
  }
  expected_groups <- c("Female__Mating", "Female__Hyperphagia", "Male__Mating", "Male__Hyperphagia")
  if (!setequal(names(saved_beta_list), expected_groups)) {
      stop("Unexpected groups in FINAL_iSSF_simulation_beta_100m.RDS.")
  }
  required_columns <- c("Sex", "Season", "real_id", "id_season", "case_", "step_id_id_year", "sl_", "log_sl_", "cos_ta_", 
      "z_end_ELE", "z_end_ELE2", "z_end_VRM", "z_end_VRM2", "z_end_PBUD", "z_end_PDBF", "z_end_PDBF2", "z_log_end_DistMainR", 
      "z_log_end_DistMinorR", "z_log_end_DistEdgeAbs", "z_start_VRM", "z_start_PDBF", "z_log_start_DistMinorR", "end_ELE", 
      "end_VRM", "end_PBUD", "end_PDBF", "end_DistMainR", "end_DistMinorR", "end_DistEdgeAbs")
  missing_columns <- setdiff(required_columns, names(df100))
  if (length(missing_columns) > 0L) {
      stop("Missing required column(s): ", paste(missing_columns, collapse = ", "))
  }
  stopifnot(nrow(df100)==207064L, n_distinct(df100$real_id)==12L, sum(df100$case_==1)==18824L)
  sample_qc <- df100 %>% filter(case_ == 1L) %>% group_by(Sex, Season) %>% summarise(n_individuals = n_distinct(real_id), 
      n_tracks = n_distinct(id_season), n_used = n(), .groups = "drop") %>% arrange(Sex, Season)
  expected_sample <- data.frame(Sex = c("Female", "Female", "Male", "Male"), Season = c("Hyperphagia", "Mating", "Hyperphagia", 
      "Mating"), n_individuals = c(7L, 7L, 5L, 2L), n_tracks = c(17L, 10L, 10L, 4L), n_used = c(8781L, 5261L, 3398L, 1384L), 
      stringsAsFactors = FALSE) %>% arrange(Sex, Season)
  cat("\n============================================================\n")
  cat("FINAL DATA SAMPLE QC\n")
  cat("============================================================\n")
  print(tibble::as_tibble(sample_qc), n = Inf, width = Inf)
  if (!isTRUE(all.equal(as.data.frame(sample_qc), expected_sample, check.attributes = FALSE))) {
      stop("Final 100-m sample QC failed.")
  }
  if (n_distinct(df100$id_season) != 41L) {
      stop("Expected exactly 41 seasonal tracks.")
  }
  read_one_track <- function(data_track) {
      n_used <- sum(data_track$case_ == 1)
      j <- match(as.character(unique(data_track$id_season)), idx$id_season)
      stopifnot(length(j) == 1, !is.na(j), n_used >= 80)
      fit <- readRDS(file.path(result_dir, "models", sprintf("track_%02d.rds", j)))
      if (is.null(fit$model)) {
          stop("amt::fit_issf returned no underlying model.")
      }
      beta <- stats::coef(fit$model)
      vc <- stats::vcov(fit$model)
      if (!setequal(names(beta), model_terms)) {
          stop("Unexpected coefficient terms in track model.")
      }
      beta <- beta[model_terms]
      vc <- vc[model_terms, model_terms, drop = FALSE]
      if (any(!is.finite(beta)) || any(!is.finite(vc)) || any(diag(vc) <= 0)) {
          stop("Non-finite or invalid coefficient covariance in track model.")
      }
      list(beta = beta, vcov = vc, se = setNames(sqrt(diag(vc)), model_terms), n_used = n_used)
  }
  pool_ivw_with_cov <- function(fits, term_names) {
      fits <- Filter(Negate(is.null), fits)
      if (length(fits) == 0L) {
          stop("No valid fits supplied to IVW pooling.")
      }
      p <- length(term_names)
      n_fit <- length(fits)
      beta_matrix <- matrix(NA_real_, nrow = n_fit, ncol = p, dimnames = list(names(fits), term_names))
      var_matrix <- matrix(NA_real_, nrow = n_fit, ncol = p, dimnames = list(names(fits), term_names))
      for (ii in seq_along(fits)) {
          fit_i <- fits[[ii]]
          beta_matrix[ii, ] <- fit_i$beta[term_names]
          var_matrix[ii, ] <- diag(fit_i$vcov[term_names, term_names, drop = FALSE])
      }
      weights_raw <- 1/var_matrix
      if (any(!is.finite(weights_raw)) || any(weights_raw <= 0)) {
          stop("Invalid inverse-variance weights.")
      }
      weights_norm <- sweep(weights_raw, 2L, colSums(weights_raw), "/")
      beta_pool <- colSums(weights_norm * beta_matrix)
      vc_pool <- matrix(0, nrow = p, ncol = p, dimnames = list(term_names, term_names))
      for (jj in seq_len(p)) {
          for (kk in seq_len(p)) {
              cov_sum <- 0
              for (ii in seq_along(fits)) {
                  fit_i <- fits[[ii]]
                  cov_sum <- cov_sum + weights_norm[ii, jj] * weights_norm[ii, kk] * fit_i$vcov[term_names[jj], term_names[kk]]
              }
              vc_pool[jj, kk] <- cov_sum
          }
      }
      se_pool <- sqrt(diag(vc_pool))
      list(beta = setNames(beta_pool, term_names), vcov = vc_pool, se = setNames(se_pool, term_names), n_contributors = n_fit)
  }
  track_index <- df100 %>% distinct(Sex, Season, real_id, id_season) %>% arrange(Sex, Season, real_id, id_season)
  if (nrow(track_index) != 41L) {
      stop("Track-index QC failed.")
  }
  track_fits <- vector("list", nrow(track_index))
  names(track_fits) <- track_index$id_season
  idx <- read.csv(file.path(result_dir, "track_index_private.csv"), stringsAsFactors = FALSE)
  stopifnot(nrow(idx) == 41, !anyDuplicated(idx$id_season), setequal(idx$id_season, track_index$id_season))
  for (ii in seq_len(nrow(track_index))) {
      sex_i <- track_index$Sex[ii]
      season_i <- track_index$Season[ii]
      track_i <- track_index$id_season[ii]
      cat(sprintf("[%02d/41] %s | %s | %s\n", ii, sex_i, season_i, track_i))
      dat_i <- df100 %>% filter(.data$Sex == .env$sex_i, .data$Season == .env$season_i, .data$id_season == .env$track_i)
      track_fits[[track_i]] <- read_one_track(dat_i)
  }
  individual_fits <- list()
  individual_index <- df100 %>% distinct(Sex, Season, real_id) %>% arrange(Sex, Season, real_id)
  for (ii in seq_len(nrow(individual_index))) {
      sex_i <- individual_index$Sex[ii]
      season_i <- individual_index$Season[ii]
      real_id_i <- individual_index$real_id[ii]
      tracks_i <- track_index %>% filter(.data$Sex == .env$sex_i, .data$Season == .env$season_i, .data$real_id == .env$real_id_i) %>% 
          pull(id_season)
      fits_i <- track_fits[tracks_i]
      key_i <- paste(sex_i, season_i, real_id_i, sep = "__")
      individual_fits[[key_i]] <- pool_ivw_with_cov(fits = fits_i, term_names = model_terms)
  }
  group_grid <- data.frame(Sex = c("Male", "Male", "Female", "Female"), Season = c("Mating", "Hyperphagia", "Mating", 
      "Hyperphagia"), stringsAsFactors = FALSE)
  population_fits <- list()
  for (gg in seq_len(nrow(group_grid))) {
      sex_i <- group_grid$Sex[gg]
      season_i <- group_grid$Season[gg]
      individuals_i <- individual_index %>% filter(.data$Sex == .env$sex_i, .data$Season == .env$season_i) %>% pull(real_id)
      keys_i <- paste(sex_i, season_i, individuals_i, sep = "__")
      group_key_i <- paste(sex_i, season_i, sep = "__")
      population_fits[[group_key_i]] <- pool_ivw_with_cov(fits = individual_fits[keys_i], term_names = model_terms)
  }
  qc_rows <- list()
  counter <- 1L
  for (group_key_i in expected_groups) {
      parts_i <- strsplit(group_key_i, "__", fixed = TRUE)[[1]]
      sex_i <- parts_i[1]
      season_i <- parts_i[2]
      fit_i <- population_fits[[group_key_i]]
      saved_i <- saved_population_coef %>% filter(.data$Sex == .env$sex_i, .data$Season == .env$season_i)
      if (nrow(saved_i) != length(model_terms)) {
          stop("Saved population coefficient table has unexpected term count.")
      }
      for (term_i in model_terms) {
          saved_row_i <- saved_i %>% filter(.data$term == .env$term_i)
          if (nrow(saved_row_i) != 1L) {
              stop("Saved coefficient not uniquely identified: ", sex_i, " / ", season_i, " / ", term_i)
          }
          qc_rows[[counter]] <- data.frame(Sex = sex_i, Season = season_i, term = term_i, saved_beta = saved_row_i$estimate, 
              rebuilt_beta = fit_i$beta[[term_i]], beta_difference = fit_i$beta[[term_i]] - saved_row_i$estimate, saved_se = saved_row_i$std_error, 
              rebuilt_se = fit_i$se[[term_i]], se_difference = fit_i$se[[term_i]] - saved_row_i$std_error, stringsAsFactors = FALSE)
          counter <- counter + 1L
      }
  }
  reproduction_qc <- bind_rows(qc_rows)
  max_beta_diff <- max(abs(reproduction_qc$beta_difference))
  max_se_diff <- max(abs(reproduction_qc$se_difference))
  cat("\n============================================================\n")
  cat("FINAL TWO-STAGE IVW REPRODUCTION QC\n")
  cat("============================================================\n")
  cat("Maximum |beta difference|: ", max_beta_diff, "\n", sep = "")
  cat("Maximum |SE difference|  : ", max_se_diff, "\n", sep = "")
  if (max_beta_diff > 1e-06 || max_se_diff > 1e-06) {
      print(tibble::as_tibble(reproduction_qc %>% arrange(desc(abs(beta_difference) + abs(se_difference))) %>% slice_head(n = 20)), 
          n = Inf, width = Inf)
      stop("Rebuilt two-stage IVW does not reproduce saved FINAL results ", "within tolerance 1e-6.")
  }
  cat("Two-stage IVW reproduction: PASS\n")
  write.csv(reproduction_qc, file.path(output_dir, "Fig6_two_stage_IVW_reproduction_QC.csv"), row.names = FALSE)
  response_specs <- list(ELE = list(label = "Elevation (m)", raw = "end_ELE", scale = "end_ELE", transform = "identity", 
      linear = "z_end_ELE", quadratic = "z_end_ELE2"), VRM = list(label = "VRM", raw = "end_VRM", scale = "end_VRM", transform = "identity", 
      linear = "z_end_VRM", quadratic = "z_end_VRM2"), PDBF = list(label = "Deciduous broadleaf forest (prop.)", raw = "end_PDBF", 
      scale = "end_PDBF", transform = "identity", linear = "z_end_PDBF", quadratic = "z_end_PDBF2"), DistEdgeAbs = list(label = "Dist. to forest edge (m)", 
      raw = "end_DistEdgeAbs", scale = "log_end_DistEdgeAbs", transform = "log", linear = "z_log_end_DistEdgeAbs", quadratic = NULL), 
      PBUD = list(label = "Built-up areas (prop.)", raw = "end_PBUD", scale = "end_PBUD", transform = "identity", linear = "z_end_PBUD", 
          quadratic = NULL), DistMainR = list(label = "Dist. to main road (m)", raw = "end_DistMainR", scale = "log_end_DistMainR", 
          transform = "log", linear = "z_log_end_DistMainR", quadratic = NULL), DistMinorR = list(label = "Dist. to minor road (m)", 
          raw = "end_DistMinorR", scale = "log_end_DistMinorR", transform = "log", linear = "z_log_end_DistMinorR", quadratic = NULL))
  transform_raw <- function(x, transformation) {
      if (transformation == "identity") {
          return(x)
      }
      if (transformation == "log") {
          return(log(x + 1e-04))
      }
      stop("Unknown transformation: ", transformation)
  }
  z_from_reference <- function(x, key) {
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
  make_logrss_curve <- function(sex_i, season_i, variable_i, n_grid = 300L) {
      spec <- response_specs[[variable_i]]
      group_key_i <- paste(sex_i, season_i, sep = "__")
      pop_fit <- population_fits[[group_key_i]]
      dat_group <- df100 %>% filter(.data$Sex == .env$sex_i, .data$Season == .env$season_i)
      x_all <- dat_group[[spec$raw]]
      x_used <- dat_group %>% filter(case_ == 1L) %>% pull(all_of(spec$raw))
      x_all <- x_all[is.finite(x_all)]
      x_used <- x_used[is.finite(x_used)]
      if (length(x_all) == 0L || length(x_used) == 0L) {
          stop("No finite raw values for ", group_key_i, " / ", variable_i)
      }
      x_range <- as.numeric(quantile(x_all, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE))
      if (length(x_range) != 2L || any(!is.finite(x_range)) || x_range[1] >= x_range[2]) {
          stop("Invalid plotting range for ", group_key_i, " / ", variable_i)
      }
      x_ref_raw <- mean(x_used, na.rm = TRUE)
      x_raw <- seq(x_range[1], x_range[2], length.out = n_grid)
      x_trans <- transform_raw(x_raw, spec$transform)
      ref_trans <- transform_raw(x_ref_raw, spec$transform)
      z <- z_from_reference(x_trans, spec$scale)
      z_ref <- z_from_reference(ref_trans, spec$scale)
      d1 <- z - z_ref
      b1 <- pop_fit$beta[[spec$linear]]
      if (!is.null(spec$quadratic)) {
          d2 <- z^2 - z_ref^2
          b2 <- pop_fit$beta[[spec$quadratic]]
          log_rss <- b1 * d1 + b2 * d2
          var_log_rss <- d1^2 * pop_fit$vcov[spec$linear, spec$linear] + d2^2 * pop_fit$vcov[spec$quadratic, spec$quadratic] + 
              2 * d1 * d2 * pop_fit$vcov[spec$linear, spec$quadratic]
      }
      else {
          log_rss <- b1 * d1
          var_log_rss <- d1^2 * pop_fit$vcov[spec$linear, spec$linear]
      }
      if (any(var_log_rss < -1e-10, na.rm = TRUE)) {
          stop("Negative propagated log-RSS variance for ", group_key_i, " / ", variable_i)
      }
      se_log_rss <- sqrt(pmax(var_log_rss, 0))
      data.frame(Sex = sex_i, Season = season_i, variable = variable_i, raw_value = x_raw, reference_value = x_ref_raw, 
          logRSS = as.numeric(log_rss), conf_low = as.numeric(log_rss - 1.96 * se_log_rss), conf_high = as.numeric(log_rss + 
              1.96 * se_log_rss), stringsAsFactors = FALSE)
  }
  curve_list <- list()
  counter <- 1L
  for (gg in seq_len(nrow(group_grid))) {
      sex_i <- group_grid$Sex[gg]
      season_i <- group_grid$Season[gg]
      for (variable_i in names(response_specs)) {
          curve_list[[counter]] <- make_logrss_curve(sex_i = sex_i, season_i = season_i, variable_i = variable_i)
          counter <- counter + 1L
      }
  }
  curve_df <- bind_rows(curve_list)
  if (any(!is.finite(curve_df$logRSS)) || any(!is.finite(curve_df$conf_low)) || any(!is.finite(curve_df$conf_high))) {
      stop("Non-finite values detected in final log-RSS curves.")
  }
  write.csv(curve_df, file.path(output_dir, "Fig6_FINAL_logRSS_curves.csv"), row.names = FALSE)
  stopifnot(nrow(reproduction_qc) == 68, length(unique(curve_df$variable)) == 7)
  reference_table <- curve_df %>% distinct(Sex, Season, variable, reference_value) %>% arrange(Season, Sex, variable)
  cat("\n============================================================\n")
  cat("FIG. 6 REFERENCE VALUES\n")
  cat("============================================================\n")
  print(tibble::as_tibble(reference_table), n = Inf, width = Inf)
  write.csv(reference_table, file.path(output_dir, "Fig6_reference_values_used_mean.csv"), row.names = FALSE)
  sex_colors <- c(Male = "#0072B2", Female = "#E69F00")
  variable_order <- c("ELE", "VRM", "PDBF", "DistEdgeAbs", "PBUD", "DistMainR", "DistMinorR")
  season_order <- c("Mating", "Hyperphagia")
  theme_logrss <- function() {
      theme_bw(base_size = BASE_FONT_SIZE) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.3, 
          color = "grey90"), axis.title.x = element_text(size = AXIS_TITLE_SIZE, margin = margin(t = 3)), axis.title.y = element_blank(), 
          axis.text = element_text(size = AXIS_TEXT_SIZE), legend.title = element_text(size = LEGEND_TITLE_SIZE), legend.text = element_text(size = LEGEND_TEXT_SIZE), 
          plot.margin = margin(PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN))
  }
  make_combined_panel <- function(season_i, variable_i, show_legend = FALSE) {
      dat_i <- curve_df %>% filter(.data$Season == .env$season_i, .data$variable == .env$variable_i)
      if (n_distinct(dat_i$Sex) != 2L || !setequal(unique(dat_i$Sex), c("Male", "Female"))) {
          stop("Expected Male and Female curves for ", season_i, " / ", variable_i)
      }
      ref_i <- dat_i %>% distinct(Sex, reference_value)
      p <- ggplot(dat_i, aes(x = raw_value, y = logRSS, color = Sex, fill = Sex)) + geom_ribbon(aes(ymin = conf_low, ymax = conf_high), 
          colour = NA, alpha = CI_ALPHA) + geom_line(linewidth = MAIN_LINE_WIDTH) + geom_hline(yintercept = 0, linetype = "dashed", 
          linewidth = ZERO_LINE_WIDTH, color = "grey55") + geom_vline(data = ref_i, aes(xintercept = reference_value, 
          color = Sex), linetype = "dotted", linewidth = REFERENCE_LINE_WIDTH, alpha = 0.8) + scale_color_manual(values = sex_colors, 
          breaks = c("Male", "Female")) + scale_fill_manual(values = sex_colors, breaks = c("Male", "Female")) + labs(x = response_specs[[variable_i]]$label, 
          y = NULL, color = "Sex", fill = "Sex") + theme_logrss() + theme(legend.position = if (show_legend) {
          "right"
      }
      else {
          "none"
      })
      if(variable_i=="PBUD") p <- p + scale_x_continuous(breaks=scales::breaks_pretty(n=3), labels=function(x) sprintf("%.4f",x))
      p
  }
  combined_plot_list <- list()
  for (season_i in season_order) for (variable_i in variable_order) {
      key_i <- paste(season_i, variable_i, sep = "__")
      combined_plot_list[[key_i]] <- make_combined_panel(season_i = season_i, variable_i = variable_i, show_legend = FALSE)
  }
  stopifnot(length(combined_plot_list) == 14)
  strip_panel_legend <- function(p) {
      p + labs(y = NULL) + theme(legend.position = "none", plot.margin = margin(PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN, 
          PANEL_MARGIN))
  }
  make_season_figure <- function(season_i) {
      p1 <- strip_panel_legend(combined_plot_list[[paste0(season_i, "__ELE")]])
      p2 <- strip_panel_legend(combined_plot_list[[paste0(season_i, "__VRM")]])
      p3 <- strip_panel_legend(combined_plot_list[[paste0(season_i, "__PDBF")]])
      p4 <- strip_panel_legend(combined_plot_list[[paste0(season_i, "__DistEdgeAbs")]])
      p5 <- strip_panel_legend(combined_plot_list[[paste0(season_i, "__PBUD")]])
      p6 <- strip_panel_legend(combined_plot_list[[paste0(season_i, "__DistMainR")]])
      p7 <- strip_panel_legend(combined_plot_list[[paste0(season_i, "__DistMinorR")]])
      legend_source <- make_combined_panel(season_i = season_i, variable_i = "DistMinorR", show_legend = TRUE) + theme(legend.position = "right", 
          legend.direction = "vertical", legend.justification = "center", legend.background = element_blank(), legend.box.background = element_blank())
      legend_grob <- cowplot::get_legend(legend_source)
      legend_panel <- cowplot::ggdraw() + cowplot::draw_grob(legend_grob, x = 0, y = 0, width = 1, height = 1)
      top_row <- cowplot::plot_grid(p1, p2, p3, p4, nrow = 1, align = "hv", axis = "tblr", rel_widths = COLUMN_WIDTHS)
      bottom_row <- cowplot::plot_grid(p5, p6, p7, legend_panel, nrow = 1, align = "hv", axis = "tblr", rel_widths = COLUMN_WIDTHS)
      main_grid <- cowplot::plot_grid(top_row, bottom_row, ncol = 1, align = "v", rel_heights = ROW_HEIGHTS)
      final_plot <- cowplot::ggdraw() + cowplot::draw_plot(main_grid, x = COMMON_Y_LEFT_SPACE, y = 0, width = 1 - COMMON_Y_LEFT_SPACE, 
          height = 1) + cowplot::draw_label("log-RSS", x = 0.018, y = 0.5, angle = 90, size = COMMON_Y_TITLE_SIZE)
      final_plot
  }
  fig_mating <- make_season_figure("Mating")
  fig_hyperphagia <- make_season_figure("Hyperphagia")
  mating_png <- file.path(season_figure_dir, "Fig6_logRSS_Mating.png")
  hyper_png <- file.path(season_figure_dir, "Fig6_logRSS_Hyperphagia.png")
  ggsave(filename = mating_png, plot = fig_mating, width = SEASON_FIG_WIDTH_IN, height = SEASON_FIG_HEIGHT_IN, units = "in", 
      dpi = FIG_DPI, bg = "white")
  ggsave(filename = hyper_png, plot = fig_hyperphagia, width = SEASON_FIG_WIDTH_IN, height = SEASON_FIG_HEIGHT_IN, units = "in", 
      dpi = FIG_DPI, bg = "white")
  stopifnot(all(file.size(c(mating_png, hyper_png)) > 0))
  cat("PNG files saved in", output_dir, "\n")
})
