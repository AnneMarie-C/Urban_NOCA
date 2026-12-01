# =============================================================================================== #
# CARDINAL ACTIVITY (ONSET / END): TEMPERATURE LAG + COLD SNAP GAMs, RUN SEPARATELY FOR EACH SITE #
# Adapted from the pooled script by Anne-Marie Cousineau (June 20, 2025)                          #
# =============================================================================================== #

library(tidyverse)
library(patchwork)
library(mgcv)
library(gratia)

# ----------------------------------------------------------------------------------------------- #
# 0. SETTINGS
# ----------------------------------------------------------------------------------------------- #
out_dir         <- "site_results"   # all figures / tables / summaries are saved here
min_n           <- 30               # sites with fewer rows than this (per dataset) are skipped
small_n         <- 100              # sites below this use simpler smooths (k = 5 instead of 10)
min_snap_events <- 5                # a cold snap threshold is only tested if >= this many snap days

# FALSE: best lag / best cold snap threshold are re-selected by AIC within each site.
# TRUE : use the choices from the pooled analysis at every site (onset: 5-day lag, -5 C;
#        end: 2-day lag, -10 C) so sites are directly comparable.
use_pooled_choices <- FALSE
pooled <- list(
  onset = list(lag = 5, snap = "cold_snap_5"),
  end   = list(lag = 2, snap = "cold_snap_10")
)

dir.create(out_dir, showWarnings = FALSE)

# ----------------------------------------------------------------------------------------------- #
# 1. DATA PREPARATION (lags are now computed WITHIN each site)
# ----------------------------------------------------------------------------------------------- #
prep_data <- function(path) {
  read.csv(path) %>%
    mutate(Site = as.factor(Site)) %>%
    group_by(Site) %>%
    arrange(Date, .by_group = TRUE) %>%
    mutate(
      Min_temp_lag1 = lag(Min_temp, 1),
      Min_temp_lag2 = lag(Min_temp, 2),
      Min_temp_lag3 = lag(Min_temp, 3),
      Min_temp_lag4 = lag(Min_temp, 4),
      Min_temp_lag5 = lag(Min_temp, 5)
    ) %>%
    filter(!is.na(Min_temp_lag5)) %>%
    mutate(
      Mean_lag1 = rowMeans(across(c(Min_temp, Min_temp_lag1)), na.rm = TRUE),
      Mean_lag2 = rowMeans(across(c(Min_temp, Min_temp_lag1, Min_temp_lag2)), na.rm = TRUE),
      Mean_lag3 = rowMeans(across(c(Min_temp, Min_temp_lag1, Min_temp_lag2, Min_temp_lag3)), na.rm = TRUE),
      Mean_lag4 = rowMeans(across(c(Min_temp, Min_temp_lag1, Min_temp_lag2, Min_temp_lag3, Min_temp_lag4)), na.rm = TRUE),
      Mean_lag5 = rowMeans(across(c(Min_temp, Min_temp_lag1, Min_temp_lag2, Min_temp_lag3, Min_temp_lag4, Min_temp_lag5)), na.rm = TRUE),
      log_precip = log(Total_precip + 1),
      temp_drop  = Min_temp - Min_temp_lag1,
      cold_snap_5  = as.factor(if_else(temp_drop <= -5, 1, 0)),
      cold_snap_7  = as.factor(if_else(temp_drop <= -7, 1, 0)),
      cold_snap_10 = as.factor(if_else(temp_drop <= -10, 1, 0))
    ) %>%
    ungroup() %>%
    mutate(ID = as.factor(ID), Winter = as.factor(Winter))
}

# ----------------------------------------------------------------------------------------------- #
# 2. HELPER FUNCTIONS
# ----------------------------------------------------------------------------------------------- #

# Fits a GAM from a character vector of terms. Random effects (Winter, ID) are only added when
# they have > 1 level at the site. Sites with fewer than small_n rows use k = 5 for every smooth;
# smooths on variables with fewer than k unique values are dropped.
fit_gam <- function(resp, fixed, data, re = c("Winter", "ID"), method = "GCV.Cp") {
  k <- if (nrow(data) < small_n) 5 else 10
  keep <- vapply(fixed, function(term) {
    if (!startsWith(term, "s(")) return(TRUE)
    v <- sub("^s\\(([^,)]+).*$", "\\1", term)
    n_distinct(data[[v]]) >= k
  }, logical(1))
  fixed <- fixed[keep]
  is_smooth <- startsWith(fixed, "s(")
  fixed[is_smooth] <- sub("\\)$", paste0(", k = ", k, ")"), fixed[is_smooth])
  re <- re[vapply(re, function(v) nlevels(droplevels(data[[v]])) > 1, logical(1))]
  rhs <- c(fixed, if (length(re)) paste0("s(", re, ", bs = \"re\")"))
  if (!length(rhs)) rhs <- "1"
  gam(as.formula(paste(resp, "~", paste(rhs, collapse = " + "))), data = data, method = method)
}

make_aic_table <- function(models) {
  tibble(Model = names(models), AIC = vapply(models, AIC, numeric(1))) %>%
    arrange(AIC) %>%
    mutate(Delta_AIC = AIC - min(AIC), Substantial = Delta_AIC <= 2)
}

plot_aic <- function(tab, model_order, title) {
  tab$Model <- factor(tab$Model, levels = model_order)
  min_aic <- min(tab$AIC)
  ggplot(tab, aes(x = Model, y = AIC)) +
    annotate("rect", xmin = 0.5, xmax = length(model_order) + 0.5,
             ymin = min_aic, ymax = min_aic + 2, alpha = 0.2, fill = "grey") +
    geom_line(group = 1, color = "black") +
    geom_point(size = 2, color = "black") +
    labs(title = title, y = "AIC", x = "Model") +
    theme_minimal(base_size = 14)
}

# Names of the non-random-effect smooths in a fitted model, e.g. "s(Min_temp)".
plot_terms <- function(model) {
  labs <- vapply(model$smooth, function(s) s$label, character(1))
  re   <- vapply(model$smooth, function(s) inherits(s, "random.effect"), logical(1))
  labs[!re]
}

term_labels <- c(
  "s(Min_temp)"            = "Minimum temperature (°C)",
  "s(log_precip)"          = "Log total precipitation",
  "s(Snow_on_grnd)"        = "Snow accumulation on the ground (cm)",
  "s(Speed_max_gust_wind)" = "Maximum wind gust speed (km/h)"
)
get_label <- function(term) {
  if (grepl("^s\\(Mean_lag[0-9]\\)$", term)) {
    return(sprintf("%s-Day mean temperature lag (°C)", sub("^s\\(Mean_lag([0-9])\\)$", "\\1", term)))
  }
  if (term %in% names(term_labels)) term_labels[[term]] else term
}

make_smooth_plot <- function(model, term, x_label, y_label) {
  draw(model, select = term) +
    theme_minimal(base_size = 13) +
    labs(title = NULL, x = x_label, y = y_label) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey90"),
      axis.title.x = element_text(face = "bold"),
      axis.title.y = element_text(face = "bold")
    )
}

make_cold_snap_boxplot <- function(model, data, x_var, x_label, y_label) {
  data$fitted <- as.numeric(predict(model, newdata = data, type = "response"))
  p_tab <- summary(model)$p.table
  p_row <- grep("cold_snap", rownames(p_tab), value = TRUE)
  p_value <- p_tab[p_row, "Pr(>|t|)"]
  p_label <- paste0("p = ", format.pval(p_value, digits = 3, eps = .001))
  y_max <- max(data$fitted, na.rm = TRUE)
  ggplot(data, aes(x = factor(.data[[x_var]]), y = fitted)) +
    geom_boxplot(fill = "steelblue", alpha = 0.6) +
    annotate("text", x = 1.5, y = y_max + 0.05 * y_max, label = p_label, size = 5, fontface = "bold") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(x = x_label, y = y_label) +
    theme_minimal(base_size = 13) +
    theme(axis.title.x = element_text(face = "bold"), axis.title.y = element_text(face = "bold"))
}

make_final_figure <- function(model, data, snap_var, smooth_y, box_y, title) {
  terms <- plot_terms(model)
  plots <- lapply(terms, function(t) make_smooth_plot(model, t, get_label(t), smooth_y))
  if (!is.na(snap_var)) {
    thr <- sub("cold_snap_", "", snap_var)
    plots <- c(plots, list(make_cold_snap_boxplot(
      model, data, snap_var, sprintf("Cold Snap -%s °C (0 = No, 1 = Yes)", thr), box_y)))
  }
  fig <- wrap_plots(plots, ncol = 3) +
    plot_annotation(title = title, theme = theme(plot.title = element_text(size = 16, face = "bold")))
  list(plot = fig, n_panels = length(plots))
}

# ----------------------------------------------------------------------------------------------- #
# 3. ANALYSIS FOR ONE SITE AND ONE RESPONSE (onset or end)
# ----------------------------------------------------------------------------------------------- #
analyze_response <- function(d, resp, type, site, wind_in_subsets, final_base) {
  
  d <- droplevels(d)
  smooth_set <- c("s(Min_temp)", "s(log_precip)", "s(Snow_on_grnd)", "s(Speed_max_gust_wind)")
  
  # Report any variable that cannot be smoothed at this site.
  smooth_vars <- sub("^s\\((.*)\\)$", "\\1", smooth_set)
  k_site  <- if (nrow(d) < small_n) 5 else 10
  too_few <- smooth_vars[vapply(smooth_vars, function(v) n_distinct(d[[v]]) < k_site, logical(1))]
  
  # ---- 3.1 Temperature lag models (default smoothing method, as in the original) ---- #
  lag_models <- list("No Lag" = fit_gam(resp, smooth_set, d))
  for (k in 1:5) {
    lag_models[[paste0(k, "-Day")]] <- fit_gam(
      resp, c("s(Min_temp)", paste0("s(Mean_lag", k, ")"), smooth_set[-1]), d)
  }
  lag_models[["Null"]] <- fit_gam(resp, character(0), d)
  
  lag_tab <- make_aic_table(lag_models)
  lag_cand <- setdiff(names(lag_models), "Null")
  best_lag_name <- lag_cand[which.min(vapply(lag_models[lag_cand], AIC, numeric(1)))]
  best_lag_k <- if (best_lag_name == "No Lag") 0 else as.integer(sub("-Day", "", best_lag_name))
  
  # ---- 3.2 Cold snap models (REML, ID random effect only, as in the original) ---- #
  snap_vars <- c("cold_snap_5", "cold_snap_7", "cold_snap_10")
  snap_ok <- snap_vars[vapply(snap_vars, function(v) {
    tb <- table(d[[v]]); length(tb) == 2 && min(tb) >= min_snap_events
  }, logical(1))]
  
  snap_models <- list("No Snap" = fit_gam(resp, smooth_set, d, re = "ID", method = "REML"))
  snap_lookup <- character(0)
  for (v in snap_ok) {
    nm <- paste0("-", sub("cold_snap_", "", v), "˚C")
    snap_models[[nm]] <- fit_gam(resp, c(smooth_set, v), d, re = "ID", method = "REML")
    snap_lookup[nm] <- v
  }
  snap_models[["Null"]] <- fit_gam(resp, character(0), d, re = "ID", method = "REML")
  
  snap_tab <- make_aic_table(snap_models)
  snap_cand <- setdiff(names(snap_models), "Null")
  best_snap_name <- snap_cand[which.min(vapply(snap_models[snap_cand], AIC, numeric(1)))]
  best_snap_var <- if (best_snap_name == "No Snap") NA_character_ else snap_lookup[[best_snap_name]]
  
  # Optionally force the pooled-analysis choices.
  if (use_pooled_choices) {
    best_lag_k <- pooled[[type]]$lag
    best_snap_var <- if (pooled[[type]]$snap %in% snap_ok) pooled[[type]]$snap else NA_character_
  }
  
  lag_term  <- if (best_lag_k > 0) paste0("s(Mean_lag", best_lag_k, ")") else NULL
  snap_term <- if (!is.na(best_snap_var)) best_snap_var else NULL
  wind      <- "s(Speed_max_gust_wind)"
  
  # ---- 3.3 Global model comparison (REML) ---- #
  global_models <- list(
    Full          = fit_gam(resp, c("s(Min_temp)", "s(log_precip)", "s(Snow_on_grnd)", lag_term, snap_term, wind),
                            d, method = "REML"),
    Precipitation = fit_gam(resp, c("s(log_precip)", "s(Snow_on_grnd)", lag_term, snap_term,
                                    if (wind_in_subsets) wind), d, method = "REML"),
    Temperature   = fit_gam(resp, c("s(Min_temp)", lag_term, snap_term, if (wind_in_subsets) wind),
                            d, method = "REML"),
    Extreme       = fit_gam(resp, c(lag_term, snap_term), d, method = "REML"),
    Null          = fit_gam(resp, character(0), d, method = "REML")
  )
  global_tab <- make_aic_table(global_models)
  
  # ---- 3.4 Final (reduced) model: same structure as the pooled final models, ID random effect ---- #
  final_model <- fit_gam(resp, c(final_base, lag_term, snap_term), d, re = "ID", method = "REML")
  
  # ---- 3.5 Plots ---- #
  site_lab <- paste0(" (", site, ")")
  p_lag    <- plot_aic(lag_tab,    names(lag_models),    paste0("AIC: lag models", site_lab))
  p_snap   <- plot_aic(snap_tab,   names(snap_models),   paste0("AIC: cold snap models", site_lab))
  p_global <- plot_aic(global_tab, names(global_models), paste0("AIC: total models", site_lab))
  
  ref <- if (type == "onset") "sunrise" else "sunset"
  fig <- make_final_figure(
    final_model, d, best_snap_var,
    smooth_y = paste("Partial effect on", type, "time"),
    box_y    = paste("Predicted", type, "time"),
    title    = paste0("Effects of environmental variables on the northern cardinal activity ", type,
                      " time relative to ", ref, " - ", site)
  )
  
  s <- summary(final_model)
  list(
    lag_aic = lag_tab, snap_aic = snap_tab, global_aic = global_tab,
    selection = tibble(n = nrow(d), best_lag_days = best_lag_k, best_snap = best_snap_var,
                       dev_explained = s$dev.expl, r_sq_adj = s$r.sq),
    final_model = final_model,
    final_param  = as.data.frame(s$p.table) %>% rownames_to_column("Term"),
    final_smooth = as.data.frame(s$s.table) %>% rownames_to_column("Term"),
    p_lag = p_lag, p_snap = p_snap, p_global = p_global,
    fig = fig$plot, fig_panels = fig$n_panels
  )
}

safe_analyze <- function(d, ..., site, type) {
  if (nrow(d) < min_n) {
    message("    ", type, ": only ", nrow(d), " rows, skipped")
    return(NULL)
  }
  tryCatch(analyze_response(d, ..., type = type, site = site),
           error = function(e) { message("    ", type, ": FAILED - ", conditionMessage(e)); NULL })
}

# ----------------------------------------------------------------------------------------------- #
# 4. RUN FOR EVERY SITE
# ----------------------------------------------------------------------------------------------- #
cp_onset <- prep_data("02_cleaned_data/cp_onset_cleaned.csv")
cp_end   <- prep_data("02_cleaned_data/cp_end_cleaned.csv")

sites <- sort(unique(as.character(c(cp_onset$Site, cp_end$Site))))
message("Sites found: ", paste(sites, collapse = ", "))

results <- list()
for (s in sites) {
  message("== Site: ", s)
  tag <- gsub("[^A-Za-z0-9]+", "_", s)
  
  results[[s]] <- list(
    onset = safe_analyze(filter(cp_onset, Site == s), resp = "cpt.sr", site = s, type = "onset",
                         wind_in_subsets = FALSE,
                         final_base = c("s(Min_temp)", "s(Snow_on_grnd)", "s(Speed_max_gust_wind)")),
    end   = safe_analyze(filter(cp_end, Site == s), resp = "cpt.ss", site = s, type = "end",
                         wind_in_subsets = TRUE,
                         final_base = c("s(Min_temp)"))
  )
  
  for (type in c("onset", "end")) {
    r <- results[[s]][[type]]
    if (is.null(r)) next
    ggsave(file.path(out_dir, paste0(type, "_plot_", tag, ".png")), plot = r$fig,
           width = 12, height = 3.5 * ceiling(r$fig_panels / 3) + 1.5, dpi = 300, bg = "transparent")
    writeLines(capture.output(summary(r$final_model)),
               file.path(out_dir, paste0("summary_final_", type, "_", tag, ".txt")))
  }
  
  # Combined AIC figure for the site (row 1 = onset, row 2 = end).
  aic_plots <- list()
  for (type in c("onset", "end")) {
    r <- results[[s]][[type]]
    if (!is.null(r)) aic_plots <- c(aic_plots, list(r$p_lag, r$p_snap, r$p_global))
  }
  if (length(aic_plots)) {
    ggsave(file.path(out_dir, paste0("aic_comparison_", tag, ".png")),
           plot = wrap_plots(aic_plots, ncol = 3),
           width = 16, height = 5 * ceiling(length(aic_plots) / 3), dpi = 300, bg = "white")
  }
}

# ----------------------------------------------------------------------------------------------- #
# 5. COMBINED TABLES ACROSS SITES
# ----------------------------------------------------------------------------------------------- #
bind_results <- function(element) {
  imap_dfr(results, function(site_res, site) {
    imap_dfr(site_res, function(r, type) {
      if (is.null(r)) return(NULL)
      mutate(r[[element]], Site = site, Response = type, .before = 1)
    })
  })
}

selection_tab    <- bind_results("selection")
lag_aic_tab      <- bind_results("lag_aic")
snap_aic_tab     <- bind_results("snap_aic")
global_aic_tab   <- bind_results("global_aic")
final_param_tab  <- bind_results("final_param")
final_smooth_tab <- bind_results("final_smooth")

write.csv(selection_tab,    file.path(out_dir, "best_lag_and_snap_by_site.csv"), row.names = FALSE)
write.csv(lag_aic_tab,      file.path(out_dir, "aic_lag_models_by_site.csv"),    row.names = FALSE)
write.csv(snap_aic_tab,     file.path(out_dir, "aic_snap_models_by_site.csv"),   row.names = FALSE)
write.csv(global_aic_tab,   file.path(out_dir, "aic_global_models_by_site.csv"), row.names = FALSE)
write.csv(final_param_tab,  file.path(out_dir, "final_models_parametric_terms.csv"), row.names = FALSE)
write.csv(final_smooth_tab, file.path(out_dir, "final_models_smooth_terms.csv"),     row.names = FALSE)

saveRDS(results, file.path(out_dir, "all_site_results.rds"))
