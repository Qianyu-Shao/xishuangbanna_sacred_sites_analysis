library(data.table)
library(e1071)
library(lmtest)
library(car)
library(sandwich)
library(spdep)
library(spatialreg)

find_data_path <- function() {
  candidates <- c(
    "/Users/shaoyuchen/Desktop/cleaned_sacred_data.csv",
    "/Users/shaoyuchen/Desktop/thesis/data/cleaned_sacred_data.csv",
    file.path(getwd(), "cleaned_sacred_data.csv")
  )
  hit <- candidates[file.exists(candidates)]
  if (!length(hit)) {
    stop("Could not find cleaned_sacred_data.csv in the expected locations.")
  }
  hit[1]
}

parse_broken_csv <- function(path) {
  txt <- readChar(path, file.info(path)$size, useBytes = TRUE)
  lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  header <- lines[1]
  cols <- gsub('^"|"$', "", strsplit(header, ",", fixed = TRUE)[[1]])
  starts <- gregexpr('(?m)^\\d+,"', txt, perl = TRUE)[[1]]
  if (length(starts) == 1 && starts[1] == -1) {
    stop("No data rows found in the CSV.")
  }

  records <- vector("list", length(starts))
  for (i in seq_along(starts)) {
    start <- starts[i]
    end <- if (i < length(starts)) starts[i + 1] - 1L else nchar(txt)
    rec <- trimws(substr(txt, start, end))

    tail3 <- tail(strsplit(rec, ",", fixed = TRUE)[[1]], 3)
    without_last3 <- sub(",[^,]*,[^,]*,[^,]*$", "", rec)
    geom_idx <- regexpr(",list\\(", without_last3, perl = TRUE)[1]
    if (geom_idx == -1) {
      stop(sprintf("Could not locate geometry column in record %d.", i))
    }

    left <- substr(without_last3, 1, geom_idx - 1)
    parsed_left <- fread(
      text = left,
      header = FALSE,
      na.strings = c("NA", "")
    )
    values <- as.character(parsed_left[1, ])
    if (length(values) != 26) {
      stop(sprintf("Record %d parsed into %d fields before geometry, expected 26.", i, length(values)))
    }

    records[[i]] <- c(values, trimws(tail3))
  }

  dt <- as.data.table(do.call(rbind, records))
  setnames(dt, c(cols[1:26], cols[28:30]))

  na_tokens <- c("NA", "", "NaN")
  for (col in names(dt)) {
    set(dt, i = which(dt[[col]] %in% na_tokens), j = col, value = NA_character_)
  }

  numeric_cols <- c(
    "X", "Y", "SHAPE_AREA", "SHAPE_LEN", "avg_elevation", "elev_range",
    "avg_annual_precip", "avg_temp_celsius", "net_change_rate",
    "forest_cover_original", "density_sf", "diversity", "area_km2",
    "net_income_adjusted", "popu", "agri_land", "female",
    "popu_density", "female_ratio", "agri_land_pp"
  )
  for (col in intersect(numeric_cols, names(dt))) {
    set(dt, j = col, value = as.numeric(dt[[col]]))
  }

  dt
}

make_knn_weights <- function(x, y, k = 5) {
  coords <- cbind(x, y)
  dup <- duplicated(coords) | duplicated(coords, fromLast = TRUE)
  if (any(dup)) {
    set.seed(42)
    coords[dup, ] <- coords[dup, ] + matrix(rnorm(sum(dup) * 2, sd = 1e-7), ncol = 2)
  }
  nb2listw(knn2nb(knearneigh(coords, k = k)), style = "W")
}

coef_table <- function(model, spatial = FALSE) {
  sm <- summary(model)
  if (spatial) {
    out <- data.table(term = rownames(sm$Coef), sm$Coef)
  } else {
    out <- data.table(term = rownames(sm$coefficients), sm$coefficients)
  }
  setnames(out, old = names(out)[-1], new = c("estimate", "std_error", "statistic", "p_value"))
  out[]
}

main <- function() {
  data_path <- find_data_path()
  out_dir <- file.path(getwd(), "analysis_output")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  dt <- parse_broken_csv(data_path)

  dt[, density_zero := as.integer(density_sf == 0)]
  dt[, log_density_pos := fifelse(density_sf > 0, log1p(density_sf), 0)]
  dt[, log_income := log1p(net_income_adjusted)]
  dt[, log_popu := log1p(popu)]

  model_dt <- dt[
    complete.cases(
      net_change_rate, density_zero, log_density_pos, forest_cover_original,
      log_income, log_popu, avg_elevation, avg_annual_precip, X, Y
    )
  ]

  form <- net_change_rate ~ density_zero + log_density_pos +
    forest_cover_original + log_income + log_popu +
    avg_elevation + avg_annual_precip

  ols <- lm(form, data = model_dt)
  ols_quad <- lm(
    net_change_rate ~ density_zero +
      log_density_pos + I(log_density_pos^2) +
      forest_cover_original + I(forest_cover_original^2) +
      log_income + I(log_income^2) +
      log_popu + I(log_popu^2) +
      avg_elevation + I(avg_elevation^2) +
      avg_annual_precip + I(avg_annual_precip^2),
    data = model_dt
  )
  listw <- make_knn_weights(model_dt$X, model_dt$Y, k = 5)

  moran_ols <- moran.test(residuals(ols), listw)
  lm_tests <- lm.LMtests(ols, listw, test = c("LMerr", "LMlag", "RLMerr", "RLMlag", "SARMA"))
  reset_ols <- resettest(ols, power = 2:3, type = "fitted")
  bp_ols <- bptest(ols)
  white_bp_ols <- bptest(ols, ~ fitted(ols) + I(fitted(ols)^2))
  ncv_ols <- ncvTest(ols)
  quad_anova <- anova(ols, ols_quad)
  ols_hc3 <- coeftest(ols, vcov. = vcovHC(ols, type = "HC3"))

  sem <- errorsarlm(form, data = model_dt, listw = listw, zero.policy = TRUE, method = "eigen")
  slm <- lagsarlm(form, data = model_dt, listw = listw, zero.policy = TRUE, method = "eigen")
  moran_sem <- moran.test(residuals(sem), listw)
  moran_slm <- moran.test(residuals(slm), listw)

  recommended <- if (AIC(slm) <= AIC(sem)) "Spatial lag model (SLM)" else "Spatial error model (SEM)"
  final_model <- if (recommended == "Spatial lag model (SLM)") slm else sem

  pos_density <- model_dt[density_sf > 0, density_sf]
  density_q25 <- unname(quantile(pos_density, 0.25, na.rm = TRUE))
  density_q75 <- unname(quantile(pos_density, 0.75, na.rm = TRUE))
  density_effect <- coef(final_model)["log_density_pos"] * (log1p(density_q75) - log1p(density_q25))

  summary_lines <- c(
    sprintf("Data file: %s", data_path),
    sprintf("Villages parsed: %d", nrow(dt)),
    sprintf("Villages used in model: %d", nrow(model_dt)),
    "",
    "Variable mapping:",
    "  net_forest_change -> net_change_rate",
    "  income -> net_income_adjusted",
    "  elevation -> avg_elevation",
    "  precipitation -> avg_annual_precip",
    "",
    "Distribution checks:",
    sprintf("  net_change_rate skewness = %.3f", skewness(model_dt$net_change_rate, type = 2)),
    sprintf("  density_sf skewness = %.3f", skewness(model_dt$density_sf, type = 2)),
    sprintf("  net_income_adjusted skewness = %.3f", skewness(model_dt$net_income_adjusted, type = 2, na.rm = TRUE)),
    sprintf("  popu skewness = %.3f", skewness(model_dt$popu, type = 2, na.rm = TRUE)),
    sprintf("  density_sf == 0 share = %.3f", mean(model_dt$density_sf == 0)),
    "",
    "Modeling choices:",
    "  Outcome kept on original scale because net_change_rate is only mildly skewed.",
    "  density_sf handled with two terms: density_zero + log_density_pos.",
    "  income and popu entered as log1p-transformed covariates to reduce right skew.",
    "  Spatial dependence modeled with 5-nearest-neighbor row-standardized weights using village centroids (X, Y).",
    "",
    "Spatial diagnostics from baseline OLS:",
    sprintf("  Moran's I on OLS residuals = %.3f (p = %.3g)", moran_ols$estimate[["Moran I statistic"]], moran_ols$p.value),
    sprintf("  Robust LM-error p = %.3g", lm_tests$RLMerr$p.value),
    sprintf("  Robust LM-lag p = %.3g", lm_tests$RLMlag$p.value),
    "",
    "Linearity and heteroscedasticity checks on the baseline OLS:",
    sprintf("  RESET test p = %.3g", reset_ols$p.value),
    sprintf("  Joint quadratic-term test p = %.3g", quad_anova$`Pr(>F)`[2]),
    sprintf("  Breusch-Pagan p = %.3g", bp_ols$p.value),
    sprintf("  White-style BP p = %.3g", white_bp_ols$p.value),
    sprintf("  NCV test p = %.3g", ncv_ols$p),
    "  Interpretation: variance is not constant, and some nonlinear structure likely remains.",
    "",
    sprintf("Recommended model: %s", recommended),
    sprintf("  AIC(SLM) = %.3f", AIC(slm)),
    sprintf("  AIC(SEM) = %.3f", AIC(sem)),
    sprintf("  Residual Moran p-value after SLM = %.3g", moran_slm$p.value),
    sprintf("  Residual Moran p-value after SEM = %.3g", moran_sem$p.value),
    "",
    "Substantive interpretation from the recommended model:",
    sprintf("  density_zero coefficient = %.4f (p = %.4f)", coef(final_model)[["density_zero"]], coef_table(final_model, spatial = TRUE)[term == "density_zero", p_value]),
    sprintf("  log_density_pos coefficient = %.4f (p = %.4f)", coef(final_model)[["log_density_pos"]], coef_table(final_model, spatial = TRUE)[term == "log_density_pos", p_value]),
    sprintf("  Moving from the 25th to the 75th percentile of positive density_sf implies an estimated %.4f change in net_change_rate.", density_effect),
    sprintf("  forest_cover_original coefficient = %.4f", coef(final_model)[["forest_cover_original"]]),
    sprintf("  log_income coefficient = %.4f", coef(final_model)[["log_income"]]),
    sprintf("  log_popu coefficient = %.4f", coef(final_model)[["log_popu"]]),
    sprintf("  avg_elevation coefficient = %.6f", coef(final_model)[["avg_elevation"]]),
    sprintf("  avg_annual_precip coefficient = %.6f", coef(final_model)[["avg_annual_precip"]])
  )

  writeLines(summary_lines, file.path(out_dir, "net_forest_change_model_summary.txt"))
  fwrite(coef_table(ols), file.path(out_dir, "ols_coefficients.csv"))
  fwrite(
    data.table(term = rownames(ols_hc3), estimate = ols_hc3[, 1], std_error = ols_hc3[, 2], statistic = ols_hc3[, 3], p_value = ols_hc3[, 4]),
    file.path(out_dir, "ols_hc3_coefficients.csv")
  )
  fwrite(coef_table(sem, spatial = TRUE), file.path(out_dir, "sem_coefficients.csv"))
  fwrite(coef_table(slm, spatial = TRUE), file.path(out_dir, "slm_coefficients.csv"))
  fwrite(model_dt, file.path(out_dir, "model_data_no_geometry.csv"))

  cat(paste(summary_lines, collapse = "\n"), "\n")
}

main()
