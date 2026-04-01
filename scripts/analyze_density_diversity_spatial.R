library(data.table)
library(e1071)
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
  header <- strsplit(txt, "\n", fixed = TRUE)[[1]][1]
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
    parsed_left <- fread(text = left, header = FALSE, na.strings = c("NA", ""))
    values <- as.character(parsed_left[1, ])
    records[[i]] <- c(values, trimws(tail3))
  }

  dt <- as.data.table(do.call(rbind, records))
  setnames(dt, c(cols[1:26], cols[28:30]))

  for (col in names(dt)) {
    set(dt, i = which(dt[[col]] %in% c("NA", "", "NaN")), j = col, value = NA_character_)
  }

  numeric_cols <- c(
    "density_sf", "diversity", "avg_temp_celsius", "avg_annual_precip",
    "popu", "net_income_adjusted", "agri_land", "X", "Y"
  )
  for (col in numeric_cols) {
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

coef_table <- function(model) {
  sm <- summary(model)
  out <- data.table(term = rownames(sm$Coef), sm$Coef)
  setnames(out, old = names(out)[-1], new = c("estimate", "std_error", "statistic", "p_value"))
  out[]
}

analyze_outcome <- function(dt, outcome, label) {
  work <- copy(dt)
  work[, log_popu := log1p(popu)]
  work[, log_income := log1p(net_income_adjusted)]
  work[, log_agri_land := log1p(agri_land)]
  work[, y := log1p(get(outcome))]

  model_dt <- work[
    complete.cases(
      y, avg_temp_celsius, avg_annual_precip,
      log_popu, log_income, log_agri_land, X, Y
    )
  ]

  form <- y ~ avg_temp_celsius + avg_annual_precip + log_popu + log_income + log_agri_land
  listw <- make_knn_weights(model_dt$X, model_dt$Y, k = 5)
  ols <- lm(form, data = model_dt)
  lm_tests <- lm.LMtests(ols, listw, test = c("LMerr", "LMlag", "RLMerr", "RLMlag", "SARMA"))
  moran_ols <- moran.test(residuals(ols), listw)

  sem <- errorsarlm(form, data = model_dt, listw = listw, zero.policy = TRUE, method = "eigen")
  slm <- lagsarlm(form, data = model_dt, listw = listw, zero.policy = TRUE, method = "eigen")
  moran_sem <- moran.test(residuals(sem), listw)
  moran_slm <- moran.test(residuals(slm), listw)

  # Use diagnostics first, then AIC when diagnostics are inconclusive.
  preferred <- if (lm_tests$adjRSlag$p.value < 0.05 && lm_tests$adjRSerr$p.value >= 0.05) {
    "SLM"
  } else if (lm_tests$adjRSerr$p.value < 0.05 && lm_tests$adjRSlag$p.value >= 0.05) {
    "SEM"
  } else if (AIC(sem) < AIC(slm)) {
    "SEM"
  } else {
    "SLM"
  }
  final_model <- if (preferred == "SEM") sem else slm

  list(
    label = label,
    outcome = outcome,
    model_dt = model_dt,
    ols = ols,
    sem = sem,
    slm = slm,
    final_model = final_model,
    preferred = preferred,
    lm_tests = lm_tests,
    moran_ols = moran_ols,
    moran_sem = moran_sem,
    moran_slm = moran_slm
  )
}

main <- function() {
  data_path <- find_data_path()
  out_dir <- file.path(getwd(), "analysis_output")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  dt <- parse_broken_csv(data_path)

  density_res <- analyze_outcome(dt, "density_sf", "Density")
  diversity_res <- analyze_outcome(dt, "diversity", "Diversity")

  for (res in list(density_res, diversity_res)) {
    prefix <- tolower(res$label)
    fwrite(coef_table(res$sem), file.path(out_dir, sprintf("%s_sem_coefficients.csv", prefix)))
    fwrite(coef_table(res$slm), file.path(out_dir, sprintf("%s_slm_coefficients.csv", prefix)))
  }

  summary_lines <- c(
    sprintf("Data file: %s", data_path),
    "",
    "Variable mapping:",
    "  temp -> avg_temp_celsius",
    "  precipitation -> avg_annual_precip",
    "  population -> popu",
    "  income -> net_income_adjusted",
    "  agri_land -> agri_land",
    "",
    "Modeling choices:",
    "  Both dependent variables were modeled as log1p(outcome) because they are right-skewed and include many zeros.",
    "  Population, income, and agri_land were entered as log1p-transformed predictors because they are strongly right-skewed.",
    "  Spatial dependence was modeled using 5-nearest-neighbor row-standardized weights from village coordinates X and Y.",
    "",
    sprintf("Density outcome: %d villages used", nrow(density_res$model_dt)),
    sprintf("  density_sf skewness = %.3f", skewness(density_res$model_dt$density_sf, type = 2)),
    sprintf("  density_sf zero share = %.3f", mean(density_res$model_dt$density_sf == 0)),
    sprintf("  OLS residual Moran's I p = %.3g", density_res$moran_ols$p.value),
    sprintf("  Robust LM-error p = %.3g", density_res$lm_tests$adjRSerr$p.value),
    sprintf("  Robust LM-lag p = %.3g", density_res$lm_tests$adjRSlag$p.value),
    sprintf("  Preferred spatial model = %s", density_res$preferred),
    sprintf("  AIC(SEM) = %.3f", AIC(density_res$sem)),
    sprintf("  AIC(SLM) = %.3f", AIC(density_res$slm)),
    sprintf("  Residual Moran p after SEM = %.3g", density_res$moran_sem$p.value),
    sprintf("  Residual Moran p after SLM = %.3g", density_res$moran_slm$p.value),
    "",
    sprintf("Diversity outcome: %d villages used", nrow(diversity_res$model_dt)),
    sprintf("  diversity skewness = %.3f", skewness(diversity_res$model_dt$diversity, type = 2)),
    sprintf("  diversity zero share = %.3f", mean(diversity_res$model_dt$diversity == 0)),
    sprintf("  OLS residual Moran's I p = %.3g", diversity_res$moran_ols$p.value),
    sprintf("  Robust LM-error p = %.3g", diversity_res$lm_tests$adjRSerr$p.value),
    sprintf("  Robust LM-lag p = %.3g", diversity_res$lm_tests$adjRSlag$p.value),
    sprintf("  Preferred spatial model = %s", diversity_res$preferred),
    sprintf("  AIC(SEM) = %.3f", AIC(diversity_res$sem)),
    sprintf("  AIC(SLM) = %.3f", AIC(diversity_res$slm)),
    sprintf("  Residual Moran p after SEM = %.3g", diversity_res$moran_sem$p.value),
    sprintf("  Residual Moran p after SLM = %.3g", diversity_res$moran_slm$p.value)
  )

  writeLines(summary_lines, file.path(out_dir, "density_diversity_spatial_summary.txt"))
  cat(paste(summary_lines, collapse = "\n"), "\n")
}

main()
