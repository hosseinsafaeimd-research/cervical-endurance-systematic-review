# Cervical muscle endurance in adults with nonspecific neck pain
# Statistical synthesis and sensitivity analysis script
#
# Requires base R only. Run from the repository root:
#   Rscript Cervical_Endurance_Analysis.R
# Or in RStudio:
#   source("Cervical_Endurance_Analysis.R", encoding = "UTF-8")
#   run_review()
# Optional arguments: data directory, output folder.
#
# Inputs: group n, mean and SD (including strata), correlations and sample
# sizes, and study-to-model assignments in the workbook. Stored estimates in
# the workbook are used only for verification. The same report can appear in
# multiple sensitivity analyses; model row counts should not be summed as
# counts of independent studies.
#
# Models: REML random effects, modified Hartung-Knapp confidence intervals,
# t prediction intervals, group MD and Hedges' g, and separate Fisher-z
# analyses for Pearson and Spearman correlations. Negative group contrasts
# indicate lower endurance with neck pain. MD uses seconds in timed tests
# and index points in the exploratory CCFT performance-index models.

# Rebuild within-study estimates from the extracted measurements.
# The "Study effects" sheet supplies study membership, order, flags and labels;
# its precomputed effects, variances, CIs and weights are not used as inputs.

group_protocols <- function(model, study) {
  if (startsWith(model, "Head lift") || model == "Supine flexor head lift")
    return("headlift")
  if (model == "Fixed load including FT058 women only" && study == "FT058")
    return("women2")
  if (startsWith(model, "Fixed load") ||
      model %in% c("Prone extension, fixed 2 kg", "All external loads, fixed 2 kg only"))
    return("prone2kg")
  if (startsWith(model, "Sex-specific load") ||
      model %in% c("Prone extension, sex-specific load", "All external loads, sex-specific load only"))
    return("prone2_4kg")
  if (model %in% c("Prone extension, all external loads",
                   "All external loads without FT017 and FT050"))
    return(c("prone2kg", "prone2_4kg"))
  if (startsWith(model, "CCFT performance index, ")) return("ccft_pi")
  stop("Unrecognized group-model protocol: ", model, call. = FALSE)
}

# FT055 did not allocate three missing tests by arm. The workbook stores all
# five denominator scenarios in separate component rows for this report.
ft055_denominators <- function(model) {
  scenarios <- list(
    "CCFT performance index, exploratory reconstructed FT055 counts" = c(121, 46),
    "CCFT performance index, FT055 complete counts 120 and 47" = c(120, 47),
    "CCFT performance index, FT055 complete counts 122 and 45" = c(122, 45),
    "CCFT performance index, FT055 complete counts 123 and 44" = c(123, 44),
    "CCFT performance index, FT055 nominal enrolled counts" = c(123, 47)
  )
  if (is.null(scenarios[[model]])) stop("Unknown FT055 scenario: ", model, call. = FALSE)
  scenarios[[model]]
}

group_study_effect <- function(groups, model, kind, study) {
  families <- group_protocols(model, study)
  rows <- groups[groups[["Report ID"]] == study &
                 groups[["Effect measure"]] == kind &
                 groups[["Protocol family"]] %in% families, , drop = FALSE]
  if (study == "FT055" && "ccft_pi" %in% families) {
    n <- ft055_denominators(model)
    rows <- rows[rows[["Pain n"]] == n[1L] & rows[["Control n"]] == n[2L], , drop = FALSE]
  }
  # Only the age strata of FT073 and the sex strata of FT058 are combined.
  expected <- if (study == "FT073" && "headlift" %in% families ||
                  study == "FT058" && any(c("headlift", "prone2_4kg") %in% families)) 2L else 1L
  if (nrow(rows) != expected)
    stop(sprintf("Expected %d component(s) for %s / %s, found %d.",
                 expected, model, study, nrow(rows)), call. = FALSE)
  n1 <- rows[["Pain n"]]
  n0 <- rows[["Control n"]]
  s1 <- rows[["Pain SD"]]
  s0 <- rows[["Control SD"]]
  effect <- rows[["Pain mean"]] - rows[["Control mean"]]
  if (any(n1 < 2 | n0 < 2 | n1 != floor(n1) | n0 != floor(n0) | s1 < 0 | s0 < 0))
    stop("Invalid group sizes or SDs for ", study, call. = FALSE)

  if (kind == "MD") {
    variance <- s1^2 / n1 + s0^2 / n0
  } else {
    df <- n1 + n0 - 2
    pooled_sd <- sqrt(((n1 - 1) * s1^2 + (n0 - 1) * s0^2) / df)
    correction <- exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
    effect <- correction * effect / pooled_sd
    variance <- 1 / n1 + 1 / n0 + effect^2 / (2 * df)
  }
  if (any(!is.finite(effect) | !is.finite(variance) | variance <= 0))
    stop("Undefined effect or sampling variance for ", study, call. = FALSE)
  precision <- 1 / variance
  c(yi = sum(precision * effect) / sum(precision), vi = 1 / sum(precision))
}

correlation_study_effect <- function(correlations, model_links, model, kind, study) {
  indices <- which(correlations[["Study"]] == study & correlations[["Coefficient type"]] == kind)
  linked <- vapply(model_links[indices], function(models) model %in% models, logical(1))
  if (sum(linked) != 1L)
    stop("Expected one correlation for ", model, " / ", study, call. = FALSE)
  row <- indices[linked]
  r <- correlations[["Coefficient"]][row]
  n <- correlations[["n"]][row]
  if (n <= 3 || n != floor(n) || abs(r) >= 1)
    stop("Invalid n or correlation for ", study, call. = FALSE)
  variance <- if (kind == "spearman") (1 + r^2 / 2) / (n - 3) else 1 / (n - 3)
  c(yi = atanh(r), vi = variance)
}

build_inputs <- function(groups, correlations, membership) {
  extract_columns <- function(sheet, required, numeric_columns = character()) {
    missing <- setdiff(required, names(sheet))
    if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
    out <- as.data.frame(sheet[, required, drop = FALSE], stringsAsFactors = FALSE)
    for (key in numeric_columns) {
      out[[key]] <- suppressWarnings(as.numeric(as.character(out[[key]])))
      if (any(!is.finite(out[[key]]))) stop("A value is missing or nonnumeric in ", key, call. = FALSE)
    }
    out
  }
  measurements <- c("Pain n", "Pain mean", "Pain SD", "Control n", "Control mean", "Control SD")
  groups <- extract_columns(groups, c("Report ID", "Protocol family", "Effect measure", measurements),
                            measurements)
  links <- "Analyses using this component"
  correlations <- extract_columns(correlations, c("Study", "Coefficient type", "n", "Coefficient", links),
                                   c("n", "Coefficient"))
  model_links <- strsplit(as.character(correlations[[links]]), " | ", fixed = TRUE)
  core <- "Core output flag (1 = selected)"
  membership <- extract_columns(membership, c("Analysis", "Effect measure", "Report ID", core, "Study label"), core)
  inputs <- data.frame(model = as.character(membership[["Analysis"]]),
                       kind = as.character(membership[["Effect measure"]]),
                       study = as.character(membership[["Report ID"]]),
                       primary = membership[[core]], label = as.character(membership[["Study label"]]),
                       stringsAsFactors = FALSE)
  if (!nrow(inputs) || anyNA(inputs) || anyDuplicated(inputs[c("model", "study")]) ||
      !all(inputs$kind %in% c("MD", "g", "pearson", "spearman")) ||
      !all(inputs$primary %in% c(0, 1)))
    stop("The Study effects sheet contains empty, duplicated, or invalid membership data.", call. = FALSE)
  values <- vapply(seq_len(nrow(inputs)), function(i) {
    kind <- inputs$kind[i]
    if (kind %in% c("MD", "g"))
      group_study_effect(groups, inputs$model[i], kind, inputs$study[i])
    else
      correlation_study_effect(correlations, model_links, inputs$model[i], kind, inputs$study[i])
  }, c(yi = 0, vi = 0))
  inputs$yi <- as.numeric(values["yi", ])
  inputs$vi <- as.numeric(values["vi", ])
  inputs[c("model", "kind", "study", "yi", "vi", "primary", "label")]
}
# Random-effects pooling. The inputs are independent contrasts within each model.
# Fisher-z effects and sampling variances enter on the z scale; only the reported
# estimate and interval endpoints are transformed back to correlations.
report_scale <- function(x, kind) {
  if (kind %in% c("pearson", "spearman")) tanh(x) else x
}

# Optimize the intercept-only restricted likelihood over nonnegative tau-squared.
# The null boundary and every minimum bracketed by the score grid are compared.
estimate_tau2 <- function(y, v) {
  span <- diff(range(y))
  if (length(y) < 2L || span == 0) return(0)
  scale <- max(span^2, max(v))
  ys <- (y - y[1L]) / sqrt(scale)
  vs <- v / scale
  score <- function(tau2) {
    w <- 1 / (vs + tau2)
    residual <- ys - weighted.mean(ys, w)
    sum(w) - sum(w^2) / sum(w) - sum((w * residual)^2)
  }
  neg_log_reml <- function(tau2) {
    w <- 1 / (vs + tau2)
    residual <- ys - weighted.mean(ys, w)
    (sum(log(vs + tau2)) + log(sum(w)) + sum(w * residual^2)) / 2
  }
  grid <- c(0, exp(seq(log(max(min(vs) * 1e-7, 1e-17)), log(64), length.out = 200L)))
  scores <- vapply(grid, score, numeric(1L))
  crossings <- which(head(scores, -1L) < 0 & tail(scores, -1L) >= 0)
  roots <- vapply(crossings, function(i) {
    uniroot(score, grid[c(i, i + 1L)], f.lower = scores[i], f.upper = scores[i + 1L],
            tol = 1e-16)$root
  }, numeric(1L))
  candidates <- c(0, roots)
  scale * candidates[which.min(vapply(candidates, neg_log_reml, numeric(1L)))]
}

pool_effects <- function(y, v, kind) {
  k <- length(y)
  result <- data.frame(
    k = k, estimate = NA_real_, low = NA_real_, high = NA_real_, analysis_scale_se = NA_real_,
    pi_low = NA_real_, pi_high = NA_real_, tau2 = NA_real_, i2 = NA_real_, q = NA_real_,
    q_p = NA_real_, hk_scale = NA_real_, egger_intercept = NA_real_, egger_se = NA_real_,
    egger_p = NA_real_
  )
  if (k == 1L) {
    result$analysis_scale_se <- sqrt(v)
    interval <- y + c(0, -1, 1) * qnorm(0.975) * sqrt(v)
    result[c("estimate", "low", "high")] <- as.list(report_scale(interval, kind))
    return(result)
  }

  df <- k - 1L
  tau2 <- estimate_tau2(y, v)
  w <- 1 / (v + tau2)
  mean_re <- y[1L] + weighted.mean(y - y[1L], w)
  q_re <- sum(w * (y - mean_re)^2)
  mean_fe <- y[1L] + weighted.mean(y - y[1L], 1 / v)
  q <- sum((y - mean_fe)^2 / v)
  hk <- max(1, q_re / df)
  se <- sqrt(hk / sum(w))
  interval <- mean_re + c(0, -1, 1) * qt(0.975, df) * se
  result[c("estimate", "low", "high")] <- as.list(report_scale(interval, kind))
  result$analysis_scale_se <- se
  result$tau2 <- tau2
  result$i2 <- if (q > df) 100 * (q - df) / q else 0
  result$q <- q
  result$q_p <- pchisq(q, df, lower.tail = FALSE)
  result$hk_scale <- hk
  if (k >= 3L) {
    pred <- mean_re + c(-1, 1) * qt(0.975, k - 2L) * sqrt(tau2 + se^2)
    result[c("pi_low", "pi_high")] <- as.list(report_scale(pred, kind))
  }

  study_se <- sqrt(v)
  if (k >= 10L && diff(range(study_se)) > 1e-12 * max(study_se)) {
    # Egger regression of standardized effect on study precision.
    x <- 1 / study_se
    z <- y / study_se
    xc <- x - mean(x)
    slope <- sum(xc * (z - mean(z))) / sum(xc^2)
    intercept <- mean(z) - slope * mean(x)
    residual <- (z - mean(z)) - slope * xc
    mse <- sum(residual^2) / (k - 2L)
    int_se <- sqrt(mse * (1 / k + mean(x)^2 / sum(xc^2)))
    result$egger_intercept <- intercept
    result$egger_se <- int_se
    if (int_se > 0) result$egger_p <- 2 * pt(abs(intercept / int_se), k - 2L, lower.tail = FALSE)
  }
  result
}

run_models <- function(inputs) {
  required <- c("model", "kind", "study", "yi", "vi", "primary", "label")
  if (!is.data.frame(inputs) || nrow(inputs) == 0L || !all(required %in% names(inputs))) {
    stop("Supply a nonempty study-effect table with columns: ", paste(required, collapse = ", "))
  }
  inputs <- inputs[required]
  for (col in c("model", "kind", "study", "label")) inputs[[col]] <- as.character(inputs[[col]])
  for (col in c("yi", "vi", "primary")) {
    value <- inputs[[col]]
    inputs[[col]] <- as.numeric(if (is.factor(value)) as.character(value) else value)
  }
  if (anyNA(inputs[c("model", "study")]) || any(!nzchar(trimws(inputs$model))) ||
      any(!nzchar(trimws(inputs$study)))) stop("Every effect requires a model name and study identifier.")
  if (!all(is.finite(inputs$yi)) || !all(is.finite(inputs$vi) & inputs$vi > 0)) {
    stop("Study effects must be finite and their sampling variances positive.")
  }
  if (!all(inputs$kind %in% c("MD", "g", "pearson", "spearman")) ||
      !all(inputs$primary %in% 0:1)) stop("Invalid effect type or primary flag.")
  if (anyDuplicated(inputs[c("model", "study")])) stop("A study occurs twice within one model.")

  models <- unique(inputs$model)
  results <- effects <- influence <- vector("list", length(models))
  for (i in seq_along(models)) {
    series <- inputs[inputs$model == models[i], , drop = FALSE]
    kind <- unique(series$kind)
    primary <- unique(series$primary)
    if (length(kind) != 1L || length(primary) != 1L) stop("Inconsistent fields in model ", models[i])
    pooled <- pool_effects(series$yi, series$vi, kind)
    results[[i]] <- cbind(model = models[i], kind = kind, primary = primary, pooled,
                          stringsAsFactors = FALSE)
    study_margin <- qnorm(0.975) * sqrt(series$vi)
    series$estimate <- report_scale(series$yi, kind)
    series$low <- report_scale(series$yi - study_margin, kind)
    series$high <- report_scale(series$yi + study_margin, kind)
    tau2 <- if (nrow(series) == 1L) 0 else pooled$tau2
    weights <- 1 / (series$vi + tau2)
    series$weight_pct <- 100 * weights / sum(weights)
    effects[[i]] <- series
    if (nrow(series) >= 2L) {
      reduced <- lapply(seq_len(nrow(series)), function(j) {
        cbind(model = models[i], kind = kind, omitted = series$study[j],
              pool_effects(series$yi[-j], series$vi[-j], kind), stringsAsFactors = FALSE)
      })
      influence[[i]] <- do.call(rbind, reduced)
    }
  }
  results <- do.call(rbind, results)
  columns <- c("model", "kind", "k", "estimate", "low", "high", "pi_low", "pi_high",
               "tau2", "i2", "q", "q_p", "primary", "analysis_scale_se", "hk_scale",
               "egger_intercept", "egger_se", "egger_p")
  results <- results[columns]
  loo <- do.call(rbind, influence)
  if (is.null(loo)) {
    empty <- pool_effects(0, 1, "MD")[FALSE, , drop = FALSE]
    loo <- cbind(model = character(), kind = character(), omitted = character(), empty,
                 stringsAsFactors = FALSE)
  }
  list(results = results, effects = do.call(rbind, effects), leave_one_out = loo)
}
# Plot only the models selected for figures in the review workbook.
write_review_figures <- function(analysis, membership, folder) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  results <- analysis$results
  units <- setNames(membership[["Effect scale or unit"]], membership[["Analysis"]])
  for (i in which(results$primary == 1)) {
    r <- results[i, , drop = FALSE]
    x <- analysis$effects[analysis$effects$model == r$model, , drop = FALSE]
    stem <- gsub("[^A-Za-z0-9_-]+", "_", r$model)
    stem <- sub("_$", "", stem)
    axis_label <- switch(r$kind, MD = paste0("Mean difference (", tolower(units[[r$model]]), ")"),
                         g = "Hedges' g", pearson = "Pearson r", spearman = "Spearman rho")
    draw_forest(x, r, axis_label, file.path(folder, paste0(stem, "_forest.pdf")))
    if (r$kind == "MD" && r$k >= 10 && grepl("head[ _-]*lift", r$model, ignore.case = TRUE)) {
      draw_funnel(x, r, axis_label, file.path(folder, paste0(stem, "_funnel.pdf")))
    }
  }
}

plot_device <- function(path, width, height) {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(path, width = width, height = height)
  } else {
    grDevices::pdf(path, width = width, height = height, useDingbats = FALSE)
  }
}
plot_labels <- function(text) {
  if (capabilities("cairo")) return(text)
  converted <- iconv(text, to = "ASCII//TRANSLIT", sub = "?")
  ifelse(is.na(converted), text, converted)
}

draw_forest <- function(x, r, axis_label, path) {
  k <- nrow(x)
  labels <- if (length(unique(x$label)) == 1L) x$study else paste(x$study, x$label)
  labels <- plot_labels(labels)
  format_ci <- function(a, b, c) {
    fmt <- if (r$kind == "MD") "%.1f [%.1f, %.1f]" else "%.2f [%.2f, %.2f]"
    sprintf(fmt, a, b, c)
  }
  y <- rev(seq_len(k)) + 1
  ylim <- c(0, k + 2.5)
  plot_device(path, 10.5, max(3.4, 2.1 + 0.39 * k))
  on.exit(grDevices::dev.off())
  graphics::layout(matrix(1:3, nrow = 1), widths = c(3.3, 3.9, 2.6))
  graphics::par(oma = c(0.4, 0.2, 2.0, 0.2), family = "sans")
  blank <- function() {
    graphics::par(mar = c(3.3, 0.1, 0.6, 0.1))
    graphics::plot.new()
    graphics::plot.window(xlim = c(0, 1), ylim = ylim, xaxs = "i", yaxs = "i")
  }
  blank()
  graphics::text(0.01, max(ylim) - 0.5, "Study", adj = 0, font = 2)
  graphics::text(0.01, y, labels, adj = 0, cex = 0.79)
  graphics::text(0.01, 0.7, "Random-effects estimate", adj = 0, font = 2, cex = 0.84)
  limits <- range(c(0, x$low, x$high, r$low, r$high))
  if (diff(limits) == 0) limits <- limits + c(-1, 1)
  graphics::par(mar = c(3.3, 0.5, 0.6, 0.5))
  graphics::plot.new()
  graphics::plot.window(xlim = limits, ylim = ylim, yaxs = "i")
  graphics::abline(v = 0, col = "grey70", lty = 2)
  graphics::segments(x$low, y, x$high, y, col = "#476E76", lwd = 1.4)
  graphics::points(x$estimate, y, pch = 15, cex = 0.5 + sqrt(x$weight_pct) * 0.11, col = "#236975")
  graphics::polygon(c(r$low, r$estimate, r$high, r$estimate), c(0.7, 0.94, 0.7, 0.46),
                    col = "#203F56", border = NA)
  graphics::axis(1, cex.axis = 0.81)
  graphics::mtext(axis_label, 1, line = 2, cex = 0.83)
  blank()
  graphics::text(0.99, max(ylim) - 0.5, "Estimate [95% CI]", adj = 1, font = 2, cex = 0.88)
  graphics::text(0.99, y, format_ci(x$estimate, x$low, x$high), adj = 1, cex = 0.8)
  graphics::text(0.99, 0.7, format_ci(r$estimate, r$low, r$high), adj = 1, font = 2, cex = 0.84)
  graphics::mtext(plot_labels(r$model), side = 3, outer = TRUE, line = 0.25, font = 2, adj = 0.01)
}

draw_funnel <- function(x, r, axis_label, path) {
  plot_device(path, 6.1, 4.9)
  on.exit(grDevices::dev.off())
  se <- sqrt(x$vi)
  height <- max(se) * 1.1
  edge <- stats::qnorm(.975) * height
  xlim <- range(c(x$yi, r$estimate + c(-edge, edge)))
  graphics::plot(x$yi, se, xlim = xlim, ylim = c(height, 0), pch = 19,
                 xlab = axis_label, ylab = "Standard error", col = "#236975",
                 main = paste(r$model, "\nFunnel plot"))
  graphics::abline(v = r$estimate, col = "grey55")
  graphics::lines(r$estimate + c(-edge, 0, edge), c(height, 0, height), lty = 2, col = "grey45")
}
# Compare numeric outputs to the reference tables by stable model/report keys.
# This is diagnostic: a deliberate change to extracted measurements should
# change the new estimates, which will still be saved for inspection.
check_reference <- function(observed, archived, table_name, keys, column_map,
                            tolerance = 1e-8) {
  make_key <- function(x, names) do.call(paste, c(as.list(x[names]), sep = "\r"))
  known <- make_key(archived, unname(keys))
  actual <- make_key(observed, names(keys))
  if (anyDuplicated(known) || anyDuplicated(actual)) stop("Duplicate comparison keys in ", table_name)
  index <- match(actual, known)
  same_keys <- setequal(known, actual)
  pieces <- lapply(names(column_map), function(name) {
    reference <- archived[[column_map[[name]]]][index]
    result <- observed[[name]]
    valid <- !is.na(result) & !is.na(reference)
    error <- abs(result[valid] - reference[valid])
    agreed <- all(is.na(result) == is.na(reference)) &&
      all(error <= tolerance * (1 + abs(reference[valid])))
    data.frame(table = table_name, statistic = name, rows_checked = length(index),
               max_absolute_error = if (length(error)) max(error) else NA_real_,
               within_tolerance = same_keys && agreed)
  })
  do.call(rbind, pieces)
}

find_data_dir <- function() {
  if (dir.exists("data")) return("data")
  stop("The data/ directory was not found. Run this script from the repository root.",
       call. = FALSE)
}

run_review <- function(data_dir = find_data_dir(),
                       out_dir = "Cervical_Endurance_R_Results") {
  if (!dir.exists(data_dir)) stop("Data directory not found: ", data_dir, call. = FALSE)
  read_csv <- function(filename) {
    path <- file.path(data_dir, filename)
    if (!file.exists(path)) stop("Required data file not found: ", path, call. = FALSE)
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                    fileEncoding = "UTF-8-BOM")
  }
  membership <- read_csv("Study_effects.csv")
  groups <- read_csv("Group_model_inputs.csv")
  correlations <- read_csv("Correlation_model_inputs.csv")
  pooled_reference <- read_csv("Pooled_results_reference.csv")
  loo_reference <- read_csv("Leave_one_out_reference.csv")
  inputs <- build_inputs(groups, correlations, membership)
  analysis <- run_models(inputs)
  ci_cols <- c(estimate = "Estimate", low = "95% CI lower", high = "95% CI upper")
  model_cols <- c(k = "Studies (k)", ci_cols, pi_low = "95% PI lower", pi_high = "95% PI upper",
                  tau2 = "Tau²", i2 = "I² (%)", q = "Q", q_p = "Q p-value",
                  analysis_scale_se = "SE on analysis scale", hk_scale = "H–K adjustment",
                  egger_intercept = "Egger intercept", egger_se = "Egger SE", egger_p = "Egger p-value")
  keys <- c(model = "Analysis", kind = "Effect measure")
  validation <- rbind(
    check_reference(analysis$results, pooled_reference, "Pooled results", keys,
                    c(model_cols, primary = "Core output flag (1 = selected)")),
    check_reference(analysis$effects, membership, "Study effects", c(keys, study = "Report ID"),
                    c(yi = "Study effect on analysis scale", vi = "Sampling variance", ci_cols,
                      weight_pct = "Random-effects weight (%)")),
    check_reference(analysis$leave_one_out, loo_reference, "Leave one out",
                    c(keys, omitted = "Omitted report"), model_cols)
  )
  if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) {
    stop("Cannot create output folder: ", out_dir)
  }
  tables <- c(list(model_inputs = inputs), analysis, list(validation = validation))
  for (name in names(tables)) {
    utils::write.csv(tables[[name]], file.path(out_dir, paste0(name, ".csv")),
                     row.names = FALSE, na = "", fileEncoding = "UTF-8")
  }
  write_review_figures(analysis, membership, file.path(out_dir, "figures"))
  writeLines(c(paste("Data directory:", normalizePath(data_dir)),
               paste("Data files:", paste(basename(list.files(data_dir, pattern = "\\.csv$", full.names = TRUE)), collapse = ", ")),
               capture.output(utils::sessionInfo())),
             file.path(out_dir, "session_info.txt"))
  message(nrow(analysis$results), " models, ", nrow(analysis$effects),
          " study-effect entries and ", nrow(analysis$leave_one_out), " leave-one-out estimates.")
  if (all(validation$within_tolerance)) {
    message("All recalculated estimates match the archived reference tables within tolerance.")
  } else {
    warning("Recalculated outputs differ from the archived reference tables. See validation.csv.",
            call. = FALSE)
  }
  message("Saved results in ", normalizePath(out_dir))
  invisible(tables)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Usage: Rscript Cervical_Endurance_Analysis.R [data_directory] [output_folder]")
  if (length(args) == 2L) run_review(args[1], args[2])
  else if (length(args) == 1L) run_review(args[1])
  else run_review()
}