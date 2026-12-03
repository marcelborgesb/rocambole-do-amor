library(shiny)
library(pls)
library(prospectr)
library(data.table)
library(ggplot2)
library(DT)
library(bslib)
library(readxl)
library(Matrix)

# Support large spectral files up to 500 MB
options(shiny.maxRequestSize = 500 * 1024^2)

# ============================================================
# HELPER FUNCTIONS
# ============================================================

safe_numeric <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("^['\"]+|['\"]+$", "", x)
  x_clean <- gsub(",", ".", x, fixed = TRUE)
  x_clean <- sub("[[:space:]]*(cm-1|cm\\^-1|nm|um|ppm)$", "", x_clean, ignore.case = TRUE)
  suppressWarnings(as.numeric(x_clean))
}

# Cross-Validation Fold Generator (Random/Stratified, Venetian Blinds, Contiguous)
createCVFolds <- function(y, k = 10, is_cls = TRUE, cv_method = "random") {
  n <- length(y)
  k <- min(max(2, as.integer(k)), n)
  folds <- vector("list", k)
  
  if (cv_method == "venetian_y") {
    ord <- if (is_cls) order(as.character(y)) else order(safe_numeric(y))
    for (i in seq_len(n)) {
      f <- ((i - 1) %% k) + 1
      folds[[f]] <- c(folds[[f]], ord[i])
    }
    return(lapply(folds, sort))
  }
  
  if (cv_method == "venetian_idx") {
    for (i in seq_len(n)) {
      f <- ((i - 1) %% k) + 1
      folds[[f]] <- c(folds[[f]], i)
    }
    return(lapply(folds, sort))
  }
  
  if (cv_method == "contiguous") {
    assign_f <- rep(seq_len(k), each = ceiling(n / k))[seq_len(n)]
    for (f in seq_len(k)) folds[[f]] <- which(assign_f == f)
    return(folds)
  }
  
  # Default: Stratified Random K-Fold
  if (is_cls) {
    for (cls in unique(y)) {
      idx <- sample(which(y == cls))
      assign_f <- rep(seq_len(k), length.out = length(idx))
      for (f in seq_len(k)) folds[[f]] <- c(folds[[f]], idx[assign_f == f])
    }
  } else {
    ord <- order(safe_numeric(y))
    for (b in seq(1, n, by = k)) {
      blk <- sample(ord[b:min(b + k - 1, n)])
      for (j in seq_along(blk)) folds[[j]] <- c(folds[[j]], blk[j])
    }
  }
  lapply(folds, sort)
}

# Kennard-Stone Split with Optional Class Balance (Stratification) & Index Sorting
runKennardStone <- function(X_mat, y_vec, train_ratio = 0.70, metric = "euclid", pc = 2,
                            is_cls = TRUE, class_balance = TRUE, sort_indices = TRUE) {
  n <- nrow(X_mat)
  if (!is_cls || !isTRUE(class_balance)) {
    k_val <- min(max(5, round(train_ratio * n)), n - 1)
    ks <- if (metric == "mahal") {
      prospectr::kenStone(X_mat, k = k_val, metric = "mahal", pc = max(1, min(pc, k_val - 1, ncol(X_mat))))
    } else {
      prospectr::kenStone(X_mat, k = k_val, metric = "euclid")
    }
    m_idx <- if (isTRUE(sort_indices)) sort(ks$model) else ks$model
    t_idx <- if (isTRUE(sort_indices)) sort(ks$test)  else ks$test
    return(list(model = m_idx, test = t_idx))
  }
  
  train_idx <- integer(0)
  test_idx  <- integer(0)
  y_chr <- trimws(as.character(y_vec))
  for (cls in sort(unique(y_chr))) {
    cls_rows <- which(y_chr == cls)
    n_cls <- length(cls_rows)
    k_cls <- min(max(2, round(n_cls * train_ratio)), n_cls - 1)
    ks <- if (metric == "mahal") {
      prospectr::kenStone(X_mat[cls_rows, , drop = FALSE], k = k_cls, metric = "mahal",
                          pc = max(1, min(pc, k_cls - 1, ncol(X_mat))))
    } else {
      prospectr::kenStone(X_mat[cls_rows, , drop = FALSE], k = k_cls, metric = "euclid")
    }
    train_idx <- c(train_idx, cls_rows[ks$model])
    test_idx  <- c(test_idx,  cls_rows[ks$test])
  }
  if (isTRUE(sort_indices)) {
    train_idx <- sort(train_idx)
    test_idx  <- sort(test_idx)
  }
  list(model = train_idx, test = test_idx)
}

readChemometricFile <- function(path) {
  if (grepl("\\.xlsx$", path, ignore.case = TRUE)) {
    df <- as.data.frame(readxl::read_excel(path, .name_repair = "minimal"))
  } else {
    df <- data.table::fread(path, header = TRUE, data.table = FALSE, check.names = FALSE, fill = TRUE)
  }
  
  raw_names <- as.character(names(df))
  raw_names <- gsub("^['\"]+|['\"]+$", "", trimws(raw_names))
  raw_names[raw_names == "" | is.na(raw_names)] <- paste0("Col_", which(raw_names == "" | is.na(raw_names)))
  unique_names <- make.unique(raw_names, sep = "_")
  names(df) <- unique_names
  
  for (j in seq_len(ncol(df))) {
    if (is.character(df[[j]])) df[[j]] <- gsub("^['\"]+|['\"]+$", "", trimws(df[[j]]))
  }
  
  header_values <- safe_numeric(raw_names)
  numeric_idx <- which(!is.na(header_values))
  
  if (length(numeric_idx) >= 3) {
    groups <- split(numeric_idx, cumsum(c(TRUE, diff(numeric_idx) != 1)))
    best_group <- groups[[which.max(lengths(groups))]]
    if (length(best_group) >= 3) {
      axis_values <- header_values[best_group]
      axis_cols <- unique_names[best_group]
      for (nm in axis_cols) if (!is.numeric(df[[nm]])) df[[nm]] <- safe_numeric(df[[nm]])
      axis_df <- data.frame(column = axis_cols, value = axis_values, stringsAsFactors = FALSE)
      return(list(data = df, axis = axis_df, first_row_axis = FALSE))
    }
  }
  
  if (nrow(df) >= 2) {
    row1_vals <- safe_numeric(unlist(df[1, , drop = TRUE], use.names = FALSE))
    num_r1 <- which(!is.na(row1_vals))
    if (length(num_r1) >= 3) {
      groups_r1 <- split(num_r1, cumsum(c(TRUE, diff(num_r1) != 1)))
      best_r1 <- groups_r1[[which.max(lengths(groups_r1))]]
      if (length(best_r1) >= max(10, floor(0.5 * ncol(df)))) {
        axis_values <- row1_vals[best_r1]
        df_data <- df[-1, , drop = FALSE]
        axis_cols <- names(df_data)[best_r1]
        for (nm in axis_cols) df_data[[nm]] <- safe_numeric(df_data[[nm]])
        axis_df <- data.frame(column = axis_cols, value = axis_values, stringsAsFactors = FALSE)
        return(list(data = df_data, axis = axis_df, first_row_axis = TRUE))
      }
    }
  }
  list(data = df, axis = NULL, first_row_axis = FALSE)
}

getAxisForColumns <- function(x_cols, axis_info, target_len = NULL) {
  if (is.null(axis_info) || nrow(axis_info) == 0) {
    len_out <- if (!is.null(target_len)) target_len else length(x_cols)
    return(list(detected = FALSE, values = seq_len(len_out), label = "Variable Number"))
  }
  match_idx <- match(x_cols, axis_info$column)
  vals <- axis_info$value[match_idx]
  if (sum(!is.na(vals)) != length(vals)) {
    parsed_cols <- safe_numeric(x_cols)
    if (sum(!is.na(parsed_cols)) == length(x_cols)) {
      vals <- parsed_cols
    } else {
      len_out <- if (!is.null(target_len)) target_len else length(x_cols)
      return(list(detected = FALSE, values = seq_len(len_out), label = "Variable Number"))
    }
  }
  if (!is.null(target_len) && length(vals) > target_len) {
    diff_len <- length(vals) - target_len
    if (diff_len %% 2 == 0) {
      pad <- diff_len / 2
      vals <- vals[(pad + 1):(length(vals) - pad)]
    } else {
      vals <- vals[seq_len(target_len)]
    }
  }
  vmax <- max(abs(vals), na.rm = TRUE)
  axis_label <- if (vmax <= 20) "Chemical Shift (ppm)" else "Wavelength / Wavenumber (cm⁻¹)"
  list(detected = TRUE, values = vals, label = axis_label)
}

computeVIP <- function(model, opt_lv) {
  opt_lv <- min(opt_lv, ncol(model$loading.weights))
  W <- model$loading.weights[, 1:opt_lv, drop = FALSE]
  T_scores <- model$scores[, 1:opt_lv, drop = FALSE]
  Q_load <- model$Yloadings[, 1:opt_lv, drop = FALSE]
  p <- nrow(W)
  SSY <- colSums(T_scores^2) * colSums(Q_load^2)
  SSY[!is.finite(SSY)] <- 0
  if (sum(SSY) == 0) return(rep(NA_real_, p))
  W_norm <- sweep(W, 2, sqrt(colSums(W^2)), "/")
  as.numeric(sqrt(p * ((W_norm^2) %*% SSY) / sum(SSY)))
}

computeOutlierStats <- function(model, X_cal, opt_lv) {
  opt_lv <- min(opt_lv, ncol(model$scores))
  T_scores <- model$scores[, 1:opt_lv, drop = FALSE]
  P_load <- model$loadings[, 1:opt_lv, drop = FALSE]
  s_cov <- apply(T_scores, 2, var, na.rm = TRUE)
  s_cov[!is.finite(s_cov) | s_cov == 0] <- 1e-10
  T2 <- rowSums(sweep(T_scores^2, 2, s_cov, "/"))
  n <- nrow(X_cal)
  T2_lim <- if (n > opt_lv) (opt_lv * (n - 1) / (n - opt_lv)) * qf(0.95, opt_lv, n - opt_lv) else Inf
  E_mat <- X_cal - (T_scores %*% t(P_load))
  Q_res <- rowSums(E_mat^2)
  q_mean <- mean(Q_res, na.rm = TRUE)
  q_var <- var(Q_res, na.rm = TRUE)
  Q_lim <- if (is.finite(q_mean) && q_mean > 0 && is.finite(q_var) && q_var > 0) (q_var / (2 * q_mean)) * qchisq(0.95, df = max(1, (2 * q_mean^2) / q_var)) else Inf
  list(T2 = T2, Q = Q_res, T2_lim = T2_lim, Q_lim = Q_lim)
}

computeROC <- function(y_true_char, scores_vec, pos_class) {
  y_bin <- ifelse(y_true_char == pos_class, 1, 0)
  valid <- is.finite(scores_vec)
  y_bin <- y_bin[valid]; scores_vec <- scores_vec[valid]
  if (length(unique(y_bin)) < 2) return(list(fpr = c(0, 1), tpr = c(0, 1), auc = NA_real_, best_thresh = 0.5, sens = NA_real_, spec = NA_real_))
  thresh_seq <- c(Inf, sort(unique(scores_vec), decreasing = TRUE), -Inf)
  tpr <- numeric(length(thresh_seq)); fpr <- numeric(length(thresh_seq))
  n_pos <- sum(y_bin == 1); n_neg <- sum(y_bin == 0)
  for (i in seq_along(thresh_seq)) {
    pred_pos <- scores_vec >= thresh_seq[i]
    tpr[i] <- if (n_pos > 0) sum(pred_pos & y_bin == 1) / n_pos else NA_real_
    fpr[i] <- if (n_neg > 0) sum(pred_pos & y_bin == 0) / n_neg else NA_real_
  }
  ord <- order(fpr, tpr)
  auc <- sum(diff(fpr[ord]) * (head(tpr[ord], -1) + tail(tpr[ord], -1)) / 2, na.rm = TRUE)
  finite_idx <- which(is.finite(thresh_seq))
  best_sub <- if (length(finite_idx) == 0) 1 else finite_idx[which.max((tpr - fpr)[finite_idx])]
  list(fpr = fpr, tpr = tpr, auc = auc, best_thresh = thresh_seq[best_sub], sens = tpr[best_sub], spec = 1 - fpr[best_sub])
}

calcClassMetrics <- function(y_true, y_pred, classes_all = NULL) {
  classes <- if (is.null(classes_all)) sort(unique(c(as.character(y_true), as.character(y_pred)))) else classes_all
  cm <- table(Actual = factor(y_true, levels = classes), Predicted = factor(y_pred, levels = classes))
  class_totals <- rowSums(cm)
  valid_cls <- class_totals > 0
  class_errors <- rep(0, length(classes))
  class_errors[valid_cls] <- 1 - (diag(cm)[valid_cls] / class_totals[valid_cls])
  
  n_tot <- sum(cm)
  p_obs <- if (n_tot > 0) sum(diag(cm)) / n_tot else NA_real_
  p_exp <- if (n_tot > 0) sum(as.numeric(rowSums(cm)) * as.numeric(colSums(cm))) / (n_tot^2) else NA_real_
  kappa <- if (!is.na(p_obs) && !is.na(p_exp) && (1 - p_exp) > 0) {
    (p_obs - p_exp) / (1 - p_exp)
  } else if (!is.na(p_obs) && p_obs == 1) {
    1.0
  } else {
    NA_real_
  }
  
  per_class_df <- do.call(rbind, lapply(seq_along(classes), function(i) {
    tp <- as.numeric(cm[i, i]); fn <- as.numeric(sum(cm[i, ]) - tp)
    fp <- as.numeric(sum(cm[, i]) - tp); tn <- as.numeric(sum(cm) - tp - fn - fp)
    sens <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
    spec <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
    prec <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
    f1 <- if (!is.na(prec) && !is.na(sens) && (prec + sens) > 0) 2 * prec * sens / (prec + sens) else NA_real_
    data.frame(Class = classes[i], Sensitivity = round(sens, 4), Specificity = round(spec, 4), Precision = round(prec, 4), F1_Score = round(f1, 4), stringsAsFactors = FALSE)
  }))
  list(cm = cm, ber = mean(class_errors[valid_cls]), accuracy = p_obs, kappa = kappa, class_errors = class_errors, per_class_df = per_class_df)
}

formatCompactCM <- function(cm) {
  cls <- rownames(cm)
  paste(vapply(seq_along(cls), function(i) {
    paste0(cls[i], ":[", paste(as.integer(cm[i, ]), collapse = ","), "]")
  }, character(1)), collapse = "; ")
}

# Threshold-based PLS-DA classification using assigned Target Class cutoff
predictClassesPLSDA <- function(scores_mat, classes, pos_class, thresh_val) {
  if (is.null(pos_class) || !(pos_class %in% classes)) pos_class <- classes[1]
  pos_idx <- match(pos_class, classes)
  pos_scores <- scores_mat[, pos_idx]
  if (length(classes) == 2) {
    other_class <- setdiff(classes, pos_class)[1]
    ifelse(pos_scores >= thresh_val, pos_class, other_class)
  } else {
    other_idx <- setdiff(seq_along(classes), pos_idx)
    other_sub <- scores_mat[, other_idx, drop = FALSE]
    best_other_col <- max.col(other_sub, ties.method = "first")
    other_max_class <- classes[other_idx[best_other_col]]
    other_max_score <- other_sub[cbind(seq_len(nrow(other_sub)), best_other_col)]
    ifelse(pos_scores >= thresh_val & pos_scores >= other_max_score, pos_class, other_max_class)
  }
}

# ============================================================
# PREPROCESSING ENGINE & COMPREHENSIVE REFERENCE CATALOG
# ============================================================

prep_choices <- c(
  "None" = "none",
  "AsLS Baseline Correction [Matrix / baseline::als]" = "als",
  "Asymmetric Baseline Smoothing [ptw::asysm]" = "ptw_asysm",
  "Modified Polynomial Baseline [baseline::modpolyfit]" = "bl_modpolyfit",
  "Rolling Ball Baseline [baseline::rollingBall]" = "bl_rollingball",
  "Polynomial Detrend [prospectr::detrend]" = "detrend",
  "Continuum Removal [prospectr::continuumRemoval]" = "cr",
  "Savitzky-Golay Smoothing / Deriv [prospectr::savitzkyGolay]" = "sg",
  "Gap-Segment Derivative [prospectr::gapDer]" = "gapDer",
  "Moving Average Smoothing [prospectr::movav]" = "movav",
  "Whittaker Smoother 2nd Order [ptw::whit2]" = "ptw_whit2",
  "Standard Normal Variate - SNV [prospectr::standardNormalVariate]" = "snv",
  "Multiplicative Scatter Correction - MSC [prospectr::msc]" = "msc",
  "Spectral Binning / Bucketing [prospectr::binning]" = "binning",
  "Block Normalization [prospectr::blockNorm]" = "blockNorm",
  "Probabilistic Quotient Norm. - PQN [KODAMA::normalization / specmine]" = "pqn",
  "Constant Sum / Total Area Norm. [KODAMA::normalization('sum')]" = "tan",
  "Sample Median Normalization [KODAMA::normalization('median') / specmine]" = "med_norm",
  "Square-Root Transform [KODAMA::transform('sqrt') / specmine]" = "sqrt_trans",
  "Cube-Root Transform [specmine::transform_data('cubert')]" = "cubert_trans",
  "Mean-Centering [KODAMA::scaling('center') / base]" = "mc",
  "Autoscaling - Unit Variance [KODAMA::scaling('auto') / base]" = "auto",
  "Pareto Scaling - 1/sqrt(SD) [KODAMA::scaling('pareto') / specmine]" = "pareto",
  "VAST Scaling [KODAMA::scaling('vast') / specmine]" = "vast",
  "Range Scaling [KODAMA::scaling('range') / specmine]" = "range_scale"
)

SCALING_METHODS <- c("mc", "auto", "pareto", "vast", "range_scale")
DATASET_DEPENDENT_METHODS <- c("msc", "pqn", "mc", "auto", "pareto", "vast", "range_scale")
COL_MODIFYING_METHODS <- c("sg", "gapDer", "movav", "binning")

prep_catalog_df <- data.frame(
  Code = c(
    "none", "als", "ptw_asysm", "bl_modpolyfit", "bl_rollingball",
    "detrend", "cr", "sg", "gapDer", "movav",
    "ptw_whit2", "snv", "msc", "binning", "blockNorm",
    "pqn", "tan", "med_norm", "sqrt_trans", "cubert_trans",
    "mc", "auto", "pareto", "vast", "range_scale"
  ),
  Method_Name = c(
    "None (Raw Data)",
    "AsLS Baseline Correction",
    "Asymmetric Baseline Smoothing",
    "Modified Polynomial Baseline",
    "Rolling Ball Baseline",
    "Polynomial Detrend",
    "Continuum Removal",
    "Savitzky-Golay Smoothing & Derivatives",
    "Gap-Segment Derivative",
    "Moving Average Smoothing",
    "Whittaker Smoother (2nd Order)",
    "Standard Normal Variate (SNV)",
    "Multiplicative Scatter Correction (MSC)",
    "Spectral Binning / Bucketing",
    "Block Normalization",
    "Probabilistic Quotient Normalization (PQN)",
    "Constant Sum / Total Area Normalization (TAN)",
    "Sample Median Normalization",
    "Square-Root Transformation",
    "Cube-Root Transformation",
    "Mean-Centering",
    "Autoscaling (Unit Variance)",
    "Pareto Scaling",
    "VAST Scaling (Variable Stability)",
    "Range Scaling"
  ),
  Category = c(
    "Pass-Through",
    "Baseline Correction", "Baseline Correction", "Baseline Correction", "Baseline Correction",
    "Baseline Correction", "Baseline Correction",
    "Smoothing & Derivatives", "Smoothing & Derivatives", "Smoothing & Derivatives", "Smoothing & Derivatives",
    "Scatter & Sample Norm.", "Scatter & Sample Norm.", "Dimensionality / Noise", "Scatter & Sample Norm.",
    "Metabolomic / NMR Norm.", "Metabolomic / NMR Norm.", "Metabolomic / NMR Norm.",
    "Variance Transform", "Variance Transform",
    "Variable Scaling", "Variable Scaling", "Variable Scaling", "Variable Scaling", "Variable Scaling"
  ),
  R_Implementation = c(
    "Base identity",
    "Matrix::bandSparse + solve (Eilers AsLS)",
    "ptw::asysm (fallback: AsLS)",
    "baseline::modpolyfit",
    "baseline::rollingBall",
    "prospectr::detrend",
    "prospectr::continuumRemoval",
    "prospectr::savitzkyGolay",
    "prospectr::gapDer",
    "prospectr::movav",
    "ptw::whit2 (fallback: Matrix penalty)",
    "prospectr::standardNormalVariate",
    "prospectr::msc",
    "prospectr::binning",
    "prospectr::blockNorm",
    "KODAMA / specmine PQN",
    "KODAMA sum normalization",
    "KODAMA / specmine median norm",
    "KODAMA / specmine sqrt transform",
    "specmine cube-root transform",
    "base::sweep (column mean)",
    "base::sweep (mean & SD)",
    "KODAMA / specmine Pareto",
    "KODAMA / specmine VAST",
    "KODAMA / specmine Range"
  ),
  Split_Sensitivity = c(
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "AFFECTED (Dataset-Dependent)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "AFFECTED (Dataset-Dependent)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "Invariant (Sample-Wise)",
    "AFFECTED (Dataset-Dependent)",
    "AFFECTED (Dataset-Dependent)",
    "AFFECTED (Dataset-Dependent)",
    "AFFECTED (Dataset-Dependent)",
    "AFFECTED (Dataset-Dependent)"
  ),
  Mathematical_Mechanism_and_Use = c(
    "Leaves spectral intensities unmodified.",
    "Iteratively fits a smooth baseline z minimizing sum(w*(y - z)^2) + lambda*sum((Delta^2 z)^2) with asymmetric weights p. Ideal for Raman, FTIR, and NMR baseline drift.",
    "Asymmetric least-squares smoothing via parametric time warping (ptw) to strip fluorescence or curved backgrounds per spectrum.",
    "Iteratively fits a degree-d polynomial beneath spectral peaks, clipping values above the fitted curve at each iteration.",
    "Applies morphological erosion followed by dilation (rolling ball of width wm and smoothing ws) to estimate broad non-linear backgrounds.",
    "Fits and subtracts a 2nd-order polynomial across the wavelength axis of each individual spectrum to remove linear/curvilinear baseline tilt.",
    "Normalizes spectra by dividing by their convex hull continuum, isolating absorption band depths in reflectance/NIR spectroscopy.",
    "Fits local polynomials of order p over an odd window w to smooth high-frequency noise (m=0) or compute 1st/2nd derivatives (m=1,2) resolving overlapping bands.",
    "Computes finite differences separated by a gap s over averaged segments of width w, suppressing noise amplification in derivatives.",
    "Replaces each spectral channel with the unweighted arithmetic mean of w neighboring channels.",
    "Penalized least-squares smoother minimizing fidelity + lambda * sum((Delta^2 z)^2) without window edge truncation.",
    "Centers and scales each spectrum individually: (x_i - mean(x_i)) / sd(x_i). Removes multiplicative pathlength and particle-size scatter.",
    "Regresses each spectrum against a reference spectrum (calibration mean): x_i = a + b * x_ref + e, correcting to (x_i - a)/b. Uses Calibration mean when fit after splitting.",
    "Averages adjacent spectral variables into bins of width b, reducing collinearity, chemical shift jitter (NMR), and computation time.",
    "Scales each spectrum so its Euclidean L2 norm equals 1: x_i / ||x_i||_2.",
    "Divides each spectrum by the median quotient relative to a reference median spectrum (computed from Calibration set when fit after splitting). Gold standard for 1H NMR dilution effects.",
    "Divides each spectrum by the sum of its absolute intensities: x_i / sum(|x_i|), normalizing total integral area to unity.",
    "Divides each spectrum by its own median absolute intensity, reducing sensitivity to large dominant peaks.",
    "Applies sign(x) * sqrt(|x|) element-wise to compress dynamic range and stabilize heteroscedastic noise.",
    "Applies sign(x) * |x|^(1/3) element-wise for stronger dynamic range compression of high-intensity signals.",
    "Subtracts the column mean mu_j from every variable: X_ij - mu_j. Centers the origin on the Calibration centroid.",
    "Centers by column mean and divides by column SD: (X_ij - mu_j) / s_j. Gives every variable unit variance (amplifies baseline noise in spectra).",
    "Centers by column mean and divides by sqrt(s_j): (X_ij - mu_j) / sqrt(s_j). Balances medium-intensity NMR/MS peaks without blowing up baseline noise.",
    "Weights autoscaled variables by inverse coefficient of variation: ((X_ij - mu_j)/s_j) * (|mu_j|/s_j), emphasizing stable variables.",
    "Centers by column mean and divides by column range: (X_ij - mu_j) / (max_j - min_j), bounding variables to a unit span."
  ),
  stringsAsFactors = FALSE
)

apply_single_prep <- function(X, wav, method, params, input) {
  if (method == "none") return(list(X = X, params = params))
  
  # 1. AsLS Baseline Correction [Matrix / baseline::als]
  if (method == "als") {
    lam <- 10^(if (!is.null(input$alsLambda)) as.numeric(input$alsLambda) else 4)
    p_asym <- if (!is.null(input$alsP)) as.numeric(input$alsP) else 0.001
    baseline_vec <- function(y_spec) {
      L <- length(y_spec)
      if (L < 4) return(y_spec)
      D <- Matrix::bandSparse(
        n = L - 2, m = L, k = c(0, 1, 2),
        diagonals = list(rep(1, L - 2), rep(-2, L - 2), rep(1, L - 2))
      )
      DtD <- lam * Matrix::crossprod(D)
      w <- rep(1, L)
      for (iter in seq_len(10)) {
        z <- as.numeric(Matrix::solve(Matrix::Diagonal(x = w) + DtD, w * y_spec))
        w <- p_asym * (y_spec > z) + (1 - p_asym) * (y_spec < z)
      }
      y_spec - z
    }
    X_new <- t(apply(X, 1, baseline_vec))
    colnames(X_new) <- colnames(X)
    return(list(X = X_new, params = params))
  }
  
  # 2. Asymmetric Baseline Smoothing [ptw::asysm]
  if (method == "ptw_asysm") {
    lam <- 10^(if (!is.null(input$alsLambda)) as.numeric(input$alsLambda) else 4)
    p_asym <- if (!is.null(input$alsP)) as.numeric(input$alsP) else 0.001
    if (requireNamespace("ptw", quietly = TRUE)) {
      X_new <- t(apply(X, 1, function(y_spec) y_spec - ptw::asysm(y_spec, lambda = lam, p = p_asym)))
    } else {
      return(apply_single_prep(X, wav, "als", params, input))
    }
    colnames(X_new) <- colnames(X)
    return(list(X = X_new, params = params))
  }
  
  # 3. Modified Polynomial Baseline [baseline::modpolyfit]
  if (method == "bl_modpolyfit") {
    deg <- if (!is.null(input$polyDeg)) as.integer(input$polyDeg) else 4L
    if (requireNamespace("baseline", quietly = TRUE)) {
      bl_obj <- baseline::baseline(X, method = "modpolyfit", degree = deg)
      X_new <- baseline::getCorrected(bl_obj)
    } else {
      x_sc <- seq(-1, 1, length.out = ncol(X))
      X_new <- t(apply(X, 1, function(y_spec) {
        y_curr <- y_spec
        for (it in seq_len(40)) {
          fit_p <- lm(y_curr ~ poly(x_sc, degree = min(deg, ncol(X) - 1), raw = TRUE))
          base_est <- predict(fit_p)
          y_curr <- pmin(y_curr, base_est)
        }
        y_spec - base_est
      }))
    }
    colnames(X_new) <- colnames(X)
    return(list(X = X_new, params = params))
  }
  
  # 4. Rolling Ball Baseline [baseline::rollingBall]
  if (method == "bl_rollingball") {
    wm <- if (!is.null(input$rbWm)) as.integer(input$rbWm) else 25L
    ws <- if (!is.null(input$rbWs)) as.integer(input$rbWs) else 15L
    if (requireNamespace("baseline", quietly = TRUE)) {
      bl_obj <- baseline::baseline(X, method = "rollingBall", wm = wm, ws = ws)
      X_new <- baseline::getCorrected(bl_obj)
    } else {
      half_w <- max(1L, floor(wm / 2))
      X_new <- t(apply(X, 1, function(y_spec) {
        L <- length(y_spec)
        eroded <- sapply(seq_len(L), function(i) min(y_spec[max(1, i - half_w):min(L, i + half_w)]))
        base_est <- sapply(seq_len(L), function(i) mean(eroded[max(1, i - half_w):min(L, i + half_w)]))
        y_spec - base_est
      }))
    }
    colnames(X_new) <- colnames(X)
    return(list(X = X_new, params = params))
  }
  
  # 5. Whittaker Smoother 2nd Order [ptw::whit2]
  if (method == "ptw_whit2") {
    lam <- 10^(if (!is.null(input$whitLambda)) as.numeric(input$whitLambda) else 2)
    if (requireNamespace("ptw", quietly = TRUE)) {
      X_new <- t(apply(X, 1, function(y_spec) ptw::whit2(y_spec, lambda = lam)))
    } else {
      X_new <- t(apply(X, 1, function(y_spec) {
        L <- length(y_spec)
        if (L < 4) return(y_spec)
        D <- Matrix::bandSparse(n = L - 2, m = L, k = c(0, 1, 2),
                                diagonals = list(rep(1, L - 2), rep(-2, L - 2), rep(1, L - 2)))
        as.numeric(Matrix::solve(Matrix::Diagonal(L) + lam * Matrix::crossprod(D), y_spec))
      }))
    }
    colnames(X_new) <- colnames(X)
    return(list(X = X_new, params = params))
  }
  
  # 6. prospectr Methods
  if (method == "snv") return(list(X = prospectr::standardNormalVariate(X), params = params))
  
  if (method == "msc") {
    ref <- if (!is.null(params$msc_ref)) params$msc_ref else colMeans(X, na.rm = TRUE)
    X_new <- as.matrix(prospectr::msc(X, ref_spectrum = ref))
    params$msc_ref <- ref
    return(list(X = X_new, params = params))
  }
  
  if (method == "detrend") return(list(X = prospectr::detrend(X, wav), params = params))
  
  if (method == "cr") return(list(X = prospectr::continuumRemoval(X, wav, type = "A"), params = params))
  
  if (method == "movav") {
    w_ma <- max(3L, as.integer(if (!is.null(input$movavW)) input$movavW else 5L))
    if (w_ma %% 2 == 0) w_ma <- w_ma + 1L
    w_ma <- min(w_ma, if (ncol(X) %% 2 == 0) ncol(X) - 1L else ncol(X))
    if (w_ma >= 3L) return(list(X = prospectr::movav(X, w = w_ma), params = params))
  }
  
  if (method == "gapDer") {
    X_new <- prospectr::gapDer(X, m = as.integer(input$gapM), w = as.integer(input$gapW), s = as.integer(input$gapS))
    return(list(X = X_new, params = params))
  }
  
  if (method == "binning") {
    b_size <- max(2L, as.integer(input$binSize))
    n_bins <- max(2L, floor(ncol(X) / b_size))
    X_bin <- prospectr::binning(X, bins = n_bins)
    if (length(wav) == ncol(X)) {
      brks <- round(seq(1, ncol(X) + 1, length.out = n_bins + 1))
      bin_wavs <- vapply(seq_len(n_bins), function(b) mean(wav[brks[b]:(brks[b + 1] - 1)], na.rm = TRUE), numeric(1))
      colnames(X_bin) <- as.character(round(bin_wavs, 6))
    }
    return(list(X = X_bin, params = params))
  }
  
  if (method == "blockNorm") {
    return(list(X = prospectr::blockNorm(X, targetnorm = 1)$Xscaled, params = params))
  }
  
  if (method == "sg") {
    p_ord <- max(1L, as.integer(input$sgP))
    w_val <- max(3L, as.integer(input$sgW))
    if (w_val <= p_ord) w_val <- p_ord + 1L
    if (w_val %% 2 == 0) w_val <- w_val + 1L
    max_odd_cols <- if (ncol(X) %% 2 == 0) ncol(X) - 1L else ncol(X)
    if (max_odd_cols > p_ord) {
      w_val <- min(w_val, max_odd_cols)
      if (w_val %% 2 == 0) w_val <- w_val - 1L
      if (w_val > p_ord) {
        return(list(X = prospectr::savitzkyGolay(X, m = as.numeric(input$sgM), p = p_ord, w = w_val), params = params))
      }
    }
  }
  
  # 7. Metabolomic / NMR Normalization [KODAMA / specmine]
  if (method == "pqn") {
    ref <- if (!is.null(params$pqn_ref)) params$pqn_ref else apply(X, 2, median, na.rm = TRUE)
    ref[!is.finite(ref) | ref == 0] <- 1e-10
    s_quotients <- apply(sweep(X, 2, ref, "/"), 1, median, na.rm = TRUE)
    s_quotients[!is.finite(s_quotients) | s_quotients == 0] <- 1
    params$pqn_ref <- ref
    return(list(X = sweep(X, 1, s_quotients, "/"), params = params))
  }
  
  if (method == "tan") {
    row_sums <- rowSums(abs(X), na.rm = TRUE)
    row_sums[!is.finite(row_sums) | row_sums == 0] <- 1
    return(list(X = sweep(X, 1, row_sums, "/"), params = params))
  }
  
  if (method == "med_norm") {
    row_meds <- apply(abs(X), 1, median, na.rm = TRUE)
    row_meds[!is.finite(row_meds) | row_meds == 0] <- 1
    return(list(X = sweep(X, 1, row_meds, "/"), params = params))
  }
  
  # 8. Variance-Stabilizing Transforms [KODAMA / specmine]
  if (method == "sqrt_trans") {
    X_new <- sign(X) * sqrt(abs(X))
    return(list(X = X_new, params = params))
  }
  
  if (method == "cubert_trans") {
    X_new <- sign(X) * (abs(X)^(1 / 3))
    return(list(X = X_new, params = params))
  }
  
  # 9. Variable Scaling [KODAMA / specmine / base]
  if (method %in% SCALING_METHODS) {
    cm <- if (!is.null(params$col_means)) params$col_means else colMeans(X, na.rm = TRUE)
    X_centered <- sweep(X, 2, cm, "-")
    params$col_means <- cm
    
    if (method == "mc") return(list(X = X_centered, params = params))
    
    cs <- if (!is.null(params$col_sds)) params$col_sds else apply(X_centered, 2, sd, na.rm = TRUE)
    cs[!is.finite(cs) | cs == 0] <- 1
    params$col_sds <- cs
    
    if (method == "auto") {
      return(list(X = sweep(X_centered, 2, cs, "/"), params = params))
    }
    if (method == "pareto") {
      return(list(X = sweep(X_centered, 2, sqrt(cs), "/"), params = params))
    }
    if (method == "vast") {
      cv_inv <- abs(cm) / cs
      cv_inv[!is.finite(cv_inv) | cv_inv == 0] <- 1
      return(list(X = sweep(sweep(X_centered, 2, cs, "/"), 2, cv_inv, "*"), params = params))
    }
    if (method == "range_scale") {
      rng <- if (!is.null(params$col_ranges)) params$col_ranges else apply(X, 2, function(z) diff(range(z, na.rm = TRUE)))
      rng[!is.finite(rng) | rng == 0] <- 1
      params$col_ranges <- rng
      return(list(X = sweep(X_centered, 2, rng, "/"), params = params))
    }
  }
  
  list(X = X, params = params)
}

preprocessIterative <- function(X_mat, methods, ref_params = NULL, input,
                                skip_scaling = FALSE, skip_dataset_dependent = FALSE) {
  X <- as.matrix(X_mat)
  storage.mode(X) <- "double"
  params <- if (is.null(ref_params)) list() else ref_params
  
  for (step_idx in seq_along(methods)) {
    m <- methods[step_idx]
    if (isTRUE(skip_scaling) && (m %in% SCALING_METHODS)) next
    if (isTRUE(skip_dataset_dependent) && (m %in% DATASET_DEPENDENT_METHODS)) next
    
    step_key <- paste0("step_", step_idx)
    step_params <- if (!is.null(params[[step_key]])) params[[step_key]] else list()
    
    cnames <- colnames(X)
    wav <- if (!is.null(cnames)) safe_numeric(cnames) else seq_len(ncol(X))
    if (any(is.na(wav))) wav <- seq_len(ncol(X))
    
    res <- apply_single_prep(X, wav, m, step_params, input)
    X <- res$X
    params[[step_key]] <- res$params
  }
  list(X = X, params = params)
}

# Unified Cross-Validation Prediction Engine (Supports Before & After Splitting Preprocessing)
runCVPredictions <- function(X_proc, raw_X, y_model, ncomp_max, folds_list,
                             prep_order = "after", methods_seq = NULL, input = NULL, col_subset = NULL) {
  n_samples <- nrow(X_proc)
  n_resp <- if (is.matrix(y_model)) ncol(y_model) else 1L
  min_train_n <- min(vapply(folds_list, function(f) n_samples - length(f), integer(1)))
  nc <- min(ncomp_max, ncol(X_proc), min_train_n - 2L)
  if (nc < 1L) return(NULL)
  
  if (prep_order == "before" || is.null(raw_X) || is.null(methods_seq)) {
    fit <- tryCatch(
      pls::plsr(y_model ~ X_proc, ncomp = nc, validation = "CV", segments = folds_list, center = FALSE, method = "kernelpls"),
      error = function(e) NULL
    )
    if (is.null(fit) || is.null(fit$validation$pred)) return(NULL)
    return(fit$validation$pred)
  }
  
  # Leak-Free CV (prep_order == "after"): Fit preprocessing inside each training fold and project onto held-out fold
  cv_preds <- array(NA_real_, dim = c(n_samples, n_resp, nc))
  has_col_mod <- any(methods_seq %in% COL_MODIFYING_METHODS)
  
  for (f in seq_along(folds_list)) {
    te_idx <- folds_list[[f]]
    tr_idx <- setdiff(seq_len(n_samples), te_idx)
    if (length(tr_idx) <= nc + 1L || length(te_idx) == 0L) return(NULL)
    
    if (!is.null(col_subset) && !has_col_mod) {
      prep_f <- preprocessIterative(raw_X[tr_idx, col_subset, drop = FALSE], methods_seq, ref_params = NULL, input = input)
      X_tr_f <- prep_f$X
      X_te_f <- preprocessIterative(raw_X[te_idx, col_subset, drop = FALSE], methods_seq, ref_params = prep_f$params, input = input)$X
    } else {
      prep_f <- preprocessIterative(raw_X[tr_idx, , drop = FALSE], methods_seq, ref_params = NULL, input = input)
      X_tr_f <- prep_f$X
      X_te_f <- preprocessIterative(raw_X[te_idx, , drop = FALSE], methods_seq, ref_params = prep_f$params, input = input)$X
      if (!is.null(col_subset)) {
        X_tr_f <- X_tr_f[, col_subset, drop = FALSE]
        X_te_f <- X_te_f[, col_subset, drop = FALSE]
      }
    }
    
    y_tr_f <- if (is.matrix(y_model)) y_model[tr_idx, , drop = FALSE] else y_model[tr_idx]
    fit_f <- tryCatch(
      pls::plsr(y_tr_f ~ X_tr_f, ncomp = nc, validation = "none", center = FALSE, method = "kernelpls"),
      error = function(e) NULL
    )
    if (is.null(fit_f)) return(NULL)
    p_f <- predict(fit_f, ncomp = 1:nc, newdata = X_te_f)
    cv_preds[te_idx, , ] <- p_f
  }
  cv_preds
}

# ============================================================
# VARIABLE SELECTION & SPARSITY ENGINE (Including NMR Peak Filter)
# ============================================================

eval_pls_subset <- function(X, cols, y_model, y_raw, ncomp, is_plsda, classes = NULL,
                            cv_folds = 5, cv_method = "random",
                            raw_X = NULL, prep_order = "before", methods_seq = NULL, input = NULL) {
  cols <- sort(unique(cols))
  if (length(cols) < 2) return(-Inf)
  X_sub <- X[, cols, drop = FALSE]
  segs <- createCVFolds(y_raw, k = cv_folds, is_cls = is_plsda, cv_method = cv_method)
  min_train_n <- min(vapply(segs, function(f) nrow(X_sub) - length(f), integer(1)))
  nc <- min(ncomp, ncol(X_sub), nrow(X_sub) - 2L, min_train_n - 2L)
  if (nc < 1L) return(-Inf)
  
  preds <- runCVPredictions(
    X_proc      = X_sub,
    raw_X       = raw_X,
    y_model     = y_model,
    ncomp_max   = nc,
    folds_list  = segs,
    prep_order  = prep_order,
    methods_seq = methods_seq,
    input       = input,
    col_subset  = cols
  )
  if (is.null(preds)) return(-Inf)
  
  if (!is_plsda) {
    max(sapply(1:nc, function(i) {
      y_pred <- preds[, 1, i]
      ss_res <- sum((y_model - y_pred)^2, na.rm = TRUE)
      ss_tot <- sum((y_model - mean(y_model, na.rm = TRUE))^2, na.rm = TRUE)
      if (ss_tot == 0) return(-Inf)
      1 - (ss_res / ss_tot)
    }), na.rm = TRUE)
  } else {
    max(sapply(1:nc, function(i) {
      pred_class <- classes[max.col(matrix(preds[, , i], nrow = nrow(X_sub), ncol = length(classes)), ties.method = "first")]
      1 - calcClassMetrics(y_raw, pred_class, classes)$ber
    }), na.rm = TRUE)
  }
}

perform_variable_selection <- function(X, X_unscaled, axis_vals, y_model, y_raw, ncomp, method, is_plsda,
                                       classes = NULL, cv_folds = 5, cv_method = "random",
                                       n_intervals = 20, sipls_comb = 2, vip_thresh = 1.0,
                                       uve_noise_ratio = 0.5, uve_cutoff_pct = 95,
                                       cars_iter = 30, spls_keepX = 50,
                                       nmr_ref_mode = "global_max", nmr_ref_shift = 1.34,
                                       nmr_ref_tol = 0.05, nmr_pct_thresh = 1.0,
                                       nmr_agg_mode = "mean", nmr_use_abs = TRUE,
                                       raw_X = NULL, prep_order = "before", methods_seq = NULL, input = NULL) {
  n_cols <- ncol(X); n_samples <- nrow(X)
  segs_full <- createCVFolds(y_raw, k = cv_folds, is_cls = is_plsda, cv_method = cv_method)
  min_train_n <- min(vapply(segs_full, function(f) n_samples - length(f), integer(1)))
  nc_full <- min(ncomp, n_cols, n_samples - 2L, min_train_n - 2L)
  
  # --- NMR / Spectral Signal vs. Non-Signal Region Filter (% of Reference Peak) ---
  if (method %in% c("nmr_signal", "nmr_nosignal")) {
    X_ref_mat <- if (!is.null(X_unscaled) && ncol(X_unscaled) == n_cols) X_unscaled else X
    if (isTRUE(nmr_use_abs)) X_ref_mat <- abs(X_ref_mat)
    
    sig_profile <- if (nmr_agg_mode == "median") {
      apply(X_ref_mat, 2, median, na.rm = TRUE)
    } else if (nmr_agg_mode == "max") {
      apply(X_ref_mat, 2, max, na.rm = TRUE)
    } else {
      colMeans(X_ref_mat, na.rm = TRUE)
    }
    sig_profile[!is.finite(sig_profile)] <- 0
    
    if (nmr_ref_mode == "specific_ppm" && length(axis_vals) == n_cols) {
      in_win <- which(abs(axis_vals - nmr_ref_shift) <= abs(nmr_ref_tol))
      if (length(in_win) == 0) in_win <- which.min(abs(axis_vals - nmr_ref_shift))
      ref_idx <- in_win[which.max(sig_profile[in_win])]
    } else {
      ref_idx <- which.max(sig_profile)
    }
    
    ref_peak_val <- sig_profile[ref_idx]
    if (!is.finite(ref_peak_val) || ref_peak_val <= 0) ref_peak_val <- max(abs(sig_profile), na.rm = TRUE) + 1e-12
    rel_pct <- (sig_profile / ref_peak_val) * 100
    
    sel_cols <- if (method == "nmr_signal") {
      which(rel_pct >= nmr_pct_thresh)
    } else {
      which(rel_pct < nmr_pct_thresh)
    }
    
    if (length(sel_cols) < 2) {
      ord <- order(rel_pct, decreasing = (method == "nmr_signal"))
      sel_cols <- ord[1:min(5, n_cols)]
    }
    
    best_m <- eval_pls_subset(X, sel_cols, y_model, y_raw, ncomp, is_plsda, classes, cv_folds, cv_method, raw_X, prep_order, methods_seq, input)
    return(list(
      cols         = sort(sel_cols),
      best_metric  = best_m,
      method       = method,
      diag_type    = "nmr_peak",
      stat_vec     = rel_pct,
      thresh_val   = nmr_pct_thresh,
      ref_idx      = ref_idx,
      ref_axis_val = if (length(axis_vals) == n_cols) axis_vals[ref_idx] else ref_idx,
      ref_peak_val = ref_peak_val
    ))
  }
  
  # --- Interval PLS Family (iPLS, fiPLS, biPLS, siPLS) ---
  if (method %in% c("ipls_single", "ipls_forward", "ipls_backward", "ipls_synergy")) {
    if (n_cols < n_intervals) return(list(cols = seq_len(n_cols), best_metric = NA, method = method, diag_type = "none"))
    breaks <- round(seq(1, n_cols + 1, length.out = n_intervals + 1))
    intervals <- lapply(1:n_intervals, function(i) breaks[i]:(breaks[i + 1] - 1))
    int_metrics <- sapply(intervals, function(cols) eval_pls_subset(X, cols, y_model, y_raw, ncomp, is_plsda, classes, cv_folds, cv_method, raw_X, prep_order, methods_seq, input))
    
    if (method == "ipls_single") {
      best_idx <- which.max(int_metrics)
      selected_intervals <- best_idx; selected_cols <- intervals[[best_idx]]; current_metric <- int_metrics[best_idx]
    } else if (method == "ipls_forward") {
      best_idx <- which.max(int_metrics)
      selected_intervals <- best_idx; selected_cols <- intervals[[best_idx]]; current_metric <- int_metrics[best_idx]
      avail_idx <- setdiff(1:n_intervals, best_idx); improved <- TRUE
      while (improved && length(avail_idx) > 0) {
        improved <- FALSE
        test_metrics <- sapply(avail_idx, function(idx) eval_pls_subset(X, c(selected_cols, intervals[[idx]]), y_model, y_raw, ncomp, is_plsda, classes, cv_folds, cv_method, raw_X, prep_order, methods_seq, input))
        best_step <- which.max(test_metrics)
        if (is.finite(test_metrics[best_step]) && test_metrics[best_step] > current_metric) {
          current_metric <- test_metrics[best_step]; chosen_int <- avail_idx[best_step]
          selected_intervals <- c(selected_intervals, chosen_int); selected_cols <- c(selected_cols, intervals[[chosen_int]])
          avail_idx <- setdiff(avail_idx, chosen_int); improved <- TRUE
        }
      }
    } else if (method == "ipls_backward") {
      active_ints <- 1:n_intervals
      current_metric <- eval_pls_subset(X, unlist(intervals[active_ints]), y_model, y_raw, ncomp, is_plsda, classes, cv_folds, cv_method, raw_X, prep_order, methods_seq, input)
      improved <- TRUE
      while (improved && length(active_ints) > 1) {
        improved <- FALSE
        test_metrics <- sapply(seq_along(active_ints), function(k) eval_pls_subset(X, unlist(intervals[active_ints[-k]]), y_model, y_raw, ncomp, is_plsda, classes, cv_folds, cv_method, raw_X, prep_order, methods_seq, input))
        best_drop <- which.max(test_metrics)
        if (is.finite(test_metrics[best_drop]) && test_metrics[best_drop] >= current_metric) {
          current_metric <- test_metrics[best_drop]; active_ints <- active_ints[-best_drop]; improved <- TRUE
        }
      }
      selected_intervals <- sort(active_ints); selected_cols <- unlist(intervals[selected_intervals])
    } else if (method == "ipls_synergy") {
      k_comb <- min(as.integer(sipls_comb), n_intervals)
      comb_mat <- combn(n_intervals, k_comb)
      if (ncol(comb_mat) > 250) comb_mat <- combn(sort(order(int_metrics, decreasing = TRUE)[1:min(n_intervals, 15)]), min(k_comb, 15))
      comb_metrics <- apply(comb_mat, 2, function(idxs) eval_pls_subset(X, unlist(intervals[idxs]), y_model, y_raw, ncomp, is_plsda, classes, cv_folds, cv_method, raw_X, prep_order, methods_seq, input))
      best_c <- which.max(comb_metrics)
      selected_intervals <- sort(comb_mat[, best_c]); selected_cols <- unlist(intervals[selected_intervals]); current_metric <- comb_metrics[best_c]
    }
    return(list(cols = sort(unique(selected_cols)), best_metric = current_metric, method = method, diag_type = "intervals", interval_metrics = int_metrics, selected_intervals = sort(selected_intervals)))
  }
  
  # --- VIP Cutoff ---
  if (method == "vip") {
    fit_full <- pls::plsr(y_model ~ X, ncomp = nc_full, validation = "CV", segments = segs_full, center = FALSE, method = "kernelpls")
    opt_lv <- if (!is_plsda) {
      which.min(sapply(1:nc_full, function(i) sqrt(mean((y_model - fit_full$validation$pred[, 1, i])^2, na.rm = TRUE))))
    } else {
      which.min(sapply(1:nc_full, function(i) calcClassMetrics(y_raw, classes[max.col(matrix(fit_full$validation$pred[, , i], nrow = n_samples, ncol = length(classes)), ties.method = "first")], classes)$ber))
    }
    vip_scores <- computeVIP(fit_full, opt_lv)
    sel_cols <- which(vip_scores >= vip_thresh)
    if (length(sel_cols) < 2) sel_cols <- order(vip_scores, decreasing = TRUE)[1:min(10, n_cols)]
    return(list(cols = sort(sel_cols), best_metric = eval_pls_subset(X, sel_cols, y_model, y_raw, ncomp, is_plsda, classes, cv_folds, cv_method, raw_X, prep_order, methods_seq, input), method = method, diag_type = "vip", stat_vec = vip_scores, thresh_val = vip_thresh))
  }
  
  # --- UVE-PLS ---
  if (method == "uve") {
    n_noise <- max(20, min(500, round(n_cols * uve_noise_ratio)))
    X_aug <- cbind(X, matrix(rnorm(n_samples * n_noise, 0, 1e-6), n_samples, n_noise))
    fit_init <- pls::plsr(y_model ~ X, ncomp = nc_full, validation = "CV", segments = segs_full, center = FALSE, method = "kernelpls")
    opt_lv <- if (!is_plsda) {
      which.min(sapply(1:nc_full, function(i) sqrt(mean((y_model - fit_init$validation$pred[, 1, i])^2, na.rm = TRUE))))
    } else {
      which.min(sapply(1:nc_full, function(i) calcClassMetrics(y_raw, classes[max.col(matrix(fit_init$validation$pred[, , i], nrow = n_samples, ncol = length(classes)), ties.method = "first")], classes)$ber))
    }
    
    folds <- segs_full
    B_jk <- matrix(0, nrow = length(folds), ncol = ncol(X_aug))
    for (f in seq_along(folds)) {
      tr_idx <- setdiff(seq_len(n_samples), folds[[f]])
      nc_use <- min(opt_lv, length(tr_idx) - 2L, ncol(X_aug))
      y_tr_sub <- if (is.matrix(y_model)) y_model[tr_idx, , drop = FALSE] else y_model[tr_idx]
      X_tr_sub <- X_aug[tr_idx, , drop = FALSE]
      cf <- drop(coef(pls::plsr(y_tr_sub ~ X_tr_sub, ncomp = nc_use, validation = "none", center = FALSE, method = "kernelpls"), ncomp = nc_use, intercept = FALSE))
      B_jk[f, ] <- if (is.matrix(cf)) rowMeans(abs(cf)) else cf
    }
    b_sd <- apply(B_jk, 2, sd, na.rm = TRUE); b_sd[b_sd == 0 | !is.finite(b_sd)] <- 1e-12
    reliability <- abs(colMeans(B_jk, na.rm = TRUE) / b_sd)
    cutoff <- as.numeric(quantile(reliability[(n_cols + 1):ncol(X_aug)], probs = min(0.999, max(0.5, uve_cutoff_pct / 100)), na.rm = TRUE))
    sel_cols <- which(reliability[1:n_cols] >= cutoff)
    if (length(sel_cols) < 2) sel_cols <- order(reliability[1:n_cols], decreasing = TRUE)[1:min(15, n_cols)]
    return(list(cols = sort(sel_cols), best_metric = eval_pls_subset(X, sel_cols, y_model, y_raw, ncomp, is_plsda, classes, cv_folds, cv_method, raw_X, prep_order, methods_seq, input), method = method, diag_type = "uve", stat_vec = reliability[1:n_cols], thresh_val = cutoff))
  }
  
  # --- CARS-PLS ---
  if (method == "cars") {
    N_iter <- max(10, as.integer(cars_iter))
    a_edf <- (n_cols / 2)^(1 / (N_iter - 1)); k_edf <- log(n_cols / 2) / (N_iter - 1)
    active_vars <- seq_len(n_cols); subsets_list <- vector("list", N_iter); metrics_vec <- numeric(N_iter)
    
    for (iter in seq_len(N_iter)) {
      k_keep <- max(2, round(n_cols * (a_edf * exp(-k_edf * iter))))
      mc_idx <- sample(seq_len(n_samples), size = max(5, floor(0.8 * n_samples)), replace = FALSE)
      X_mc <- X[mc_idx, active_vars, drop = FALSE]
      y_mc <- if (is.matrix(y_model)) y_model[mc_idx, , drop = FALSE] else y_model[mc_idx]
      nc_mc <- min(ncomp, ncol(X_mc), nrow(X_mc) - 2L)
      
      fit_mc <- tryCatch(pls::plsr(y_mc ~ X_mc, ncomp = max(1, nc_mc), validation = "none", center = FALSE, method = "kernelpls"), error = function(e) NULL)
      if (!is.null(fit_mc)) {
        cf <- drop(coef(fit_mc, ncomp = max(1, nc_mc), intercept = FALSE))
        w_abs <- if (is.matrix(cf)) rowMeans(abs(cf)) else abs(cf)
        w_abs[!is.finite(w_abs)] <- 0; if (sum(w_abs) == 0) w_abs <- rep(1, length(active_vars))
        if (length(active_vars) > k_keep) {
          n_det <- max(1, round(k_keep * 0.5)); det_idx <- order(w_abs, decreasing = TRUE)[1:n_det]
          rem_pool <- setdiff(seq_along(active_vars), det_idx)
          if (length(rem_pool) > 0 && (k_keep - n_det) > 0) {
            w_rem <- w_abs[rem_pool]
            w_sum <- sum(w_rem)
            prob_vec <- if (is.finite(w_sum) && w_sum > 0) w_rem / w_sum else rep(1 / length(rem_pool), length(rem_pool))
            sampled_rem <- sample(rem_pool, size = min(length(rem_pool), k_keep - n_det), prob = prob_vec)
            active_vars <- sort(active_vars[c(det_idx, sampled_rem)])
          } else {
            active_vars <- sort(active_vars[det_idx])
          }
        }
      }
      subsets_list[[iter]] <- active_vars
      metrics_vec[iter] <- eval_pls_subset(X, active_vars, y_model, y_raw, ncomp, is_plsda, classes, cv_folds, cv_method, raw_X, prep_order, methods_seq, input)
    }
    best_iter <- which.max(metrics_vec)
    return(list(cols = sort(subsets_list[[best_iter]]), best_metric = metrics_vec[best_iter], method = method, diag_type = "cars", cars_metrics = metrics_vec, best_iter = best_iter))
  }
  
  # --- sPLS ---
  if (method == "spls") {
    keep_k <- min(max(2, as.integer(spls_keepX)), n_cols)
    fit_full <- pls::plsr(y_model ~ X, ncomp = nc_full, validation = "CV", segments = segs_full, center = FALSE, method = "kernelpls")
    opt_lv <- if (!is_plsda) {
      which.min(sapply(1:nc_full, function(i) sqrt(mean((y_model - fit_full$validation$pred[, 1, i])^2, na.rm = TRUE))))
    } else {
      which.min(sapply(1:nc_full, function(i) calcClassMetrics(y_raw, classes[max.col(matrix(fit_full$validation$pred[, , i], nrow = n_samples, ncol = length(classes)), ties.method = "first")], classes)$ber))
    }
    
    W <- fit_full$loading.weights[, 1:opt_lv, drop = FALSE]
    W_sparse <- matrix(0, nrow = nrow(W), ncol = ncol(W))
    for (h in seq_len(opt_lv)) {
      w_h <- W[, h]; abs_w <- abs(w_h)
      W_sparse[, h] <- if (keep_k < n_cols) sign(w_h) * pmax(0, abs_w - sort(abs_w, decreasing = TRUE)[keep_k]) else w_h
    }
    importance_l1 <- rowSums(abs(W_sparse))
    sel_cols <- if (sum(importance_l1 > 0) > keep_k) order(importance_l1, decreasing = TRUE)[1:keep_k] else if (sum(importance_l1 > 0) < 2) order(rowSums(abs(W)), decreasing = TRUE)[1:keep_k] else which(importance_l1 > 0)
    return(list(cols = sort(sel_cols), best_metric = eval_pls_subset(X, sel_cols, y_model, y_raw, ncomp, is_plsda, classes, cv_folds, cv_method, raw_X, prep_order, methods_seq, input), method = method, diag_type = "spls", stat_vec = rowSums(abs(W)), thresh_val = sort(rowSums(abs(W)), decreasing = TRUE)[min(n_cols, keep_k)]))
  }
  
  list(cols = seq_len(n_cols), best_metric = NA, method = "none", diag_type = "none")
}

# ============================================================
# AUDITABLE STEP-BY-STEP R SCRIPT GENERATOR
# ============================================================

generateAuditableRScript <- function(input, res, dataset_filename) {
  prep_labels <- c(
    names(prep_choices)[match(input$prep1, prep_choices)],
    names(prep_choices)[match(input$prep2, prep_choices)],
    names(prep_choices)[match(input$prep3, prep_choices)],
    names(prep_choices)[match(input$prep4, prep_choices)]
  )
  methods_vec <- c(input$prep1, input$prep2, input$prep3, input$prep4)
  
  header_block <- paste0(
    "# ============================================================================\n",
    "# AUDITABLE & REPRODUCIBLE CHEMOMETRICS WORKFLOW (GENERATED BY SHINY APP)\n",
    "# Generated on: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n",
    "# Dataset File: ", dataset_filename, "\n",
    "# Task Mode:    ", input$modelType, " | Validation: ", input$evalMode, "\n",
    "# Prep Timing:  ", ifelse(input$prepOrder == "after", "AFTER Splitting (Leak-Free)", "BEFORE Splitting (Global)"), "\n",
    "# Random Seed:  ", input$seedVal, "\n",
    "# ============================================================================\n\n",
    "# ----------------------------------------------------------------------------\n",
    "# STEP 0: LOAD REQUIRED PACKAGES & SET SEED\n",
    "# ----------------------------------------------------------------------------\n",
    "library(pls)\n",
    "library(prospectr)\n",
    "library(data.table)\n",
    "library(readxl)\n",
    "library(Matrix)\n",
    "library(ggplot2)\n\n",
    "set.seed(", as.integer(input$seedVal), ")\n\n"
  )
  
  var_sel_code <- if (input$varSelMode == "spectral") {
    paste0(
      "# Select spectral predictors within detected numeric axis [", input$axisMin, ", ", input$axisMax, "]\n",
      "header_nums <- safe_numeric(names(df))\n",
      "x_cols <- names(df)[!is.na(header_nums) & header_nums >= ", min(input$axisMin, input$axisMax),
      " & header_nums <= ", max(input$axisMin, input$axisMax), "]\n"
    )
  } else if (input$varSelMode == "range") {
    paste0(
      "# Select spectral predictors by explicit column range\n",
      "idx_start <- match(\"", input$startCol, "\", names(df))\n",
      "idx_end   <- match(\"", input$endCol, "\", names(df))\n",
      "x_cols    <- names(df)[min(idx_start, idx_end):max(idx_start, idx_end)]\n"
    )
  } else {
    "# Select all numeric spectral predictor columns\nx_cols <- names(df)[vapply(df, is.numeric, logical(1))]\n"
  }
  
  exclude_cols <- if (input$evalMode == "split") {
    paste0("c(\"", input$dep, "\", \"", input$splitCol, "\")")
  } else {
    paste0("\"", input$dep, "\"")
  }
  
  step1_block <- paste0(
    "# ----------------------------------------------------------------------------\n",
    "# STEP 1: IMPORT DATASET & DEFINE PREDICTORS (X) AND RESPONSE (Y)\n",
    "# ----------------------------------------------------------------------------\n",
    "safe_numeric <- function(x) {\n",
    "  x <- gsub(\"^['\\\"]+|['\\\"]+$\", \"\", trimws(as.character(x)))\n",
    "  x <- sub(\"[[:space:]]*(cm-1|cm\\\\^-1|nm|um|ppm)$\", \"\", gsub(\",\", \".\", x, fixed = TRUE), ignore.case = TRUE)\n",
    "  suppressWarnings(as.numeric(x))\n",
    "}\n\n",
    "file_path <- \"", dataset_filename, "\"\n",
    "if (grepl(\"\\\\.xlsx$\", file_path, ignore.case = TRUE)) {\n",
    "  df <- as.data.frame(readxl::read_excel(file_path, .name_repair = \"minimal\"))\n",
    "} else {\n",
    "  df <- data.table::fread(file_path, header = TRUE, data.table = FALSE, check.names = FALSE)\n",
    "}\n",
    "names(df) <- make.unique(gsub(\"^['\\\"]+|['\\\"]+$\", \"\", trimws(names(df))), sep = \"_\")\n\n",
    "dep_col <- \"", input$dep, "\"\n",
    var_sel_code,
    "x_cols <- setdiff(x_cols, ", exclude_cols, ")\n",
    "x_cols <- x_cols[vapply(df[, x_cols, drop = FALSE], is.numeric, logical(1))]\n\n",
    "# Remove rows with missing response or missing spectral values\n",
    "y_chr_chk <- trimws(as.character(df[[dep_col]]))\n",
    "keep_rows <- !is.na(df[[dep_col]]) & y_chr_chk != \"\" & y_chr_chk != \"NA\" & y_chr_chk != \"N/A\" & complete.cases(df[, x_cols, drop = FALSE])\n",
    "df <- df[keep_rows, , drop = FALSE]\n\n",
    "X_raw <- as.matrix(df[, x_cols, drop = FALSE])\n",
    "storage.mode(X_raw) <- \"double\"\n",
    if (input$modelType == "PLSDA") {
      "y_raw <- trimws(as.character(df[[dep_col]]))\n\n"
    } else {
      "y_raw <- safe_numeric(df[[dep_col]])\n\n"
    }
  )
  
  build_step_fn <- function(step_num, m) {
    header_s <- paste0("# --- Preprocessing Step ", step_num, ": ", prep_labels[step_num], " ---\n")
    if (m == "none") {
      return(paste0(header_s, "prep_step_", step_num, " <- function(X, params = list()) list(X = X, params = params)\n\n"))
    }
    if (m == "als") {
      return(paste0(
        header_s,
        "prep_step_", step_num, " <- function(X, params = list()) {\n",
        "  lam <- 10^(", as.numeric(input$alsLambda), ")\n",
        "  p_asym <- ", as.numeric(input$alsP), "\n",
        "  X_new <- t(apply(X, 1, function(y_spec) {\n",
        "    L <- length(y_spec)\n",
        "    D <- Matrix::bandSparse(n = L - 2, m = L, k = c(0, 1, 2),\n",
        "                            diagonals = list(rep(1, L - 2), rep(-2, L - 2), rep(1, L - 2)))\n",
        "    DtD <- lam * Matrix::crossprod(D)\n",
        "    w <- rep(1, L)\n",
        "    for (iter in 1:10) {\n",
        "      z <- as.numeric(Matrix::solve(Matrix::Diagonal(x = w) + DtD, w * y_spec))\n",
        "      w <- p_asym * (y_spec > z) + (1 - p_asym) * (y_spec < z)\n",
        "    }\n",
        "    y_spec - z\n",
        "  }))\n",
        "  colnames(X_new) <- colnames(X)\n",
        "  list(X = X_new, params = params)\n",
        "}\n\n"
      ))
    }
    if (m == "snv") {
      return(paste0(
        header_s,
        "prep_step_", step_num, " <- function(X, params = list()) {\n",
        "  list(X = prospectr::standardNormalVariate(X), params = params)\n",
        "}\n\n"
      ))
    }
    if (m == "msc") {
      return(paste0(
        header_s,
        "prep_step_", step_num, " <- function(X, params = list()) {\n",
        "  ref <- if (!is.null(params$msc_ref)) params$msc_ref else colMeans(X, na.rm = TRUE)\n",
        "  X_new <- as.matrix(prospectr::msc(X, ref_spectrum = ref))\n",
        "  params$msc_ref <- ref\n",
        "  list(X = X_new, params = params)\n",
        "}\n\n"
      ))
    }
    if (m == "sg") {
      return(paste0(
        header_s,
        "prep_step_", step_num, " <- function(X, params = list()) {\n",
        "  X_new <- prospectr::savitzkyGolay(X, m = ", as.integer(input$sgM), ", p = ", as.integer(input$sgP), ", w = ", as.integer(input$sgW), ")\n",
        "  list(X = X_new, params = params)\n",
        "}\n\n"
      ))
    }
    if (m == "pqn") {
      return(paste0(
        header_s,
        "prep_step_", step_num, " <- function(X, params = list()) {\n",
        "  ref <- if (!is.null(params$pqn_ref)) params$pqn_ref else apply(X, 2, median, na.rm = TRUE)\n",
        "  ref[!is.finite(ref) | ref == 0] <- 1e-10\n",
        "  quotients <- apply(sweep(X, 2, ref, \"/\"), 1, median, na.rm = TRUE)\n",
        "  quotients[!is.finite(quotients) | quotients == 0] <- 1\n",
        "  params$pqn_ref <- ref\n",
        "  list(X = sweep(X, 1, quotients, \"/\"), params = params)\n",
        "}\n\n"
      ))
    }
    if (m == "tan") {
      return(paste0(
        header_s,
        "prep_step_", step_num, " <- function(X, params = list()) {\n",
        "  rs <- rowSums(abs(X), na.rm = TRUE); rs[rs == 0] <- 1\n",
        "  list(X = sweep(X, 1, rs, \"/\"), params = params)\n",
        "}\n\n"
      ))
    }
    if (m == "mc") {
      return(paste0(
        header_s,
        "prep_step_", step_num, " <- function(X, params = list()) {\n",
        "  cm <- if (!is.null(params$col_means)) params$col_means else colMeans(X, na.rm = TRUE)\n",
        "  params$col_means <- cm\n",
        "  list(X = sweep(X, 2, cm, \"-\"), params = params)\n",
        "}\n\n"
      ))
    }
    if (m == "auto") {
      return(paste0(
        header_s,
        "prep_step_", step_num, " <- function(X, params = list()) {\n",
        "  cm <- if (!is.null(params$col_means)) params$col_means else colMeans(X, na.rm = TRUE)\n",
        "  Xc <- sweep(X, 2, cm, \"-\")\n",
        "  cs <- if (!is.null(params$col_sds)) params$col_sds else apply(Xc, 2, sd, na.rm = TRUE)\n",
        "  cs[!is.finite(cs) | cs == 0] <- 1\n",
        "  params$col_means <- cm; params$col_sds <- cs\n",
        "  list(X = sweep(Xc, 2, cs, \"/\"), params = params)\n",
        "}\n\n"
      ))
    }
    if (m == "pareto") {
      return(paste0(
        header_s,
        "prep_step_", step_num, " <- function(X, params = list()) {\n",
        "  cm <- if (!is.null(params$col_means)) params$col_means else colMeans(X, na.rm = TRUE)\n",
        "  Xc <- sweep(X, 2, cm, \"-\")\n",
        "  cs <- if (!is.null(params$col_sds)) params$col_sds else apply(Xc, 2, sd, na.rm = TRUE)\n",
        "  cs[!is.finite(cs) | cs == 0] <- 1\n",
        "  params$col_means <- cm; params$col_sds <- cs\n",
        "  list(X = sweep(Xc, 2, sqrt(cs), \"/\"), params = params)\n",
        "}\n\n"
      ))
    }
    paste0(
      header_s,
      "prep_step_", step_num, " <- function(X, params = list()) {\n",
      "  wav <- safe_numeric(colnames(X)); if (any(is.na(wav))) wav <- seq_len(ncol(X))\n",
      "  method <- \"", m, "\"\n",
      "  if (method == \"detrend\") return(list(X = prospectr::detrend(X, wav), params = params))\n",
      "  if (method == \"cr\") return(list(X = prospectr::continuumRemoval(X, wav, type = \"A\"), params = params))\n",
      "  if (method == \"movav\") return(list(X = prospectr::movav(X, w = ", as.integer(input$movavW), "), params = params))\n",
      "  if (method == \"gapDer\") return(list(X = prospectr::gapDer(X, m = ", as.integer(input$gapM), ", w = ", as.integer(input$gapW), ", s = ", as.integer(input$gapS), "), params = params))\n",
      "  if (method == \"binning\") return(list(X = prospectr::binning(X, bins = max(2L, floor(ncol(X) / ", as.integer(input$binSize), "))), params = params))\n",
      "  if (method == \"blockNorm\") return(list(X = prospectr::blockNorm(X, targetnorm = 1)$Xscaled, params = params))\n",
      "  if (method == \"med_norm\") { rm <- apply(abs(X), 1, median, na.rm = TRUE); rm[rm == 0] <- 1; return(list(X = sweep(X, 1, rm, \"/\"), params = params)) }\n",
      "  if (method == \"sqrt_trans\") return(list(X = sign(X) * sqrt(abs(X)), params = params))\n",
      "  if (method == \"cubert_trans\") return(list(X = sign(X) * (abs(X)^(1/3)), params = params))\n",
      "  if (method == \"ptw_asysm\") return(list(X = t(apply(X, 1, function(y) y - ptw::asysm(y, lambda = 10^(", as.numeric(input$alsLambda), "), p = ", as.numeric(input$alsP), "))), params = params))\n",
      "  if (method == \"bl_modpolyfit\") return(list(X = baseline::getCorrected(baseline::baseline(X, method = \"modpolyfit\", degree = ", as.integer(input$polyDeg), ")), params = params))\n",
      "  if (method == \"bl_rollingball\") return(list(X = baseline::getCorrected(baseline::baseline(X, method = \"rollingBall\", wm = ", as.integer(input$rbWm), ", ws = ", as.integer(input$rbWs), ")), params = params))\n",
      "  if (method == \"ptw_whit2\") return(list(X = t(apply(X, 1, function(y) ptw::whit2(y, lambda = 10^(", as.numeric(input$whitLambda), ")))), params = params))\n",
      "  if (method %in% c(\"vast\", \"range_scale\")) {\n",
      "    cm <- if (!is.null(params$col_means)) params$col_means else colMeans(X, na.rm = TRUE)\n",
      "    Xc <- sweep(X, 2, cm, \"-\")\n",
      "    cs <- if (!is.null(params$col_sds)) params$col_sds else apply(Xc, 2, sd, na.rm = TRUE); cs[cs == 0] <- 1\n",
      "    rng <- if (!is.null(params$col_ranges)) params$col_ranges else apply(X, 2, function(z) diff(range(z, na.rm = TRUE))); rng[rng == 0] <- 1\n",
      "    params$col_means <- cm; params$col_sds <- cs; params$col_ranges <- rng\n",
      "    if (method == \"vast\") return(list(X = sweep(sweep(Xc, 2, cs, \"/\"), 2, abs(cm)/cs, \"*\"), params = params))\n",
      "    return(list(X = sweep(Xc, 2, rng, \"/\"), params = params))\n",
      "  }\n",
      "  list(X = X, params = params)\n",
      "}\n\n"
    )
  }
  
  step2_block <- paste0(
    "# ----------------------------------------------------------------------------\n",
    "# STEP 2: EXPLICIT PREPROCESSING FUNCTIONS (4-STEP PIPELINE)\n",
    "# ----------------------------------------------------------------------------\n",
    build_step_fn(1, methods_vec[1]),
    build_step_fn(2, methods_vec[2]),
    build_step_fn(3, methods_vec[3]),
    build_step_fn(4, methods_vec[4]),
    "run_preprocessing_pipeline <- function(X_in, fitted_params = NULL) {\n",
    "  p1 <- prep_step_1(X_in, if (!is.null(fitted_params$s1)) fitted_params$s1 else list())\n",
    "  p2 <- prep_step_2(p1$X, if (!is.null(fitted_params$s2)) fitted_params$s2 else list())\n",
    "  p3 <- prep_step_3(p2$X, if (!is.null(fitted_params$s3)) fitted_params$s3 else list())\n",
    "  p4 <- prep_step_4(p3$X, if (!is.null(fitted_params$s4)) fitted_params$s4 else list())\n",
    "  list(X = p4$X, params = list(s1 = p1$params, s2 = p2$params, s3 = p3$params, s4 = p4$params))\n",
    "}\n\n"
  )
  
  split_logic <- if (input$evalMode == "split") {
    paste0(
      "sp_vec    <- trimws(as.character(df[[\"", input$splitCol, "\"]]))\n",
      "cal_idx   <- which(sp_vec == \"", trimws(input$calLabel), "\")\n",
      "train_idx <- which(sp_vec == \"", trimws(input$trainLabel), "\")\n",
      "val_idx   <- which(sp_vec == \"", trimws(input$valLabel), "\")\n"
    )
  } else if (input$evalMode == "systematic") {
    paste0(
      "ord_idx <- ", ifelse(input$modelType == "PLSR", "order(y_raw)", "order(as.character(y_raw))"), "\n",
      "step_by <- max(2, round(1 / (1 - (", as.numeric(input$sysSplit), " / 100))))\n",
      "val_idx <- sort(ord_idx[seq(1, length(ord_idx), by = step_by)])\n",
      "cal_idx <- sort(setdiff(ord_idx, val_idx))\n"
    )
  } else if (input$evalMode == "ks") {
    if (input$modelType == "PLSDA" && isTRUE(input$ksStratified)) {
      paste0(
        "# Class-Balanced (Stratified) Kennard-Stone Split (", input$ksMetric, ", Cal % = ", input$ksSplit, "%)\n",
        "ks_input <- ", ifelse(input$prepOrder == "before", "X_all_proc", "X_raw"), "\n",
        "cal_idx <- integer(0); val_idx <- integer(0)\n",
        "for (cls in sort(unique(y_raw))) {\n",
        "  cls_rows <- which(y_raw == cls)\n",
        "  k_cls <- min(max(2, round(length(cls_rows) * (", as.numeric(input$ksSplit), " / 100))), length(cls_rows) - 1)\n",
        "  ks_cls <- prospectr::kenStone(ks_input[cls_rows, , drop = FALSE], k = k_cls, metric = \"", input$ksMetric, "\")\n",
        "  cal_idx <- c(cal_idx, cls_rows[ks_cls$model])\n",
        "  val_idx <- c(val_idx, cls_rows[ks_cls$test])\n",
        "}\n",
        "cal_idx <- sort(cal_idx); val_idx <- sort(val_idx)\n"
      )
    } else {
      paste0(
        "# Kennard-Stone Split (", input$ksMetric, ", Cal % = ", input$ksSplit, "%)\n",
        "ks_input <- ", ifelse(input$prepOrder == "before", "X_all_proc", "X_raw"), "\n",
        "ks_out   <- prospectr::kenStone(ks_input, k = min(max(5, round((", as.numeric(input$ksSplit), "/100) * nrow(ks_input))), nrow(ks_input) - 1), metric = \"", input$ksMetric, "\")\n",
        "cal_idx  <- sort(ks_out$model)\n",
        "val_idx  <- sort(ks_out$test)\n"
      )
    }
  } else {
    "# Cross-Validation Mode: All samples belong to calibration pool\ncal_idx <- seq_len(nrow(X_raw))\n"
  }
  
  prep_timing_code <- if (input$prepOrder == "before") {
    paste0(
      "# MODE: PREPROCESSING BEFORE SPLITTING (Global preprocessing on full dataset)\n",
      "prep_global <- run_preprocessing_pipeline(X_raw, fitted_params = NULL)\n",
      "X_all_proc  <- prep_global$X\n\n",
      split_logic, "\n",
      "X_cal <- X_all_proc[cal_idx, , drop = FALSE]\n",
      "y_cal <- y_raw[cal_idx]\n",
      if (input$evalMode == "split") "X_train <- X_all_proc[train_idx, , drop = FALSE]; y_train <- y_raw[train_idx]\n" else "",
      if (input$evalMode != "cv") "X_val   <- X_all_proc[val_idx, , drop = FALSE];   y_val   <- y_raw[val_idx]\n" else ""
    )
  } else {
    paste0(
      "# MODE: PREPROCESSING AFTER SPLITTING (Fit parameters on Calibration ONLY; project onto Val)\n",
      split_logic, "\n",
      "prep_cal <- run_preprocessing_pipeline(X_raw[cal_idx, , drop = FALSE], fitted_params = NULL)\n",
      "X_cal    <- prep_cal$X\n",
      "y_cal    <- y_raw[cal_idx]\n",
      if (input$evalMode == "split") "X_train  <- run_preprocessing_pipeline(X_raw[train_idx, , drop = FALSE], fitted_params = prep_cal$params)$X; y_train <- y_raw[train_idx]\n" else "",
      if (input$evalMode != "cv") "X_val    <- run_preprocessing_pipeline(X_raw[val_idx, , drop = FALSE], fitted_params = prep_cal$params)$X;   y_val   <- y_raw[val_idx]\n" else ""
    )
  }
  
  step3_block <- paste0(
    "# ----------------------------------------------------------------------------\n",
    "# STEP 3: DATA SPLITTING & PREPROCESSING EXECUTION\n",
    "# ----------------------------------------------------------------------------\n",
    prep_timing_code, "\n"
  )
  
  step4_block <- if (input$varSelAlgo == "none") {
    paste0(
      "# ----------------------------------------------------------------------------\n",
      "# STEP 4: VARIABLE SELECTION (Disabled - Using Full Selected Region)\n",
      "# ----------------------------------------------------------------------------\n",
      "sel_cols <- seq_len(ncol(X_cal))\n\n"
    )
  } else {
    paste0(
      "# ----------------------------------------------------------------------------\n",
      "# STEP 4: VARIABLE SELECTION (", toupper(input$varSelAlgo), ")\n",
      "# ----------------------------------------------------------------------------\n",
      "# Selected variable indices from calibration set (", length(res$ipls_sel), " / ", length(res$original_x_cols), " variables retained)\n",
      "sel_cols <- c(", paste(res$ipls_sel, collapse = ", "), ")\n",
      "X_cal <- X_cal[, sel_cols, drop = FALSE]\n",
      if (input$evalMode == "split") "X_train <- X_train[, sel_cols, drop = FALSE]\n" else "",
      if (input$evalMode != "cv") "X_val <- X_val[, sel_cols, drop = FALSE]\n\n" else "\n"
    )
  }
  
  lv_use <- if (!is.null(input$selectedLV) && input$selectedLV > 0 && input$selectedLV <= res$ncomp) input$selectedLV else res$opt_lv
  
  step5_block <- paste0(
    "# ----------------------------------------------------------------------------\n",
    "# STEP 5: PLS MODEL FITTING & LATENT VARIABLE SELECTION\n",
    "# ----------------------------------------------------------------------------\n",
    if (input$modelType == "PLSDA") {
      paste0(
        "classes     <- sort(unique(y_cal))\n",
        "y_cal_model <- model.matrix(~ factor(y_cal, levels = classes) - 1)\n",
        "colnames(y_cal_model) <- classes\n"
      )
    } else {
      "y_cal_model <- y_cal\n"
    },
    "ncomp_max <- ", res$ncomp, "\n",
    "opt_lv    <- ", lv_use, "\n\n",
    "pls_model <- pls::plsr(y_cal_model ~ X_cal, ncomp = ncomp_max, validation = \"CV\", segments = ", as.integer(input$cvFolds), ", center = FALSE, method = \"kernelpls\")\n",
    "summary(pls_model)\n\n"
  )
  
  eval_target_X <- if (input$evalMode == "cv") "pls_model$validation$pred" else "predict(pls_model, ncomp = 1:ncomp_max, newdata = X_val)"
  eval_target_y <- if (input$evalMode == "cv") "y_cal" else "y_val"
  
  step6_block <- if (input$modelType == "PLSR") {
    paste0(
      "# ----------------------------------------------------------------------------\n",
      "# STEP 6: PLS-R PREDICTIONS & ANALYTICAL FIGURES OF MERIT\n",
      "# ----------------------------------------------------------------------------\n",
      "preds_all <- ", eval_target_X, "\n",
      "y_eval    <- ", eval_target_y, "\n",
      "y_pred    <- preds_all[, 1, opt_lv]\n\n",
      "rmse <- sqrt(mean((y_eval - y_pred)^2))\n",
      "bias <- mean(y_pred - y_eval)\n",
      "sep  <- sd(y_eval - y_pred)\n",
      "r2   <- 1 - sum((y_eval - y_pred)^2) / sum((y_eval - mean(y_eval))^2)\n",
      "rpd  <- sd(y_eval) / rmse\n",
      "rpiq <- IQR(y_eval) / rmse\n\n",
      "cat(sprintf(\"PLS-R Results (LV = %d): RMSE = %.5f | R2 = %.5f | RPD = %.5f | RPIQ = %.5f | Bias = %.5f\\n\", opt_lv, rmse, r2, rpd, rpiq, bias))\n"
    )
  } else {
    pos_c <- if (!is.null(input$posClass) && input$posClass %in% res$classes) input$posClass else res$classes[1]
    paste0(
      "# ----------------------------------------------------------------------------\n",
      "# STEP 6: PLS-DA PREDICTIONS, THRESHOLDING, KAPPA & CONFUSION MATRIX\n",
      "# ----------------------------------------------------------------------------\n",
      "preds_all  <- ", eval_target_X, "\n",
      "y_eval     <- ", eval_target_y, "\n",
      "pos_class  <- \"", pos_c, "\"\n",
      "scores_mat <- matrix(preds_all[, , opt_lv, drop = FALSE], nrow = nrow(preds_all), ncol = length(classes))\n",
      "colnames(scores_mat) <- classes\n",
      "cutoff_val <- ", if (input$threshMode == "manual") as.numeric(input$manualThresh) else 0.5, " # Adjust or optimize via Youden's J on CV/Training ROC\n\n",
      "if (length(classes) == 2) {\n",
      "  other_cls <- setdiff(classes, pos_class)[1]\n",
      "  y_pred <- ifelse(scores_mat[, pos_class] >= cutoff_val, pos_class, other_cls)\n",
      "} else {\n",
      "  other_idx <- setdiff(seq_along(classes), match(pos_class, classes))\n",
      "  other_sub <- scores_mat[, other_idx, drop = FALSE]\n",
      "  best_other <- max.col(other_sub, ties.method = \"first\")\n",
      "  y_pred <- ifelse(scores_mat[, pos_class] >= cutoff_val & scores_mat[, pos_class] >= other_sub[cbind(seq_len(nrow(other_sub)), best_other)], pos_class, classes[other_idx[best_other]])\n",
      "}\n\n",
      "conf_mat <- table(Actual = factor(y_eval, levels = classes), Predicted = factor(y_pred, levels = classes))\n",
      "print(conf_mat)\n",
      "n_tot <- sum(conf_mat)\n",
      "acc   <- sum(diag(conf_mat)) / n_tot\n",
      "p_exp <- sum(as.numeric(rowSums(conf_mat)) * as.numeric(colSums(conf_mat))) / (n_tot^2)\n",
      "kappa <- (acc - p_exp) / (1 - p_exp)\n",
      "cat(sprintf(\"Overall Accuracy: %.4f | Cohen's Kappa: %.4f\\n\", acc, kappa))\n"
    )
  }
  
  paste0(header_block, step1_block, step2_block, step3_block, step4_block, step5_block, step6_block)
}

# ============================================================
# USER INTERFACE (MODERN SCIENTIFIC DESIGN)
# ============================================================

app_theme <- bs_theme(
  version = 5,
  bootswatch = "flatly",
  primary = "#1E3A5F",
  secondary = "#4A6B82",
  success = "#0D9488",
  info = "#0284C7",
  warning = "#D97706",
  danger = "#DC2626",
  base_font = font_google("Inter"),
  heading_font = font_google("Inter"),
  code_font = font_google("JetBrains Mono"),
  bg = "#F4F7FA",
  fg = "#1E293B"
)

custom_css <- tags$head(
  tags$style(HTML("
    body {
      background-color: #F4F7FA;
      color: #1E293B;
    }
    .app-hero-banner {
      background: linear-gradient(135deg, #1E3A5F 0%, #0F766E 100%);
      color: #FFFFFF;
      padding: 18px 26px;
      border-radius: 12px;
      margin-top: 12px;
      margin-bottom: 20px;
      box-shadow: 0 4px 16px rgba(15, 23, 42, 0.12);
      display: flex;
      align-items: center;
      justify-content: space-between;
      flex-wrap: wrap;
      gap: 12px;
    }
    .app-hero-title {
      font-size: 1.55rem;
      font-weight: 700;
      margin: 0;
      letter-spacing: -0.02em;
    }
    .app-hero-subtitle {
      font-size: 0.9rem;
      opacity: 0.9;
      margin: 4px 0 0 0;
    }
    .hero-badge {
      background: rgba(255, 255, 255, 0.16);
      border: 1px solid rgba(255, 255, 255, 0.28);
      padding: 6px 14px;
      border-radius: 999px;
      font-size: 0.82rem;
      font-weight: 600;
    }
    .well {
      background-color: #FFFFFF !important;
      border: 1px solid #E2E8F0 !important;
      border-radius: 12px !important;
      box-shadow: 0 2px 10px rgba(15, 23, 42, 0.04) !important;
      padding: 18px !important;
    }
    .sidebar-section-header {
      font-size: 0.96rem;
      font-weight: 700;
      color: #1E3A5F;
      background: #F1F5F9;
      padding: 8px 12px;
      border-left: 4px solid #0D9488;
      border-radius: 6px;
      margin-top: 10px;
      margin-bottom: 12px;
    }
    .nav-pills > li > a {
      background-color: #FFFFFF;
      color: #334155;
      border: 1px solid #E2E8F0;
      border-radius: 8px !important;
      margin-right: 6px;
      margin-bottom: 6px;
      font-weight: 600;
      font-size: 0.88rem;
      padding: 8px 14px;
      transition: all 0.18s ease;
    }
    .nav-pills > li > a:hover {
      background-color: #E2E8F0;
      color: #0F172A;
    }
    .nav-pills > li.active > a,
    .nav-pills > li.active > a:focus,
    .nav-pills > li.active > a:hover,
    .nav-pills .nav-link.active {
      background-color: #1E3A5F !important;
      color: #FFFFFF !important;
      border-color: #1E3A5F !important;
      box-shadow: 0 3px 8px rgba(30, 58, 95, 0.25);
    }
    .tab-content {
      background: #FFFFFF;
      border: 1px solid #E2E8F0;
      border-radius: 12px;
      padding: 22px;
      margin-top: 8px;
      box-shadow: 0 2px 12px rgba(15, 23, 42, 0.04);
    }
    .sci-card {
      background: #F8FAFC;
      border: 1px solid #E2E8F0;
      border-radius: 10px;
      padding: 16px 18px;
      margin-bottom: 16px;
    }
    .sci-card-leakfree {
      background: #F0FDFA;
      border: 1px solid #99F6E4;
      border-left: 5px solid #0D9488;
      border-radius: 10px;
      padding: 16px 18px;
      margin-bottom: 16px;
    }
    .sci-card-global {
      background: #FFFBEB;
      border: 1px solid #FDE68A;
      border-left: 5px solid #D97706;
      border-radius: 10px;
      padding: 16px 18px;
      margin-bottom: 16px;
    }
    .kpi-grid {
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(170px, 1fr));
      gap: 12px;
      margin-bottom: 18px;
    }
    .kpi-box {
      background: linear-gradient(180deg, #FFFFFF 0%, #F8FAFC 100%);
      border: 1px solid #E2E8F0;
      border-top: 3px solid #1E3A5F;
      border-radius: 8px;
      padding: 12px 14px;
    }
    .kpi-label {
      font-size: 0.75rem;
      text-transform: uppercase;
      letter-spacing: 0.04em;
      color: #64748B;
      font-weight: 700;
    }
    .kpi-value {
      font-size: 1.18rem;
      font-weight: 700;
      color: #0F172A;
      margin-top: 3px;
    }
    pre.shiny-text-output {
      background-color: #F8FAFC;
      border: 1px solid #CBD5E1;
      border-radius: 8px;
      padding: 14px;
      font-size: 0.87rem;
      color: #0F172A;
    }
    .btn-primary {
      background-color: #1E3A5F;
      border-color: #1E3A5F;
      border-radius: 8px;
    }
    .btn-primary:hover {
      background-color: #152A45;
      border-color: #152A45;
    }
    .btn-success {
      background-color: #0D9488;
      border-color: #0D9488;
      border-radius: 8px;
    }
    .btn-success:hover {
      background-color: #0F766E;
      border-color: #0F766E;
    }
  "))
)

ui <- fluidPage(
  theme = app_theme,
  custom_css,
  
  div(
    class = "app-hero-banner",
    div(
      tags$h1(class = "app-hero-title", icon("flask"), "Chemometrics Suite: Multivariate Spectroscopy & NMR Modeling"),
      tags$p(class = "app-hero-subtitle", "Auditable PCA, PLS-R, PLS-DA, Leak-Free Preprocessing Control, Variable Selection & Multi-Model Benchmarking")
    ),
    div(
      span(class = "hero-badge", icon("shield-alt"), " Reproducible Workflow Engine")
    )
  ),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      div(class = "sidebar-section-header", icon("database"), " 1. Dataset & Task Mode"),
      fileInput("masterFile", "Upload Dataset (CSV / TXT / XLSX)", accept = c(".csv", ".txt", ".tsv", ".xlsx")),
      radioButtons("modelType", "Supervised Analysis Mode:", choices = c("PLS-R (Regression)" = "PLSR", "PLS-DA (Classification)" = "PLSDA"), selected = "PLSDA", inline = TRUE),
      radioButtons("evalMode", "Validation Strategy:", choices = c("1. Provided Split Column" = "split", "2. Systematic Split" = "systematic", "3. Kennard-Stone" = "ks", "4. Cross-Validation (CV)" = "cv"), selected = "ks"),
      numericInput("seedVal", "Random Seed:", value = 2026, min = 1),
      
      conditionalPanel(
        condition = "input.evalMode == 'systematic'",
        sliderInput("sysSplit", "Calibration Set %:", min = 50, max = 95, value = 70)
      ),
      
      conditionalPanel(
        condition = "input.evalMode == 'ks'",
        checkboxInput("ksStratified", "Class-Balanced (Stratified) KS Split", value = TRUE),
        checkboxInput("ksSort", "Sort Selected Indices (Recommended)", value = TRUE),
        radioButtons("ksMetric", "KS Distance Metric:", choices = c("Euclidean" = "euclid", "Mahalanobis" = "mahal"), inline = TRUE),
        conditionalPanel(condition = "input.ksMetric == 'mahal'", numericInput("ksPC", "Mahalanobis PCs:", value = 2, min = 1, max = 20)),
        sliderInput("ksSplit", "Calibration Set %:", min = 50, max = 95, value = 70)
      ),
      
      conditionalPanel(
        condition = "input.evalMode == 'cv' || input.evalMode == 'ks' || input.evalMode == 'systematic'",
        selectInput(
          "cvMethod",
          "Cross-Validation Segment Type:",
          choices = c(
            "Venetian Blinds (Sorted by Y - PLS-R Standard)" = "venetian_y",
            "Venetian Blinds (Sample Index Order)" = "venetian_idx",
            "Stratified / Random K-Fold" = "random",
            "Contiguous Blocks" = "contiguous"
          ),
          selected = "random"
        ),
        numericInput("cvFolds", "Number of CV Folds / Segments (k):", value = 5, min = 2, max = 20)
      ),
      
      div(class = "sidebar-section-header", icon("filter"), " 2. Variable & Split Selection"),
      selectizeInput("dep", "Response Variable (Y):", choices = NULL),
      conditionalPanel(condition = "input.evalMode == 'split'", selectizeInput("splitCol", "Split Column:", choices = NULL), uiOutput("splitLabelsUI")),
      radioButtons("varSelMode", "Predictor (X) Selection Method:", choices = c("Spectral Range (Recommended)" = "spectral", "Column Range (Fallback)" = "range", "All Numeric" = "auto"), selected = "spectral"),
      conditionalPanel(condition = "input.varSelMode == 'spectral'", uiOutput("spectralRangeUI")),
      conditionalPanel(condition = "input.varSelMode == 'range'", selectizeInput("startCol", "First X Column:", choices = NULL), selectizeInput("endCol", "Last X Column:", choices = NULL)),
      checkboxInput("reverseXAxis", "Reverse Spectral X-Axis", value = FALSE),
      
      div(class = "sidebar-section-header", icon("magic"), " 3. Preprocessing & Timing"),
      radioButtons(
        "prepOrder",
        "Preprocessing Timing (All Modes):",
        choices = c(
          "After Splitting (Fit on Cal/Train Only - Leak-Free)" = "after",
          "Before Splitting (Global / Full Dataset)" = "before"
        ),
        selected = "after"
      ),
      tags$small(class = "text-muted d-block mb-2", icon("info-circle"), " See Tab 8 ('Preprocessing Guide') for full technical details."),
      selectInput("prep1", "Step 1:", choices = prep_choices, selected = "als"),
      selectInput("prep2", "Step 2:", choices = prep_choices, selected = "pqn"),
      selectInput("prep3", "Step 3:", choices = prep_choices, selected = "none"),
      selectInput("prep4", "Step 4:", choices = prep_choices, selected = "auto"),
      
      conditionalPanel(
        condition = "input.prep1 == 'als' || input.prep2 == 'als' || input.prep3 == 'als' || input.prep4 == 'als' || input.prep1 == 'ptw_asysm' || input.prep2 == 'ptw_asysm' || input.prep3 == 'ptw_asysm' || input.prep4 == 'ptw_asysm'",
        fluidRow(
          column(6, numericInput("alsLambda", "AsLS log10(λ):", value = 4, min = 1, max = 9, step = 0.5)),
          column(6, numericInput("alsP", "Asymmetry p:", value = 0.001, min = 0.0001, max = 0.1, step = 0.001))
        )
      ),
      
      conditionalPanel(
        condition = "input.prep1 == 'bl_modpolyfit' || input.prep2 == 'bl_modpolyfit' || input.prep3 == 'bl_modpolyfit' || input.prep4 == 'bl_modpolyfit'",
        numericInput("polyDeg", "ModPolyFit Polynomial Degree:", value = 4, min = 1, max = 10)
      ),
      
      conditionalPanel(
        condition = "input.prep1 == 'bl_rollingball' || input.prep2 == 'bl_rollingball' || input.prep3 == 'bl_rollingball' || input.prep4 == 'bl_rollingball'",
        fluidRow(
          column(6, numericInput("rbWm", "RollingBall wm:", value = 25, min = 3, step = 2)),
          column(6, numericInput("rbWs", "RollingBall ws:", value = 15, min = 3, step = 2))
        )
      ),
      
      conditionalPanel(
        condition = "input.prep1 == 'ptw_whit2' || input.prep2 == 'ptw_whit2' || input.prep3 == 'ptw_whit2' || input.prep4 == 'ptw_whit2'",
        numericInput("whitLambda", "Whittaker log10(λ):", value = 2, min = 0, max = 8, step = 0.5)
      ),
      
      conditionalPanel(
        condition = "input.prep1 == 'movav' || input.prep2 == 'movav' || input.prep3 == 'movav' || input.prep4 == 'movav'",
        numericInput("movavW", "Moving Average Window:", value = 5, min = 3, step = 2)
      ),
      
      conditionalPanel(
        condition = "input.prep1 == 'sg' || input.prep2 == 'sg' || input.prep3 == 'sg' || input.prep4 == 'sg'",
        fluidRow(column(4, selectInput("sgM", "Deriv:", choices = c("0"=0, "1"=1, "2"=2), selected=1)), column(4, numericInput("sgP", "Poly:", value=2, min=1, max=5)), column(4, numericInput("sgW", "Window:", value=15, min=3, step=2)))
      ),
      
      conditionalPanel(
        condition = "input.prep1 == 'gapDer' || input.prep2 == 'gapDer' || input.prep3 == 'gapDer' || input.prep4 == 'gapDer'",
        fluidRow(
          column(4, numericInput("gapM", "Gap Order:", value=1, min=1, max=4)),
          column(4, numericInput("gapW", "Gap Window:", value=11, min=1, step=2)),
          column(4, numericInput("gapS", "Gap Segm:", value=1, min=1))
        )
      ),
      
      conditionalPanel(
        condition = "input.prep1 == 'binning' || input.prep2 == 'binning' || input.prep3 == 'binning' || input.prep4 == 'binning'",
        numericInput("binSize", "Binning Size (vars/bin):", value = 4, min = 2)
      ),
      
      div(class = "sidebar-section-header", icon("compress-arrows-alt"), " 4. Variable Selection (Sparsity)"),
      selectInput(
        "varSelAlgo",
        "Variable Selection Method:",
        choices = c(
          "None (Full Selected Region)" = "none",
          "1H NMR / Peak Filter: Keep Signal Regions (>= X% of Peak)" = "nmr_signal",
          "1H NMR / Peak Filter: Keep Non-Signal Regions (< X% of Peak)" = "nmr_nosignal",
          "iPLS: Single Best Interval" = "ipls_single",
          "fiPLS: Forward iPLS" = "ipls_forward",
          "biPLS: Backward iPLS" = "ipls_backward",
          "siPLS: Synergy iPLS" = "ipls_synergy",
          "sPLS: Sparse PLS (L1)" = "spls",
          "VIP: Importance Cutoff" = "vip",
          "UVE-PLS: Uninformative Elim." = "uve",
          "CARS-PLS: Competitive Sampling" = "cars"
        ),
        selected = "none"
      ),
      
      conditionalPanel(
        condition = "input.varSelAlgo == 'nmr_signal' || input.varSelAlgo == 'nmr_nosignal'",
        radioButtons(
          "nmrRefMode",
          "Reference Peak Definition:",
          choices = c(
            "Global Maximum Peak (100%)" = "global_max",
            "Specific Peak Shift / Wavelength" = "specific_ppm"
          ),
          selected = "global_max"
        ),
        conditionalPanel(
          condition = "input.nmrRefMode == 'specific_ppm'",
          fluidRow(
            column(6, numericInput("nmrRefShift", "Peak Position:", value = 1.34, step = 0.01)),
            column(6, numericInput("nmrRefTol", "Window (±):", value = 0.05, min = 0.001, step = 0.01))
          )
        ),
        numericInput("nmrPctThresh", "Intensity Threshold (% of Ref Peak):", value = 1.0, min = 0.0001, max = 100, step = 0.25),
        selectInput("nmrAggMode", "Calibration Profile Metric:", choices = c("Mean Spectrum" = "mean", "Median Spectrum" = "median", "Max Envelope" = "max"), selected = "mean"),
        checkboxInput("nmrUseAbs", "Use Absolute Intensity |I|", value = TRUE)
      ),
      
      conditionalPanel(condition = "input.varSelAlgo == 'ipls_single' || input.varSelAlgo == 'ipls_forward' || input.varSelAlgo == 'ipls_backward' || input.varSelAlgo == 'ipls_synergy'", numericInput("ipls_intervals", "Spectral Intervals:", value = 20, min = 2, max = 100)),
      conditionalPanel(condition = "input.varSelAlgo == 'ipls_synergy'", selectInput("sipls_comb", "Synergy Tuple:", choices = c("2 Intervals"=2, "3 Intervals"=3), selected = 2)),
      conditionalPanel(condition = "input.varSelAlgo == 'spls'", numericInput("spls_keepX", "Max Variables (keepX):", value = 50, min = 2, max = 2000, step = 5)),
      conditionalPanel(condition = "input.varSelAlgo == 'vip'", numericInput("vip_thresh", "VIP Threshold:", value = 1.0, min = 0.1, max = 5.0, step = 0.1)),
      conditionalPanel(condition = "input.varSelAlgo == 'uve'", fluidRow(column(6, numericInput("uve_noise", "Noise Ratio:", value=0.5, min=0.1, max=1.0, step=0.1)), column(6, numericInput("uve_pct", "Noise Cutoff %:", value=95, min=50, max=99.9, step=1)))),
      conditionalPanel(condition = "input.varSelAlgo == 'cars'", numericInput("cars_iter", "MC Iterations:", value = 30, min = 10, max = 100, step = 5)),
      
      div(class = "sidebar-section-header", icon("cog"), " 5. Model & LV Settings"),
      numericInput("ncomp", "Max Latent Variables:", value = 10, min = 1, max = 50),
      uiOutput("manualLvUI"),
      conditionalPanel(
        condition = "input.modelType == 'PLSDA'",
        selectInput(
          "plsdaOptCriterion",
          "PLS-DA LV Optimization Criterion:",
          choices = c(
            "Maximize Target Class ROC-AUC"     = "roc_target",
            "Maximize Multiclass Macro ROC-AUC" = "roc_macro",
            "Minimize Dummy Y RMSECV / RMSE"    = "rmsecv",
            "Minimize Balanced Error Rate (BER)" = "ber"
          ),
          selected = "roc_target"
        ),
        uiOutput("plsdaTargetUI"),
        radioButtons(
          "threshMode",
          "Classification Cutoff Mode:",
          choices = c("Auto Best (Youden's J)" = "best", "Manual Threshold" = "manual"),
          selected = "best"
        ),
        conditionalPanel(condition = "input.threshMode == 'manual'", numericInput("manualThresh", "Manual Cutoff:", value = 0.5, step = 0.05))
      ),
      textInput("compModelName", "Comparison Label (Optional):", value = "", placeholder = "e.g., After-Split + AsLS+PQN+Auto"),
      checkboxInput("autoLogComp", "Auto-add run to Model Comparison", value = TRUE),
      actionButton("runBtn", "Run Pipeline", icon = icon("play"), class = "btn-primary btn-lg", style = "width: 100%; margin-top: 8px; font-weight: bold;"),
      downloadButton("downloadRScript", "Export Explicit R Script (.R)", class = "btn-success", style = "width: 100%; margin-top: 10px; font-weight: bold;")
    ),
    
    mainPanel(
      width = 9,
      tabsetPanel(
        type = "pills",
        tabPanel(
          title = tagList(icon("table"), "1. Data & Spectra"),
          br(),
          uiOutput("dataKpiCards"),
          h4("Pipeline & Dataset Summary"), verbatimTextOutput("dataSummary"),
          hr(), h4("Preprocessed Spectra Preview"), plotOutput("spectraPlot", height = "360px"),
          conditionalPanel(condition = "input.varSelAlgo != 'none'", hr(), h4("Variable Selection Diagnostics"), fluidRow(column(6, plotOutput("iplsPlot", height = "320px")), column(6, plotOutput("iplsMetricPlot", height = "320px"))), br(), downloadButton("downloadIpls", "Export Selected Variables (CSV)", class = "btn-success"))
        ),
        tabPanel(
          title = tagList(icon("project-diagram"), "2. PCA"),
          br(), fluidRow(column(3, selectizeInput("pcaColor", "Color:", choices=NULL)), column(3, selectizeInput("pcaShape", "Shape:", choices=NULL)), column(2, numericInput("pcX", "PC X:", value=1, min=1)), column(2, numericInput("pcY", "PC Y:", value=2, min=1)), column(2, checkboxInput("pcaEllipse", "Ellipses", value=TRUE))), plotOutput("pcaScoresPlot", height = "460px"), hr(), fluidRow(column(6, plotOutput("pcaScreePlot", height = "320px")), column(6, plotOutput("pcaLoadingsPlot", height = "320px")))
        ),
        tabPanel(
          title = tagList(icon("chart-line"), "3. LV Optimization"),
          br(),
          h4("Latent Variable Optimization"),
          plotOutput("lvOptPlot", height = "420px"),
          hr(),
          verbatimTextOutput("optLvInfo"),
          DTOutput("lvMetricsTable")
        ),
        tabPanel(
          title = tagList(icon("bullseye"), "4. Preds & ROC"),
          br(), fluidRow(column(6, plotOutput("predPlot", height="380px")), column(6, plotOutput("resOrRocPlot", height="380px"))), hr(), fluidRow(column(6, plotOutput("distOrBoxPlot", height="350px")), column(6, plotOutput("coefPlot", height="350px")))
        ),
        tabPanel(
          title = tagList(icon("exclamation-triangle"), "5. VIP & Outliers"),
          br(), fluidRow(column(6, plotOutput("vipPlot", height="380px")), column(6, plotOutput("outlierPlot", height="380px"))), hr(), fluidRow(column(3, numericInput("plsLvX", "Score LV X:", value=1)), column(3, numericInput("plsLvY", "Score LV Y:", value=2))), fluidRow(column(6, plotOutput("plsScoresPlot", height="380px")), column(6, plotOutput("plsLoadingsPlot", height="380px")))
        ),
        tabPanel(
          title = tagList(icon("list-alt"), "6. Metrics"),
          br(), verbatimTextOutput("perfMetricsText"), hr(), conditionalPanel(condition = "input.modelType == 'PLSDA'", h4("Confusion Matrix"), DTOutput("confMatTable"), br(), h4("Per-Class Metrics"), DTOutput("classMetricsTable"))
        ),
        tabPanel(
          title = tagList(icon("balance-scale"), "7. Model Comparison"),
          br(),
          fluidRow(
            column(3, actionButton("addCompBtn", "Add Current Model", icon = icon("plus-circle"), class = "btn-primary", style = "width: 100%;")),
            column(3, actionButton("deleteSelCompBtn", "Delete Selected Runs", icon = icon("minus-circle"), class = "btn-warning", style = "width: 100%;")),
            column(3, downloadButton("downloadCompCsv", "Export Table (CSV)", class = "btn-success", style = "width: 100%;")),
            column(3, actionButton("clearCompBtn", "Clear All History", icon = icon("trash"), class = "btn-danger", style = "width: 100%;"))
          ),
          tags$small(class = "text-muted d-block mt-2", icon("info-circle"), " Click the red 'Delete' button on any row to remove a single run, or select multiple rows in the table and click 'Delete Selected Runs'."),
          hr(),
          h4("Logged Models Comparison Table"),
          DTOutput("compTable"),
          uiOutput("compConfusionSectionUI"),
          hr(),
          h4("Visual Benchmarking Across Models"),
          fluidRow(
            column(4, uiOutput("compMetricSelectUI"))
          ),
          fluidRow(
            column(6, plotOutput("compBarPlot", height = "380px")),
            column(6, plotOutput("compOverlayPlot", height = "380px"))
          )
        ),
        tabPanel(
          title = tagList(icon("book-open"), "8. Preprocessing Guide"),
          br(),
          h3(icon("microscope"), " Preprocessing Timing (Before vs. After Splitting) & Method Reference", style = "color: #1E3A5F; font-weight: 700;"),
          p("In chemometric modeling, whether preprocessing is affected by splitting depends on whether the mathematical operator acts ",
            strong("row-wise (per individual spectrum)"), " or ", strong("column/set-wise (across multiple samples)"), "."),
          
          uiOutput("activePrepAuditUI"),
          
          hr(),
          h4(icon("exchange-alt"), " How Splitting Timing Affects Preprocessing & Validation"),
          fluidRow(
            column(
              6,
              div(
                class = "sci-card-leakfree",
                h5(icon("check-circle"), " Option A: After Splitting (Leak-Free Standard)", style = "color: #0F766E; font-weight: 700;"),
                tags$ul(
                  tags$li(strong("Dataset-Dependent Methods (7 methods): "), "MSC, PQN, Mean-Centering, Autoscaling, Pareto, VAST, and Range Scaling compute reference spectra, column means, standard deviations, or ranges ", strong("strictly from the Calibration set"), " and project those fixed parameters onto Training, Validation, and Test sets."),
                  tags$li(strong("Kennard-Stone Protection: "), "Before running Kennard-Stone sample selection, dataset-dependent steps are skipped so validation candidates cannot alter distance metrics; they are fitted on the selected Calibration set afterward."),
                  tags$li(strong("Leak-Free K-Fold Cross-Validation: "), "Inside each CV fold k, dataset-dependent parameters are recomputed from scratch using only the (k - 1) training folds and applied to the held-out fold.")
                )
              )
            ),
            column(
              6,
              div(
                class = "sci-card-global",
                h5(icon("exclamation-triangle"), " Option B: Before Splitting (Global Preprocessing)", style = "color: #B45309; font-weight: 700;"),
                tags$ul(
                  tags$li(strong("Global Statistics Across All Rows: "), "All 4 sequential preprocessing steps are executed on the full dataset upfront before partitioning into Calibration, Validation, or CV folds."),
                  tags$li(strong("Which Methods Change? "), "Only the ", strong("7 dataset-dependent methods"), " (MSC, PQN, Mean-Centering, Autoscaling, Pareto, VAST, Range Scaling) produce different numerical values compared to 'After Splitting', because validation samples contribute to global means, medians, SDs, and ranges."),
                  tags$li(strong("Which Methods Are Unaffected? "), "All ", strong("18 sample-wise (row-wise) methods"), " (AsLS, ModPolyFit, Rolling Ball, Detrend, Continuum Removal, Savitzky-Golay, Gap-Segment, Moving Average, Whittaker, SNV, Binning, Block Norm, TAN, Median Norm, Sqrt, Cube-Root) transform each spectrum independently and yield identical results either way.")
                )
              )
            )
          ),
          
          hr(),
          h4(icon("layer-group"), " Summary of Affected vs. Unaffected Methods"),
          fluidRow(
            column(
              6,
              div(
                class = "sci-card",
                h5(icon("users"), " Affected by Before vs. After Splitting (7 Dataset-Dependent Methods)", style = "color: #B45309; font-weight: 700;"),
                tags$ol(
                  tags$li(strong("Multiplicative Scatter Correction (MSC): "), "Uses the mean spectrum as reference."),
                  tags$li(strong("Probabilistic Quotient Normalization (PQN): "), "Uses the column-wise median spectrum as reference."),
                  tags$li(strong("Mean-Centering: "), "Subtracts column means."),
                  tags$li(strong("Autoscaling (Unit Variance): "), "Subtracts column means and divides by column SDs."),
                  tags$li(strong("Pareto Scaling: "), "Subtracts column means and divides by sqrt(SD)."),
                  tags$li(strong("VAST Scaling: "), "Weights autoscaled columns by |mean|/SD."),
                  tags$li(strong("Range Scaling: "), "Subtracts column means and divides by column (max - min).")
                )
              )
            ),
            column(
              6,
              div(
                class = "sci-card",
                h5(icon("user"), " Invariant to Splitting Timing (18 Sample-Wise / Row-Wise Methods)", style = "color: #1E3A5F; font-weight: 700;"),
                tags$ul(
                  tags$li(strong("Baseline & Trend (6): "), "AsLS, Asymmetric Smoothing (asysm), Modified Polynomial Fit, Rolling Ball, Polynomial Detrend, Continuum Removal."),
                  tags$li(strong("Smoothing, Derivatives & Binning (5): "), "Savitzky-Golay, Gap-Segment Derivative, Moving Average, Whittaker 2nd-Order Smoother, Spectral Binning."),
                  tags$li(strong("Row Normalization & Transforms (7): "), "SNV, Block Normalization (L2), Constant Sum / Total Area (TAN), Sample Median Normalization, Square-Root, Cube-Root, and None.")
                )
              )
            )
          ),
          
          hr(),
          h4(icon("table"), " Complete Reference Catalog of All 25 Preprocessing Functions in This Software"),
          p("Use the search box or column filters below to inspect R packages, split-timing sensitivity, mathematical equations, and spectroscopic applications for every preprocessing option."),
          DTOutput("prepCatalogTable")
        )
      )
    )
  )
)

# ============================================================
# SERVER
# ============================================================

server <- function(input, output, session) {
  
  # Automatically switch default CV method to Venetian Blinds when PLS-R is chosen
  observeEvent(input$modelType, {
    if (input$modelType == "PLSR") {
      updateSelectInput(session, "cvMethod", selected = "venetian_y")
    } else {
      updateSelectInput(session, "cvMethod", selected = "random")
    }
  }, ignoreInit = TRUE)
  
  fileData <- reactive({
    if (is.null(input$masterFile)) {
      default_path <- "example_dataset.csv"
      if (file.exists(default_path)) {
        return(readChemometricFile(default_path))
      } else {
        return(list(data = NULL, axis = NULL, first_row_axis = FALSE))
      }
    } else {
      return(readChemometricFile(input$masterFile$datapath))
    }
  })
  
  masterData <- reactive({
    validate(need(!is.null(fileData()$data), "Upload a spectral dataset (CSV, TXT, or XLSX) using the sidebar to begin."))
    fileData()$data
  })
  
  spectralAxisInfo <- reactive({ fileData()$axis })
  
  getXLim <- function(x_vals) { rng <- range(x_vals, na.rm = TRUE); if (isTRUE(input$reverseXAxis)) c(rng[2], rng[1]) else rng }
  
  observeEvent(masterData(), {
    df <- masterData(); req(df); cols <- names(df); axis_info <- spectralAxisInfo()
    meta_cols <- if (!is.null(axis_info)) setdiff(cols, axis_info$column) else cols
    if (length(meta_cols) == 0) meta_cols <- cols[1]
    
    sel_dep <- meta_cols[1]
    guess_dep <- meta_cols[grep("label|class|group|status|target|diagnosis|type|y|n/p|ct", meta_cols, ignore.case = TRUE)]
    if (length(guess_dep) > 0) sel_dep <- guess_dep[1] else if (length(meta_cols) >= 2 && grepl("^id$|^sample|^code|^name", meta_cols[1], ignore.case = TRUE)) sel_dep <- meta_cols[2]
    
    guess_split <- meta_cols[grep("split|set|cal|train|test|val|fold", meta_cols, ignore.case = TRUE)]
    sel_split <- if (length(guess_split) > 0) guess_split[1] else sel_dep
    first_x <- if (!is.null(axis_info) && nrow(axis_info) > 0) axis_info$column[1] else cols[min(length(meta_cols) + 1, length(cols))]
    last_x <- if (!is.null(axis_info) && nrow(axis_info) > 0) tail(axis_info$column, 1) else cols[length(cols)]
    
    ordered_choices <- c(meta_cols, setdiff(cols, meta_cols))
    updateSelectizeInput(session, "dep", choices = ordered_choices, selected = sel_dep, server = TRUE)
    updateSelectizeInput(session, "splitCol", choices = ordered_choices, selected = sel_split, server = TRUE)
    updateSelectizeInput(session, "startCol", choices = cols, selected = first_x, server = TRUE)
    updateSelectizeInput(session, "endCol", choices = cols, selected = last_x, server = TRUE)
    updateSelectizeInput(session, "pcaColor", choices = c("None" = "none", ordered_choices), selected = sel_dep, server = TRUE)
    updateSelectizeInput(session, "pcaShape", choices = c("None" = "none", ordered_choices), selected = "none", server = TRUE)
    
    if (!is.null(axis_info) && nrow(axis_info) >= 2) {
      valid_vals <- axis_info$value[is.finite(axis_info$value)]
      updateCheckboxInput(session, "reverseXAxis", value = (length(valid_vals) >= 2 && head(valid_vals, 1) > tail(valid_vals, 1)))
    }
  })
  
  output$splitLabelsUI <- renderUI({
    df <- masterData(); req(df, input$splitCol, input$splitCol %in% names(df))
    raw_vals <- as.character(df[[input$splitCol]]); clean_vals <- unique(trimws(raw_vals[!is.na(raw_vals) & trimws(raw_vals) != ""]))
    if (length(clean_vals) == 0) return(helpText("No valid split labels found."))
    cal_match <- clean_vals[grep("cal", clean_vals, ignore.case = TRUE)]; train_match <- clean_vals[grep("train|opt|tun", clean_vals, ignore.case = TRUE)]; val_match <- clean_vals[grep("val|test|ext", clean_vals, ignore.case = TRUE)]
    sel_cal <- if (length(cal_match) > 0) cal_match[1] else clean_vals[1]
    sel_train <- if (length(train_match) > 0) train_match[1] else sel_cal
    sel_val <- if (length(val_match) > 0) val_match[1] else sel_train
    tagList(selectInput("calLabel", "Calibration Label:", choices = clean_vals, selected = sel_cal), selectInput("trainLabel", "Training / Optimization:", choices = clean_vals, selected = sel_train), selectInput("valLabel", "Validation Label:", choices = clean_vals, selected = sel_val))
  })
  
  output$spectralRangeUI <- renderUI({
    axis_info <- spectralAxisInfo()
    if (is.null(axis_info) || nrow(axis_info) < 3) return(tagList(strong("No numerical spectral axis detected."), helpText("Use Column Range fallback.")))
    vals <- axis_info$value[is.finite(axis_info$value)]; low <- min(vals, na.rm = TRUE); high <- max(vals, na.rm = TRUE)
    tagList(strong(paste0("Detected axis: ", round(low, 4), " to ", round(high, 4))), fluidRow(column(6, numericInput("axisMin", "Min value:", value = low, min = low, max = high)), column(6, numericInput("axisMax", "Max value:", value = high, min = low, max = high))))
  })
  
  output$manualLvUI <- renderUI({ numericInput("selectedLV", "Override Optimal LV (0 = Auto):", value = 0, min = 0, max = max(1, if (is.null(input$ncomp) || is.na(input$ncomp)) 10 else input$ncomp)) })
  
  output$plsdaTargetUI <- renderUI({
    df <- masterData(); req(df, input$dep, input$dep %in% names(df))
    classes <- sort(unique(trimws(as.character(df[[input$dep]]))))
    classes <- classes[!is.na(classes) & classes != "" & classes != "N/A" & classes != "NA"]
    lbl <- if (length(classes) > 2) "Target Class for ROC Curve & Cutoff (OvR):" else "Target / Positive Class:"
    selectInput("posClass", lbl, choices = classes, selected = classes[1])
  })
  
  getSelectedXCols <- reactive({
    df <- masterData(); req(df, input$dep, input$dep %in% names(df)); all_cols <- names(df); axis_info <- spectralAxisInfo()
    meta_cols <- if (!is.null(axis_info)) setdiff(all_cols, axis_info$column) else character(0)
    
    if (input$varSelMode == "spectral") {
      validate(need(!is.null(axis_info) && nrow(axis_info) >= 3, "Numerical axis missing.")); req(!is.null(input$axisMin), !is.null(input$axisMax), is.finite(input$axisMin), is.finite(input$axisMax))
      low <- min(input$axisMin, input$axisMax); high <- max(input$axisMin, input$axisMax)
      sel_cols <- axis_info$column[is.finite(axis_info$value) & axis_info$value >= low & axis_info$value <= high]
      sel_cols <- sel_cols[sel_cols %in% all_cols]
      validate(need(length(sel_cols) >= 2, "Interval too small."))
    } else if (input$varSelMode == "range") {
      req(input$startCol, input$endCol)
      idx1 <- match(input$startCol, all_cols); idx2 <- match(input$endCol, all_cols)
      sel_cols <- all_cols[min(idx1, idx2):max(idx1, idx2)]
    } else {
      sel_cols <- setdiff(all_cols[vapply(df, is.numeric, logical(1))], meta_cols)
    }
    sel_cols <- setdiff(sel_cols, c(input$dep, if (input$evalMode == "split") input$splitCol else NULL))
    sel_cols[vapply(df[, sel_cols, drop = FALSE], is.numeric, logical(1))]
  })
  
  output$dataKpiCards <- renderUI({
    df <- masterData()
    x_cols <- getSelectedXCols()
    req(df, x_cols)
    timing_short <- if (input$prepOrder == "after") "After Split (Leak-Free)" else "Before Split (Global)"
    div(
      class = "kpi-grid",
      div(class = "kpi-box", div(class = "kpi-label", "Total Samples"), div(class = "kpi-value", nrow(df))),
      div(class = "kpi-box", div(class = "kpi-label", "Selected X Variables"), div(class = "kpi-value", length(x_cols))),
      div(class = "kpi-box", div(class = "kpi-label", "Task & Validation"), div(class = "kpi-value", paste0(input$modelType, " / ", toupper(input$evalMode)))),
      div(class = "kpi-box", div(class = "kpi-label", "Preprocessing Timing"), div(class = "kpi-value", timing_short))
    )
  })
  
  output$dataSummary <- renderText({
    df <- masterData(); x_cols <- getSelectedXCols(); req(df, input$dep, input$dep %in% names(df)); axis_info <- spectralAxisInfo()
    p1_lbl <- names(prep_choices)[match(input$prep1, prep_choices)]
    p2_lbl <- names(prep_choices)[match(input$prep2, prep_choices)]
    p3_lbl <- names(prep_choices)[match(input$prep3, prep_choices)]
    p4_lbl <- names(prep_choices)[match(input$prep4, prep_choices)]
    timing_lbl <- if (input$prepOrder == "after") "After Splitting (Fit on Cal/Train Only - Leak-Free)" else "Before Splitting (Global / Full Dataset)"
    
    msg <- paste0(
      "Samples: ", nrow(df), " | Columns: ", ncol(df),
      "\nResponse (Y): ", input$dep, " | Mode: ", input$modelType,
      "\nInitial X Variables: ", length(x_cols),
      "\nPreprocessing Timing: ", timing_lbl,
      "\nPreprocessing Pipeline (4 Sequential Steps):",
      "\n  Step 1: ", p1_lbl,
      "\n  Step 2: ", p2_lbl,
      "\n  Step 3: ", p3_lbl,
      "\n  Step 4: ", p4_lbl, "\n"
    )
    if (input$evalMode == "ks") {
      msg <- paste0(msg, "Kennard-Stone Config: Class-Balanced = ", input$ksStratified,
                    " | Sorted = ", input$ksSort, " | Metric = ", input$ksMetric, "\n")
    }
    if (input$evalMode %in% c("cv", "ks", "systematic")) {
      msg <- paste0(msg, "CV Segment Strategy: ", input$cvMethod, " (k = ", input$cvFolds, ")\n")
    }
    if (input$varSelAlgo != "none") msg <- paste0(msg, "Variable Selection Engine: ", input$varSelAlgo, "\n")
    axis_for_x <- getAxisForColumns(x_cols, axis_info)
    msg <- paste0(msg, "Spectral axis: ", if (!is.null(axis_info)) paste0("YES (", axis_for_x$label, ")") else "NO", "\n")
    if (input$modelType == "PLSDA") {
      tb_y <- table(trimws(as.character(df[[input$dep]]))); msg <- paste0(msg, "\nClass Distribution:\n")
      for (nm in names(tb_y)) msg <- paste0(msg, "  ", nm, ": ", tb_y[nm], "\n")
    }
    msg
  })
  
  output$spectraPlot <- renderPlot({
    df <- masterData(); x_cols <- getSelectedXCols(); req(df, length(x_cols) > 2)
    sub_df <- df[1:min(150, nrow(df)), x_cols, drop = FALSE]
    proc_X <- preprocessIterative(sub_df, c(input$prep1, input$prep2, input$prep3, input$prep4), ref_params = NULL, input = input)$X
    axis_for_x <- getAxisForColumns(if (!is.null(colnames(proc_X))) colnames(proc_X) else x_cols, spectralAxisInfo(), target_len = ncol(proc_X))
    matplot(axis_for_x$values, t(proc_X), type = "l", lty = 1, lwd = 1, xlim = getXLim(axis_for_x$values), col = adjustcolor("#1E3A5F", 0.35), xlab = axis_for_x$label, ylab = "Processed Signal", main = "Spectra Preview (150 Samples max)")
    grid()
  })
  
  pcaRes <- reactive({
    df <- masterData(); x_cols <- getSelectedXCols(); req(df, length(x_cols) > 2)
    df_clean <- df[complete.cases(df[, x_cols, drop = FALSE]), , drop = FALSE]
    proc_X <- preprocessIterative(df_clean[, x_cols, drop = FALSE], c(input$prep1, input$prep2, input$prep3, input$prep4), ref_params = NULL, input = input)$X
    list(pca = prcomp(proc_X, center = FALSE, scale. = FALSE), df = df_clean, x_cols = if (!is.null(colnames(proc_X))) colnames(proc_X) else x_cols, axis_info = spectralAxisInfo())
  })
  
  output$pcaScoresPlot <- renderPlot({
    res <- pcaRes(); req(res, input$pcX, input$pcY); pca <- res$pca; df <- res$df
    pcx <- min(input$pcX, ncol(pca$x)); pcy <- min(input$pcY, ncol(pca$x)); var_exp <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 2)
    plot_df <- data.frame(PCX = pca$x[, pcx], PCY = pca$x[, pcy]); aes_mapping <- aes(x = PCX, y = PCY)
    if (!is.null(input$pcaColor) && input$pcaColor != "none") { plot_df$ColorGroup <- factor(df[[input$pcaColor]]); aes_mapping$colour <- quo(ColorGroup) }
    if (!is.null(input$pcaShape) && input$pcaShape != "none") { plot_df$ShapeGroup <- factor(df[[input$pcaShape]]); aes_mapping$shape <- quo(ShapeGroup) }
    p <- ggplot(plot_df, aes_mapping) + geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") + geom_vline(xintercept = 0, linetype = "dashed", color = "gray60") + geom_point(size = 3.2, alpha = 0.85) + labs(title = paste0("PCA Scores: PC", pcx, " vs PC", pcy), x = paste0("PC", pcx, " (", var_exp[pcx], "%)"), y = paste0("PC", pcy, " (", var_exp[pcy], "%)"), colour = if (!is.null(input$pcaColor) && input$pcaColor != "none") input$pcaColor else NULL, shape = if (!is.null(input$pcaShape) && input$pcaShape != "none") input$pcaShape else NULL) + theme_bw(base_size = 13)
    if (isTRUE(input$pcaEllipse) && "ColorGroup" %in% names(plot_df)) p <- p + stat_ellipse(aes(group = ColorGroup, colour = ColorGroup), level = 0.95, linetype = 2)
    p
  })
  
  output$pcaScreePlot <- renderPlot({
    res <- pcaRes(); req(res); var_exp <- 100 * (res$pca$sdev^2 / sum(res$pca$sdev^2)); n_show <- min(10, length(var_exp))
    barplot(var_exp[1:n_show], names.arg = paste0("PC", 1:n_show), col = "#1E3A5F", border = "white", ylab = "Variance Explained (%)", main = "PCA Scree Plot")
    grid()
  })
  
  output$pcaLoadingsPlot <- renderPlot({
    res <- pcaRes(); req(res, input$pcX, input$pcY)
    pcx <- min(input$pcX, ncol(res$pca$rotation)); pcy <- min(input$pcY, ncol(res$pca$rotation))
    axis_for_x <- getAxisForColumns(res$x_cols, res$axis_info, target_len = nrow(res$pca$rotation))
    matplot(axis_for_x$values, res$pca$rotation[, c(pcx, pcy)], type = "l", lty = c(1, 2), lwd = 2, xlim = getXLim(axis_for_x$values), col = c("#DC2626", "#0284C7"), xlab = axis_for_x$label, ylab = "Loading", main = paste0("PCA Loadings: PC", pcx, " & PC", pcy))
    abline(h = 0, col = "gray50", lty = 3); legend("topright", legend = paste0("PC", c(pcx, pcy)), col = c("#DC2626", "#0284C7"), lty = c(1, 2), lwd = 2); grid()
  })
  
  pipelineRes <- eventReactive(input$runBtn, {
    df <- masterData(); x_cols <- getSelectedXCols(); req(df, input$dep, length(x_cols) > 1); set.seed(input$seedVal)
    y_char_check <- trimws(as.character(df[[input$dep]])); keep <- !is.na(df[[input$dep]]) & y_char_check != "" & y_char_check != "N/A" & y_char_check != "NA" & complete.cases(df[, x_cols, drop = FALSE])
    df <- df[keep, , drop = FALSE]; validate(need(nrow(df) > 4, paste0("Insufficient complete samples for '", input$dep, "'.")))
    
    methods_seq <- c(input$prep1, input$prep2, input$prep3, input$prep4)
    prep_order <- input$prepOrder
    raw_X_all <- as.matrix(df[, x_cols, drop = FALSE])
    storage.mode(raw_X_all) <- "double"
    
    withProgress(message = "Executing Pipeline...", value = 0.1, {
      if (prep_order == "before") {
        X_all_global <- preprocessIterative(raw_X_all, methods_seq, ref_params = NULL, input = input)$X
        X_all_global_unscaled <- preprocessIterative(raw_X_all, methods_seq, ref_params = NULL, input = input, skip_scaling = TRUE)$X
      }
      
      # 1. Splitting & Preprocessing
      if (input$evalMode == "split") {
        req(input$splitCol, input$calLabel, input$trainLabel, input$valLabel)
        sp <- trimws(as.character(df[[input$splitCol]]))
        cal_idx <- which(sp == trimws(input$calLabel)); train_idx <- which(sp == trimws(input$trainLabel)); val_idx <- which(sp == trimws(input$valLabel))
        validate(need(length(cal_idx) > 2, "Not enough calibration samples.")); if (length(train_idx) == 0) train_idx <- cal_idx; if (length(val_idx) == 0) val_idx <- train_idx
        
        if (prep_order == "before") {
          X_cal <- X_all_global[cal_idx, , drop = FALSE]
          X_cal_unscaled <- X_all_global_unscaled[cal_idx, , drop = FALSE]
          X_train <- X_all_global[train_idx, , drop = FALSE]
          X_val <- X_all_global[val_idx, , drop = FALSE]
        } else {
          prep_cal <- preprocessIterative(raw_X_all[cal_idx, , drop = FALSE], methods_seq, NULL, input)
          X_cal <- prep_cal$X
          X_cal_unscaled <- preprocessIterative(raw_X_all[cal_idx, , drop = FALSE], methods_seq, NULL, input, skip_scaling = TRUE)$X
          X_train <- preprocessIterative(raw_X_all[train_idx, , drop = FALSE], methods_seq, prep_cal$params, input)$X
          X_val   <- preprocessIterative(raw_X_all[val_idx, , drop = FALSE],   methods_seq, prep_cal$params, input)$X
        }
        raw_X_cal <- raw_X_all[cal_idx, , drop = FALSE]
        active_cols <- if (!is.null(colnames(X_cal))) colnames(X_cal) else x_cols
        y_cal_raw <- df[[input$dep]][cal_idx]; y_train_raw <- df[[input$dep]][train_idx]; y_val_raw <- df[[input$dep]][val_idx]
        
      } else if (input$evalMode == "systematic") {
        y_vec <- df[[input$dep]]; idx_ordered <- if (input$modelType == "PLSR") order(safe_numeric(y_vec)) else order(as.character(y_vec))
        val_idx <- idx_ordered[seq(1, length(idx_ordered), by = max(2, round(1 / (1 - (input$sysSplit / 100)))))]; cal_idx <- sort(setdiff(idx_ordered, val_idx)); val_idx <- sort(val_idx)
        
        if (prep_order == "before") {
          X_cal <- X_all_global[cal_idx, , drop = FALSE]
          X_cal_unscaled <- X_all_global_unscaled[cal_idx, , drop = FALSE]
          X_val <- X_all_global[val_idx, , drop = FALSE]
        } else {
          prep_cal <- preprocessIterative(raw_X_all[cal_idx, , drop = FALSE], methods_seq, NULL, input)
          X_cal <- prep_cal$X
          X_cal_unscaled <- preprocessIterative(raw_X_all[cal_idx, , drop = FALSE], methods_seq, NULL, input, skip_scaling = TRUE)$X
          X_val <- preprocessIterative(raw_X_all[val_idx, , drop = FALSE], methods_seq, prep_cal$params, input)$X
        }
        raw_X_cal <- raw_X_all[cal_idx, , drop = FALSE]
        active_cols <- if (!is.null(colnames(X_cal))) colnames(X_cal) else x_cols
        y_cal_raw <- df[[input$dep]][cal_idx]; y_val_raw <- df[[input$dep]][val_idx]
        
      } else if (input$evalMode == "ks") {
        if (prep_order == "before") {
          X_for_ks <- X_all_global
        } else {
          X_for_ks <- preprocessIterative(raw_X_all, methods_seq, NULL, input, skip_dataset_dependent = TRUE)$X
        }
        ks_res <- runKennardStone(
          X_mat         = X_for_ks,
          y_vec         = df[[input$dep]],
          train_ratio   = input$ksSplit / 100,
          metric        = input$ksMetric,
          pc            = input$ksPC,
          is_cls        = (input$modelType == "PLSDA"),
          class_balance = isTRUE(input$ksStratified),
          sort_indices  = isTRUE(input$ksSort)
        )
        
        if (prep_order == "before") {
          X_cal <- X_all_global[ks_res$model, , drop = FALSE]
          X_cal_unscaled <- X_all_global_unscaled[ks_res$model, , drop = FALSE]
          X_val <- X_all_global[ks_res$test, , drop = FALSE]
        } else {
          prep_cal <- preprocessIterative(raw_X_all[ks_res$model, , drop = FALSE], methods_seq, NULL, input)
          X_cal <- prep_cal$X
          X_cal_unscaled <- preprocessIterative(raw_X_all[ks_res$model, , drop = FALSE], methods_seq, NULL, input, skip_scaling = TRUE)$X
          X_val <- preprocessIterative(raw_X_all[ks_res$test, , drop = FALSE], methods_seq, prep_cal$params, input)$X
        }
        raw_X_cal <- raw_X_all[ks_res$model, , drop = FALSE]
        active_cols <- if (!is.null(colnames(X_cal))) colnames(X_cal) else x_cols
        y_cal_raw <- df[[input$dep]][ks_res$model]; y_val_raw <- df[[input$dep]][ks_res$test]
        
      } else {
        if (prep_order == "before") {
          X_cal <- X_all_global
          X_cal_unscaled <- X_all_global_unscaled
        } else {
          X_cal <- preprocessIterative(raw_X_all, methods_seq, NULL, input)$X
          X_cal_unscaled <- preprocessIterative(raw_X_all, methods_seq, NULL, input, skip_scaling = TRUE)$X
        }
        raw_X_cal <- raw_X_all
        active_cols <- if (!is.null(colnames(X_cal))) colnames(X_cal) else x_cols
        y_cal_raw <- df[[input$dep]]
      }
      
      classes <- if (input$modelType == "PLSDA") sort(unique(trimws(as.character(y_cal_raw)))) else NULL
      if (input$modelType == "PLSDA") {
        validate(need(length(classes) >= 2, "At least 2 distinct classes are required in the Calibration set for PLS-DA."))
      }
      y_cal_model <- if (input$modelType == "PLSDA") model.matrix(~ factor(trimws(as.character(y_cal_raw)), levels = classes) - 1) else safe_numeric(y_cal_raw)
      if (input$modelType == "PLSDA") colnames(y_cal_model) <- classes
      y_cal_eval <- if (input$modelType == "PLSDA") trimws(as.character(y_cal_raw)) else safe_numeric(y_cal_raw)
      
      pre_vs_cols <- active_cols
      axis_pre_vs <- getAxisForColumns(pre_vs_cols, spectralAxisInfo(), target_len = ncol(X_cal))$values
      
      # 2. Variable Selection
      if (input$varSelAlgo != "none") {
        incProgress(0.4, detail = paste0("Running ", input$varSelAlgo, "..."))
        ncomp_vs <- min(input$ncomp, nrow(X_cal) - 2L, ncol(X_cal))
        vs_res <- perform_variable_selection(
          X               = X_cal,
          X_unscaled      = X_cal_unscaled,
          axis_vals       = axis_pre_vs,
          y_model         = y_cal_model,
          y_raw           = y_cal_eval,
          ncomp           = ncomp_vs,
          method          = input$varSelAlgo,
          is_plsda        = (input$modelType == "PLSDA"),
          classes         = classes,
          cv_folds        = as.numeric(input$cvFolds),
          cv_method       = input$cvMethod,
          n_intervals     = as.numeric(input$ipls_intervals),
          sipls_comb      = as.numeric(input$sipls_comb),
          vip_thresh      = as.numeric(input$vip_thresh),
          uve_noise_ratio = as.numeric(input$uve_noise),
          uve_cutoff_pct  = as.numeric(input$uve_pct),
          cars_iter       = as.numeric(input$cars_iter),
          spls_keepX      = as.numeric(input$spls_keepX),
          nmr_ref_mode    = input$nmrRefMode,
          nmr_ref_shift   = as.numeric(input$nmrRefShift),
          nmr_ref_tol     = as.numeric(input$nmrRefTol),
          nmr_pct_thresh  = as.numeric(input$nmrPctThresh),
          nmr_agg_mode    = input$nmrAggMode,
          nmr_use_abs     = isTRUE(input$nmrUseAbs),
          raw_X           = raw_X_cal,
          prep_order      = prep_order,
          methods_seq     = methods_seq,
          input           = input
        )
        sel_indices <- vs_res$cols
        validate(need(length(sel_indices) >= 2, "Selection returned < 2 variables. Adjust threshold or interval."))
        X_cal <- X_cal[, sel_indices, drop = FALSE]; active_cols <- active_cols[sel_indices]
        if (input$evalMode == "split") {
          X_train <- X_train[, sel_indices, drop = FALSE]; X_val <- X_val[, sel_indices, drop = FALSE]
        } else if (input$evalMode %in% c("systematic", "ks")) {
          X_val <- X_val[, sel_indices, drop = FALSE]
        }
      } else {
        vs_res <- NULL; sel_indices <- NULL
      }
      
      incProgress(0.7, detail = "Building Final Model & Optimizing LVs...")
      
      compute_plsda_lv_curves <- function(cal_p, opt_p, y_cal_m, y_cal_e, y_opt_m, y_opt_e, cls_vec, nc_m, pos_cls_sel, opt_crit) {
        pos_i <- if (!is.null(pos_cls_sel) && pos_cls_sel %in% cls_vec) match(pos_cls_sel, cls_vec) else 1
        pos_c <- cls_vec[pos_i]
        
        cal_rmse <- sapply(1:nc_m, function(i) sqrt(mean((y_cal_m - cal_p[, , i])^2)))
        opt_rmse <- sapply(1:nc_m, function(i) sqrt(mean((y_opt_m - opt_p[, , i])^2)))
        
        cal_tauc <- sapply(1:nc_m, function(i) computeROC(y_cal_e, cal_p[, pos_i, i], pos_c)$auc)
        opt_tauc <- sapply(1:nc_m, function(i) computeROC(y_opt_e, opt_p[, pos_i, i], pos_c)$auc)
        
        cal_mauc <- sapply(1:nc_m, function(i) mean(sapply(seq_along(cls_vec), function(j) computeROC(y_cal_e, cal_p[, j, i], cls_vec[j])$auc), na.rm = TRUE))
        opt_mauc <- sapply(1:nc_m, function(i) mean(sapply(seq_along(cls_vec), function(j) computeROC(y_opt_e, opt_p[, j, i], cls_vec[j])$auc), na.rm = TRUE))
        
        cal_ber  <- sapply(1:nc_m, function(i) calcClassMetrics(y_cal_e, cls_vec[max.col(matrix(cal_p[, , i], nrow = nrow(cal_p), ncol = length(cls_vec)))], cls_vec)$ber)
        opt_ber  <- sapply(1:nc_m, function(i) calcClassMetrics(y_opt_e, cls_vec[max.col(matrix(opt_p[, , i], nrow = nrow(opt_p), ncol = length(cls_vec)))], cls_vec)$ber)
        
        if (opt_crit == "roc_target") {
          list(curve_cal = cal_tauc, curve_opt = opt_tauc, opt_lv = which.max(opt_tauc),
               metric_name = paste0("Target ROC-AUC (", pos_c, ")"),
               cal_rmse = cal_rmse, opt_rmse = opt_rmse, cal_tauc = cal_tauc, opt_tauc = opt_tauc,
               cal_mauc = cal_mauc, opt_mauc = opt_mauc, cal_ber = cal_ber, opt_ber = opt_ber)
        } else if (opt_crit == "roc_macro") {
          list(curve_cal = cal_mauc, curve_opt = opt_mauc, opt_lv = which.max(opt_mauc),
               metric_name = "Multiclass Macro ROC-AUC (OvR)",
               cal_rmse = cal_rmse, opt_rmse = opt_rmse, cal_tauc = cal_tauc, opt_tauc = opt_tauc,
               cal_mauc = cal_mauc, opt_mauc = opt_mauc, cal_ber = cal_ber, opt_ber = opt_ber)
        } else if (opt_crit == "rmsecv") {
          list(curve_cal = cal_rmse, curve_opt = opt_rmse, opt_lv = which.min(opt_rmse),
               metric_name = "Dummy-Y RMSECV / RMSE",
               cal_rmse = cal_rmse, opt_rmse = opt_rmse, cal_tauc = cal_tauc, opt_tauc = opt_tauc,
               cal_mauc = cal_mauc, opt_mauc = opt_mauc, cal_ber = cal_ber, opt_ber = opt_ber)
        } else {
          list(curve_cal = cal_ber, curve_opt = opt_ber, opt_lv = which.min(opt_ber),
               metric_name = "Balanced Error Rate (BER)",
               cal_rmse = cal_rmse, opt_rmse = opt_rmse, cal_tauc = cal_tauc, opt_tauc = opt_tauc,
               cal_mauc = cal_mauc, opt_mauc = opt_mauc, cal_ber = cal_ber, opt_ber = opt_ber)
        }
      }
      
      # 3. Final Fit & Evaluation
      if (input$evalMode == "split") {
        ncomp_max <- min(input$ncomp, nrow(X_cal) - 2L, ncol(X_cal))
        validate(need(ncomp_max >= 1L, "Not enough samples or columns left for modeling."))
        
        y_train_eval <- if (input$modelType == "PLSR") safe_numeric(y_train_raw) else trimws(as.character(y_train_raw))
        y_val_eval   <- if (input$modelType == "PLSR") safe_numeric(y_val_raw)   else trimws(as.character(y_val_raw))
        if (input$modelType == "PLSDA") {
          validate(need(all(y_train_eval %in% classes), "Training set contains class labels not present in the Calibration set."))
        }
        y_train_model <- if (input$modelType == "PLSDA") model.matrix(~ factor(y_train_eval, levels = classes) - 1) else y_train_eval
        
        fit <- pls::plsr(y_cal_model ~ X_cal, ncomp = ncomp_max, validation = "none", center = FALSE, method = "kernelpls")
        cal_preds <- predict(fit, ncomp = 1:ncomp_max, newdata = X_cal)
        opt_preds <- predict(fit, ncomp = 1:ncomp_max, newdata = X_train)
        val_preds <- predict(fit, ncomp = 1:ncomp_max, newdata = X_val)
        
        if (input$modelType == "PLSR") {
          curve_cal <- sapply(1:ncomp_max, function(i) sqrt(mean((y_cal_eval - cal_preds[, 1, i])^2)))
          curve_opt <- sapply(1:ncomp_max, function(i) sqrt(mean((y_train_eval - opt_preds[, 1, i])^2)))
          lv_bundle <- list(curve_cal = curve_cal, curve_opt = curve_opt, opt_lv = which.min(curve_opt), metric_name = "RMSE (Train)")
        } else {
          lv_bundle <- compute_plsda_lv_curves(cal_preds, opt_preds, y_cal_model, y_cal_eval, y_train_model, y_train_eval, classes, ncomp_max, input$posClass, input$plsdaOptCriterion)
        }
        
        return(c(list(mode = input$modelType, eval = "split", prep_order = prep_order, model = fit, ncomp = ncomp_max, classes = classes, X_cal = X_cal, x_cols = active_cols, axis_info = spectralAxisInfo(), y_cal = y_cal_eval, y_opt = y_train_eval, preds_opt_all = opt_preds, y_eval = y_val_eval, preds_all = val_preds, eval_label = paste0("Validation Set ('", input$valLabel, "')"), ipls_sel = sel_indices, original_x_cols = pre_vs_cols, vs_info = vs_res), lv_bundle))
        
      } else if (input$evalMode %in% c("systematic", "ks")) {
        y_val_eval <- if (input$modelType == "PLSR") safe_numeric(y_val_raw) else trimws(as.character(y_val_raw))
        segs_inner <- createCVFolds(y_cal_eval, k = min(as.numeric(input$cvFolds), nrow(X_cal)), is_cls = (input$modelType == "PLSDA"), cv_method = input$cvMethod)
        min_train_n <- min(vapply(segs_inner, function(f) nrow(X_cal) - length(f), integer(1)))
        ncomp_max <- min(input$ncomp, nrow(X_cal) - 2L, min_train_n - 2L, ncol(X_cal))
        validate(need(ncomp_max >= 1L, "Not enough calibration samples inside CV folds for modeling. Reduce Max LVs or CV folds."))
        
        fit <- pls::plsr(y_cal_model ~ X_cal, ncomp = ncomp_max, validation = "none", center = FALSE, method = "kernelpls")
        cal_preds <- predict(fit, ncomp = 1:ncomp_max, newdata = X_cal)
        cv_preds <- runCVPredictions(X_cal, raw_X_cal, y_cal_model, ncomp_max, segs_inner, prep_order, methods_seq, input, sel_indices)
        validate(need(!is.null(cv_preds), "Cross-validation failed inside calibration folds. Check sample size or preprocessing settings."))
        val_preds <- predict(fit, ncomp = 1:ncomp_max, newdata = X_val)
        
        if (input$modelType == "PLSR") {
          curve_cal <- sapply(1:ncomp_max, function(i) sqrt(mean((y_cal_eval - cal_preds[, 1, i])^2)))
          curve_cv  <- sapply(1:ncomp_max, function(i) sqrt(mean((y_cal_eval - cv_preds[, 1, i])^2)))
          lv_bundle <- list(curve_cal = curve_cal, curve_opt = curve_cv, opt_lv = which.min(curve_cv), metric_name = paste0("RMSECV (", input$cvMethod, ")"))
        } else {
          lv_bundle <- compute_plsda_lv_curves(cal_preds, cv_preds, y_cal_model, y_cal_eval, y_cal_model, y_cal_eval, classes, ncomp_max, input$posClass, input$plsdaOptCriterion)
        }
        
        ks_lbl <- if (input$evalMode == "ks") {
          paste0(if (isTRUE(input$ksStratified)) "Stratified KS Val" else "Unbalanced KS Val",
                 " (Cal n=", nrow(X_cal), ", Val n=", nrow(X_val), ")")
        } else {
          "Systematic Val"
        }
        
        return(c(list(mode = input$modelType, eval = input$evalMode, prep_order = prep_order, model = fit, ncomp = ncomp_max, classes = classes, X_cal = X_cal, x_cols = active_cols, axis_info = spectralAxisInfo(), y_cal = y_cal_eval, y_opt = y_cal_eval, preds_opt_all = cv_preds, y_eval = y_val_eval, preds_all = val_preds, eval_label = ks_lbl, ipls_sel = sel_indices, original_x_cols = pre_vs_cols, vs_info = vs_res), lv_bundle))
        
      } else {
        k_folds <- as.numeric(input$cvFolds)
        folds_list <- createCVFolds(y_cal_eval, k = k_folds, is_cls = (input$modelType == "PLSDA"), cv_method = input$cvMethod)
        min_train_n <- min(vapply(folds_list, function(f) nrow(X_cal) - length(f), integer(1)))
        ncomp_max <- min(input$ncomp, nrow(X_cal) - 2L, min_train_n - 2L, ncol(X_cal))
        validate(need(ncomp_max >= 1L, "Not enough samples inside CV folds for modeling. Reduce Max LVs or CV folds."))
        
        fit <- pls::plsr(y_cal_model ~ X_cal, ncomp = ncomp_max, validation = "none", center = FALSE, method = "kernelpls")
        cal_preds <- predict(fit, ncomp = 1:ncomp_max, newdata = X_cal)
        cv_preds <- runCVPredictions(X_cal, raw_X_cal, y_cal_model, ncomp_max, folds_list, prep_order, methods_seq, input, sel_indices)
        validate(need(!is.null(cv_preds), "Cross-validation failed inside folds. Check sample size or preprocessing settings."))
        
        if (input$modelType == "PLSR") {
          curve_cal <- sapply(1:ncomp_max, function(i) sqrt(mean((y_cal_eval - cal_preds[, 1, i])^2)))
          curve_cv  <- sapply(1:ncomp_max, function(i) sqrt(mean((y_cal_eval - cv_preds[, 1, i])^2)))
          lv_bundle <- list(curve_cal = curve_cal, curve_opt = curve_cv, opt_lv = which.min(curve_cv), metric_name = paste0(k_folds, "-Fold RMSECV (", input$cvMethod, ")"))
        } else {
          lv_bundle <- compute_plsda_lv_curves(cal_preds, cv_preds, y_cal_model, y_cal_eval, y_cal_model, y_cal_eval, classes, ncomp_max, input$posClass, input$plsdaOptCriterion)
        }
        
        return(c(list(mode = input$modelType, eval = "cv", prep_order = prep_order, model = fit, ncomp = ncomp_max, classes = classes, X_cal = X_cal, x_cols = active_cols, axis_info = spectralAxisInfo(), y_cal = y_cal_eval, y_opt = y_cal_eval, preds_opt_all = cv_preds, y_eval = y_cal_eval, preds_all = cv_preds, eval_label = paste0(k_folds, "-Fold CV (", input$cvMethod, ")"), ipls_sel = sel_indices, original_x_cols = pre_vs_cols, vs_info = vs_res), lv_bundle))
      }
    })
  })
  
  output$iplsPlot <- renderPlot({
    res <- pipelineRes(); req(res, res$ipls_sel)
    df_full <- masterData()
    y_chk <- trimws(as.character(df_full[[input$dep]]))
    valid_rows <- which(!is.na(df_full[[input$dep]]) & y_chk != "" & y_chk != "N/A" & y_chk != "NA" & complete.cases(df_full[, res$original_x_cols, drop = FALSE]))
    sub_idx <- valid_rows[seq_len(min(150, length(valid_rows)))]
    sub_df <- df_full[sub_idx, res$original_x_cols, drop = FALSE]
    proc_X_all <- preprocessIterative(sub_df, c(input$prep1, input$prep2, input$prep3, input$prep4), NULL, input)$X
    mean_spec <- colMeans(proc_X_all, na.rm = TRUE)
    axis_for_all <- getAxisForColumns(res$original_x_cols, spectralAxisInfo(), target_len = length(mean_spec))
    plot(axis_for_all$values, mean_spec, type = "l", lwd = 2, col = "gray60", xlim = getXLim(axis_for_all$values), xlab = axis_for_all$label, ylab = "Mean Signal", main = paste0("Variables Kept (", length(res$ipls_sel), " / ", length(mean_spec), ")"))
    points(axis_for_all$values[res$ipls_sel], mean_spec[res$ipls_sel], col = "#DC2626", pch = 16, cex = 1.1)
    if (!is.null(res$vs_info) && res$vs_info$diag_type == "nmr_peak") {
      abline(v = res$vs_info$ref_axis_val, col = "#0D9488", lty = 2, lwd = 2)
      legend("topright", legend = c("Full Spectrum", "Selected Variables", sprintf("Ref Peak (%.3f)", res$vs_info$ref_axis_val)), col = c("gray60", "#DC2626", "#0D9488"), lty = c(1, NA, 2), pch = c(NA, 16, NA), lwd = 2)
    } else {
      legend("topright", legend = c("Full Spectrum", "Selected Variables"), col = c("gray60", "#DC2626"), lty = c(1, NA), pch = c(NA, 16), lwd = 2, NA)
    }
    grid()
  })
  
  output$iplsMetricPlot <- renderPlot({
    res <- pipelineRes(); req(res, res$vs_info); vs <- res$vs_info
    metric_name <- if (res$mode == "PLSR") "Cross-Validated R²" else "Balanced Accuracy"
    
    if (vs$diag_type == "nmr_peak") {
      axis_for_all <- getAxisForColumns(res$original_x_cols, spectralAxisInfo(), target_len = length(vs$stat_vec))
      plot(axis_for_all$values, vs$stat_vec, type = "l", lwd = 1.8, col = "#1E3A5F", xlim = getXLim(axis_for_all$values),
           xlab = axis_for_all$label, ylab = "% of Reference Peak Intensity",
           main = sprintf("Peak Intensity Filter (Cutoff = %.3f%% of Peak @ %.3f)", vs$thresh_val, vs$ref_axis_val))
      abline(h = vs$thresh_val, col = "#DC2626", lty = 2, lwd = 2)
      points(axis_for_all$values[res$ipls_sel], vs$stat_vec[res$ipls_sel], col = "#DC2626", pch = 16, cex = 0.85)
      legend("topright", legend = c("% of Ref Peak", sprintf("Cutoff = %.3f%%", vs$thresh_val), "Selected"), col = c("#1E3A5F", "#DC2626", "#DC2626"), lty = c(1, 2, NA), pch = c(NA, NA, 16), lwd = 2)
      grid()
    } else if (vs$diag_type == "intervals") {
      metrics <- vs$interval_metrics; metrics[!is.finite(metrics)] <- NA
      bar_cols <- rep("#0284C7", length(metrics)); bar_cols[vs$selected_intervals] <- "#DC2626"
      barplot(metrics, names.arg = seq_along(metrics), col = bar_cols, border = "white", xlab = "Interval Number", ylab = metric_name, main = paste0("iPLS Base Performance (", metric_name, ")"), ylim = c(min(0, min(metrics, na.rm = TRUE)), max(metrics, na.rm = TRUE) * 1.15))
      grid(nx = NA, ny = NULL); legend("topright", legend = c("Evaluated", "Selected"), fill = c("#0284C7", "#DC2626"), border = "white", bty = "n")
    } else if (vs$diag_type %in% c("vip", "uve", "spls")) {
      axis_for_all <- getAxisForColumns(res$original_x_cols, spectralAxisInfo(), target_len = length(vs$stat_vec))
      ylab_txt <- if (vs$diag_type == "vip") "VIP Score" else if (vs$diag_type == "uve") "UVE Reliability |m/sd|" else "L1 Magnitude"
      plot(axis_for_all$values, vs$stat_vec, type = "l", lwd = 1.8, col = "#1E3A5F", xlim = getXLim(axis_for_all$values), xlab = axis_for_all$label, ylab = ylab_txt, main = "Variable Statistic Profile")
      abline(h = vs$thresh_val, col = "#DC2626", lty = 2, lwd = 2)
      legend("topright", legend = c("Statistic", paste0("Cutoff = ", round(vs$thresh_val, 3))), col = c("#1E3A5F", "#DC2626"), lty = c(1, 2), lwd = 2); grid()
    } else if (vs$diag_type == "cars") {
      plot(seq_along(vs$cars_metrics), vs$cars_metrics, type = "b", pch = 19, col = "#0284C7", lwd = 2, xlab = "Monte Carlo Iteration", ylab = metric_name, main = paste0("CARS Trajectory (Opt Iter = ", vs$best_iter, ")"))
      abline(v = vs$best_iter, col = "#DC2626", lty = 2, lwd = 2); points(vs$best_iter, vs$cars_metrics[vs$best_iter], col = "#DC2626", pch = 19, cex = 1.6); grid()
    }
  })
  
  getActiveLV <- reactive({ res <- pipelineRes(); req(res); if (!is.null(input$selectedLV) && input$selectedLV > 0 && input$selectedLV <= res$ncomp) return(input$selectedLV); res$opt_lv })
  
  plsdaRocInfo <- reactive({
    res <- pipelineRes(); req(res, res$mode == "PLSDA"); lv_use <- getActiveLV()
    pos_cls <- if (!is.null(input$posClass) && input$posClass %in% res$classes) input$posClass else res$classes[1]
    roc_opt <- computeROC(res$y_opt, res$preds_opt_all[, match(pos_cls, res$classes), lv_use], pos_cls)
    roc_eval <- computeROC(res$y_eval, res$preds_all[, match(pos_cls, res$classes), lv_use], pos_cls)
    
    all_rocs <- lapply(res$classes, function(cl) {
      computeROC(res$y_eval, res$preds_all[, match(cl, res$classes), lv_use], cl)
    })
    names(all_rocs) <- res$classes
    macro_auc_eval <- mean(sapply(all_rocs, function(r) r$auc), na.rm = TRUE)
    
    list(
      pos_class      = pos_cls,
      roc_opt        = roc_opt,
      roc_eval       = roc_eval,
      all_rocs       = all_rocs,
      macro_auc_eval = macro_auc_eval,
      active_thresh  = if (input$threshMode == "best") roc_opt$best_thresh else input$manualThresh
    )
  })
  
  output$lvOptPlot <- renderPlot({
    res <- pipelineRes(); req(res); lv_use <- getActiveLV(); lvs <- seq_len(res$ncomp)
    plot(lvs, res$curve_opt, type = "b", pch = 19, col = "#DC2626", lwd = 2, ylim = range(c(res$curve_cal, res$curve_opt), na.rm = TRUE), xlab = "Latent Variables (LVs)", ylab = res$metric_name, main = paste0("LV Optimization: ", res$metric_name))
    lines(lvs, res$curve_cal, type = "b", pch = 17, col = "#0284C7", lwd = 2, lty = 2); abline(v = lv_use, col = "#0D9488", lty = 3, lwd = 2)
    legend_pos <- if (grepl("AUC", res$metric_name, ignore.case = TRUE)) "bottomright" else "topright"
    legend(legend_pos, legend = c("Validation / CV", "Calibration", paste0("Active LV = ", lv_use)), col = c("#DC2626", "#0284C7", "#0D9488"), lty = c(1, 2, 3), pch = c(19, 17, NA), lwd = 2); grid()
  })
  
  output$optLvInfo <- renderText({
    res <- pipelineRes(); req(res); lv_use <- getActiveLV()
    base_txt <- paste0(
      "Preprocessing Timing: ", ifelse(res$prep_order == "after", "After Splitting (Leak-Free)", "Before Splitting (Global)"),
      "\nOptimization Criterion: ", res$metric_name,
      "\nAuto-Optimized LV: ", res$opt_lv,
      "\nActive LV: ", lv_use,
      "\nValidation ", res$metric_name, " at Active LV: ", round(res$curve_opt[lv_use], 5)
    )
    if (res$mode == "PLSDA" && !is.null(res$opt_rmse)) {
      base_txt <- paste0(
        base_txt,
        sprintf("\nAll Metrics at LV = %d -> Dummy RMSECV: %.5f | Target ROC-AUC: %.5f | Macro ROC-AUC: %.5f | BER: %.5f",
                lv_use, res$opt_rmse[lv_use], res$opt_tauc[lv_use], res$opt_mauc[lv_use], res$opt_ber[lv_use])
      )
    }
    base_txt
  })
  
  output$lvMetricsTable <- renderDT({
    res <- pipelineRes(); req(res)
    if (res$mode == "PLSDA" && !is.null(res$opt_rmse)) {
      df_tab <- data.frame(
        LV             = seq_len(res$ncomp),
        Cal_RMSE       = round(res$cal_rmse, 5),
        Val_RMSECV     = round(res$opt_rmse, 5),
        Cal_Target_AUC = round(res$cal_tauc, 5),
        Val_Target_AUC = round(res$opt_tauc, 5),
        Val_Macro_AUC  = round(res$opt_mauc, 5),
        Cal_BER        = round(res$cal_ber, 5),
        Val_BER        = round(res$opt_ber, 5)
      )
    } else {
      df_tab <- data.frame(
        LV                = seq_len(res$ncomp),
        Calibration_Error = round(res$curve_cal, 5),
        Validation_Error  = round(res$curve_opt, 5)
      )
    }
    datatable(df_tab, options = list(pageLength = 10, dom = "t", scrollX = TRUE), rownames = FALSE)
  })
  
  output$predPlot <- renderPlot({
    res <- pipelineRes(); req(res); lv_use <- getActiveLV()
    if (res$mode == "PLSR") {
      preds <- res$preds_all[, 1, lv_use]; y_true <- res$y_eval; lims <- range(c(y_true, preds), na.rm = TRUE)
      plot(y_true, preds, xlim = lims, ylim = lims, pch = 19, col = adjustcolor("#0284C7", 0.7), xlab = "Measured", ylab = "Predicted", main = paste0("Predicted vs Measured (", res$eval_label, ")"))
      abline(0, 1, col = "#DC2626", lwd = 2, lty = 2); abline(lm(preds ~ y_true), col = "#0D9488", lwd = 1.5); grid()
    } else {
      roc_info <- plsdaRocInfo(); scores_vec <- res$preds_all[, match(roc_info$pos_class, res$classes), lv_use]; actual_f <- factor(res$y_eval, levels = res$classes)
      plot(seq_along(scores_vec), scores_vec, pch = 19, col = as.numeric(actual_f) + 1, xlab = "Sample Index", ylab = paste0("Score for Target '", roc_info$pos_class, "'"), main = paste0("PLS-DA Scores (LV ", lv_use, ")"))
      abline(h = roc_info$active_thresh, col = "#0D9488", lwd = 2, lty = 2); legend("topright", legend = c(levels(actual_f), paste0("Cutoff = ", round(roc_info$active_thresh, 3))), col = c(seq_along(levels(actual_f)) + 1, "#0D9488"), pch = c(rep(19, length(levels(actual_f))), NA), lty = c(rep(NA, length(levels(actual_f))), 2), lwd = 2); grid()
    }
  })
  
  output$resOrRocPlot <- renderPlot({
    res <- pipelineRes(); req(res); lv_use <- getActiveLV()
    if (res$mode == "PLSR") {
      preds <- res$preds_all[, 1, lv_use]; plot(preds, res$y_eval - preds, pch = 19, col = adjustcolor("#DC2626", 0.7), xlab = "Predicted Y", ylab = "Residual", main = "Residual Plot")
      abline(h = 0, col = "black", lwd = 2, lty = 2); grid()
    } else {
      ri <- plsdaRocInfo(); rk <- ri$roc_eval
      plot(rk$fpr, rk$tpr, type = "l", lwd = 2.8, col = "#DC2626", xlim = c(0, 1), ylim = c(0, 1),
           xlab = "1 - Specificity (FPR)", ylab = "Sensitivity (TPR)",
           main = if (length(res$classes) > 2) {
             sprintf("Target ROC (%s): AUC = %.4f | Macro OvR AUC = %.4f", ri$pos_class, rk$auc, ri$macro_auc_eval)
           } else {
             sprintf("ROC (%s): AUC = %.4f", ri$pos_class, rk$auc)
           })
      abline(0, 1, lty = 2, col = "gray50")
      
      if (length(res$classes) > 2) {
        other_cls <- setdiff(res$classes, ri$pos_class)
        pal <- c("#0284C7", "#0D9488", "#6A1B9A", "#D97706", "#00838F")
        for (idx_o in seq_along(other_cls)) {
          cl_o <- other_cls[idx_o]
          ro <- ri$all_rocs[[cl_o]]
          lines(ro$fpr, ro$tpr, lwd = 1.6, lty = 2, col = pal[(idx_o - 1) %% length(pal) + 1])
        }
        leg_txt <- c(
          sprintf("Target: %s (AUC=%.3f)", ri$pos_class, rk$auc),
          sapply(other_cls, function(c_o) sprintf("%s vs Rest (AUC=%.3f)", c_o, ri$all_rocs[[c_o]]$auc))
        )
        leg_col <- c("#DC2626", pal[seq_along(other_cls)])
        leg_lty <- c(1, rep(2, length(other_cls)))
        legend("bottomright", legend = leg_txt, col = leg_col, lty = leg_lty, lwd = 2, cex = 0.85, bty = "n")
      }
      points(1 - rk$spec, rk$sens, pch = 19, col = "#0D9488", cex = 1.6); grid()
    }
  })
  
  output$distOrBoxPlot <- renderPlot({
    res <- pipelineRes(); req(res); lv_use <- getActiveLV()
    if (res$mode == "PLSR") {
      residuals <- res$y_eval - res$preds_all[, 1, lv_use]
      hist(residuals, breaks = 15, freq = FALSE, col = adjustcolor("#0284C7", 0.5), border = "white", main = "Residual Distribution", xlab = "Residual")
      if (length(na.omit(residuals)) > 2) lines(density(residuals, na.rm = TRUE), col = "#DC2626", lwd = 2)
      abline(v = 0, col = "black", lty = 2, lwd = 2); grid()
    } else {
      roc_info <- plsdaRocInfo(); actual_f <- factor(res$y_eval, levels = res$classes)
      boxplot(res$preds_all[, match(roc_info$pos_class, res$classes), lv_use] ~ actual_f, col = adjustcolor(seq_along(levels(actual_f)) + 1, 0.5), xlab = "True Class", ylab = paste0("Score for '", roc_info$pos_class, "'"), main = "Target Class Score Distribution")
      abline(h = roc_info$active_thresh, col = "#0D9488", lwd = 2, lty = 2); grid()
    }
  })
  
  output$coefPlot <- renderPlot({
    res <- pipelineRes(); req(res); lv_use <- getActiveLV()
    coef_mat <- drop(coef(res$model, ncomp = lv_use, intercept = FALSE)); if (is.null(dim(coef_mat))) coef_mat <- matrix(coef_mat, ncol = 1) else if (nrow(coef_mat) != ncol(res$X_cal)) coef_mat <- t(coef_mat)
    axis_for_x <- getAxisForColumns(res$x_cols, res$axis_info, target_len = nrow(coef_mat))
    if (res$mode == "PLSR") {
      plot(axis_for_x$values, coef_mat[, 1], type = "l", lwd = 2, col = "#1E3A5F", xlim = getXLim(axis_for_x$values), xlab = axis_for_x$label, ylab = "Coefficient", main = "Regression Coefficients")
      abline(h = 0, col = "gray50", lty = 3); grid()
    } else {
      matplot(axis_for_x$values, coef_mat, type = "l", lty = 1, lwd = 2, xlim = getXLim(axis_for_x$values), xlab = axis_for_x$label, ylab = "Coefficient", main = "PLS-DA Regression Coefficients")
      abline(h = 0, col = "gray50", lty = 3); legend("topright", legend = if (!is.null(res$classes) && length(res$classes) == ncol(coef_mat)) res$classes else paste0("Class ", seq_len(ncol(coef_mat))), lty = 1, lwd = 2, col = seq_len(ncol(coef_mat))); grid()
    }
  })
  
  output$vipPlot <- renderPlot({
    res <- pipelineRes(); req(res); lv_use <- getActiveLV(); vip_vals <- computeVIP(res$model, lv_use)
    axis_for_x <- getAxisForColumns(res$x_cols, res$axis_info, target_len = length(vip_vals))
    plot(axis_for_x$values, vip_vals, type = "l", lwd = 2, col = "#1E3A5F", xlim = getXLim(axis_for_x$values), xlab = axis_for_x$label, ylab = "VIP Score", main = "Variable Importance in Projection (VIP)")
    abline(h = 1, col = "#DC2626", lty = 2, lwd = 2); grid()
  })
  
  output$outlierPlot <- renderPlot({
    res <- pipelineRes(); req(res); lv_use <- getActiveLV(); out <- computeOutlierStats(res$model, res$X_cal, lv_use)
    is_outlier <- (out$T2 > out$T2_lim) | (out$Q > out$Q_lim); pt_col <- ifelse(is_outlier, "#DC2626", "#0284C7")
    x_max <- max(c(out$T2, if (is.finite(out$T2_lim)) out$T2_lim * 1.15 else NULL), na.rm = TRUE)
    y_max <- max(c(out$Q,  if (is.finite(out$Q_lim))  out$Q_lim * 1.15  else NULL), na.rm = TRUE)
    if (!is.finite(x_max) || x_max <= 0) x_max <- 1
    if (!is.finite(y_max) || y_max <= 0) y_max <- 1
    plot(out$T2, out$Q, pch = 19, col = adjustcolor(pt_col, 0.75), xlim = c(0, x_max), ylim = c(0, y_max), xlab = "Hotelling T²", ylab = "Q Residual", main = "Outlier Diagnostics")
    if (is.finite(out$T2_lim)) abline(v = out$T2_lim, col = "#991B1B", lty = 2, lwd = 2)
    if (is.finite(out$Q_lim)) abline(h = out$Q_lim, col = "#0D9488", lty = 2, lwd = 2)
    if (any(is_outlier)) text(out$T2[which(is_outlier)], out$Q[which(is_outlier)], labels = which(is_outlier), pos = 3, cex = 0.8, col = "#991B1B")
    grid()
  })
  
  output$plsScoresPlot <- renderPlot({
    res <- pipelineRes(); req(res, input$plsLvX, input$plsLvY); mod <- res$model
    lvx <- min(input$plsLvX, ncol(mod$scores)); lvy <- min(input$plsLvY, ncol(mod$scores))
    df_sc <- data.frame(LVX = mod$scores[, lvx], LVY = mod$scores[, lvy], Y = res$y_cal)
    if (res$mode == "PLSDA") {
      ggplot(df_sc, aes(x = LVX, y = LVY, colour = factor(Y))) + geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") + geom_vline(xintercept = 0, linetype = "dashed", color = "gray60") + geom_point(size = 3, alpha = 0.85) + stat_ellipse(level = 0.95, linetype = 2) + labs(title = paste0("PLS-DA Scores: LV", lvx, " vs LV", lvy), x = paste0("LV", lvx, " (", round(100 * mod$Xvar[lvx] / mod$Xtotvar, 2), "%)"), y = paste0("LV", lvy, " (", round(100 * mod$Xvar[lvy] / mod$Xtotvar, 2), "%)"), colour = "Class") + theme_bw(base_size = 13)
    } else {
      ggplot(df_sc, aes(x = LVX, y = LVY, colour = Y)) + geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") + geom_vline(xintercept = 0, linetype = "dashed", color = "gray60") + geom_point(size = 3, alpha = 0.85) + scale_colour_viridis_c() + labs(title = paste0("PLS-R Scores: LV", lvx, " vs LV", lvy), x = paste0("LV", lvx, " (", round(100 * mod$Xvar[lvx] / mod$Xtotvar, 2), "%)"), y = paste0("LV", lvy, " (", round(100 * mod$Xvar[lvy] / mod$Xtotvar, 2), "%)"), colour = "Y") + theme_bw(base_size = 13)
    }
  })
  
  output$plsLoadingsPlot <- renderPlot({
    res <- pipelineRes(); req(res, input$plsLvX, input$plsLvY); mod <- res$model
    lvx <- min(input$plsLvX, ncol(mod$loadings)); lvy <- min(input$plsLvY, ncol(mod$loadings))
    axis_for_x <- getAxisForColumns(res$x_cols, res$axis_info, target_len = nrow(mod$loadings))
    matplot(axis_for_x$values, mod$loadings[, c(lvx, lvy)], type = "l", lty = c(1, 2), lwd = 2, xlim = getXLim(axis_for_x$values), col = c("#DC2626", "#0284C7"), xlab = axis_for_x$label, ylab = "X-Loading", main = paste0("X-Loadings: LV", lvx, " & LV", lvy))
    abline(h = 0, col = "gray50", lty = 3); legend("topright", legend = paste0("LV", c(lvx, lvy)), col = c("#DC2626", "#0284C7"), lty = c(1, 2), lwd = 2); grid()
  })
  
  output$perfMetricsText <- renderText({
    res <- pipelineRes()
    req(res)
    lv_use <- getActiveLV()
    timing_str <- ifelse(res$prep_order == "after", "After Splitting (Leak-Free)", "Before Splitting (Global)")
    
    vs_str <- ""
    if (!is.null(res$ipls_sel) && !is.null(res$vs_info)) {
      metric_name <- if (res$mode == "PLSR") "Cross-Validated R²" else "Cross-Validated Balanced Accuracy"
      extra_nmr <- if (res$vs_info$diag_type == "nmr_peak") {
        sprintf(" | Ref Peak @ %.4f (Cutoff: %.3f%%)", res$vs_info$ref_axis_val, res$vs_info$thresh_val)
      } else ""
      vs_str <- paste0(
        "\n[Variable Selection: ", res$vs_info$method, "] Retained ",
        length(res$ipls_sel), " / ", length(res$original_x_cols), " variables", extra_nmr,
        " | Internal ", metric_name, ": ", round(res$vs_info$best_metric, 5)
      )
    }
    
    if (res$mode == "PLSR") {
      preds <- res$preds_all[, 1, lv_use]; y_true <- res$y_eval
      rmse <- sqrt(mean((y_true - preds)^2)); bias <- mean(preds - y_true)
      sep <- sd(y_true - preds); r2 <- 1 - sum((y_true - preds)^2) / sum((y_true - mean(y_true))^2)
      rpd <- sd(y_true) / rmse; rpiq <- IQR(y_true) / rmse
      lm_fit <- lm(preds ~ y_true); slope <- coef(lm_fit)[2]; intercept <- coef(lm_fit)[1]
      
      paste0("=== PLS-R Analytical Figures of Merit ===\n\nEvaluation: ", res$eval_label,
             "\nPreprocessing Timing: ", timing_str,
             "\nActive LV: ", lv_use, vs_str, "\n\n",
             "RMSEC: ", round(res$curve_cal[lv_use], 5), "\nRMSEP / RMSECV: ", round(rmse, 5), "\nSEP: ", round(sep, 5), "\nBias: ", round(bias, 5), "\n",
             "R²: ", round(r2, 5), "\nRPD: ", round(rpd, 5), "\nRPIQ: ", round(rpiq, 5), "\nSlope: ", round(slope, 5), "\nIntercept: ", round(intercept, 5))
    } else {
      roc_info <- plsdaRocInfo()
      scores_mat <- matrix(res$preds_all[, , lv_use, drop = FALSE], nrow = nrow(res$preds_all), ncol = length(res$classes))
      pred_cls <- predictClassesPLSDA(scores_mat, res$classes, roc_info$pos_class, roc_info$active_thresh)
      cm_res <- calcClassMetrics(res$y_eval, pred_cls, res$classes)
      
      paste0("=== PLS-DA Analytical Figures of Merit ===\n\nEvaluation: ", res$eval_label,
             "\nPreprocessing Timing: ", timing_str,
             "\nLV Optimization Criterion: ", res$metric_name,
             "\nActive LV: ", lv_use, vs_str, "\n\n",
             "Assigned Target Class (ROC & Cutoff): ", roc_info$pos_class,
             "\nCutoff Mode: ", input$threshMode,
             "\nYouden Cutoff: ", round(roc_info$roc_opt$best_thresh, 5),
             "\nActive Cutoff: ", round(roc_info$active_thresh, 5),
             "\nTarget Class ROC-AUC: ", round(roc_info$roc_eval$auc, 5),
             "\nMulticlass Macro ROC-AUC (OvR): ", round(roc_info$macro_auc_eval, 5),
             "\nDummy-Y RMSECV / RMSE: ", round(res$opt_rmse[lv_use], 5),
             "\nBER: ", round(cm_res$ber, 5),
             "\nAccuracy: ", round(cm_res$accuracy, 5),
             "\nCohen's Kappa: ", round(cm_res$kappa, 5))
    }
  })
  
  output$confMatTable <- renderDT({
    res <- pipelineRes(); req(res, res$mode == "PLSDA"); roc_info <- plsdaRocInfo()
    scores_mat <- matrix(res$preds_all[, , getActiveLV(), drop = FALSE], nrow = nrow(res$preds_all), ncol = length(res$classes))
    cm_obj <- calcClassMetrics(res$y_eval, predictClassesPLSDA(scores_mat, res$classes, roc_info$pos_class, roc_info$active_thresh), res$classes)$cm
    datatable(cbind(Actual_Class = rownames(cm_obj), as.data.frame.matrix(cm_obj)), options = list(dom = "t"), rownames = FALSE)
  })
  
  output$classMetricsTable <- renderDT({
    res <- pipelineRes(); req(res, res$mode == "PLSDA"); roc_info <- plsdaRocInfo()
    scores_mat <- matrix(res$preds_all[, , getActiveLV(), drop = FALSE], nrow = nrow(res$preds_all), ncol = length(res$classes))
    datatable(calcClassMetrics(res$y_eval, predictClassesPLSDA(scores_mat, res$classes, roc_info$pos_class, roc_info$active_thresh), res$classes)$per_class_df, options = list(dom = "t"), rownames = FALSE)
  })
  
  output$downloadIpls <- downloadHandler(
    filename = function() paste0("Selected_Variables_", input$varSelAlgo, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      res <- pipelineRes(); req(res, res$ipls_sel); sel_cols <- res$x_cols; axis_vals <- rep(NA, length(sel_cols))
      if (!is.null(res$axis_info)) axis_vals <- res$axis_info$value[match(sel_cols, res$axis_info$column)]
      out_df <- data.frame(Method = input$varSelAlgo, Original_Index = res$ipls_sel, Column_Name = sel_cols, Spectral_Value = axis_vals)
      if (!is.null(res$vs_info) && res$vs_info$diag_type == "nmr_peak") {
        out_df$Pct_of_Ref_Peak <- round(res$vs_info$stat_vec[res$ipls_sel], 4)
      }
      write.csv(out_df, file, row.names = FALSE)
    }
  )
  
  # ============================================================
  # EXPORT AUDITABLE R SCRIPT DOWNLOAD HANDLER
  # ============================================================
  output$downloadRScript <- downloadHandler(
    filename = function() {
      paste0("Chemometrics_Pipeline_", input$modelType, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".R")
    },
    content = function(file) {
      if (input$runBtn == 0) {
        showNotification("Click 'Run Pipeline' first so the active model parameters can be exported.", type = "warning")
      }
      res <- pipelineRes()
      req(res)
      ds_name <- if (!is.null(input$masterFile)) input$masterFile$name else "example_dataset.csv"
      script_txt <- generateAuditableRScript(input, res, ds_name)
      writeLines(script_txt, con = file)
    }
  )
  
  # ============================================================
  # MODEL COMPARISON PANEL LOGIC (WITH KAPPA, CM & ROW DELETION)
  # ============================================================
  compHistory <- reactiveVal(list())
  compRunCounter <- reactiveVal(0L)
  
  snapshotCurrentModel <- function() {
    res <- pipelineRes()
    req(res)
    lv_use <- getActiveLV()
    hist_list <- compHistory()
    run_id <- compRunCounter() + 1L
    compRunCounter(run_id)
    
    prep_str <- paste(c(input$prep1, input$prep2, input$prep3, input$prep4), collapse = " -> ")
    vs_str <- if (input$varSelAlgo == "none") {
      paste0("none (", ncol(res$X_cal), ")")
    } else {
      paste0(input$varSelAlgo, " (", length(res$ipls_sel), "/", length(res$original_x_cols), ")")
    }
    timing_short <- ifelse(res$prep_order == "after", "After Split", "Before Split")
    user_lbl <- trimws(input$compModelName)
    lbl <- if (nzchar(user_lbl)) user_lbl else paste0("Run #", run_id, ": ", res$mode, " | ", timing_short, " | ", prep_str)
    
    if (res$mode == "PLSR") {
      preds <- res$preds_all[, 1, lv_use]; y_true <- res$y_eval
      rmse <- sqrt(mean((y_true - preds)^2)); bias <- mean(preds - y_true)
      sep <- sd(y_true - preds); r2 <- 1 - sum((y_true - preds)^2) / sum((y_true - mean(y_true))^2)
      rpd <- sd(y_true) / rmse; rpiq <- IQR(y_true) / rmse
      
      row_df <- data.frame(
        Run_ID = run_id,
        Label = lbl,
        Mode = "PLS-R",
        Validation = res$eval_label,
        Prep_Timing = timing_short,
        Preprocessing = prep_str,
        Var_Selection = vs_str,
        Active_LV = lv_use,
        RMSEC = round(res$curve_cal[lv_use], 5),
        RMSEP_RMSECV = round(rmse, 5),
        SEP = round(sep, 5),
        Bias = round(bias, 5),
        R2 = round(r2, 5),
        RPD = round(rpd, 5),
        RPIQ = round(rpiq, 5),
        Target_ROC_AUC = NA_real_,
        Macro_ROC_AUC = NA_real_,
        BER = NA_real_,
        Accuracy = NA_real_,
        Kappa = NA_real_,
        Confusion_Matrix = NA_character_,
        stringsAsFactors = FALSE
      )
      curve_data <- list(y_true = y_true, y_pred = preds)
      cm_data <- NULL
      per_class_data <- NULL
    } else {
      roc_info <- plsdaRocInfo()
      scores_mat <- matrix(res$preds_all[, , lv_use, drop = FALSE], nrow = nrow(res$preds_all), ncol = length(res$classes))
      pred_cls <- predictClassesPLSDA(scores_mat, res$classes, roc_info$pos_class, roc_info$active_thresh)
      cm_res <- calcClassMetrics(res$y_eval, pred_cls, res$classes)
      cm_compact <- formatCompactCM(cm_res$cm)
      
      row_df <- data.frame(
        Run_ID = run_id,
        Label = lbl,
        Mode = "PLS-DA",
        Validation = res$eval_label,
        Prep_Timing = timing_short,
        Preprocessing = prep_str,
        Var_Selection = vs_str,
        Active_LV = lv_use,
        RMSEC = round(res$cal_rmse[lv_use], 5),
        RMSEP_RMSECV = round(res$opt_rmse[lv_use], 5),
        SEP = NA_real_,
        Bias = NA_real_,
        R2 = NA_real_,
        RPD = NA_real_,
        RPIQ = NA_real_,
        Target_ROC_AUC = round(roc_info$roc_eval$auc, 5),
        Macro_ROC_AUC = round(roc_info$macro_auc_eval, 5),
        BER = round(cm_res$ber, 5),
        Accuracy = round(cm_res$accuracy, 5),
        Kappa = round(cm_res$kappa, 5),
        Confusion_Matrix = cm_compact,
        stringsAsFactors = FALSE
      )
      curve_data <- list(fpr = roc_info$roc_eval$fpr, tpr = roc_info$roc_eval$tpr, auc = roc_info$roc_eval$auc)
      cm_data <- cm_res$cm
      per_class_data <- cm_res$per_class_df
    }
    
    new_entry <- list(
      run_id = run_id,
      summary = row_df,
      curve = curve_data,
      cm = cm_data,
      per_class_df = per_class_data
    )
    compHistory(c(hist_list, list(new_entry)))
  }
  
  observeEvent(pipelineRes(), {
    if (isTRUE(input$autoLogComp)) {
      snapshotCurrentModel()
    }
  })
  
  observeEvent(input$addCompBtn, {
    snapshotCurrentModel()
  })
  
  # Delete a single run via inline row button
  observeEvent(input$delete_single_run, {
    del_id <- as.integer(input$delete_single_run)
    hist_list <- compHistory()
    if (length(hist_list) == 0) return()
    kept <- Filter(function(x) x$run_id != del_id, hist_list)
    compHistory(kept)
    showNotification(paste0("Removed Run #", del_id, " from comparison."), type = "message", duration = 2)
  })
  
  # Delete multiple selected rows from DT
  observeEvent(input$deleteSelCompBtn, {
    sel_rows <- input$compTable_rows_selected
    hist_list <- compHistory()
    if (length(hist_list) == 0 || length(sel_rows) == 0) {
      showNotification("Select one or more rows in the table first (or click a row's Delete button).", type = "warning", duration = 3)
      return()
    }
    valid_sel <- sel_rows[sel_rows >= 1 & sel_rows <= length(hist_list)]
    if (length(valid_sel) > 0) {
      compHistory(hist_list[-valid_sel])
      showNotification(paste0("Deleted ", length(valid_sel), " selected run(s) from comparison."), type = "message", duration = 2)
    }
  })
  
  observeEvent(input$clearCompBtn, {
    compHistory(list())
    compRunCounter(0L)
  })
  
  compSummaryDF <- reactive({
    hist_list <- compHistory()
    if (length(hist_list) == 0) return(data.frame())
    do.call(rbind, lapply(hist_list, function(x) x$summary))
  })
  
  output$compTable <- renderDT({
    df_c <- compSummaryDF()
    validate(need(nrow(df_c) > 0, "No models logged yet. Click 'Run Pipeline' to automatically add runs here for comparison."))
    del_btns <- vapply(df_c$Run_ID, function(rid) {
      sprintf(
        "<button type='button' class='btn btn-danger btn-sm' style='padding: 2px 8px; font-size: 0.78rem;' onclick=\"event.stopPropagation(); Shiny.setInputValue('delete_single_run', %d, {priority: 'event'});\"><i class='fa fa-trash'></i> Delete</button>",
        rid
      )
    }, character(1))
    disp_df <- cbind(Action = del_btns, df_c)
    datatable(
      disp_df,
      escape = FALSE,
      selection = "multiple",
      options = list(
        pageLength = 10,
        scrollX = TRUE,
        columnDefs = list(list(orderable = FALSE, targets = 0))
      ),
      rownames = FALSE
    )
  })
  
  # Confusion Matrix & Per-Class Comparison Viewer for Logged PLS-DA Runs
  output$compConfusionSectionUI <- renderUI({
    hist_list <- compHistory()
    plsda_runs <- Filter(function(x) x$summary$Mode == "PLS-DA" && !is.null(x$cm), hist_list)
    if (length(plsda_runs) == 0) return(NULL)
    
    run_choices <- setNames(
      vapply(plsda_runs, function(x) as.character(x$run_id), character(1)),
      vapply(plsda_runs, function(x) x$summary$Label, character(1))
    )
    default_1 <- tail(run_choices, 1)
    default_2 <- if (length(run_choices) >= 2) run_choices[length(run_choices) - 1] else "none"
    
    tagList(
      hr(),
      h4(icon("th"), " Confusion Matrix & Kappa Comparison Across Logged PLS-DA Runs"),
      fluidRow(
        column(6, selectInput("compCmRun1", "Primary Run (Confusion Matrix A):", choices = run_choices, selected = default_1)),
        column(6, selectInput("compCmRun2", "Compare With Run (Confusion Matrix B - Optional):", choices = c("None" = "none", run_choices), selected = default_2))
      ),
      fluidRow(
        column(
          6,
          div(
            class = "sci-card",
            uiOutput("compCmHeader1"),
            DTOutput("compCmTable1"),
            br(),
            DTOutput("compPerClassTable1")
          )
        ),
        column(
          6,
          conditionalPanel(
            condition = "input.compCmRun2 != 'none'",
            div(
              class = "sci-card",
              uiOutput("compCmHeader2"),
              DTOutput("compCmTable2"),
              br(),
              DTOutput("compPerClassTable2")
            )
          )
        )
      )
    )
  })
  
  getLoggedRunById <- function(id_str) {
    if (is.null(id_str) || id_str == "none" || id_str == "") return(NULL)
    target_id <- suppressWarnings(as.integer(id_str))
    if (is.na(target_id)) return(NULL)
    matches <- Filter(function(x) x$run_id == target_id, compHistory())
    if (length(matches) == 0) return(NULL)
    matches[[1]]
  }
  
  output$compCmHeader1 <- renderUI({
    entry <- getLoggedRunById(input$compCmRun1)
    req(entry)
    sm <- entry$summary
    tags$div(
      style = "margin-bottom: 8px;",
      tags$strong(sm$Label, style = "color: #1E3A5F;"),
      tags$br(),
      tags$span(
        class = "badge bg-primary",
        sprintf("Accuracy: %.4f | Kappa: %.4f | BER: %.4f", sm$Accuracy, sm$Kappa, sm$BER)
      )
    )
  })
  
  output$compCmTable1 <- renderDT({
    entry <- getLoggedRunById(input$compCmRun1)
    req(entry, entry$cm)
    cm_obj <- entry$cm
    datatable(cbind(Actual_Class = rownames(cm_obj), as.data.frame.matrix(cm_obj)), options = list(dom = "t", scrollX = TRUE), rownames = FALSE)
  })
  
  output$compPerClassTable1 <- renderDT({
    entry <- getLoggedRunById(input$compCmRun1)
    req(entry, entry$per_class_df)
    datatable(entry$per_class_df, options = list(dom = "t", scrollX = TRUE), rownames = FALSE)
  })
  
  output$compCmHeader2 <- renderUI({
    entry <- getLoggedRunById(input$compCmRun2)
    req(entry)
    sm <- entry$summary
    tags$div(
      style = "margin-bottom: 8px;",
      tags$strong(sm$Label, style = "color: #0F766E;"),
      tags$br(),
      tags$span(
        class = "badge bg-success",
        sprintf("Accuracy: %.4f | Kappa: %.4f | BER: %.4f", sm$Accuracy, sm$Kappa, sm$BER)
      )
    )
  })
  
  output$compCmTable2 <- renderDT({
    entry <- getLoggedRunById(input$compCmRun2)
    req(entry, entry$cm)
    cm_obj <- entry$cm
    datatable(cbind(Actual_Class = rownames(cm_obj), as.data.frame.matrix(cm_obj)), options = list(dom = "t", scrollX = TRUE), rownames = FALSE)
  })
  
  output$compPerClassTable2 <- renderDT({
    entry <- getLoggedRunById(input$compCmRun2)
    req(entry, entry$per_class_df)
    datatable(entry$per_class_df, options = list(dom = "t", scrollX = TRUE), rownames = FALSE)
  })
  
  output$downloadCompCsv <- downloadHandler(
    filename = function() paste0("Model_Comparison_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      df_c <- compSummaryDF()
      req(nrow(df_c) > 0)
      write.csv(df_c, file, row.names = FALSE)
    }
  )
  
  output$compMetricSelectUI <- renderUI({
    choices_m <- if (input$modelType == "PLSR") {
      c("RMSEP / RMSECV" = "RMSEP_RMSECV", "R²" = "R2", "RPD" = "RPD", "RPIQ" = "RPIQ", "RMSEC" = "RMSEC")
    } else {
      c("Target ROC-AUC" = "Target_ROC_AUC", "Macro ROC-AUC" = "Macro_ROC_AUC", "Cohen's Kappa" = "Kappa", "Accuracy" = "Accuracy", "Balanced Error Rate (BER)" = "BER", "Dummy RMSE" = "RMSEP_RMSECV")
    }
    selectInput("compMetricCol", "Select Metric to Compare:", choices = choices_m)
  })
  
  output$compBarPlot <- renderPlot({
    df_c <- compSummaryDF()
    req(nrow(df_c) > 0, input$compMetricCol)
    target_mode <- ifelse(input$modelType == "PLSR", "PLS-R", "PLS-DA")
    sub_c <- df_c[df_c$Mode == target_mode, , drop = FALSE]
    validate(need(nrow(sub_c) > 0, paste0("No ", target_mode, " runs logged yet.")))
    
    vals <- sub_c[[input$compMetricCol]]
    pal <- grDevices::hcl.colors(nrow(sub_c), palette = "Dark 3")
    y_lower <- min(0, min(vals, na.rm = TRUE) * 1.15)
    y_upper <- max(vals, na.rm = TRUE) * 1.18
    if (!is.finite(y_lower)) y_lower <- 0
    if (!is.finite(y_upper) || y_upper <= y_lower) y_upper <- y_lower + 1
    bp <- barplot(vals, names.arg = paste0("Run #", sub_c$Run_ID), col = pal, border = "white",
                  ylab = input$compMetricCol, main = paste0("Model Comparison: ", input$compMetricCol),
                  ylim = c(y_lower, y_upper))
    grid(nx = NA, ny = NULL)
    text(x = bp, y = vals, labels = round(vals, 4), pos = ifelse(vals >= 0, 3, 1), cex = 0.9, font = 2)
    legend("topright", legend = sub_c$Label, fill = pal, bty = "n", cex = 0.8)
  })
  
  output$compOverlayPlot <- renderPlot({
    hist_list <- compHistory()
    req(length(hist_list) > 0)
    target_mode <- ifelse(input$modelType == "PLSR", "PLS-R", "PLS-DA")
    matching <- Filter(function(x) x$summary$Mode == target_mode, hist_list)
    validate(need(length(matching) > 0, paste0("No ", target_mode, " runs logged yet.")))
    
    pal <- grDevices::hcl.colors(length(matching), palette = "Dark 3")
    if (target_mode == "PLS-DA") {
      plot(c(0, 1), c(0, 1), type = "n", xlab = "1 - Specificity (FPR)", ylab = "Sensitivity (TPR)",
           main = "Overlayed ROC Curves Across Logged Models")
      abline(0, 1, lty = 2, col = "gray60")
      leg_txt <- character(length(matching))
      for (i in seq_along(matching)) {
        cv <- matching[[i]]$curve
        sm <- matching[[i]]$summary
        lines(cv$fpr, cv$tpr, lwd = 2.4, col = pal[i])
        leg_txt[i] <- sprintf("%s (AUC=%.3f, K=%.3f)", sm$Label, cv$auc, sm$Kappa)
      }
      legend("bottomright", legend = leg_txt, col = pal, lwd = 2.4, cex = 0.8, bty = "n")
      grid()
    } else {
      all_y <- unlist(lapply(matching, function(x) c(x$curve$y_true, x$curve$y_pred)))
      lims <- range(all_y, na.rm = TRUE)
      plot(lims, lims, type = "n", xlab = "Measured Y", ylab = "Predicted Y",
           main = "Overlayed Predicted vs. Measured Across Logged Models")
      abline(0, 1, lty = 2, col = "gray50", lwd = 2)
      leg_txt <- character(length(matching))
      for (i in seq_along(matching)) {
        cv <- matching[[i]]$curve
        sm <- matching[[i]]$summary
        points(cv$y_true, cv$y_pred, pch = 16, col = adjustcolor(pal[i], 0.65))
        abline(lm(cv$y_pred ~ cv$y_true), col = pal[i], lwd = 2)
        leg_txt[i] <- sprintf("%s (R2=%.3f, RMSE=%.3f)", sm$Label, sm$R2, sm$RMSEP_RMSECV)
      }
      legend("topleft", legend = leg_txt, col = pal, lwd = 2, pch = 16, cex = 0.8, bty = "n")
      grid()
    }
  })
  
  # ============================================================
  # TAB 8: LIVE PIPELINE AUDIT & PREPROCESSING REFERENCE TABLE
  # ============================================================
  output$activePrepAuditUI <- renderUI({
    steps <- c(input$prep1, input$prep2, input$prep3, input$prep4)
    step_labels <- vapply(steps, function(m) names(prep_choices)[match(m, prep_choices)], character(1))
    is_dep <- steps %in% DATASET_DEPENDENT_METHODS
    affected_steps <- step_labels[is_dep]
    invariant_steps <- step_labels[!is_dep & steps != "none"]
    
    card_cls <- if (input$prepOrder == "after") "sci-card-leakfree" else "sci-card-global"
    status_title <- if (input$prepOrder == "after") {
      "Current Pipeline Status: Leak-Free Execution (After Splitting)"
    } else {
      "Current Pipeline Status: Global Execution (Before Splitting)"
    }
    
    affected_msg <- if (length(affected_steps) > 0) {
      paste(affected_steps, collapse = "; ")
    } else {
      "None (All currently selected steps are sample-wise / row-wise and yield identical numbers before or after splitting)."
    }
    
    invariant_msg <- if (length(invariant_steps) > 0) {
      paste(invariant_steps, collapse = "; ")
    } else {
      "None"
    }
    
    div(
      class = card_cls,
      h5(icon("stethoscope"), " ", status_title, style = "font-weight: 700; margin-bottom: 8px;"),
      p(strong("Steps Sensitive to Split Timing (Dataset-Dependent): "), affected_msg),
      p(strong("Steps Invariant to Split Timing (Sample-Wise): "), invariant_msg, style = "margin-bottom: 0;")
    )
  })
  
  output$prepCatalogTable <- renderDT({
    disp_df <- prep_catalog_df[, c("Method_Name", "Category", "Split_Sensitivity", "R_Implementation", "Mathematical_Mechanism_and_Use")]
    names(disp_df) <- c("Preprocessing Method", "Category", "Split Timing Sensitivity", "R Implementation", "Mathematical Mechanism & Analytical Use")
    datatable(
      disp_df,
      options = list(pageLength = 25, scrollX = TRUE, dom = "ftip"),
      rownames = FALSE
    ) %>%
      formatStyle(
        "Split Timing Sensitivity",
        backgroundColor = styleEqual(
          c("AFFECTED (Dataset-Dependent)", "Invariant (Sample-Wise)"),
          c("#FEF3C7", "#CCFBF1")
        ),
        fontWeight = "bold"
      )
  })
}

shinyApp(ui = ui, server = server)