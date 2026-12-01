
model_performance <- function(observed, predicted, na.rm = TRUE) {
  # Check inputs
  if (!is.numeric(observed) || !is.numeric(predicted)) {
    stop("'observed' and 'predicted' must be numeric vectors.")
  }
  
  if (length(observed) != length(predicted)) {
    stop("'observed' and 'predicted' must have the same length.")
  }
  
  # Retain complete observed-predicted pairs
  if (na.rm) {
    keep <- is.finite(observed) & is.finite(predicted)
    observed  <- observed[keep]
    predicted <- predicted[keep]
  } else if (any(!is.finite(observed)) ||
             any(!is.finite(predicted))) {
    stop("Missing or non-finite values are present.")
  }
  
  n <- length(observed)
  
  if (n < 2L) {
    stop("At least two complete observed-predicted pairs are required.")
  }
  
  # Residuals are defined as predicted minus observed.
  # Positive MBE therefore indicates model overprediction.
  residuals <- predicted - observed
  
  # Error metrics
  rmse <- sqrt(mean(residuals^2))
  mae  <- mean(abs(residuals))
  mbe  <- mean(residuals)
  
  # Pearson correlation
  if (sd(observed) == 0 || sd(predicted) == 0) {
    pearson_r <- NA_real_
    r_squared <- NA_real_
  } else {
    pearson_r <- cor(observed,predicted,method = "pearson")
    r_squared <- pearson_r^2
  }
  
  # Nash-Sutcliffe efficiency
  nse_denominator <- sum((observed - mean(observed))^2)
  if (nse_denominator == 0) {
    nse <- NA_real_
  } else {
    nse <- 1 -
      sum((predicted - observed)^2) /
      nse_denominator
  }
  
  # Kling-Gupta efficiency, original 2009 formulation
  # r     = Pearson correlation
  # alpha = ratio of predicted to observed standard deviations
  # beta  = ratio of predicted to observed means
  
  mean_observed <- mean(observed)
  mean_predicted <- mean(predicted)
  
  if (
    is.na(pearson_r) ||
    sd(observed) == 0 ||
    mean_observed == 0
  ) {
    alpha <- NA_real_
    beta  <- NA_real_
    kge   <- NA_real_
  } else {
    alpha <- sd(predicted) / sd(observed)
    beta  <- mean_predicted / mean_observed
    
    kge <- 1 - sqrt(
      (pearson_r - 1)^2 +
        (alpha - 1)^2 +
        (beta - 1)^2
    )
  }
  
  # Return named output
  data.frame(
    n          = n,
    RMSE       = rmse,
    MAE        = mae,
    MBE        = mbe,
    Pearson_r  = pearson_r,
    R_squared  = r_squared,
    NSE        = nse,
    KGE        = kge,
    KGE_alpha  = alpha,
    KGE_beta   = beta,
    row.names  = NULL
  )
}

sum_fun <- function(x) {
  x <- x[is.finite(x)]
  
  data.frame(
    n = length(x),
    mean = mean(x),
    median = median(x),
    q25 = unname(quantile(x, 0.25)),
    q75 = unname(quantile(x, 0.75)),
    minimum = min(x),
    maximum = max(x),
    frequency_20 = 100 * sum(x >= 20)/length(x),
    frequency_40 = 100 * sum(x >= 40)/length(x)
  )
}


stage_to_storage <- function(stage,
                             sav = c43res_sav,
                             stage_col = "stg_mNGVD",
                             volume_col = "volume_hm3",
                             rule = 2) {
  
  approx(
    x = sav[[stage_col]],
    y = sav[[volume_col]],
    xout = stage,
    rule = rule
  )$y
}



persistent_baseline <- function(date, chl,
                                window = 61,
                                prob = 0.20,
                                spar = 0.60) {
  
  stopifnot(length(date) == length(chl))
  stopifnot(window %% 2 == 1)
  
  o <- order(date)
  date <- as.Date(date[o])
  chl  <- chl[o]
  
  n <- length(chl)
  half_window <- floor(window / 2)
  
  lower_q <- rep(NA_real_, n)
  
  for (i in seq_len(n)) {
    
    lo <- max(1, i - half_window)
    hi <- min(n, i + half_window)
    
    x <- chl[lo:hi]
    x <- x[is.finite(x)]
    
    if (length(x) >= ceiling(window * 0.50)) {
      lower_q[i] <- as.numeric(
        quantile(x, probs = prob, na.rm = TRUE, type = 8)
      )
    }
  }
  
  ok <- is.finite(lower_q)
  
  fit <- smooth.spline(
    x = as.numeric(date[ok]),
    y = lower_q[ok],
    spar = spar
  )
  
  baseline <- predict(
    fit,
    x = as.numeric(date)
  )$y
  
  baseline_raw <- baseline
  baseline <- pmax(0, pmin(baseline, chl))
  bloom_excess <- pmax(0, chl - baseline)
  
  data.frame(
    date = date,
    chlorophyll = chl,
    lower_quantile = lower_q,
    baseline_raw = baseline_raw,
    baseline = baseline,
    bloom_excess = bloom_excess,
    bloom_fraction = ifelse(
      chl > 0,
      bloom_excess / chl,
      0
    )
  )
}
