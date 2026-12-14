# =====================================================================
# CRITICAL VALUES OF FIVE UNIT ROOT TESTS WITH THE SAME AIC GRID SEARCH
# AS THE EMPIRICAL ANALYSIS (Table 1)
#
#   ADF and ARNN-ADF: lag length p
#   FADF:             frequency k and lag length p
#   ADF-SB:           break date T_B and lag length p
#   FADF-SB:          k, T_B and p
#   p = 1, ..., p_max, with p_max = int{12 (T/100)^(1/4)} (Schwert, 1989) = 17
#   k = 1, 2, 3;  T_B in [0.15T, 0.85T]
#
# Each simulated random walk is analysed EXACTLY like the real data:
# the regression functions, the AIC, the grid search and the final model
# are copied from "5. R-code for empirical analysis ... (d) grid search.R".
# Because k, T_B and p are chosen by AIC in every replication, each test
# has ONE set of 1%, 5% and 10% critical values.
# =====================================================================

# Set Working Directory (WD)
setwd("C:/R/arnn")

# ---------------------------------------------------------------------
# PART 0: Settings
# ---------------------------------------------------------------------
quick_test    <- FALSE           # TRUE: 10 replications to check the code and the time
n_obs         <- 428            # sample size of the study
n_simulations <- if (quick_test) 10 else 1000
p_max         <- floor(12 * (n_obs / 100)^(1/4))   # Schwert (1989): 17 for T = 428
k_values      <- c(1, 2, 3)     # Fourier frequencies
trim          <- 0.15           # 15% trimming: TB in [0.15T, 0.85T]
percentiles   <- c(0.01, 0.05, 0.10)

# Tests to simulate. ADF-SB and FADF-SB take by far the longest time,
# so they can be run separately, e.g. tests_to_run <- c("ADF", "FADF", "ARNN_ADF")
tests_to_run  <- c("ADF", "FADF", "ADF_SB", "FADF_SB", "ARNN_ADF")

out_file      <- "C:/R/arnn/cv_aic_grid_tstats.csv"   # all simulated t-statistics (saved as it runs)

# ---------------------------------------------------------------------
# PART 1: Data Generating Process (DGP) for Unit Root Null Hypothesis
# ---------------------------------------------------------------------
# Generates a pure random walk: y_t = y_{t-1} + u_t
simulate_unit_root_dgp <- function(n, rho = 1) {
  u <- rnorm(n, mean = 0, sd = 1)
  y <- numeric(n)
  y[1] <- u[1]
  for (t in 2:n) {
    y[t] <- rho * y[t-1] + u[t]
  }
  return(y)
}

# ---------------------------------------------------------------------
# PART 2: Functions copied from the empirical code
# ---------------------------------------------------------------------
# AIC of an lm() model (K = number of coefficients)
aic_lm <- function(mod) {
  e    <- mod$residuals
  nobs <- length(e)
  K    <- length(coef(mod))            # number of estimated coefficients
  ssr  <- sum(e^2)
  log(ssr / nobs) + 2 * K / nobs
}

# Data for a given lag length LL
#   start = p_max + 2 during the grid search (same sample for all models)
#   start = LL + 2    for the final estimation
prep_data <- function(y, LL, start) {
  n     <- length(y)
  dy    <- c(NA, diff(y))              # dy[t] = y[t] - y[t-1]
  tt    <- 1:n
  idx   <- start:n
  lags  <- matrix(sapply(1:LL, function(i) dy[idx - i]), ncol = LL)  # dy_{t-1}, ..., dy_{t-LL}
  list(n = n, tt = tt, idx = idx,
       y_dep = dy[idx], trend = tt[idx], ylag = y[idx - 1], lags = lags)
}

# --- 1. Standard ADF ---
reg_adf <- function(y, LL, start) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  lm(y_dep ~ trend + ylag + lags)
}

# --- 2. Fourier ADF (FADF) ---
reg_fadf <- function(y, LL, start, k) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  sinf <- sin((2 * pi * d$tt * k) / d$n)[d$idx]
  cosf <- cos((2 * pi * d$tt * k) / d$n)[d$idx]
  lm(y_dep ~ trend + sinf + cosf + ylag + lags)
}

# --- 3. ADF with Structural Break (ADF-SB) ---
reg_adf_sb <- function(y, LL, start, TB) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  dbp <- as.numeric(d$tt[d$idx] == TB + 1)   # pulse at TB + 1 (Perron, 1989)
  du  <- as.numeric(d$tt[d$idx] >  TB)       # level shift after TB
  lm(y_dep ~ trend + dbp + du + ylag + lags)
}

# --- 4. Fourier ADF with Structural Break (FADF-SB) ---
reg_fadf_sb <- function(y, LL, start, k, TB) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  sinf <- sin((2 * pi * d$tt * k) / d$n)[d$idx]
  cosf <- cos((2 * pi * d$tt * k) / d$n)[d$idx]
  dbp  <- as.numeric(d$tt[d$idx] == TB + 1)
  du   <- as.numeric(d$tt[d$idx] >  TB)
  lm(y_dep ~ trend + sinf + cosf + dbp + du + ylag + lags)
}

# --- 5. ARNN-ADF ---
reg_arnn <- function(y, LL, start) {
  d <- prep_data(y, LL, start)
  y_dep <- d$y_dep; trend <- d$trend; ylag <- d$ylag; lags <- d$lags
  y1y1   <- ylag * ylag
  y1y1y1 <- y1y1 * ylag
  lm(y_dep ~ trend + ylag + y1y1 + y1y1y1 + lags)
}

# t-statistic on y_{t-1} (the unit root test statistic)
t_ylag <- function(mod) summary(mod)$coefficients["ylag", "t value"]

# Grid search (Table 1): choose LL, k and TB by minimum AIC
grid_search <- function(y, test) {
  n        <- length(y)
  start    <- p_max + 2                                   # common sample
  k_grid   <- if (test %in% c("FADF", "FADF_SB")) k_values else NA
  TB_grid  <- if (test %in% c("ADF_SB", "FADF_SB")) floor(trim * n):ceiling((1 - trim) * n) else NA

  best <- list(aic = Inf)
  for (LL in 1:p_max) {
    for (k in k_grid) {
      for (TB in TB_grid) {
        mod <- switch(test,
          ADF      = reg_adf(y, LL, start),
          FADF     = reg_fadf(y, LL, start, k),
          ADF_SB   = reg_adf_sb(y, LL, start, TB),
          FADF_SB  = reg_fadf_sb(y, LL, start, k, TB),
          ARNN_ADF = reg_arnn(y, LL, start))
        a <- aic_lm(mod)
        if (a < best$aic) best <- list(aic = a, LL = LL, k = k, TB = TB)
      }
    }
  }
  best
}

# Final model with the selected LL, k and TB (all available observations)
final_model <- function(y, test, sel) {
  start <- sel$LL + 2
  switch(test,
    ADF      = reg_adf(y, sel$LL, start),
    FADF     = reg_fadf(y, sel$LL, start, sel$k),
    ADF_SB   = reg_adf_sb(y, sel$LL, start, sel$TB),
    FADF_SB  = reg_fadf_sb(y, sel$LL, start, sel$k, sel$TB),
    ARNN_ADF = reg_arnn(y, sel$LL, start))
}

# ---------------------------------------------------------------------
# PART 3: Unit Root Test Statistic Calculators
#   For each test: grid search by AIC, then the t-value of the final model,
#   exactly as for the real unemployment data.
# ---------------------------------------------------------------------
get_adf_stats <- function(y, tests) {
  out <- c()
  for (test in tests) {
    sel <- grid_search(y, test)
    mod <- final_model(y, test, sel)
    out[paste0(test, "_t")]  <- t_ylag(mod)
    out[paste0(test, "_LL")] <- sel$LL          # selected lag length
    out[paste0(test, "_k")]  <- sel$k           # selected frequency (NA if none)
    out[paste0(test, "_TB")] <- sel$TB          # selected break date (NA if none)
  }
  out
}

# ---------------------------------------------------------------------
# PART 4: Monte Carlo simulation
# ---------------------------------------------------------------------
set.seed(123)
if (file.exists(out_file)) file.remove(out_file)

cat("========================================================\n")
cat(" CRITICAL VALUES WITH AIC GRID SEARCH (n =", n_obs, ", p_max =", p_max, ")\n")
cat("========================================================\n")

sim_results <- NULL
t0 <- Sys.time()
for (i in 1:n_simulations) {
  # Generate unit root series (H0)
  y <- simulate_unit_root_dgp(n_obs, rho = 1)

  # All five tests with the AIC grid search
  r <- get_adf_stats(y, tests_to_run)
  sim_results <- rbind(sim_results, r)

  # Save each replication as it is finished (nothing is lost if R stops)
  write.table(t(r), out_file, sep = ",", row.names = FALSE,
              col.names = (i == 1), append = (i > 1))

  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  if (i %% 10 == 0 || i == 1)
    cat(sprintf("replication %d of %d: %.1f minutes (about %.0f minutes left)\n",
                i, n_simulations, el, el / i * (n_simulations - i)))
}

# ---------------------------------------------------------------------
# PART 5: Critical values (1%, 5%, 10% quantiles of the t-statistics)
# ---------------------------------------------------------------------
cv_rows <- list()
for (test in tests_to_run) {
  q <- quantile(sim_results[, paste0(test, "_t")], probs = percentiles, na.rm = TRUE, names = FALSE)
  cv_rows[[test]] <- data.frame(test = test, "1%" = q[1], "5%" = q[2], "10%" = q[3],
                                reps = nrow(sim_results), check.names = FALSE)
}
cv_table <- do.call(rbind, cv_rows)
rownames(cv_table) <- NULL

cat("\n=== Critical values (k, T_B and p selected by AIC, as in the empirical analysis) ===\n")
cv_print <- cv_table
cv_print[, 2:4] <- round(cv_print[, 2:4], 3)
print(cv_print, row.names = FALSE)
write.csv(cv_table, "C:/R/arnn/cv_aic_grid.csv", row.names = FALSE)

# How often each lag length was selected (for information)
cat("\n=== Selected lag length p (share of replications) ===\n")
for (test in tests_to_run) {
  cat(test, ": ")
  print(round(table(factor(sim_results[, paste0(test, "_LL")], levels = 1:p_max)) / nrow(sim_results), 3))
}

cat("\nDone. Critical values saved to cv_aic_grid.csv;",
    "all t-statistics saved to cv_aic_grid_tstats.csv\n")
