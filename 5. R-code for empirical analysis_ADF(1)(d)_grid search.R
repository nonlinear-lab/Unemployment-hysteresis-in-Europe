# Load required libraries
library(lmtest)

# Set Working Directory (WD)
setwd("C:/R/arnn")

# LOAD DATA
my_data   <- read.csv("OECD(1).csv")
my_data   <- my_data[, c("France","Germany","UK","US")]
countries <- colnames(my_data)

# ---------------------------------------------------------------------
# PART 1: Grid settings (Table 2)
# ---------------------------------------------------------------------
p_max    <- 17                # Schwert (1989): floor(12 * (428/100)^(1/4)) = 17
k_values <- c(1, 2, 3)        # Fourier frequencies
trim     <- 0.15              # 15% trimming: TB in [0.15T, 0.85T]

start_year  <- 1991           # first observation: 1991M01
start_month <- 1

# ---------------------------------------------------------------------
# PART 2: Critical values from Table 4 (T = 428; columns: 1%, 5%, 10%)
# ---------------------------------------------------------------------
cv <- list(
  ADF  = c(-4.036, -3.450, -3.168),
  ARNN = c(-3.532, -2.863, -2.472),
  FADF = rbind(                                   # rows: k = 1, 2, 3
    c(-4.827, -4.293, -4.037),
    c(-4.665, -4.011, -3.704),
    c(-4.279, -3.733, -3.429)),
  ADF_SB = rbind(                                 # rows: lambda = 0.1, ..., 0.9
    c(-4.265, -3.680, -3.372),
    c(-4.266, -3.758, -3.446),
    c(-4.315, -3.747, -3.472),
    c(-4.229, -3.708, -3.409),
    c(-4.265, -3.699, -3.395),
    c(-4.303, -3.731, -3.438),
    c(-4.361, -3.798, -3.493),
    c(-4.349, -3.777, -3.495),
    c(-4.265, -3.664, -3.356)),
  FADF_SB = list(                                 # one matrix per k; rows: lambda = 0.1, ..., 0.9
    rbind(  # k = 1
      c(-5.013, -4.493, -4.230),
      c(-5.022, -4.481, -4.191),
      c(-5.031, -4.499, -4.203),
      c(-4.974, -4.509, -4.205),
      c(-5.003, -4.498, -4.221),
      c(-5.071, -4.488, -4.210),
      c(-5.080, -4.518, -4.233),
      c(-5.086, -4.515, -4.215),
      c(-5.087, -4.525, -4.231)),
    rbind(  # k = 2
      c(-4.907, -4.295, -3.980),
      c(-4.959, -4.361, -4.079),
      c(-5.020, -4.387, -4.079),
      c(-4.894, -4.261, -3.930),
      c(-4.851, -4.148, -3.832),
      c(-4.867, -4.241, -3.943),
      c(-4.878, -4.333, -4.051),
      c(-4.936, -4.335, -4.062),
      c(-4.835, -4.293, -3.972)),
    rbind(  # k = 3
      c(-4.629, -3.977, -3.665),
      c(-4.704, -4.110, -3.770),
      c(-4.762, -4.172, -3.844),
      c(-4.684, -4.085, -3.796),
      c(-4.712, -4.150, -3.809),
      c(-4.776, -4.157, -3.830),
      c(-4.789, -4.156, -3.855),
      c(-4.689, -4.052, -3.752),
      c(-4.654, -4.034, -3.706)))
)

# ---------------------------------------------------------------------
# PART 3: AIC of an lm() model (your formula, with K = number of coefficients)
# ---------------------------------------------------------------------
aic_lm <- function(mod) {
  e    <- mod$residuals
  nobs <- length(e)
  K    <- length(coef(mod))            # number of estimated coefficients
  ssr  <- sum(e^2)
  log(ssr / nobs) + 2 * K / nobs
}

# ---------------------------------------------------------------------
# PART 4: The five test regressions for a given lag length LL,
#         frequency k and breakpoint TB (same models as before)
#   start = first observation used:
#     start = p_max + 2 during the grid search (same sample for all models)
#     start = LL + 2    for the final estimation
# ---------------------------------------------------------------------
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

# ---------------------------------------------------------------------
# PART 5: Grid search (Table 2): choose LL, k and TB by minimum AIC
# ---------------------------------------------------------------------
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

# Critical values for the selected k and TB (nearest lambda in Table 4)
get_cv <- function(test, k, TB, n) {
  if (test == "ADF")      return(cv$ADF)
  if (test == "ARNN_ADF") return(cv$ARNN)
  if (test == "FADF")     return(cv$FADF[k, ])
  j <- min(max(round(10 * TB / n), 1), 9)                 # nearest lambda in 0.1, ..., 0.9
  if (test == "ADF_SB")   return(cv$ADF_SB[j, ])
  if (test == "FADF_SB")  return(cv$FADF_SB[[k]][j, ])
}

# Calendar date of observation t (monthly data)
obs_date <- function(t) {
  m <- (start_month - 1) + (t - 1)
  sprintf("%dM%02d", start_year + m %/% 12, m %% 12 + 1)
}

# ---------------------------------------------------------------------
# PART 6: Run the tests for each country
# ---------------------------------------------------------------------
tests   <- c("ADF", "FADF", "ADF_SB", "FADF_SB", "ARNN_ADF")
results <- list()

for (country in countries) {
  y <- na.omit(my_data[[country]])          # drop NAs (only at the start or end of the sample)
  n <- length(y)
  cat("\n=====", country, " (T =", n, ") =====\n")

  for (test in tests) {
    sel <- grid_search(y, test)
    mod <- final_model(y, test, sel)
    t_stat <- t_ylag(mod)
    cvs    <- get_cv(test, sel$k, sel$TB, n)
    stars  <- if (t_stat < cvs[1]) "***" else if (t_stat < cvs[2]) "**" else if (t_stat < cvs[3]) "*" else ""

    # Residual diagnostics (12 lags = one year)
    lb <- Box.test(mod$residuals, lag = 12, type = "Ljung-Box")
    bg <- bgtest(mod, order = 12)

    cat(sprintf("%-9s t = %7.3f %-3s  LL = %2d  k = %s  break = %s\n",
                test, t_stat, stars, sel$LL,
                ifelse(is.na(sel$k), "-", sel$k),
                ifelse(is.na(sel$TB), "-", obs_date(sel$TB))))

    results[[length(results) + 1]] <- data.frame(
      country = country, test = test,
      t_stat = round(t_stat, 3), signif = stars,
      LL = sel$LL,
      k  = ifelse(is.na(sel$k), NA, sel$k),
      TB = ifelse(is.na(sel$TB), NA, sel$TB),
      break_date = ifelse(is.na(sel$TB), "", obs_date(sel$TB)),
      lambda = ifelse(is.na(sel$TB), NA, round(sel$TB / n, 3)),
      cv_1 = cvs[1], cv_5 = cvs[2], cv_10 = cvs[3],
      LB12_p = round(lb$p.value, 3), BG12_p = round(bg$p.value, 3))
  }
}

# All countries in one table
results_table <- do.call(rbind, results)
print(results_table)
write.csv(results_table, "C:/R/arnn/unit_root_results_grid.csv", row.names = FALSE)

# Notes:
# *** / ** / * : unit root rejected at the 1% / 5% / 10% level (Table 4)
# TB: last observation before the break; the level shift starts at TB + 1
# LB12_p, BG12_p: p-values of Ljung-Box and Breusch-Godfrey tests (12 lags)
