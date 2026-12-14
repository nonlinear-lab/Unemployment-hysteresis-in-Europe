# =====================================================================
# RESPONSE SURFACE FOR THE CRITICAL VALUES OF FIVE UNIT ROOT TESTS
# (built on the user's critical-value code; MacKinnon 1996, 2010)
#
# Step 1: For each sample size n, run 20 experiments. Each experiment
#         simulates n_simulations random walks and gives one estimate
#         of the 1%, 5% and 10% critical values.
#         10 sample sizes x 20 experiments = 200 observations per test.
# Step 2: Response surface regression for every test (and k, omega) and
#         every level:
#           q = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3 + e
#         T = n - 2 = number of observations in the test regression
# Step 3: Output of theta_inf, theta_1, theta_2, theta_3 and the
#         critical values for n = 428
#
# Note: omega = break fraction (lambda) as in the original code, so the
#       response surface coefficients are called theta to avoid confusion.
# =====================================================================

setwd("C:/R/arnn")
set.seed(123)

# ---------------------------------------------------------------------
# PART 0: Settings
# ---------------------------------------------------------------------
quick_test    <- FALSE        # TRUE: short check run; FALSE: full run for the paper
n_values      <- c(50, 75, 100, 150, 200, 300, 400, 500, 750, 1000)   # 10 sample sizes
n_exp         <- if (quick_test) 2   else 20    # experiments per sample size
n_simulations <- if (quick_test) 200 else 1000  # replications per experiment (5000 is better)
k_values      <- 1:3
omega_values  <- seq(0.1, 0.9, by = 0.1)
percentiles   <- c(0.01, 0.05, 0.10)
n_target      <- 428

sim_file       <- "C:/R/arnn/rs_experiments.csv"
run_simulation <- TRUE       # FALSE: skip Step 1 and use the saved file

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
# PART 2: List of the 41 test versions
#   ADF (1), FADF k = 1-3 (3), ADF-SB omega = 0.1-0.9 (9),
#   FADF-SB k x omega (27), ARNN-ADF (1)
# ---------------------------------------------------------------------
g <- expand.grid(k = k_values, omega = omega_values)
specs <- rbind(
  data.frame(name = "ADF", test = "ADF", k = NA, omega = NA),
  data.frame(name = sprintf("FADF_k%d", k_values), test = "FADF",
             k = k_values, omega = NA),
  data.frame(name = sprintf("ADF_SB_w%.1f", omega_values), test = "ADF_SB",
             k = NA, omega = omega_values),
  data.frame(name = sprintf("FADF_SB_k%d_w%.1f", g$k, g$omega), test = "FADF_SB",
             k = g$k, omega = g$omega),
  data.frame(name = "ARNN_ADF", test = "ARNN_ADF", k = NA, omega = NA)
)

# ---------------------------------------------------------------------
# PART 3: Unit Root Test Statistic Calculators
#   Same lm() regressions and t-values as get_adf_stats() in the original
#   code. All k and omega are computed for the same simulated series.
# ---------------------------------------------------------------------
get_all_stats <- function(y, LL_fix = 1) {
  n <- length(y)
  dy <- diff(y)
  tt <- 1:n
  idx1 <- (LL_fix + 2):n
  idx2 <- (LL_fix + 1):(n-1)
  idx3 <- (LL_fix + 0):(n-2)
  y_dep <- dy[idx2]

  out <- setNames(numeric(nrow(specs)), specs$name)

  # --- 1. Standard ADF ---
  mod1 <- lm(y_dep~tt[idx1]+y[idx2]+dy[idx3])
  out["ADF"] <- summary(mod1)$coefficients[3, "t value"]

  # --- 2. Fourier ADF (FADF) for k = 1, 2, 3 ---
  for (k in k_values) {
    sinf <- sin((2 * pi * tt * k) / n)
    cosf <- cos((2 * pi * tt * k) / n)
    mod2 <- lm(y_dep~tt[idx1]+sinf[idx1]+cosf[idx1]+y[idx2]+dy[idx3])
    out[sprintf("FADF_k%d", k)] <- summary(mod2)$coefficients[5, "t value"]
  }

  for (omega in omega_values) {
    ddd <- floor(omega * n)
    dbp <- rep(0, n)
    if (ddd >= 1 && ddd <= n) dbp[ddd+1] <- 1
    du <- rep(0, n)
    if (ddd >= 1 && ddd < n) du[(ddd + 1):n] <- 1

    # --- 3. ADF with Structural Break (ADF-SB) for omega ---
    mod3 <- lm(y_dep~tt[idx1]+dbp[idx1]+du[idx1]+y[idx2]+dy[idx3])
    out[sprintf("ADF_SB_w%.1f", omega)] <- summary(mod3)$coefficients[5, "t value"]

    # --- 4. Fourier ADF with Structural Break (FADF-SB) for k and omega ---
    for (k in k_values) {
      sinf <- sin((2 * pi * tt * k) / n)
      cosf <- cos((2 * pi * tt * k) / n)
      mod4 <- lm(y_dep~tt[idx1]+sinf[idx1]+cosf[idx1]+dbp[idx1]+du[idx1]+y[idx2]+dy[idx3])
      out[sprintf("FADF_SB_k%d_w%.1f", k, omega)] <- summary(mod4)$coefficients[7, "t value"]
    }
  }

  # --- 5. ARNN-ADF ---
  y1     <- y[idx2]
  y1y1   <- y1 * y1
  y1y1y1 <- y1y1 * y1
  mod5 <- lm(y_dep~tt[idx1]+y1+y1y1+y1y1y1+dy[idx3])
  out["ARNN_ADF"] <- summary(mod5)$coefficients[3, "t value"]

  out
}

# ---------------------------------------------------------------------
# STEP 1: 20 experiments for each sample size
#   Each experiment: n_simulations random walks -> 1%, 5%, 10% quantiles
# ---------------------------------------------------------------------
if (run_simulation) {
  if (file.exists(sim_file)) file.remove(sim_file)
  cat("========================================================\n")
  cat(" STEP 1: MONTE CARLO EXPERIMENTS FOR THE RESPONSE SURFACE\n")
  cat("========================================================\n")
  for (n in n_values) {
    t0 <- Sys.time()
    for (ex in 1:n_exp) {
      # rows = replications, columns = 41 test versions
      sim_results <- t(replicate(n_simulations, get_all_stats(simulate_unit_root_dgp(n))))
      cv_matrix   <- apply(sim_results, 2, quantile, probs = percentiles, names = FALSE)
      df <- data.frame(n = n, T_reg = n - 2, experiment = ex, specs,
                       q01 = cv_matrix[1, ], q05 = cv_matrix[2, ], q10 = cv_matrix[3, ])
      write.table(df, sim_file, sep = ",", row.names = FALSE,
                  col.names = !file.exists(sim_file), append = file.exists(sim_file))
    }
    cat(sprintf("n = %4d: %d experiments done (%.1f minutes)\n", n, n_exp,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
}

# ---------------------------------------------------------------------
# STEP 2: Response surface regressions
#   q = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3 + e
#   one regression per test version (41) and level (3) = 123 regressions,
#   each with 10 sample sizes x 20 experiments = 200 observations
# ---------------------------------------------------------------------
sim <- read.csv(sim_file, stringsAsFactors = FALSE)
level_cols <- c(q01 = "1%", q05 = "5%", q10 = "10%")

coef_rows <- list()
for (nm in specs$name) {
  d <- sim[sim$name == nm, ]
  for (lc in names(level_cols)) {
    fit <- lm(d[[lc]] ~ I(1 / T_reg) + I(1 / T_reg^2) + I(1 / T_reg^3), data = d)
    b   <- coef(fit)
    se  <- summary(fit)$coefficients[, 2]
    coef_rows[[length(coef_rows) + 1]] <- data.frame(
      name = nm, test = d$test[1], k = d$k[1], omega = d$omega[1],
      level = level_cols[[lc]],
      theta_inf = b[1], theta_1 = b[2], theta_2 = b[3], theta_3 = b[4],
      se_theta_inf = se[1], R2 = summary(fit)$r.squared, obs = nrow(d))
  }
}
rs_coef <- do.call(rbind, coef_rows)
rownames(rs_coef) <- NULL
write.csv(rs_coef, "C:/R/arnn/rs_coefficients.csv", row.names = FALSE)

# ---------------------------------------------------------------------
# STEP 3a: OUTPUT - theta_inf, theta_1, theta_2, theta_3 for each test
# ---------------------------------------------------------------------
rs_show <- rs_coef
num_cols <- c("theta_inf", "theta_1", "theta_2", "theta_3", "se_theta_inf", "R2")
rs_show[, num_cols] <- round(rs_show[, num_cols], 4)

show_cols <- list(
  ADF      = c("level", num_cols, "obs"),
  FADF     = c("k", "level", num_cols, "obs"),
  ADF_SB   = c("omega", "level", num_cols, "obs"),
  FADF_SB  = c("k", "omega", "level", num_cols, "obs"),
  ARNN_ADF = c("level", num_cols, "obs"))

for (tst in names(show_cols)) {
  cat("\n==============================================================\n")
  cat(" Response surface coefficients:", tst, "\n")
  cat(" q(T) = theta_inf + theta_1/T + theta_2/T^2 + theta_3/T^3\n")
  cat("==============================================================\n")
  print(rs_show[rs_show$test == tst, show_cols[[tst]]], row.names = FALSE)
}
write.csv(rs_show, "C:/R/arnn/rs_coefficients_rounded.csv", row.names = FALSE)

# ---------------------------------------------------------------------
# STEP 3b: Critical values for n = 428 from the response surfaces,
#          compared with the direct simulation (Table 5 / Table A1)
# ---------------------------------------------------------------------
rs_cv <- function(nm, n, level) {
  r <- rs_coef[rs_coef$name == nm & rs_coef$level == level, ]
  T <- n - 2
  r$theta_inf + r$theta_1 / T + r$theta_2 / T^2 + r$theta_3 / T^3
}

table5_5pct <- c(
  ADF = -3.450, FADF_k1 = -4.293, FADF_k2 = -4.011, FADF_k3 = -3.733,
  setNames(c(-3.680, -3.758, -3.747, -3.708, -3.699, -3.731, -3.798, -3.777, -3.664),
           sprintf("ADF_SB_w%.1f", omega_values)),
  setNames(c(-4.493, -4.481, -4.499, -4.509, -4.498, -4.488, -4.518, -4.515, -4.525),
           sprintf("FADF_SB_k1_w%.1f", omega_values)),
  setNames(c(-4.295, -4.361, -4.387, -4.261, -4.148, -4.241, -4.333, -4.335, -4.293),
           sprintf("FADF_SB_k2_w%.1f", omega_values)),
  setNames(c(-3.977, -4.110, -4.172, -4.085, -4.150, -4.157, -4.156, -4.052, -4.034),
           sprintf("FADF_SB_k3_w%.1f", omega_values)),
  ARNN_ADF = -2.863)

cv428 <- data.frame(
  name     = specs$name,
  RS_1pct  = round(sapply(specs$name, rs_cv, n = n_target, level = "1%"), 3),
  RS_5pct  = round(sapply(specs$name, rs_cv, n = n_target, level = "5%"), 3),
  RS_10pct = round(sapply(specs$name, rs_cv, n = n_target, level = "10%"), 3),
  Table5_5pct = table5_5pct[specs$name])
rownames(cv428) <- NULL

cat("\n=== Critical values for n = 428: response surface vs Table 5 (5%) ===\n")
cat("ADF check, MacKinnon (2010), T = 426: -3.980  -3.421  -3.133\n")
print(cv428, row.names = FALSE)
write.csv(cv428, "C:/R/arnn/rs_cv_428.csv", row.names = FALSE)
