# Set Working Directory (WD)
setwd("C:/R/arnn") 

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
# PART 2: Unit Root Test Statistic Calculators (Fixed k and omega)
# ---------------------------------------------------------------------
get_adf_stats <- function(y, k, omega, LL_fix = 1) {
  n <- length(y)
  dy <- diff(y)
  const <- rep(1, n)
  tt <- 1:n
  #idx_reg <- (LL_fix + 2):n
  #y_dep <- dy[(LL_fix + 1):(n - 1)]
  idx1 <- (LL_fix + 2):n
  idx2 <- (LL_fix + 1):(n-1)
  idx3 <- (LL_fix + 0):(n-2)
  y_dep <- dy[idx2]
  ddd  <- floor(omega * n)
  
  # --- 1. Standard ADF ---
  mod1    <- lm(y_dep~tt[idx1]+y[idx2]+dy[idx3])
  e1     <- residuals(mod1)
  t1      <- summary(mod1)$coefficients[3, "t value"]
  
  # --- 2. Fourier ADF (FADF) for fixed k ---
  sinf    <- sin((2 * pi * tt * k) / n)
  cosf    <- cos((2 * pi * tt * k) / n)
  mod2    <- lm(y_dep~tt[idx1]+sinf[idx1]+cosf[idx1]+y[idx2]+dy[idx3])
  e2     <- residuals(mod2)
  t2      <- summary(mod2)$coefficients[5, "t value"]
  
  # --- 3. ADF with Structural Break (ADF-SB) for fixed omega ---
  dbp <- rep(0, n)
  if (ddd >= 1 && ddd <= n) dbp[ddd+1] <- 1
  du <- rep(0, n)
  if (ddd >= 1 && ddd < n) du[(ddd + 1):n] <- 1
  mod3       <- lm(y_dep~tt[idx1]+dbp[idx1]+du[idx1]+y[idx2]+dy[idx3])
  e3         <- residuals(mod3)
  t3         <- summary(mod3)$coefficients[5, "t value"]
  
  # --- 4. Fourier ADF with Structural Break (FADF-SB) for fixed k and omega ---
  mod4      <- lm(y_dep~tt[idx1]+sinf[idx1]+cosf[idx1]+dbp[idx1]+du[idx1]+y[idx2]+dy[idx3])
  e4        <- residuals(mod4)
  t4        <- summary(mod4)$coefficients[7, "t value"]
  
  # --- 5. ARNN-ADF Variants (Independent of k and omega) ---
  y1          <- y[idx2]
  y1y1        <- y1 * y1
  y1y1y1      <- y1y1 * y1
  mod5        <- lm(y_dep~tt[idx1]+y1+y1y1+y1y1y1+dy[idx3])
  e5          <- residuals(mod5)
  t5          <- summary(mod5)$coefficients[3, "t value"]
  
  return(c(t1, t2, t3, t4, t5))
}

# ---------------------------------------------------------------------
# PART 3: General Empirical Distribution Estimator
# ---------------------------------------------------------------------
estimate_empirical_cvs <- function(n_sim = 5000, n_obs = 100, k = 1, omega = 0.125) {
  
  # Matrix to store results for 5 tests
  sim_results <- matrix(NA, nrow = n_sim, ncol = 5)
  
  for (i in 1:n_sim) {
    # Generate unit root series (H0)
    y <- simulate_unit_root_dgp(n_obs, rho = 1)
    
    # Calculate all ADF statistics using the specific k and omega
    sim_results[i, ] <- get_adf_stats(y, k = k, omega = omega, LL_fix = 1)
  }
  
  # For ADF tests, we look at the LEFT tail (1%, 5%, 10%)
  percentiles <- c(0.01, 0.05, 0.10)
  
  cv_matrix <- apply(sim_results, 2, quantile, probs = percentiles, na.rm = TRUE)
  rownames(cv_matrix) <- c("1%", "5%", "10%")
  colnames(cv_matrix) <- c("ADF", "FADF", "ADF_SB", "FADF_SB", "ARNN_ADF")
  
  return(t(cv_matrix)) # Transpose for nicer formatting
}

# ---------------------------------------------------------------------
# PART 4: Execution Setup
# ---------------------------------------------------------------------
set.seed(123)

# Define grid of parameters
n_values      <- c(428)
k_values      <- c(1, 2, 3)
# omega_values  <- c(0.125, 0.375, 0.625, 0.875)
omega_values  <- seq(0.1, 0.9, by = 0.1)
n_simulations <- 5000

cat("========================================================\n")
cat(" ESTIMATING EMPIRICAL CRITICAL VALUES FOR ADF TESTS \n")
cat("========================================================\n")

# Collect every (n, k, omega) combination's results here
all_results <- list()
counter <- 1

for (n in n_values) {
  for (k in k_values) {
    for (omega in omega_values) {
      
      cat(sprintf("\n--- Critical Values for n = %d, k = %d, omega = %.3f ---\n", 
                  n, k, omega))
      
      cvs <- estimate_empirical_cvs(n_sim = n_simulations, 
                                    n_obs = n, 
                                    k = k, 
                                    omega = omega)
      print(round(cvs, 3))
      
      # Format to data frame
      df <- as.data.frame(cvs)
      df$test  <- rownames(cvs)
      df$n     <- n
      df$k     <- k
      df$omega <- omega
      rownames(df) <- NULL
      
      all_results[[counter]] <- df
      counter <- counter + 1
    }
  }
}

# Combine all combinations into one long-format table
final_results <- do.call(rbind, all_results)

# Reorder columns nicely: n, k, omega, test, then the percentiles
final_results <- final_results[, c("n", "k", "omega", "test", "1%", "5%", "10%")]

# Save the full grid to CSV
write.csv(final_results, "C:/R/arnn/empirical_distribution_ADF.csv", row.names = FALSE)

cat("\nDone. Full results (n x k x omega x test) saved to empirical_distribution_ADF.csv\n")