# =====================================================================
# MONTE CARLO SIMULATION: EMPIRICAL SIZE AND POWER FOR ADF-TYPE TESTS
# INCORPORATING MOVING AVERAGE (MA) ERRORS (Schwert, 1989)
# T = 428, k = 1, 2, 3, lambda (omega) = 0.1, ..., 0.9
# Power evaluated at rho = 0.975 and MA parameter theta = 0.24
# (average AR and MA coefficients)
# =====================================================================

# Set Working Directory (WD)
setwd("C:/R/arnn")

library(ggplot2)
library(tidyr)
library(dplyr)

# ---------------------------------------------------------------------
# PART 1: Data Generating Process (DGP)
# ---------------------------------------------------------------------
# Generates y_t = rho*y_{t-1} + u_t + theta*u_{t-1}
# (same sign convention as Equation (1) and Table 2 in the paper)
# H0 (Unit Root): rho = 1.0   (Size analysis)
# H1 (Stationary): rho < 1.0  (Power analysis)
simulate_unit_root_dgp <- function(n, rho, theta = 0) {
  u <- rnorm(n, mean = 0, sd = 1)
  y <- numeric(n)

  # Initialise the first observation
  y[1] <- u[1]

  for (t in 2:n) {
    # Include the Moving Average (MA) component: + theta * u_{t-1}
    y[t] <- rho * y[t-1] + u[t] + (theta * u[t-1])
  }
  return(y)
}

# ---------------------------------------------------------------------
# PART 2: Unit Root Test Statistic Calculators (Fixed k and omega)
# ---------------------------------------------------------------------
get_adf_stats <- function(y, k = 1, omega = 0.1, LL_fix = 1) {
  n <- length(y)
  dy <- diff(y)

  const <- rep(1, n)
  tt <- 1:n
  idx1 <- (LL_fix + 2):(n - 0)
  idx2 <- (LL_fix + 1):(n - 1)
  idx3 <- (LL_fix + 0):(n - 2)
  y_dep <- dy[idx2]
  ddd <- floor(omega * n)

  # --- 1. Standard ADF ---
  mod1 <- lm(y_dep ~ tt[idx1] + y[idx2] + dy[idx3])
  t_adf <- summary(mod1)$coefficients[3, "t value"]

  # --- 2. Fourier ADF (FADF) for fixed k ---
  sinf <- sin((2 * pi * tt * k) / n)
  cosf <- cos((2 * pi * tt * k) / n)
  mod2 <- lm(y_dep ~ tt[idx1] + sinf[idx1] + cosf[idx1] + y[idx2] + dy[idx3])
  t_fadf <- summary(mod2)$coefficients[5, "t value"]

  # --- 3. ADF with Structural Break (ADF-SB) for fixed omega ---
  dbp <- rep(0, n)
  if (ddd >= 1 && ddd < n) dbp[ddd+1] <- 1
  du <- rep(0, n)
  if (ddd >= 1 && ddd < n) du[(ddd + 1):n] <- 1
  mod3 <- lm(y_dep ~ tt[idx1] + dbp[idx1] + du[idx1] + y[idx2] + dy[idx3])
  t_adf_sb <- summary(mod3)$coefficients[5, "t value"]

  # --- 4. Fourier ADF with Structural Break (FADF-SB) ---
  mod4 <- lm(y_dep ~ tt[idx1] + sinf[idx1] + cosf[idx1] + dbp[idx1] + du[idx1] + y[idx2] + dy[idx3])
  t_fadf_sb <- summary(mod4)$coefficients[7, "t value"]

  # --- 5. ARNN-ADF ---
  y1 <- y[idx2]
  y1y1 <- y1 * y1
  y1y1y1 <- y1y1 * y1
  mod5 <- lm(y_dep ~ tt[idx1] + y1 + y1y1 + y1y1y1 + dy[idx3])
  t_arnn <- summary(mod5)$coefficients[3, "t value"]

  return(c(ADF = t_adf, FADF = t_fadf, ADF_SB = t_adf_sb, FADF_SB = t_fadf_sb, ARNN_ADF = t_arnn))
}

# ---------------------------------------------------------------------
# PART 3: 5% critical values for T = 428
# ---------------------------------------------------------------------
# ADF and ARNN-ADF: independent of k and lambda
# FADF: depends on k
# ADF-SB: depends on lambda
# FADF-SB: depends on k and lambda
cv5 <- list(
  adf  = -3.450,
  arnn = -2.863,
  fadf = c(-4.293, -4.011, -3.733),                       # k = 1, 2, 3
  adf_sb = c(-3.680, -3.758, -3.747, -3.708, -3.699,      # lambda = 0.1, ..., 0.5
             -3.731, -3.798, -3.777, -3.664),             # lambda = 0.6, ..., 0.9
  fadf_sb = rbind(                                        # rows: k; columns: lambda 0.1..0.9
    c(-4.493, -4.481, -4.499, -4.509, -4.498, -4.488, -4.518, -4.515, -4.525),  # k = 1
    c(-4.295, -4.361, -4.387, -4.261, -4.148, -4.241, -4.333, -4.335, -4.293),  # k = 2
    c(-3.977, -4.110, -4.172, -4.085, -4.150, -4.157, -4.156, -4.052, -4.034)   # k = 3
  )
)


# Returns the 5% critical values matching a given k and omega (lambda)
get_critical_values <- function(k, omega) {
  j <- round(omega * 10)                 # lambda 0.1 -> column 1, ..., 0.9 -> column 9
  if (!(k %in% 1:3) || !(j %in% 1:9)) {
    stop(sprintf("No critical values for k = %s, omega = %s", k, omega))
  }
  list(adf      = cv5$adf,
       fadf     = cv5$fadf[k],
       adf_sb   = cv5$adf_sb[j],
       fadf_sb  = cv5$fadf_sb[k, j],
       arnn_adf = cv5$arnn)
}

# ---------------------------------------------------------------------
# PART 4: Simulation Execution Wrapper
# ---------------------------------------------------------------------
run_power_simulation <- function(n_sim = 1000, n_obs = 428, rho = 1, theta = 0,
                                 k = 1, omega = 0.1, cvs) {

  # For left-tailed tests (ADF), we reject H0 if test_stat < Critical Value
  rejections <- c(ADF = 0, FADF = 0, ADF_SB = 0, FADF_SB = 0, ARNN_ADF = 0)

  for (i in 1:n_sim) {
    y <- simulate_unit_root_dgp(n_obs, rho, theta)
    stats <- get_adf_stats(y, k = k, omega = omega, LL_fix = 1)

    if (stats["ADF"]      < cvs$adf)      rejections["ADF"]      <- rejections["ADF"] + 1
    if (stats["FADF"]     < cvs$fadf)     rejections["FADF"]     <- rejections["FADF"] + 1
    if (stats["ADF_SB"]   < cvs$adf_sb)   rejections["ADF_SB"]   <- rejections["ADF_SB"] + 1
    if (stats["FADF_SB"]  < cvs$fadf_sb)  rejections["FADF_SB"]  <- rejections["FADF_SB"] + 1
    if (stats["ARNN_ADF"] < cvs$arnn_adf) rejections["ARNN_ADF"] <- rejections["ARNN_ADF"] + 1
  }

  return(rejections / n_sim)
}

# ---------------------------------------------------------------------
# PART 5: Execution Setup
# ---------------------------------------------------------------------
set.seed(123)

n_obs        <- 428
n_sim_power  <- 1000                     # replications per cell (try 100 first to time it)
k_values     <- c(1, 2, 3)
omega_values <- seq(0.1, 0.9, by = 0.1)
theta_values <- c(0.24)                  # MA parameter: average theta in Table 2 (DGP uses + theta * u_{t-1})

# rho = 1     : empirical SIZE  (H0 true)
# rho = 0.975 : empirical POWER (H1 true; average AR coefficient in Table 2)
# Delete 1.0 below if you only want the power results
rho_values   <- c(1.0, 0.975)

test_labels  <- c("ADF", "FADF", "ADF_SB", "FADF_SB", "ARNN_ADF")

# Set run_simulation <- FALSE to redraw the graphs from the saved CSV
# without re-running the simulation
run_simulation <- TRUE
csv_file       <- "C:/R/arnn/size_power_k_lambda_rho0975_theta024.csv"

if (run_simulation) {
  all_results  <- list()
  counter      <- 1

  for (th in theta_values) {
    for (k in k_values) {
      for (om in omega_values) {
        cvs <- get_critical_values(k, om)
        for (r in rho_values) {
          cat(sprintf("theta = %.2f, k = %d, lambda = %.1f, rho = %.3f ...\n", th, k, om, r))

          res <- run_power_simulation(n_sim = n_sim_power, n_obs = n_obs, rho = r,
                                      theta = th, k = k, omega = om, cvs = cvs)
          print(round(res, 3))

          all_results[[counter]] <- data.frame(
            theta = th, k = k, lambda = om, rho = r,
            Test = factor(names(res), levels = test_labels),
            RejectionRate = as.numeric(res)
          )
          counter <- counter + 1
        }
      }
    }
  }

  results <- do.call(rbind, all_results)
  results$Type <- factor(ifelse(results$rho == 1, "Size (rho = 1)",
                                sprintf("Power (rho = %.3f)", results$rho)),
                         levels = c("Size (rho = 1)",
                                    sprintf("Power (rho = %.3f)", sort(unique(results$rho[results$rho < 1]),
                                                                      decreasing = TRUE))))

  # Save all results (theta x k x lambda x rho x test) to CSV
  write.csv(results, csv_file, row.names = FALSE)
} else {
  results <- read.csv(csv_file)
  results$Test <- factor(results$Test, levels = test_labels)
}

# ---------------------------------------------------------------------
# PART 6: Six separate graphs: k = 1, 2, 3  x  (power, size)
#   k1 power, k1 size, k2 power, k2 size, k3 power, k3 size
# ---------------------------------------------------------------------
line_types   <- c("dashed", "dotted", "longdash", "dotdash", "solid")
point_shapes <- c(15, 17, 4, 18, 16)

# y-axis: power on 0-1; size zoomed in so deviations from 5% are visible
# (the upper limit of the size graphs expands automatically if needed)
power_ylim   <- c(0, 1.0)
power_breaks <- seq(0, 1.0, 0.2)
size_top     <- max(0.20, ceiling(max(results$RejectionRate[results$rho == 1]) / 0.05) * 0.05)
size_ylim    <- c(0, size_top)
size_breaks  <- seq(0, size_top, 0.05)

# 5% nominal size reference line on the size graphs (black-and-white friendly)
#   show_5pct_line <- FALSE removes the line completely
show_5pct_line  <- TRUE
ref_line_colour <- "grey50"   # neutral grey, distinct from the black test lines
ref_line_width  <- 0.6

make_plot <- function(pd, type, k, r, th) {
  is_size <- (type == "size")
  
  p <- ggplot(pd, aes(x = lambda, y = RejectionRate, group = Test,
                      linetype = Test, shape = Test)) +
    geom_line(linewidth = 1) +
    geom_point(size = 3.5) +
    scale_x_continuous(breaks = omega_values) +
    scale_y_continuous(limits = if (is_size) size_ylim   else power_ylim,
                       breaks = if (is_size) size_breaks else power_breaks) +
    scale_linetype_manual(values = line_types) +
    scale_shape_manual(values = point_shapes) +
    theme_bw(base_size = 14) +
    labs(title = sprintf("Empirical %s (k = %d, T = %d, \u03C1 = %s, \u03B8 = %.2f)",
                         if (is_size) "Size" else "Power", k, n_obs,
                         format(r), th),
         x = "Break fraction (\u03BB)",
         y = if (is_size) "Empirical size" else "Empirical power") +
    theme(legend.position = "bottom",
          legend.title = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold"))
  
  # 5% nominal size line on the size graphs: thin grey solid line with a label,
  # drawn BEHIND the test lines so it never covers them
  if (is_size && show_5pct_line) {
    ref_layers <- list(
      geom_hline(yintercept = 0.05, colour = ref_line_colour,
                 linewidth = ref_line_width, linetype = "solid"),
      annotate("text", x = min(omega_values), y = 0.05, label = "5%",
               hjust = 0.5, vjust = 1.6, size = 4, colour = ref_line_colour)
    )
    p <- p + ref_layers
    n <- length(p$layers)
    p$layers <- c(p$layers[(n - 1):n], p$layers[1:(n - 2)])   # move to the back
  }
  p
}

rho_power <- rho_values[rho_values < 1]   # rho values used for the power graphs

for (th in theta_values) {
  for (kk in k_values) {   # loop variable named kk: "k" is also a column in results
    
    # --- Power graph(s) for this k ---
    for (r in rho_power) {
      pd <- subset(results, theta == th & k == kk & rho == r, select = -Type)
      p  <- make_plot(pd, "power", kk, r, th)
      print(p)
      ggsave(sprintf("Power_k%d_T%d_rho%s_theta%0.2f.tiff", kk, n_obs, format(r), th),
             plot = p, width = 9, height = 6, dpi = 300, device = "tiff")
    }
    
    # --- Size graph for this k ---
    pd <- subset(results, theta == th & k == kk & rho == 1, select = -Type)
    p  <- make_plot(pd, "size", kk, 1, th)
    print(p)
    ggsave(sprintf("Size_k%d_T%d_theta%0.2f.tiff", kk, n_obs, th),
           plot = p, width = 9, height = 6, dpi = 300, device = "tiff")
  }
}

cat("\nDone. Results saved to size_power_k_lambda_rho0975_theta024.csv\n")
