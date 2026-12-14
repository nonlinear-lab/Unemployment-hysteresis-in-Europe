# =====================================================================
# MONTE CARLO SIMULATION 3: SIZE AND POWER WHEN THE DATA CONTAIN
# A STRUCTURAL BREAK AND/OR A SMOOTH (FOURIER) SHIFT
# T = 428, theta = 0.24, p = 1, k = 1, lambda = 0.5
# 5% critical values from Table A1, Panel A (k = 1, lambda = 0.5)
#
# Five DGPs:
#   A: no break
#   B: sudden level break (AO),            delta_AO = 20
#   C: gradual structural break (IO),      delta_IO = 20
#   D: smooth shift (Fourier),             gamma    = 10
#   E: level shift + smooth shift:  y_t = x_t + 40*DU_t + 10*S_t
#      (delta = delta_1 + delta_2 = 20 + 20 = 40, gamma = 10)
# Five tests: ADF, FADF, ADF-SB, FADF-SB, ARNN-ADF
# =====================================================================

setwd("C:/R/arnn")

# ---------------------------------------------------------------------
# PART 1: Settings
# ---------------------------------------------------------------------
set.seed(123)
n_obs   <- 428
n_sim   <- 5000
theta   <- 0.24
k_test  <- 1                         # Fourier frequency in the DGP and in FADF / FADF-SB
lam     <- 0.5                       # break fraction (true and assumed)
TB      <- floor(lam * n_obs)        # 214

# 5% critical values from Table A1, Panel A (k = 1, lambda = 0.5)
cv5  <- c(ADF = -3.450, FADF = -4.293, ADF_SB = -3.699, FADF_SB = -4.498, ARNN_ADF = -2.863)

tt   <- 1:n_obs
sinf <- sin(2 * pi * k_test * tt / n_obs)   # S_t
cosf <- cos(2 * pi * k_test * tt / n_obs)
DU   <- as.numeric(tt > TB)                 # level-shift dummy
DTB  <- as.numeric(tt == TB + 1)            # one-time pulse dummy

# ---------------------------------------------------------------------
# PART 2: Data generating processes
#   y_t = x_t + AO part + IO part + smooth shift part
#   x_t = rho * x_{t-1} + e_t + theta * e_{t-1},  x_1 = e_1   (ARMA(1,1))
#
#   AO (sudden):  + delta_AO * DU_t
#        equivalent to y_t = rho*y_{t-1} + delta_AO*(DU_t - rho*DU_{t-1}) + ...
#   IO (gradual): + g_t, with g_t = rho * g_{t-1} + (1 - rho) * delta_IO * DU_t, g_1 = 0
#        equivalent to y_t = rho*y_{t-1} + (1 - rho)*delta_IO*DU_t + ...
#        under rho = 1 (null): one-time jump, g_t = delta_IO * DU_t (Perron, 1989)
#   Smooth shift: + gamma * S_t, S_t = sin(2*pi*k*t/T)
#        equivalent to y_t = rho*y_{t-1} + gamma*(S_t - rho*S_{t-1}) + ...
#
#   DGP E: y_t = x_t + 40*DU_t + 10*S_t
#        equivalent to y_t = rho*y_{t-1} + 40*(DU_t - rho*DU_{t-1})
#                            + 10*(S_t - rho*S_{t-1}) + e_t + theta*e_{t-1}
# ---------------------------------------------------------------------
arma11 <- function(n, rho, theta) {
  e <- rnorm(n)
  x <- numeric(n)
  x[1] <- e[1]
  for (t in 2:n) {
    x[t] <- rho * x[t-1] + e[t] + theta * e[t-1]
  }
  return(x)
}

# Deterministic path of the gradual (IO) break
io_path <- function(n, rho, delta_IO) {
  if (rho == 1) return(delta_IO * DU)        # null: one-time jump
  g <- numeric(n)
  for (t in 2:n) {
    g[t] <- rho * g[t-1] + (1 - rho) * delta_IO * DU[t]
  }
  g                                          # = delta_IO * (1 - rho^(t - TB)) for t > TB
}

simulate_dgp <- function(n, rho, theta, delta_AO = 0, delta_IO = 0, gamma = 0) {
  y <- arma11(n, rho, theta)
  if (delta_AO != 0) y <- y + delta_AO * DU                 # sudden break
  if (delta_IO != 0) y <- y + io_path(n, rho, delta_IO)     # gradual break
  if (gamma    != 0) y <- y + gamma * sinf                  # smooth shift
  y
}

# ---------------------------------------------------------------------
# PART 3: Test statistics (p = 1), same regressions as Simulations 1 and 2
# ---------------------------------------------------------------------
get_stats <- function(y) {
  n <- length(y); dy <- diff(y)
  idx1 <- 3:n; idx2 <- 2:(n - 1); idx3 <- 1:(n - 2)
  y_dep <- dy[idx2]; ylag <- y[idx2]; dylag <- dy[idx3]; trend <- tt[idx1]

  t1 <- summary(lm(y_dep ~ trend + ylag + dylag))$coefficients["ylag", "t value"]
  t2 <- summary(lm(y_dep ~ trend + sinf[idx1] + cosf[idx1] + ylag + dylag))$coefficients["ylag", "t value"]
  t3 <- summary(lm(y_dep ~ trend + DTB[idx1] + DU[idx1] + ylag + dylag))$coefficients["ylag", "t value"]
  t4 <- summary(lm(y_dep ~ trend + sinf[idx1] + cosf[idx1] + DTB[idx1] + DU[idx1] + ylag + dylag))$coefficients["ylag", "t value"]
  y2 <- ylag^2; y3 <- ylag^3
  t5 <- summary(lm(y_dep ~ trend + ylag + y2 + y3 + dylag))$coefficients["ylag", "t value"]
  c(ADF = t1, FADF = t2, ADF_SB = t3, FADF_SB = t4, ARNN_ADF = t5)
}

rejection_rates <- function(rho, delta_AO = 0, delta_IO = 0, gamma = 0) {
  rej <- matrix(NA, n_sim, 5, dimnames = list(NULL, names(cv5)))
  for (i in 1:n_sim) {
    s <- get_stats(simulate_dgp(n_obs, rho, theta, delta_AO, delta_IO, gamma))
    rej[i, ] <- s < cv5
  }
  colMeans(rej)
}

# ---------------------------------------------------------------------
# PART 4: Experiments
# ---------------------------------------------------------------------
dgps <- data.frame(
  label    = c("A: no break",
               "B: sudden break (AO), delta = 20",
               "C: gradual break (IO), delta = 20",
               "D: smooth shift, gamma = 10",
               "E: level shift (delta = 40) + smooth shift (gamma = 10)"),
  delta_AO = c(0, 20,  0,  0, 40),     # E: y_t = x_t + 40*DU_t + 10*S_t
  delta_IO = c(0,  0, 20,  0,  0),
  gamma    = c(0,  0,  0, 10, 10),
  stringsAsFactors = FALSE
)

out <- list()
for (rho in c(1, 0.975)) {                 # rho = 1: size; rho = 0.975: power
  for (j in seq_len(nrow(dgps))) {
    cat(sprintf("rho = %.3f, %s ...\n", rho, dgps$label[j]))
    r <- rejection_rates(rho, dgps$delta_AO[j], dgps$delta_IO[j], dgps$gamma[j])
    out[[length(out) + 1]] <- data.frame(rho = rho, DGP = dgps$label[j], t(round(r, 3)),
                                         check.names = FALSE)
  }
}
results <- do.call(rbind, out)

cat("\n=== Empirical size (rho = 1) ===\n")
print(results[results$rho == 1, ], row.names = FALSE)
cat("\n=== Empirical power (rho = 0.975) ===\n")
print(results[results$rho == 0.975, ], row.names = FALSE)

write.csv(results, "C:/R/arnn/size_power_breaks_5dgp.csv", row.names = FALSE)
