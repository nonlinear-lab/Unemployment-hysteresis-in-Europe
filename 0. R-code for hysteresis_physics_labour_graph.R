## =====================================================================
## Hysteresis in physics and in the labour market (version 4: no arrowheads in panel c)
##
## Relay (0/1):  R_t = 1        if x_t >= alpha
##               R_t = 0        if x_t <= beta
##               R_t = R_{t-1}  if beta < x_t < alpha   (memory)
##
## Labour market: x_t = level of economic crisis, starts at 0,
##   Stage 1: 0 <= x_t < alpha          -> R = 0, d_t = c0 + c1*t
##   Stage 2: x_t reaches alpha (T_B1)  -> R = 1, d_t = c0 + c1*t + delta
##            stays 1 while x_t > beta (even after x_t falls below alpha)
##   Stage 3: x_t reaches beta (T_B2)   -> R = 0, d_t = c0 + c1*t
##
## d_t = c0 + c1*t + delta*R_t,  equivalently R_t = DU1_t - DU2_t
## Base R only.
## =====================================================================

draw_v4 <- function() {

  ## ---------------- settings ----------------
  alpha <- 0.7       # upper threshold
  beta  <- 0.3       # lower threshold, 0 < beta < alpha < 1
  n     <- 100
  tt    <- 1:n
  c0    <- 2         # intercept
  c1    <- 0.04      # trend coefficient
  delta <- 2         # effect of the relay on the level of unemployment

  ## ---------------- crisis: 0 -> rises above alpha -> falls below beta ----------------
  u <- (tt - 1) / 22
  x <- 0.9 * u * exp(1 - u)          # x_1 = 0, peak 0.9, ends about 0.12

  ## ---------------- relay (starts at 0) ----------------
  R <- numeric(n)
  state <- 0
  for (i in 1:n) {
    state <- if (x[i] >= alpha) 1 else if (x[i] <= beta) 0 else state
    R[i] <- state
  }
  TB1 <- which(diff(R) ==  1)[1]     # last period before R switches to 1
  TB2 <- which(diff(R) == -1)[1]     # last period before R switches to 0
  stopifnot(!is.na(TB1), !is.na(TB2))

  trend <- c0 + c1 * tt              # intercept + trend
  d     <- trend + delta * R         # deterministic component

  layout(matrix(c(1, 1, 2, 3), nrow = 2), widths = c(1, 1.3), heights = c(1, 1.1))

  ## ================= (a) Physics: relay =================
  par(mar = c(4.5, 5, 3, 1))
  plot(NA, xlim = c(0, 1), ylim = c(-0.4, 1.4), axes = FALSE,
       xlab = expression("Input " * x * " (magnetic field)"),
       ylab = expression("Relay " * R(x)),
       main = "(a) Hysteresis in physics", cex.main = 1)
  rect(beta, -0.4, alpha, 1.4, col = "grey92", border = NA)

  segments(0,     0, alpha, 0, lwd = 3)   # R = 0
  segments(alpha, 0, alpha, 1, lwd = 3)   # switch on at alpha
  segments(beta,  1, 1,     1, lwd = 3)   # R = 1
  segments(beta,  1, beta,  0, lwd = 3)   # switch off at beta

  arrows(0.05, 0, 0.20, 0, length = 0.12, lwd = 2)
  arrows(0.95, 1, 0.80, 1, length = 0.12, lwd = 2)
  arrows(alpha, 0.25, alpha, 0.75, length = 0.12, lwd = 2)
  arrows(beta,  0.75, beta,  0.25, length = 0.12, lwd = 2)

  text(0.5, 0.5, "memory\nregion", cex = 0.85)
  axis(1, at = c(0, beta, alpha, 1), labels = expression(0, beta, alpha, 1), cex.axis = 1.1)
  axis(2, at = c(0, 1), labels = c("0", "1"), las = 1)
  box(bty = "l")

  ## ================= (b) Labour market: level of crisis =================
  par(mar = c(3.5, 5, 3, 1))
  plot(tt, x, type = "n", ylim = c(-0.12, 1.12), axes = FALSE,
       xlab = "", ylab = expression("Level of crisis " * x[t]),
       main = "(a) Labour market: crisis crossing the thresholds", cex.main = 1)
  rect(par("usr")[1], beta, par("usr")[2], alpha, col = "grey92", border = NA)
  abline(h = c(alpha, beta), lty = 2)
  abline(v = c(TB1, TB2) + 0.5, lty = 3, col = "grey50")
  lines(tt, x, lwd = 3)
  points(c(TB1, TB2) + 1, x[c(TB1, TB2) + 1], pch = 19)
  text(TB1 + 2, 1.07, expression(x[t] >= alpha * ": R = 1"), adj = 0, cex = 0.8)
  text(TB2 + 2, -0.07, expression(x[t] <= beta * ": R = 0"), adj = 0, cex = 0.8)
  text(30, 0.5, "memory:\nR unchanged", cex = 0.75)
  axis(1, at = c(TB1, TB2) + 0.5, labels = expression(T[B1], T[B2]))
  axis(2, at = c(0, beta, alpha, 1), labels = expression(0, beta, alpha, 1), las = 1)
  box(bty = "l")

  ## ================= (c) Deterministic component =================
  par(mar = c(4.5, 5, 2.5, 1))
  yl <- range(c(d, trend)) + c(-0.4, 0.8)
  plot(NA, xlim = c(1, n), ylim = yl, axes = FALSE,
       xlab = expression("Time " * t),
       ylab = expression("Deterministic component " * d[t]),
       main = "(b) Deterministic component of unemployment", cex.main = 1)
  abline(v = c(TB1, TB2) + 0.5, lty = 3, col = "grey50")
  lines(tt, trend, lty = 3)                     # intercept + trend
  for (s in list(1:TB1, (TB1 + 1):TB2, (TB2 + 1):n)) {
    lines(tt[s], d[s], lwd = 3)
  }
  segments(TB1 + 0.5, d[TB1], TB1 + 0.5, d[TB1 + 1], lwd = 3)   # jump, no arrowhead
  segments(TB2 + 0.5, d[TB2], TB2 + 0.5, d[TB2 + 1], lwd = 3)   # drop, no arrowhead
  text(TB1 + 2, mean(d[c(TB1, TB1 + 1)]), "R: 0 to 1", adj = 0, cex = 0.8)
  text(TB2 + 2, mean(d[c(TB2, TB2 + 1)]), "R: 1 to 0", adj = 0, cex = 0.8)

  ## stage labels
  ytop <- yl[2] - 0.3
  text(TB1 / 2,             ytop, "Stage 1\nR = 0", cex = 0.75)
  text((TB1 + TB2) / 2,     ytop, "Stage 2\nR = 1", cex = 0.75)
  text((TB2 + n) / 2,       ytop, "Stage 3\nR = 0", cex = 0.75)

  axis(1, at = c(TB1, TB2) + 0.5, labels = expression(T[B1], T[B2]), cex.axis = 1.1)
  box(bty = "l")
}

## On screen
draw_v4()

## Save (working directory)
png("hysteresis_physics_labour_v4.png", width = 2800, height = 1800, res = 220)
draw_v4()
dev.off()

pdf("hysteresis_physics_labour_v4.pdf", width = 12, height = 7.7)
draw_v4()
dev.off()
