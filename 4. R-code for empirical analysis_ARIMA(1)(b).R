# Set Working Directory (WD)
setwd("C:/R/arnn")

# LOAD DATA
my_data   <- read.csv("OECD(1).csv")
my_data   <- my_data[, c("France","Germany","Italy","UK","US")]
countries <- colnames(my_data)

# Helper function to calculate and print t-statistics
print_arima_tstats <- function(model) {
  coefs <- model$coef
  # Suppress warnings to handle potential NaNs (like the boundary issue in Germany)
  se <- suppressWarnings(sqrt(diag(model$var.coef)))
  t_stats <- coefs / se
  
  results <- data.frame(
    Estimate = coefs,
    Std_Error = se,
    t_stat = t_stats
  )
  print(round(results, 4))
}

for (country in countries) {
  y <- na.omit(my_data[[country]]) # Drop NAs if any
  # Create the TIME variable (a linear trend from 1 to the number of observations)
  TIME <- 1:length(y)
  
  fit_arima <- function(y, xreg = NULL) {
    for (m in c("CSS-ML", "ML", "CSS")) {
      fit <- tryCatch(
        arima(y, order = c(1, 0, 1), xreg = xreg, method = m,
              optim.control = list(maxit = 1000)),
        error = function(e) NULL
      )
      if (!is.null(fit)) { cat("  [method used:", m, "]\n"); return(fit) }
    }
    stop("All estimation methods failed")
  }
  
  cat("\n======================================================\n")
  cat("=====", country, "=====\n")
  cat("======================================================\n")
  
  cat("\n--- Model 1 (Without Time Trend) ---\n")
  model_without_trend <- fit_arima(y)
  print_arima_tstats(model_without_trend)
  
  cat("\n--- Model 2 (With Time Trend) ---\n")
  model_with_trend <- fit_arima(y, xreg = TIME)
  print_arima_tstats(model_with_trend)
  
  fitted_values <- y - model_with_trend$residuals
  rss <- sum(model_with_trend$residuals^2)
  tss <- sum((y - mean(y))^2)
  r_squared <- 1 - (rss / tss)

  cat("\nApproximate R-squared (Model 2):", round(r_squared, 4), "\n")
}