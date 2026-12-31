################################################################################
# Scenarios_and_figures.R
# Runs the four scenarios of the paper with the two models and draws Figures 4 to 7
#
#   Scenario 1 (Figure 4)  Real government consumption: +1% of real GDP, permanent
#   Scenario 2 (Figure 5)  Global financial volatility: VIX +10 points for four quarters
#   Scenario 3 (Figure 6)  Oil price: +30% for four quarters
#   Scenario 4 (Figure 7)  Discount rate and bond rate: +1 percentage point, permanent
#
# Every shock starts in 2012Q1 and is simulated for 24 quarters, until 2017Q4. The figures are
# saved in the working directory as Figure4.pdf, Figure5.pdf, Figure6.pdf and Figure7.pdf
################################################################################

# Before running it, the VIX index has to be added to Data_DK_SFC.csv (see README.md)

# Working directory: the folder that holds this script, the two model files and Data_DK_SFC.csv
# (in RStudio: Session > Set Working Directory > To Source File Location)

library(bimets)

##### Step 1: I load the two models #####

source("Model_without_expectations.R")   # creates Model_noexp
source("Model_with_expectations.R")      # creates Model_exp

##### Step 2: I calculate the add factors of the baseline #####

# The baseline of both models is the data. For this, the residual of every equation (the observed
# value minus the value the equation gives with the observed data) is added to the equation as an
# add factor (bimets calls them constant adjustments). RESCHECK is the bimets simulation that
# evaluates each equation on the data.

# The simulations start in 2011Q1, one year before the shocks, because some variables of the
# figures are sums of the last four quarters
sim_range <- c(2011, 1, 2017, 4)

# Variables whose equation is written in logs in the models, LOG(x) = ... : their residual is in
# logs too
log_variables_noexp <- c("c_sa", "m_sa", "L_sa", "LF_sa", "pc_bp_sa", "W_sa", "x_sa", "hp", "ih_sa")
log_variables_exp   <- c(log_variables_noexp, "yp_sa", "sentiment", "conf")

# Model without expectations
Check_noexp <- SIMULATE(Model_noexp, simType = "RESCHECK", TSRANGE = sim_range, quietly = TRUE)
add_factors_noexp <- list()
for (v in Model_noexp$vendog) {
  observed <- Model_noexp$modelData[[v]]
  fitted   <- Check_noexp$simulation[[v]]
  if (v %in% log_variables_noexp) {
    add_factors_noexp[[v]] <- log(observed) - log(fitted)
  } else {
    add_factors_noexp[[v]] <- observed - fitted
  }
}

# Model with expectations
Check_exp <- SIMULATE(Model_exp, simType = "RESCHECK", TSRANGE = sim_range, quietly = TRUE)
add_factors_exp <- list()
for (v in Model_exp$vendog) {
  observed <- Model_exp$modelData[[v]]
  fitted   <- Check_exp$simulation[[v]]
  if (v %in% log_variables_exp) {
    add_factors_exp[[v]] <- log(observed) - log(fitted)
  } else {
    add_factors_exp[[v]] <- observed - fitted
  }
}

##### Step 3: I define the shocks #####

# Rows of the data in which the shocks are applied (row 1 is 1999Q1)
permanent <- 53:110   # from 2012Q1 on
one_year  <- 53:56    # 2012Q1-2012Q4

# Scenario 1: real government consumption (g) rises by 1% of real GDP (seasonally adjusted)
increase <- 0.01 * data$y_sa
g_shock <- data$g
g_shock[permanent] <- data$g[permanent] + increase[permanent]

# Scenario 2: the VIX index rises by 10 points for four quarters
VIX_shock <- data$VIX
VIX_shock[one_year] <- data$VIX[one_year] + 10

# Scenario 3: the oil price (WTI) rises by 30% for four quarters
WTI_shock <- data$WTI
WTI_shock[one_year] <- data$WTI[one_year] * 1.30

# Scenario 4: the discount rate of Danmarks Nationalbank (iNB) and the interest rate on
# government bonds (iB) rise by one percentage point
iNB_shock <- data$iNB
iNB_shock[permanent] <- data$iNB[permanent] + 0.01
iB_shock <- data$iB
iB_shock[permanent] <- data$iB[permanent] + 0.01

# The shocked series as time series
g_shock   <- TIMESERIES(g_shock,   START = c(1999, 1), FREQ = 4)
VIX_shock <- TIMESERIES(VIX_shock, START = c(1999, 1), FREQ = 4)
WTI_shock <- TIMESERIES(WTI_shock, START = c(1999, 1), FREQ = 4)
iNB_shock <- TIMESERIES(iNB_shock, START = c(1999, 1), FREQ = 4)
iB_shock  <- TIMESERIES(iB_shock,  START = c(1999, 1), FREQ = 4)

##### Step 4: I simulate the baseline and the four scenarios #####

#### Model without expectations ####

# Baseline
Baseline_noexp <- SIMULATE(Model_noexp, simType = "DYNAMIC", TSRANGE = sim_range,
                           ConstantAdjustment = add_factors_noexp,
                           simConvergence = 1e-7, simIterLimit = 1000, quietly = TRUE)

# Scenario 1: government consumption
Shocked_model <- Model_noexp
Shocked_model$modelData$g <- g_shock
Scenario1_noexp <- SIMULATE(Shocked_model, simType = "DYNAMIC", TSRANGE = sim_range,
                            ConstantAdjustment = add_factors_noexp,
                            simConvergence = 1e-7, simIterLimit = 1000, quietly = TRUE)

# Scenario 2: global financial volatility
Shocked_model <- Model_noexp
Shocked_model$modelData$VIX <- VIX_shock
Scenario2_noexp <- SIMULATE(Shocked_model, simType = "DYNAMIC", TSRANGE = sim_range,
                            ConstantAdjustment = add_factors_noexp,
                            simConvergence = 1e-7, simIterLimit = 1000, quietly = TRUE)

# Scenario 3: oil price
Shocked_model <- Model_noexp
Shocked_model$modelData$WTI <- WTI_shock
Scenario3_noexp <- SIMULATE(Shocked_model, simType = "DYNAMIC", TSRANGE = sim_range,
                            ConstantAdjustment = add_factors_noexp,
                            simConvergence = 1e-7, simIterLimit = 1000, quietly = TRUE)

# Scenario 4: interest rates
Shocked_model <- Model_noexp
Shocked_model$modelData$iNB <- iNB_shock
Shocked_model$modelData$iB <- iB_shock
Scenario4_noexp <- SIMULATE(Shocked_model, simType = "DYNAMIC", TSRANGE = sim_range,
                            ConstantAdjustment = add_factors_noexp,
                            simConvergence = 1e-7, simIterLimit = 1000, quietly = TRUE)

#### Model with expectations ####

# Baseline
Baseline_exp <- SIMULATE(Model_exp, simType = "DYNAMIC", TSRANGE = sim_range,
                         ConstantAdjustment = add_factors_exp,
                         simConvergence = 1e-7, simIterLimit = 1000, quietly = TRUE)

# Scenario 1: government consumption
Shocked_model <- Model_exp
Shocked_model$modelData$g <- g_shock
Scenario1_exp <- SIMULATE(Shocked_model, simType = "DYNAMIC", TSRANGE = sim_range,
                          ConstantAdjustment = add_factors_exp,
                          simConvergence = 1e-7, simIterLimit = 1000, quietly = TRUE)

# Scenario 2: global financial volatility
Shocked_model <- Model_exp
Shocked_model$modelData$VIX <- VIX_shock
Scenario2_exp <- SIMULATE(Shocked_model, simType = "DYNAMIC", TSRANGE = sim_range,
                          ConstantAdjustment = add_factors_exp,
                          simConvergence = 1e-7, simIterLimit = 1000, quietly = TRUE)

# Scenario 3: oil price
Shocked_model <- Model_exp
Shocked_model$modelData$WTI <- WTI_shock
Scenario3_exp <- SIMULATE(Shocked_model, simType = "DYNAMIC", TSRANGE = sim_range,
                          ConstantAdjustment = add_factors_exp,
                          simConvergence = 1e-7, simIterLimit = 1000, quietly = TRUE)

# Scenario 4: interest rates
Shocked_model <- Model_exp
Shocked_model$modelData$iNB <- iNB_shock
Shocked_model$modelData$iB <- iB_shock
Scenario4_exp <- SIMULATE(Shocked_model, simType = "DYNAMIC", TSRANGE = sim_range,
                          ConstantAdjustment = add_factors_exp,
                          simConvergence = 1e-7, simIterLimit = 1000, quietly = TRUE)

##### Step 5: I calculate the variables of the figures that are not in the models #####

# All the simulations in one list
Simulations <- list(Baseline_noexp  = Baseline_noexp$simulation,
                    Scenario1_noexp = Scenario1_noexp$simulation,
                    Scenario2_noexp = Scenario2_noexp$simulation,
                    Scenario3_noexp = Scenario3_noexp$simulation,
                    Scenario4_noexp = Scenario4_noexp$simulation,
                    Baseline_exp    = Baseline_exp$simulation,
                    Scenario1_exp   = Scenario1_exp$simulation,
                    Scenario2_exp   = Scenario2_exp$simulation,
                    Scenario3_exp   = Scenario3_exp$simulation,
                    Scenario4_exp   = Scenario4_exp$simulation)

# Variables shown in the figures (the last three are only in the model with expectations)
figure_variables <- c("y_sa", "c_sa", "infc_sa", "ih_sa", "x_sa", "m_sa", "prod_sa", "ps_sa", "u_sa",
                      "ur_sa", "pi_rate", "House_sa", "iL", "NLh_GDP", "NLg_GDP", "CA_GDP", "Bg_GDP",
                      "WH_GDP", "exp_pc", "sentiment", "conf")

for (k in names(Simulations)) {

  S <- Simulations[[k]]

  # Real NFC investment (s.a.): investment rate times last quarter's real capital stock
  S$infc_sa <- S$ik_sa * TSLAG(S$knfc, 1)

  # Balances of the last four quarters, as a percentage of the GDP of the last four quarters
  # (MOVTOT is the bimets moving sum). The current account is minus the net lending of the rest
  # of the world
  annual_GDP <- MOVTOT(S$Y, 4)
  S$NLh_GDP  <- 100 * MOVTOT(S$NLh, 4) / annual_GDP
  S$NLg_GDP  <- 100 * MOVTOT(S$NLg, 4) / annual_GDP
  S$CA_GDP   <- -100 * MOVTOT(S$NLrw, 4) / annual_GDP

  # Government debt securities (Bg is negative in the model, since it is a liability) and
  # household net financial wealth, as a percentage of the GDP of the last four quarters
  S$Bg_GDP <- -100 * S$Bg / annual_GDP
  S$WH_GDP <- 100 * S$WH / annual_GDP

  # The figures show the quarters from the shock on: 2012Q1-2017Q4
  for (v in figure_variables) {
    if (v %in% names(S)) S[[v]] <- window(S[[v]], start = c(2012, 1))
  }

  Simulations[[k]] <- S
}

##### Step 6: I draw Figures 4 to 7 #####

# The four figures have the same twenty panels. Variables that are always positive are shown as a
# ratio to the baseline (1.01 is 1% above it). Rates, shares, balances and the expected-prices
# indicator are shown as differences from the baseline.
# Dashed gray: model without expectations. Red: model with expectations.

quarters  <- 1:24
col_noexp <- "gray"
col_exp   <- "red"

for (n in 1:4) {

  # Baseline (B) and scenario (S) of each model
  B_noexp <- Simulations[["Baseline_noexp"]]
  B_exp   <- Simulations[["Baseline_exp"]]
  S_noexp <- Simulations[[paste0("Scenario", n, "_noexp")]]
  S_exp   <- Simulations[[paste0("Scenario", n, "_exp")]]

  # Scenario 1 is Figure 4, scenario 2 is Figure 5, and so on
  pdf(paste0("Figure", n + 3, ".pdf"), width = 10, height = 10.75)
  par(mfrow = c(5, 4), mar = c(2.3, 3.4, 1.8, 0.6), mgp = c(1.4, 0.45, 0), tcl = -0.25,
      cex.main = 0.95, cex.axis = 0.85, las = 1)

  # Real GDP
  without_exp <- S_noexp$y_sa / B_noexp$y_sa
  with_exp    <- S_exp$y_sa / B_exp$y_sa
  plot(quarters, with_exp, type = "n", ylim = range(1, without_exp, with_exp), xlab = "", ylab = "", main = "Real GDP")
  abline(h = 1, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Real consumption
  without_exp <- S_noexp$c_sa / B_noexp$c_sa
  with_exp    <- S_exp$c_sa / B_exp$c_sa
  plot(quarters, with_exp, type = "n", ylim = range(1, without_exp, with_exp), xlab = "", ylab = "", main = "Real consumption")
  abline(h = 1, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Real NFC investment
  without_exp <- S_noexp$infc_sa / B_noexp$infc_sa
  with_exp    <- S_exp$infc_sa / B_exp$infc_sa
  plot(quarters, with_exp, type = "n", ylim = range(1, without_exp, with_exp), xlab = "", ylab = "", main = "Real NFC investment")
  abline(h = 1, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Real household investment
  without_exp <- S_noexp$ih_sa / B_noexp$ih_sa
  with_exp    <- S_exp$ih_sa / B_exp$ih_sa
  plot(quarters, with_exp, type = "n", ylim = range(1, without_exp, with_exp), xlab = "", ylab = "", main = "Real household investment")
  abline(h = 1, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Real exports
  without_exp <- S_noexp$x_sa / B_noexp$x_sa
  with_exp    <- S_exp$x_sa / B_exp$x_sa
  plot(quarters, with_exp, type = "n", ylim = range(1, without_exp, with_exp), xlab = "", ylab = "", main = "Real exports")
  abline(h = 1, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Real imports
  without_exp <- S_noexp$m_sa / B_noexp$m_sa
  with_exp    <- S_exp$m_sa / B_exp$m_sa
  plot(quarters, with_exp, type = "n", ylim = range(1, without_exp, with_exp), xlab = "", ylab = "", main = "Real imports")
  abline(h = 1, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Labor productivity
  without_exp <- S_noexp$prod_sa / B_noexp$prod_sa
  with_exp    <- S_exp$prod_sa / B_exp$prod_sa
  plot(quarters, with_exp, type = "n", ylim = range(1, without_exp, with_exp), xlab = "", ylab = "", main = "Labor productivity")
  abline(h = 1, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Profit share
  without_exp <- 100 * (S_noexp$ps_sa - B_noexp$ps_sa)
  with_exp    <- 100 * (S_exp$ps_sa - B_exp$ps_sa)
  plot(quarters, with_exp, type = "n", ylim = range(0, without_exp, with_exp), xlab = "", ylab = "", main = "Profit share (pp)")
  abline(h = 0, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Capacity utilization
  without_exp <- 100 * (S_noexp$u_sa - B_noexp$u_sa)
  with_exp    <- 100 * (S_exp$u_sa - B_exp$u_sa)
  plot(quarters, with_exp, type = "n", ylim = range(0, without_exp, with_exp), xlab = "", ylab = "", main = "Capacity utilization (pp)")
  abline(h = 0, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Unemployment rate
  without_exp <- 100 * (S_noexp$ur_sa - B_noexp$ur_sa)
  with_exp    <- 100 * (S_exp$ur_sa - B_exp$ur_sa)
  plot(quarters, with_exp, type = "n", ylim = range(0, without_exp, with_exp), xlab = "", ylab = "", main = "Unemployment rate (pp)")
  abline(h = 0, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Inflation
  without_exp <- 100 * (S_noexp$pi_rate - B_noexp$pi_rate)
  with_exp    <- 100 * (S_exp$pi_rate - B_exp$pi_rate)
  plot(quarters, with_exp, type = "n", ylim = range(0, without_exp, with_exp), xlab = "", ylab = "", main = "Inflation (pp)")
  abline(h = 0, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # House prices
  without_exp <- S_noexp$House_sa / B_noexp$House_sa
  with_exp    <- S_exp$House_sa / B_exp$House_sa
  plot(quarters, with_exp, type = "n", ylim = range(1, without_exp, with_exp), xlab = "", ylab = "", main = "House prices")
  abline(h = 1, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Expected prices (only in the model with expectations)
  with_exp <- S_exp$exp_pc - B_exp$exp_pc
  plot(quarters, with_exp, type = "n", ylim = range(0, with_exp), xlab = "", ylab = "", main = "Expected prices (points)")
  abline(h = 0, col = "gray80")
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Sentiment and confidence (only in the model with expectations)
  sentiment  <- S_exp$sentiment / B_exp$sentiment
  confidence <- S_exp$conf / B_exp$conf
  plot(quarters, sentiment, type = "n", ylim = range(1, sentiment, confidence), xlab = "", ylab = "", main = "Sentiment and confidence")
  abline(h = 1, col = "gray80")
  lines(quarters, sentiment, col = col_exp, lwd = 2)
  lines(quarters, confidence, col = col_exp, lwd = 2, lty = 3)
  if (mean(sentiment + confidence) > 2) legend_position <- "topright" else legend_position <- "bottomright"
  legend(legend_position, c("sentiment", "confidence"), col = col_exp, lty = c(1, 3), lwd = 2, bty = "n", cex = 0.8)

  # Loan rate
  without_exp <- 100 * (S_noexp$iL - B_noexp$iL)
  with_exp    <- 100 * (S_exp$iL - B_exp$iL)
  plot(quarters, with_exp, type = "n", ylim = range(0, without_exp, with_exp), xlab = "", ylab = "", main = "Loan rate (pp)")
  abline(h = 0, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Household net lending
  without_exp <- S_noexp$NLh_GDP - B_noexp$NLh_GDP
  with_exp    <- S_exp$NLh_GDP - B_exp$NLh_GDP
  plot(quarters, with_exp, type = "n", ylim = range(0, without_exp, with_exp), xlab = "", ylab = "", main = "Household net lending (pp of GDP)")
  abline(h = 0, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Government net lending
  without_exp <- S_noexp$NLg_GDP - B_noexp$NLg_GDP
  with_exp    <- S_exp$NLg_GDP - B_exp$NLg_GDP
  plot(quarters, with_exp, type = "n", ylim = range(0, without_exp, with_exp), xlab = "", ylab = "", main = "Gov. net lending (pp of GDP)")
  abline(h = 0, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Current account
  without_exp <- S_noexp$CA_GDP - B_noexp$CA_GDP
  with_exp    <- S_exp$CA_GDP - B_exp$CA_GDP
  plot(quarters, with_exp, type = "n", ylim = range(0, without_exp, with_exp), xlab = "", ylab = "", main = "Current account (pp of GDP)")
  abline(h = 0, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Government debt securities
  without_exp <- S_noexp$Bg_GDP - B_noexp$Bg_GDP
  with_exp    <- S_exp$Bg_GDP - B_exp$Bg_GDP
  plot(quarters, with_exp, type = "n", ylim = range(0, without_exp, with_exp), xlab = "", ylab = "", main = "Gov. debt securities (pp of GDP)")
  abline(h = 0, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  # Household net financial wealth
  without_exp <- S_noexp$WH_GDP - B_noexp$WH_GDP
  with_exp    <- S_exp$WH_GDP - B_exp$WH_GDP
  plot(quarters, with_exp, type = "n", ylim = range(0, without_exp, with_exp), xlab = "", ylab = "", main = "Household fin. wealth (pp of GDP)")
  abline(h = 0, col = "gray80")
  lines(quarters, without_exp, col = col_noexp, lwd = 2, lty = 2)
  lines(quarters, with_exp, col = col_exp, lwd = 2)

  dev.off()
}
