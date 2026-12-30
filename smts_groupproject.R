# Set working directory to the folder containing this script and the CSV files before running
#setwd("~/corvinus/semester5/Statistical Methods for Time Series Analysis/groupproject")
#setwd("C:/Users/david/OneDrive - Corvinus University of Budapest/Class documents/5. Semester/Statistical methods for Time Series/timeseries-project-main/timeseries-project-main")
rm(list = ls())    # delete all variables from memory
cat("\014")    # clean result window (Ctrl + L

# Data reading =================================================================

library(readr)
eu_natural_gas <- read_csv('PNGASEUUSDM.csv')
eu_natural_gas <- eu_natural_gas[
  eu_natural_gas$observation_date >= as.Date("2015-01-01") &
    eu_natural_gas$observation_date <= as.Date("2026-10-01"),
]
eu_wholesale_electricity <- read_csv('european_wholesale_electricity_price_data_monthly.csv')
#View(eu_wholesale_electricity)
eu_wholesale_electricity <- eu_wholesale_electricity[
  eu_wholesale_electricity$Date >= as.Date("2015-01-01") &
    eu_wholesale_electricity$Date <= as.Date("2026-10-01"),
]

finland_elec <- eu_wholesale_electricity[eu_wholesale_electricity$Country == "Finland",]
finland_elec <- finland_elec[,3:4]

hungary_elec <- eu_wholesale_electricity[eu_wholesale_electricity$Country == "Hungary",]
hungary_elec <- hungary_elec[,3:4]

italy_elec <- eu_wholesale_electricity[eu_wholesale_electricity$Country == "Italy",]
italy_elec <- italy_elec[,3:4]

# Time Series Plots ============================================================

hun_elec_ts <- ts(hungary_elec, start = c(2015,1), end = c(2026,10), frequency = 12)
fin_elec_ts <- ts(finland_elec, start = c(2015,1), end = c(2026,10), frequency = 12)
ita_elec_ts <- ts(italy_elec, start = c(2015,1), end = c(2026,10), frequency = 12)
eu_ng_ts <- ts(eu_natural_gas, start = c(2015,1), end = c(2026,10), frequency = 12)

par(mfrow = c(2, 2))

plot(hun_elec_ts[,2])
plot(fin_elec_ts[,2])
plot(ita_elec_ts[,2])
plot(eu_ng_ts[,2])

par(mfrow = c(1,1))

# ==============================================================================
# 1. Log Transformation & OLS Monthly Seasonal Adjustment ======================
# ==============================================================================
library(urca)
library(forecast)

# Natural logarithms (linearizes trends & makes seasonality additive)
l_hun <- log(hun_elec_ts[, 2])
l_fin <- log(fin_elec_ts[, 2])
l_ita <- log(ita_elec_ts[, 2])
l_ng  <- log(eu_ng_ts[, 2])

# OLS regressions on 11 monthly dummies (Dec = base month)
sa_hun   <- lm(l_hun ~ seasonaldummy(l_hun))
l_hun_SA <- ts(resid(sa_hun) + sa_hun$coefficients[1], start = c(2015, 1), frequency = 12)

sa_fin   <- lm(l_fin ~ seasonaldummy(l_fin))
l_fin_SA <- ts(resid(sa_fin) + sa_fin$coefficients[1], start = c(2015, 1), frequency = 12)

sa_ita   <- lm(l_ita ~ seasonaldummy(l_ita))
l_ita_SA <- ts(resid(sa_ita) + sa_ita$coefficients[1], start = c(2015, 1), frequency = 12)

sa_ng    <- lm(l_ng ~ seasonaldummy(l_ng))
l_ng_SA  <- ts(resid(sa_ng) + sa_ng$coefficients[1],   start = c(2015, 1), frequency = 12)

# First log-differences of seasonally adjusted series
dl_hun_SA <- diff(l_hun_SA)
dl_fin_SA <- diff(l_fin_SA)
dl_ita_SA <- diff(l_ita_SA)
dl_ng_SA  <- diff(l_ng_SA)

# ==============================================================================
# 2. Visual & Correlogram Inspection (Workflow 1, Step 1.1) ====================
# ==============================================================================
par(mfrow = c(2, 2))
plot.ts(l_hun_SA, main = "Hungary Log Elec (SA)", ylab = "ln(EUR/MWh)")
plot.ts(l_fin_SA, main = "Finland Log Elec (SA)", ylab = "ln(EUR/MWh)")
plot.ts(l_ita_SA, main = "Italy Log Elec (SA)",   ylab = "ln(EUR/MWh)")
plot.ts(l_ng_SA,  main = "EU Log Gas (SA)",       ylab = "ln(USD/MMBtu)")
par(mfrow = c(1, 1))

ggAcf(l_hun_SA); ggPacf(l_hun_SA)
ggAcf(l_fin_SA); ggPacf(l_fin_SA)
ggAcf(l_ita_SA); ggPacf(l_ita_SA)
ggAcf(l_ng_SA);  ggPacf(l_ng_SA)

# ==============================================================================
# 3. Unit Root & Stationarity Tests in LEVELS (Steps 1.2 & 1.4) ================
# ==============================================================================
# Sequential ADF protocol: start with "trend" -> check tt in @testreg -> "drift" -> "none"

# --- HUNGARY (Levels) ---
adf_hun_tr <- urca::ur.df(l_hun_SA, type = "trend", lags = 12, selectlags = "BIC")
summary(adf_hun_tr)
#trend not significant, onto drift

adf_hun_dr <- urca::ur.df(l_hun_SA, type = "drift", lags = 12, selectlags = "BIC")
summary(adf_hun_dr)
#intercept not significant, none

adf_hun_no <- urca::ur.df(l_hun_SA, type = "none",  lags = 12, selectlags = "BIC")
summary(adf_hun_no)
#highly non stationary

summary(urca::ur.kpss(l_hun_SA, type = "tau"))
#strong cofirmatiojn for non stationarity

summary(urca::ur.kpss(l_hun_SA, type = "mu"))
#even more

#Hungary in levels is not stationary


# --- FINLAND (Levels) ---
adf_fin_tr <- urca::ur.df(l_fin_SA, type = "trend", lags = 12, selectlags = "BIC")
summary(adf_fin_tr)
#trend not signif

adf_fin_dr <- urca::ur.df(l_fin_SA, type = "drift", lags = 12, selectlags = "BIC")
summary(adf_fin_dr)
#intercept signifant, seems to be signif at 5%, but not at 1%

adf_fin_no <- urca::ur.df(l_fin_SA, type = "none",  lags = 12, selectlags = "BIC")
summary(adf_fin_no)
#none version shows strong non stationarity, this is my final pick

summary(urca::ur.kpss(l_fin_SA, type = "tau"))
#non stationary

summary(urca::ur.kpss(l_fin_SA, type = "mu"))
#also

#Finland in levels is not stationary

# --- ITALY (Levels) ---
adf_ita_tr <- urca::ur.df(l_ita_SA, type = "trend", lags = 12, selectlags = "BIC")
summary(adf_ita_tr)
#trend not signif

adf_ita_dr <- urca::ur.df(l_ita_SA, type = "drift", lags = 12, selectlags = "BIC")
summary(adf_ita_dr)
#intercept not signif

adf_ita_no <- urca::ur.df(l_ita_SA, type = "none",  lags = 12, selectlags = "BIC")
summary(adf_ita_no)
#strong non stationarity

summary(urca::ur.kpss(l_ita_SA, type = "tau"))
#strong non stationarity

summary(urca::ur.kpss(l_ita_SA, type = "mu"))

#Italy in levels is not stationary

# --- EU NATURAL GAS (Levels) ---
adf_ng_tr <- urca::ur.df(l_ng_SA, type = "trend", lags = 12, selectlags = "BIC")
summary(adf_ng_tr)
#trend not signif

adf_ng_dr <- urca::ur.df(l_ng_SA, type = "drift", lags = 12, selectlags = "BIC")
summary(adf_ng_dr)
#intercept not signif

adf_ng_no <- urca::ur.df(l_ng_SA, type = "none",  lags = 12, selectlags = "BIC")
summary(adf_ng_no)
#strong non statinarity

summary(urca::ur.kpss(l_ng_SA, type = "tau"))
#stroong non stationarity

summary(urca::ur.kpss(l_ng_SA, type = "mu"))

# ==============================================================================
# 4. Unit Root & Stationarity Tests in FIRST DIFFERENCES (Confirming I(1)) =====
# ==============================================================================

# --- HUNGARY (First Differences) ---
dadf_hun_dr <- urca::ur.df(dl_hun_SA, type = "drift", lags = 12, selectlags = "BIC")
summary(dadf_hun_dr)
#intercept not signif

dadf_hun_no <- urca::ur.df(dl_hun_SA, type = "none",  lags = 12, selectlags = "BIC")
summary(dadf_hun_no)
#Stationary af

summary(urca::ur.kpss(dl_hun_SA, type = "mu"))
#also

#Hungary in differences is stationary

# --- FINLAND (First Differences) ---
dadf_fin_dr <- urca::ur.df(dl_fin_SA, type = "drift", lags = 12, selectlags = "BIC")
summary(dadf_fin_dr)
#intercept not signif

dadf_fin_no <- urca::ur.df(dl_fin_SA, type = "none",  lags = 12, selectlags = "BIC")
summary(dadf_fin_no)
#Stationary af

summary(urca::ur.kpss(dl_fin_SA, type = "mu"))
#also

#Finland in differences is stationary

# --- ITALY (First Differences) ---
dadf_ita_dr <- urca::ur.df(dl_ita_SA, type = "drift", lags = 12, selectlags = "BIC")
summary(dadf_ita_dr)
#intercept not signif


dadf_ita_no <- urca::ur.df(dl_ita_SA, type = "none",  lags = 12, selectlags = "BIC")
summary(dadf_ita_no)
#Stationary af


summary(urca::ur.kpss(dl_ita_SA, type = "mu"))
#Stationary af


# --- EU NATURAL GAS (First Differences) ---
dadf_ng_dr <- urca::ur.df(dl_ng_SA, type = "drift", lags = 12, selectlags = "BIC")
summary(dadf_ng_dr)
#intercept not signif

dadf_ng_no <- urca::ur.df(dl_ng_SA, type = "none",  lags = 12, selectlags = "BIC")
summary(dadf_ng_no)
#Stationary af


summary(urca::ur.kpss(dl_ng_SA, type = "mu"))
#also stationary

#Since for all levels we have non stationarity and for all differences we have stationarity,
#all our variables are integrated of order 1

# ==============================================================================
# 5. Presentation Visualizations (ggplot2) =====================================
# ==============================================================================
library(ggplot2)

# --- 5.1 All Four Seasonally Adjusted Log Series Together ---
df_levels_sa <- rbind(
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_hun_SA)),
             Series = "Hungary Electricity (ln EUR/MWh)", Value = as.numeric(l_hun_SA)),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_fin_SA)),
             Series = "Finland Electricity (ln EUR/MWh)", Value = as.numeric(l_fin_SA)),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_ita_SA)),
             Series = "Italy Electricity (ln EUR/MWh)",   Value = as.numeric(l_ita_SA)),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_ng_SA)),
             Series = "EU Natural Gas (ln USD/MMBtu)",    Value = as.numeric(l_ng_SA))
)

p_all_levels <- ggplot(df_levels_sa, aes(x = Date, y = Value, color = Series)) +
  geom_line(linewidth = 0.85) +
  scale_color_manual(values = c(
    "Hungary Electricity (ln EUR/MWh)" = "#D55E00",
    "Finland Electricity (ln EUR/MWh)" = "#0072B2",
    "Italy Electricity (ln EUR/MWh)"   = "#009E73",
    "EU Natural Gas (ln USD/MMBtu)"    = "#333333"
  )) +
  labs(
    title = "Seasonally Adjusted Log Energy Prices (2015–2026)",
    subtitle = "Wholesale electricity prices vs. EU natural gas benchmark (OLS monthly dummy adjusted)",
    x = NULL,
    y = "Log Price",
    color = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

print(p_all_levels)

# --- 5.2 Seasonal Adjustment Check: Unadjusted vs. Seasonally Adjusted ---
df_sa_check <- rbind(
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_hun)),
             Series = "Hungary Electricity", Type = "Unadjusted (Log)", Value = as.numeric(l_hun)),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_hun_SA)),
             Series = "Hungary Electricity", Type = "Seasonally Adjusted (OLS)", Value = as.numeric(l_hun_SA)),
  
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_fin)),
             Series = "Finland Electricity", Type = "Unadjusted (Log)", Value = as.numeric(l_fin)),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_fin_SA)),
             Series = "Finland Electricity", Type = "Seasonally Adjusted (OLS)", Value = as.numeric(l_fin_SA)),
  
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_ita)),
             Series = "Italy Electricity", Type = "Unadjusted (Log)", Value = as.numeric(l_ita)),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_ita_SA)),
             Series = "Italy Electricity", Type = "Seasonally Adjusted (OLS)", Value = as.numeric(l_ita_SA)),
  
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_ng)),
             Series = "EU Natural Gas", Type = "Unadjusted (Log)", Value = as.numeric(l_ng)),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_ng_SA)),
             Series = "EU Natural Gas", Type = "Seasonally Adjusted (OLS)", Value = as.numeric(l_ng_SA))
)

p_sa_check <- ggplot(df_sa_check, aes(x = Date, y = Value, color = Type, linetype = Type)) +
  geom_line(linewidth = 0.75) +
  facet_wrap(~ Series, scales = "free_y", ncol = 2) +
  scale_color_manual(values = c("Unadjusted (Log)" = "#999999", "Seasonally Adjusted (OLS)" = "#0072B2")) +
  scale_linetype_manual(values = c("Unadjusted (Log)" = "dashed", "Seasonally Adjusted (OLS)" = "solid")) +
  labs(
    title = "Seasonal Adjustment Verification (OLS Monthly Dummies)",
    subtitle = "Comparing raw log series against deseasonalized series (December baseline)",
    x = NULL,
    y = "Log Price",
    color = NULL,
    linetype = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

print(p_sa_check)

# --- 5.3 Cleaned-Up Differenced Stationary Series (First Log-Differences) ---
df_diffs <- rbind(
  data.frame(Date = seq.Date(as.Date("2015-02-01"), by = "month", length.out = length(dl_hun_SA)),
             Series = "Hungary Electricity (d.ln SA)", Value = as.numeric(dl_hun_SA)),
  data.frame(Date = seq.Date(as.Date("2015-02-01"), by = "month", length.out = length(dl_fin_SA)),
             Series = "Finland Electricity (d.ln SA)", Value = as.numeric(dl_fin_SA)),
  data.frame(Date = seq.Date(as.Date("2015-02-01"), by = "month", length.out = length(dl_ita_SA)),
             Series = "Italy Electricity (d.ln SA)",   Value = as.numeric(dl_ita_SA)),
  data.frame(Date = seq.Date(as.Date("2015-02-01"), by = "month", length.out = length(dl_ng_SA)),
             Series = "EU Natural Gas (d.ln SA)",       Value = as.numeric(dl_ng_SA))
)

p_diffs <- ggplot(df_diffs, aes(x = Date, y = Value)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#666666") +
  geom_line(color = "#1B4F72", linewidth = 0.7) +
  facet_wrap(~ Series, scales = "free_y", ncol = 2) +
  labs(
    title = "Stationary First Log-Differences of Seasonally Adjusted Series",
    subtitle = "Monthly log growth rates (I(0) verified via ADF and KPSS tests)",
    x = NULL,
    y = "First Log-Difference (Δ ln P)"
  ) +
  theme_minimal(base_size = 12)

print(p_diffs)

# --- 5.4 Side-by-Side Raw Levels vs. Natural Logs ---
df_raw_log <- rbind(
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_hun)),
             Country = "Hungary", Panel = "Hungary Electricity (EUR/MWh)",    Value = as.numeric(hun_elec_ts[, 2])),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_hun)),
             Country = "Hungary", Panel = "Hungary Electricity (ln EUR/MWh)", Value = as.numeric(l_hun)),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_fin)),
             Country = "Finland", Panel = "Finland Electricity (EUR/MWh)",    Value = as.numeric(fin_elec_ts[, 2])),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_fin)),
             Country = "Finland", Panel = "Finland Electricity (ln EUR/MWh)", Value = as.numeric(l_fin)),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_ita)),
             Country = "Italy",   Panel = "Italy Electricity (EUR/MWh)",      Value = as.numeric(ita_elec_ts[, 2])),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_ita)),
             Country = "Italy",   Panel = "Italy Electricity (ln EUR/MWh)",   Value = as.numeric(l_ita)),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_ng)),
             Country = "EU Gas",  Panel = "EU Natural Gas (USD/MMBtu)",       Value = as.numeric(eu_ng_ts[, 2])),
  data.frame(Date = seq.Date(as.Date("2015-01-01"), by = "month", length.out = length(l_ng)),
             Country = "EU Gas",  Panel = "EU Natural Gas (ln USD/MMBtu)",    Value = as.numeric(l_ng))
)

df_raw_log$Panel <- factor(df_raw_log$Panel, levels = c(
  "Hungary Electricity (EUR/MWh)", "Hungary Electricity (ln EUR/MWh)",
  "Finland Electricity (EUR/MWh)", "Finland Electricity (ln EUR/MWh)",
  "Italy Electricity (EUR/MWh)",   "Italy Electricity (ln EUR/MWh)",
  "EU Natural Gas (USD/MMBtu)",    "EU Natural Gas (ln USD/MMBtu)"
))

p_raw_vs_log <- ggplot(df_raw_log, aes(x = Date, y = Value, color = Country)) +
  geom_line(linewidth = 0.75, show.legend = FALSE) +
  facet_wrap(~ Panel, scales = "free_y", ncol = 2) +
  scale_color_manual(values = c(
    "Hungary" = "#D55E00",
    "Finland" = "#0072B2",
    "Italy"   = "#009E73",
    "EU Gas"  = "#333333"
  )) +
  labs(
    title = "Raw Price Levels vs. Natural Logs (Jan 2015–Oct 2026)",
    subtitle = "Unadjusted monthly series (T = 142) | Left: raw levels, Right: natural logarithms",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 11)

print(p_raw_vs_log)


# BOX-JENKINS ==================================================================
# stationarity tests are done 

## Model Selection and Diagnostics =============================================
### Hungary --------------------------------------------------------------------
library(gridExtra)
library(lmtest)

# White Noise Pre-Check (Workflow 2, Step 2.1)
bgtest(dl_hun_SA ~ 1, order = 12)
# autocorrelation present in the differenced series (not white noise)

p1 <- ggAcf(dl_hun_SA)
p2 <- ggPacf(dl_hun_SA)
grid.arrange(p1,p2,ncol=2)
# not sure, max 3 lags acf max 2 lags pacf, so ma max 3, ar max 2
# q = 3 included because ACF showed spikes up to lag 3 (pure MA(3) and ARMA(1,3) not estimated)

hun_ar1 <- Arima(dl_hun_SA, c(1,0,0))
hun_ar2 <- Arima(dl_hun_SA, c(2,0,0))
hun_ar12 <- Arima(dl_hun_SA, c(12,0,0))
hun_ma1 <- Arima(dl_hun_SA, c(0,0,1))
hun_ma2 <- Arima(dl_hun_SA, c(0,0,2))
hun_ma3 <- Arima(dl_hun_SA, c(0,0,3))
hun_arma11 <- Arima(dl_hun_SA, c(1,0,1))
hun_arma12 <- Arima(dl_hun_SA, c(1,0,2))
hun_arma13 <- Arima(dl_hun_SA, c(1,0,3))
hun_arma21 <- Arima(dl_hun_SA, c(2,0,1))
hun_arma22 <- Arima(dl_hun_SA, c(2,0,2))
hun_arma23 <- Arima(dl_hun_SA, c(2,0,3))

cbind(AIC(hun_ar1,hun_ar2,hun_ma1,hun_ma2,hun_ma3,hun_arma11,hun_arma12,hun_arma13,hun_arma21,hun_arma22,hun_arma23,hun_ar12),
      BIC(hun_ar1,hun_ar2,hun_ma1,hun_ma2,hun_ma3,hun_arma11,hun_arma12,hun_arma13,hun_arma21,hun_arma22,hun_arma23,hun_ar12))

# AIC selects MA(3), ARMA(1,3) and AR(2), but BIC selects AR(2) so we go with it

library(tseries)

coeftest(hun_ar2) # coefs significant enough
bgtest(resid(hun_ar2) ~ 1, order = 12)
# fail to reject H0: no remaining autocorrelation in the residuals (white noise check passed)

jarque.bera.test(resid(hun_ar2))
hist(resid(hun_ar2))
# Jarque-Bera rejects normality due to heavy tails/outliers; normality is checked separately from white noise (autocorrelation passed via BG test)

### Italy ----------------------------------------------------------------------
# White Noise Pre-Check (Workflow 2, Step 2.1)
bgtest(dl_ita_SA ~ 1, order = 12)
# fail to reject H0 of no autocorrelation in the differenced series; ARMA modelling is inconclusive

p1 <- ggAcf(dl_ita_SA)
p2 <- ggPacf(dl_ita_SA)
grid.arrange(p1,p2,ncol=2)
# maybe ar2 or ma2?

ita_ar1 <- Arima(dl_ita_SA, c(1,0,0))
ita_ar2 <- Arima(dl_ita_SA, c(2,0,0))
ita_ma1 <- Arima(dl_ita_SA, c(0,0,1))
ita_ma2 <- Arima(dl_ita_SA, c(0,0,2))
ita_arma11 <- Arima(dl_ita_SA, c(1,0,1))
ita_arma12 <- Arima(dl_ita_SA, c(1,0,2))
ita_arma21 <- Arima(dl_ita_SA, c(2,0,1))
ita_arma22 <- Arima(dl_ita_SA, c(2,0,2))

cbind(AIC(ita_ar1,ita_ar2,ita_ma1,ita_ma2,ita_arma11,ita_arma12,ita_arma21,ita_arma22),
      BIC(ita_ar1,ita_ar2,ita_ma1,ita_ma2,ita_arma11,ita_arma12,ita_arma21,ita_arma22))

# AIC chooses arma22, ar1 or ma1, BIC chooses ar1 and ma1

coeftest(ita_ar1) # coef not significant
bgtest(resid(ita_ar1)~1, order = 12)
# fail to reject H0: no remaining autocorrelation in the residuals (consistent with pre-check)

jarque.bera.test(resid(ita_ar1))
hist(resid(ita_ar1)) # Jarque-Bera rejects normality due to outliers/heavy tails (separate from white noise/autocorrelation check)

coeftest(ita_ma1) # coef not significant
bgtest(resid(ita_ma1)~1, order = 12)
# fail to reject H0: no remaining autocorrelation in the residuals (consistent with pre-check)
jarque.bera.test(resid(ita_ma1))
hist(resid(ita_ma1)) # Jarque-Bera rejects normality due to outliers/heavy tails (separate from white noise/autocorrelation check)

coeftest(ita_arma22) # all coefs significant
bgtest(resid(ita_arma22)~1, order = 12)
# fail to reject H0: no remaining autocorrelation in the residuals
jarque.bera.test(resid(ita_arma22))
hist(resid(ita_arma22)) # Jarque-Bera rejects normality due to outliers/heavy tails (separate from white noise/autocorrelation check)

# ARMA(2,2) fits with significant coefficients and passes BG(12),
# but ARMA modelling is inconclusive due to no autocorrelation in the pre-check

### Finland --------------------------------------------------------------------
# White Noise Pre-Check (Workflow 2, Step 2.1)
bgtest(dl_fin_SA ~ 1, order = 12)
# H1: autocorrelation exists.
# clear evidence for autocorrelation in the differenced series, arma modelling needed

p1 <- ggAcf(dl_fin_SA)
p2 <- ggPacf(dl_fin_SA)
grid.arrange(p1,p2,ncol=2)
# ar2,ma2,arma22 or some combination of these

fin_ar1 <- Arima(dl_fin_SA, c(1,0,0))
fin_ar2 <- Arima(dl_fin_SA, c(2,0,0))
fin_ma1 <- Arima(dl_fin_SA, c(0,0,1))
fin_ma2 <- Arima(dl_fin_SA, c(0,0,2))
fin_arma11 <- Arima(dl_fin_SA, c(1,0,1))
fin_arma12 <- Arima(dl_fin_SA, c(1,0,2))
fin_arma21 <- Arima(dl_fin_SA, c(2,0,1))
fin_arma22 <- Arima(dl_fin_SA, c(2,0,2))

cbind(AIC(fin_ar1,fin_ar2,fin_ma1,fin_ma2,fin_arma11,fin_arma12,fin_arma21,fin_arma22),
      BIC(fin_ar1,fin_ar2,fin_ma1,fin_ma2,fin_arma11,fin_arma12,fin_arma21,fin_arma22))
# AIC suggests ar2, arma22 or arma21, BIC indicates ar2 or ma1

coeftest(fin_ar2) # all coefs signif
bgtest(resid(fin_ar2)~1, order = 12)
# fail to reject H0: no remaining autocorrelation in the residuals
jarque.bera.test(resid(fin_ar2))
hist(resid(fin_ar2)) # Jarque-Bera rejects normality due to heavy tails/excess kurtosis (separate from white noise/autocorrelation check)

coeftest(fin_ma1) # coef signif
bgtest(resid(fin_ma1)~1, order = 12)
# BG test not significant at the 10% significance level (fail to reject H0 of no remaining autocorrelation)
jarque.bera.test(resid(fin_ma1))
hist(resid(fin_ma1)) # Jarque-Bera rejects normality due to heavy tails/outliers (separate from white noise/autocorrelation check)

coeftest(fin_arma21) # only ar2 coef significant
bgtest(resid(fin_arma21)~1, order = 12)
# fail to reject H0: no remaining autocorrelation in the residuals
jarque.bera.test(resid(fin_arma21))
hist(resid(fin_arma21)) # Jarque-Bera rejects normality due to heavy tails/outliers (separate from white noise/autocorrelation check)

coeftest(fin_arma22) # all coefs significant
bgtest(resid(fin_arma22)~1, order = 12)
# fail to reject H0: no remaining autocorrelation in the residuals
jarque.bera.test(resid(fin_arma22))
hist(resid(fin_arma22)) # Jarque-Bera rejects normality due to outliers and excess kurtosis (separate from white noise/autocorrelation check)

#go with ar2 since both ICs suggested it and it is a simpler model, arma22 comes close but BIC does not rate it

### Natural gas ----------------------------------------------------------------
# White Noise Pre-Check (Workflow 2, Step 2.1)
bgtest(dl_ng_SA ~ 1, order = 12)
# autocorrelation exists in the differenced series

p1 <- ggAcf(dl_ng_SA)
p2 <- ggPacf(dl_ng_SA)
grid.arrange(p1,p2,ncol=2)
# not sure, only large lags significant, maybe ar 12, but it adds too may vairables?

ng_ar1 <- Arima(dl_ng_SA, c(1,0,0))
ng_ar2 <- Arima(dl_ng_SA, c(2,0,0))
ng_ar12 <- Arima(dl_ng_SA, c(12,0,0))
ng_ma1 <- Arima(dl_ng_SA, c(0,0,1))
ng_ma2 <- Arima(dl_ng_SA, c(0,0,2))
ng_arma11 <- Arima(dl_ng_SA, c(1,0,1))
ng_arma12 <- Arima(dl_ng_SA, c(1,0,2))
ng_arma21 <- Arima(dl_ng_SA, c(2,0,1))
ng_arma22 <- Arima(dl_ng_SA, c(2,0,2))

cbind(AIC(ng_ar1,ng_ar2,ng_ma1,ng_ma2,ng_arma11,ng_arma12,ng_arma21,ng_arma22,ng_ar12),
      BIC(ng_ar1,ng_ar2,ng_ma1,ng_ma2,ng_arma11,ng_arma12,ng_arma21,ng_arma22,ng_ar12))

# AIC: arma11, ma1, ma2; BIC: ma1, ar1
#ar12 is okay in aic but falls of in BIC due to many parameters

coeftest(ng_ar1) # coef not signif
bgtest(resid(ng_ar1)~1, order = 12)
# remaining autocorrelation
jarque.bera.test(resid(ng_ar1))
hist(resid(ng_ar1)) # Jarque-Bera rejects normality due to outliers/heavy tails (separate from white noise/autocorrelation check)

coeftest(ng_ma1) # coef not signif
bgtest(resid(ng_ma1)~1, order = 12)
# remaining autocorrelation
jarque.bera.test(resid(ng_ma1))
hist(resid(ng_ma1)) # Jarque-Bera rejects normality due to outliers/heavy tails (separate from white noise/autocorrelation check)

coeftest(ng_arma11) # both coefs significant
bgtest(resid(ng_arma11)~1, order = 12)
# fail to reject H0: no remaining autocorrelation in the residuals
jarque.bera.test(resid(ng_arma11))
hist(resid(ng_arma11)) # Jarque-Bera rejects normality due to outliers/heavy tails (separate from white noise/autocorrelation check)

#arma11

## ARMA Model Selection Summary (on first-differenced SA log series) ==========
# - Hungary (dl_hun_SA): 
#   AR(2) 
# - Italy (dl_ita_SA):   No ARMA  vs. ARMA(2,2)
#   ARMA modelling is inconclusive because the pre-check found no autocorr
# - Finland (dl_fin_SA): 
#   AR(2)  Pre-check found autocorr
#   favored by both AIC & BIC, simpler than ARMA(2,2)
# - EU Gas (dl_ng_SA):  
#   ARMA(1,1) | Pre-check found autocorr

# Note: All 4 models pass BG(12) (no remaining autocorrelation / white noise
#       check), while rejecting Jarque-Bera normality due to heavy tails /
#       outliers (e.g., 2022 shocks), which is a separate secondary check.



## Forecast (Workflow 2, Step 2.3 #6 & Step 2.4) ===============================
# One-step combined ARIMAX in log-levels with monthly seasonal dummies as xreg
# Training hold-out split: 1:130 (Jan 2015 - Oct 2025), Test: 131:142 (Nov 2025 - Oct 2026), h = 12
# Note: update order = c(p, 1, q) below if order = 12 bgtest changes a selected model.
# INTERPRETATION CRITERIA for EVERY series below:
#   - bgtest(..., order = 12): H0: no residual autocorrelation (WN). Want p > 0.05.
#   - coeftest(whole_model_short): check parameter stability vs. full-sample model.
#   - accuracy(fc_short, l_*[131:142]): compare Training set vs. Test set RMSE, MAE, MAPE.
#     Similar or moderately higher Test errors indicate reasonable out-of-sample fit;
#     much larger Test errors signal overfitting or structural change.
#   - fc_*$mean: 12-month-ahead log-price forecasts (Nov 2026 - Oct 2027).

### Hungary (AR(2) -> ARIMA(2,1,0) + monthly dummies) --------------------------
dum_hun        <- as.matrix(seasonaldummy(l_hun))
dum_hun_train  <- dum_hun[1:130, ]
dum_hun_test   <- dum_hun[131:142, ]
dum_hun_future <- as.matrix(seasonaldummy(l_hun, h = 12))

hun_whole <- Arima(l_hun, order = c(2, 1, 0), xreg = dum_hun)
bgtest(hun_whole$residuals ~ 1, order = 12)
# with previously selected best model, and with dummies added the autocorrelation remains


#lest try arma 21, which was second best
hun_whole <- Arima(l_hun, order = c(2, 1, 1), xreg = dum_hun)
bgtest(hun_whole$residuals ~ 1, order = 12)
#better but also not perfect

# Compare with vs. without seasonal dummies
hun_no_dum <- Arima(l_hun, order = c(2, 1, 0))
bgtest(hun_no_dum$residuals ~ 1, order = 12)

# Check which exact lag(s) drive the BG statistic
bgtest(hun_whole$residuals ~ 1, order = 12)
ggAcf(hun_whole$residuals)
#remaining autocorrelation at ar 12
#adding an ma term did not help and ar 12 adds
#too many parameters to be a good model, went back to check ar12 on hungary, 12th lag is significant but adds 8 other insignificant ones, doesnt feel like good choice

#proceeding with arma21, but we must note that there will be some remaining autocorrelation in resids
fc_hun <- forecast(hun_whole, h = 12, xreg = dum_hun_future)
fc_hun$mean
plot(fc_hun, main = "Hungary Log Elec Forecast (12 months)")

hun_whole_short <- Arima(l_hun[1:130], order = c(2, 1, 1), xreg = dum_hun_train)
coeftest(hun_whole_short)
bgtest(hun_whole_short$residuals ~ 1, order = 12)
#for the short one there is no remaining autocorrelation

fc_hun_short <- forecast(hun_whole_short, h = 12, xreg = dum_hun_test)
accuracy(fc_hun_short, l_hun[131:142])

#For Hungary's ARIMA(2,1,1) model with monthly dummies,
#forecast errors nearly double outside the training sample:
#RMSE rises from 0.180 to 0.343, and MAE rises from 0.140 to 0.284.
#Because test ME equals MAE (0.284) and MPE equals MAPE (5.68%),
#the model predicted too low in all 12 hold-out months.

### Italy (ARMA(2,2) -> ARIMA(2,1,2) + monthly dummies) ------------------------
dum_ita        <- as.matrix(seasonaldummy(l_ita))
dum_ita_train  <- dum_ita[1:130, ]
dum_ita_test   <- dum_ita[131:142, ]
dum_ita_future <- as.matrix(seasonaldummy(l_ita, h = 12))

ita_whole <- Arima(l_ita, order = c(2, 1, 2), xreg = dum_ita)
bgtest(ita_whole$residuals ~ 1, order = 12)
# no remaining autocorrelation in resids

fc_ita <- forecast(ita_whole, h = 12, xreg = dum_ita_future)
fc_ita$mean
plot(fc_ita, main = "Italy Log Elec Forecast (12 months)")

ita_whole_short <- Arima(l_ita[1:130], order = c(2, 1, 2), xreg = dum_ita_train)
coeftest(ita_whole_short)
bgtest(ita_whole_short$residuals ~ 1, order = 12)
fc_ita_short <- forecast(ita_whole_short, h = 12, xreg = dum_ita_test)
accuracy(fc_ita_short, l_ita[131:142])

#For Italy's ARIMA(2,1,2) model with monthly dummies,
#forecast errors roughly triple outside the training sample:
#RMSE rises from 0.144 to 0.398, and MAE rises from 0.108 to 0.344.
#Because test ME (0.333) is close to MAE (0.344) and MPE (6.55%) is close to MAPE (6.77%),
#the model predicted too low in nearly all hold-out months.

### Finland (AR(2) -> ARIMA(2,1,0) + monthly dummies) --------------------------
dum_fin        <- as.matrix(seasonaldummy(l_fin))
dum_fin_train  <- dum_fin[1:130, ]
dum_fin_test   <- dum_fin[131:142, ]
dum_fin_future <- as.matrix(seasonaldummy(l_fin, h = 12))

fin_whole <- Arima(l_fin, order = c(2, 1, 0), xreg = dum_fin)
bgtest(fin_whole$residuals ~ 1, order = 12)
# no remaining autocorrealtion in residuals

fc_fin <- forecast(fin_whole, h = 12, xreg = dum_fin_future)
fc_fin$mean
plot(fc_fin, main = "Finland Log Elec Forecast (12 months)")
#higher variance visible

fin_whole_short <- Arima(l_fin[1:130], order = c(2, 1, 0), xreg = dum_fin_train)
coeftest(fin_whole_short)
bgtest(fin_whole_short$residuals ~ 1, order = 12)
fc_fin_short <- forecast(fin_whole_short, h = 12, xreg = dum_fin_test)
accuracy(fc_fin_short, l_fin[131:142])

#For Finland's ARIMA(2,1,0) model with monthly dummies,
#forecast errors nearly double outside the training sample:
#RMSE rises from 0.301 to 0.532, and MAE rises from 0.219 to 0.421.
#Because test ME (0.018) is close to zero while MAE (0.421) and MAPE (11.20%) are large,
#the model shows little overall bias and misses mainly due to large swings in both directions.


### Natural gas (ARMA(1,1) -> ARIMA(1,1,1) + monthly dummies) ------------------
dum_ng        <- as.matrix(seasonaldummy(l_ng))
dum_ng_train  <- dum_ng[1:130, ]
dum_ng_test   <- dum_ng[131:142, ]
dum_ng_future <- as.matrix(seasonaldummy(l_ng, h = 12))

ng_whole <- Arima(l_ng, order = c(1, 1, 1), xreg = dum_ng)
bgtest(ng_whole$residuals ~ 1, order = 12)
# borderline, at most significance levels we accept that 
#there is no autocorrelation remaining in the model

fc_ng <- forecast(ng_whole, h = 12, xreg = dum_ng_future)
fc_ng$mean
plot(fc_ng, main = "EU Natural Gas Log Price Forecast (12 months)")

ng_whole_short <- Arima(l_ng[1:130], order = c(1, 1, 1), xreg = dum_ng_train)
coeftest(ng_whole_short)
bgtest(ng_whole_short$residuals ~ 1, order = 12)
fc_ng_short <- forecast(ng_whole_short, h = 12, xreg = dum_ng_test)
accuracy(fc_ng_short, l_ng[131:142])

#For EU natural gas's ARIMA(1,1,1) model with monthly dummies,
#forecast errors more than triple outside the training sample:
#RMSE rises from 0.170 to 0.551, and MAE rises from 0.124 to 0.477.
#Because test ME (0.403) is close to MAE (0.477) and MPE (13.17%) is close to MAPE (16.43%),
#the model strongly underpredicted most of the hold-out period, with smaller overprediction in part of the year.


# Cointegration ================================================================
# Fixed: run cointegrating regressions on seasonally adjusted log series (l_*_SA)
coint_hunng <- lm(l_hun_SA ~ 1 + l_ng_SA)
summary(coint_hunng)

# estimated equation (if coint exists):

# l_hun_SA = 2.55624 + 0.80999*l_ng_SA

#cointegrating vector:

# [1,-0.81]

#R squared : 0.84

resid_hunng <- resid(coint_hunng)
plot(resid_hunng, type = "l", main = "Cointegrating Residual: Hungary - EU Gas (SA)")


coint_itang <- lm(l_ita_SA ~ 1 + l_ng_SA)
summary(coint_itang)

# estimated equation (if coint exists):

# l_ita_SA = 2.63283     + 0.83290    *l_ng_SA

#cointegrating vector:

# [1,-0.8329]

#R squared : 0.9207

resid_itang <- resid(coint_itang)
plot(resid_itang, type = "l", main = "Cointegrating Residual: Italy - EU Gas (SA)")

coint_finng <- lm(l_fin_SA ~ 1 + l_ng_SA)
summary(coint_finng)

# estimated equation (if coint exists):

# l_fin_SA = 2.85964         + 0.49480      *l_ng_SA

#cointegrating vector:

# [1,-0.49480]

#R squared : 0.4552

#here, should these relationships be confirmed by the following tests, we 
# can already see how finland is less defined by gas prices

resid_finng <- resid(coint_finng)
plot(resid_finng, type = "l", main = "Cointegrating Residual: Finland - EU Gas (SA)")


## Engle-Granger Test (ADF on Residuals, Workflow 4, Step 4.3 #1) ==============
# CRITICAL: ALWAYS use type = "none" and DO NOT use R's printed Dickey-Fuller critical values!
# H0: residuals have a unit root (NO cointegration; spurious regression)
# H1: residuals are stationary (cointegration exists)
# LEFT-TAILED vs. Engle-Granger CVs (2 variables with constant):
#   10%: -3.07  |  5%: -3.37  |  1%: -3.95
#   Reject H0 (cointegration exists) if tau1 < EG CV (more negative).
#   Check @testreg for actual BIC-selected lags (@lags only prints max = 10).

eg_adf_hunng <- urca::ur.df(resid_hunng, type = "none", lags = 10, selectlags = "BIC")
summary(eg_adf_hunng)
eg_adf_hunng@testreg

# there is a cointegrating relelationship for 5% and 10%, but only close to 1%

eg_adf_itang <- urca::ur.df(resid_itang, type = "none", lags = 10, selectlags = "BIC")
summary(eg_adf_itang)
eg_adf_itang@testreg

#same result, there is a cointegrating relationship at 10 and 5%, but not qute at 1%

eg_adf_finng <- urca::ur.df(resid_finng, type = "none", lags = 10, selectlags = "BIC")
summary(eg_adf_finng)
eg_adf_finng@testreg

#-5.0578, cointegration exists at 10,5 and 1% as well
#(-3.07 / -3.37 / -3.95)

## Phillips-Ouliaris Test (ca.po, Workflow 4, Step 4.3 #2) =====================
# H0: residuals are non-stationary (NO cointegration)
# H1: residuals are stationary (cointegration exists)
# RIGHT-TAILED: reject H0 if Pu test-statistic > critical value (10pct / 5pct / 1pct).

eg_hunng <- ca.po(cbind(l_hun_SA, l_ng_SA), demean = "constant", lag = "short")
summary(eg_hunng)

#there is a cointegrating relationship at 10 and 5%, but not at 1%

# --> there is cointegration !!

eg_itang <- ca.po(cbind(l_ita_SA, l_ng_SA), demean = "constant", lag = "short")
summary(eg_itang)

#not significant even at 10%, there is no cointegration based on this test

eg_finng <- ca.po(cbind(l_fin_SA, l_ng_SA), demean = "constant", lag = "short")
summary(eg_finng)

#once again there is a very clear signal for cointegration for finland, which is counter intuitive

## Cointegration Test Summary (on SA log series, Jan 2015 - Oct 2026) ==========
# CVs | EG (left-tailed): -3.07 (10%), -3.37 (5%), -3.95 (1%)
#     | PO Pu (right-tailed): 27.85 (10%), 33.71 (5%), 48.00 (1%)
#
# - Hungary (l_hun_SA ~ l_ng_SA): beta = 0.810, R^2 = 0.840, z.lag.1 = -0.243
#   | EG = -3.925 (5%, near 1%), PO Pu = 36.294 (5%).
#   | Verdict: Cointegrated at 5% (both tests agree) -> run ECM.
# - Italy (l_ita_SA ~ l_ng_SA):   beta = 0.833, R^2 = 0.921, z.lag.1 = -0.198
#   | EG = -3.613 (5%), PO Pu = 26.474 (fails 10%).
#   | Verdict: Mixed / borderline -> run ECM as tie-breaker + 1st-diff VAR check.
# - Finland (l_fin_SA ~ l_ng_SA): beta = 0.495, R^2 = 0.455, z.lag.1 = -0.429
#   | EG = -5.058 (1%), PO Pu = 95.043 (1%).
#   | Verdict: Cointegrated at 1% (both tests agree) -> run ECM, noting weaker
#     gas explanatory power (beta = 0.495) and larger, fast-reverting shocks characteristic of renewables.
#
# Takeaway: Elasticity and R^2 match expectations (Italy/Hungary >> Finland).
# Finland rejects non stationary residuals more strongly. High deviations but very quick recovery
# Italy shows tighter fit but cannot be confirmed as cointegrated.

# ==============================================================================
# 6. Error Correction Model (ECM) (Workflow 4, Step 4.4) =======================
# ==============================================================================
# ECM on first-differenced SA log series with lagged ECT and 4 monthly lags.
# Hungary/Finland: cointegration confirmed. Italy: mixed evidence -> ECM check.
# INTERPRETATION CRITERIA for EVERY pair below:
#   - Electricity equation: negative & significant ECT -> equilibrium adjustment.
#   - Gas equation: positive & significant ECT -> equilibrium adjustment
#     (given positive long-run elasticity).
#   - Insignificant ECT: insufficient evidence of adjustment.
#   - bgtest(..., order = 12): H0: no residual autocorrelation (want p > 0.05).
#   - linearHypothesis(): H0: tested short-run coefficients are jointly zero.
#     Reject if p < 0.05 -> joint exclusion is not supported.

library(dynlm)
library(car)

resid_hunng_ts <- ts(resid_hunng, start = c(2015, 1), frequency = 12)
resid_itang_ts <- ts(resid_itang, start = c(2015, 1), frequency = 12)
resid_finng_ts <- ts(resid_finng, start = c(2015, 1), frequency = 12)

### Hungary - EU Gas ECM -------------------------------------------------------

### Hungary - Electricity equation
eq_dhun_hunng <- dynlm(dl_hun_SA ~ 1 + L(resid_hunng_ts, 1) + L(dl_hun_SA, 1:4) + L(dl_ng_SA, 1:4))

#Examine coefficient significance
summary(eq_dhun_hunng)
# L(resid_hunng_ts, 1) =  -0.1407 and p value = 0.0576 - 
# significant at 10% level but not at 5% 
# L(dl_hun_sa, 1:4)2 - Second electricity price lag significant at 5% level

# Residual diagnostics
bgtest(resid(eq_dhun_hunng) ~ 1, order = 12)

# Joint test of seven potentially redundant short-run coefficients
car::linearHypothesis(
  eq_dhun_hunng,
  c(
    paste0("L(dl_hun_SA, 1:4)", c(1, 3, 4), " = 0"),
    paste0("L(dl_ng_SA, 1:4)", 1:4, " = 0")
  )
)
#p = 0.2061
# Fail to reject joint exclusion of seven short-run coefficients.
# Unrestricted model retained as baseline.

### Hungary - Natural gas equation
eq_dng_hunng <- dynlm(dl_ng_SA ~ 1 + L(resid_hunng_ts, 1) + L(dl_hun_SA, 1:4) + L(dl_ng_SA, 1:4))

#Examine coefficient significance
summary(eq_dng_hunng)

# L(resid_hunng_ts, 1) value is 0.0836 and the p value is 0.254 
# Not significant at any level
# All short-run coefficients are individually insignificant at 5%.

bgtest(resid(eq_dng_hunng) ~ 1, order = 12)

# Joint test of all eight short-run coefficients
car::linearHypothesis(
  eq_dng_hunng,
  c(
    paste0("L(dl_hun_SA, 1:4)", 1:4, " = 0"),
    paste0("L(dl_ng_SA, 1:4)", 1:4, " = 0")))
# P value is 0.2413 
# Fail to reject H0 at 5%
# Insufficient evidence of overall short-run joint significance.

### Italy - EU Gas ECM ---------------------------------------------------------

### Italy - Electricity equation 

eq_dita_itang <- dynlm(dl_ita_SA ~ 1 + L(resid_itang_ts, 1) + L(dl_ita_SA, 1:4) + L(dl_ng_SA, 1:4))

# Examine coefficient significance
summary(eq_dita_itang)
# L(resid_itang_ts, 1) value is -0.0882 and the p value is 0.326
# Not significant at any level
# All short-run coefficients are individually insignificant at 5%.

# Residual diagnostics
bgtest(resid(eq_dita_itang) ~ 1, order = 12)

# Joint test of all eight short-run coefficients
car::linearHypothesis(
  eq_dita_itang,
  c(
    paste0("L(dl_ita_SA, 1:4)", 1:4, " = 0"),
    paste0("L(dl_ng_SA, 1:4)", 1:4, " = 0")))
# P value is 0.6045 
# Fail to reject H0 at 5%
# Insufficient evidence of overall short-run joint significance.

### Italy - Natural gas equation

eq_dng_itang <- dynlm(dl_ng_SA ~ 1 + L(resid_itang_ts, 1) + L(dl_ita_SA, 1:4) + L(dl_ng_SA, 1:4))

# Examine coefficient significance
summary(eq_dng_itang)
# L(resid_itang_ts, 1) value is 0.1382 and the p value is 0.202 
# Statistically insignificant.
# All short-run coefficients are individually insignificant at 5%.

# Residual diagnostics
bgtest(resid(eq_dng_itang) ~ 1, order = 12)

# Joint test of all eight short-run coefficients
car::linearHypothesis(
  eq_dng_itang,
  c(
    paste0("L(dl_ita_SA, 1:4)", 1:4, " = 0"),
    paste0("L(dl_ng_SA, 1:4)", 1:4, " = 0")))
# P value is 0.3544 
# Fail to reject H0 at 5%.
# Insufficient evidence of overall short-run joint significance.

### Finland - EU Gas ECM -------------------------------------------------------

### Finland - Electricity equation

eq_dfin_finng <- dynlm(dl_fin_SA ~ 1 + L(resid_finng_ts, 1) + L(dl_fin_SA, 1:4) + L(dl_ng_SA, 1:4))

# Examine coefficient significance
summary(eq_dfin_finng)

# L(resid_finng_ts, 1) value is -0.3385 and the p value is 0.0014 
# Statistically significant at 1%
# Approximately 33.85% of the previous equilibrium deviation is corrected through electricity prices, other terms held constant.
# All short-run coefficients are individually insignificant at 5%

# Residual diagnostics
bgtest(resid(eq_dfin_finng) ~ 1, order = 12)

# Joint test of all eight short-run coefficients
car::linearHypothesis(
  eq_dfin_finng,
  c(
    paste0("L(dl_fin_SA, 1:4)", 1:4, " = 0"),
    paste0("L(dl_ng_SA, 1:4)", 1:4, " = 0")))
# P value is 0.2006 
# Fail to reject H0 at 5%.
# Insufficient evidence of overall short-run joint significance.

### Finland - Natural gas equation

eq_dng_finng <- dynlm(dl_ng_SA ~ 1 + L(resid_finng_ts, 1) + L(dl_fin_SA, 1:4) + L(dl_ng_SA, 1:4))

# Examine coefficient significance
summary(eq_dng_finng)

# L(resid_hunng_ts, 1) value is -0.0.257 and the p value is 0.0014 
# Statistically insignificant.
# L(dl_fin_SA, 1:4)3 - third Finish electricity lag is significant at 10% (p = 0.0899) but not at 5%
# All short-run coefficients are individually insignificant at 5%.

# Residual diagnostics
bgtest(resid(eq_dng_finng) ~ 1, order = 12)

# Joint test of all eight short-run coefficients
car::linearHypothesis(
  eq_dng_finng,
  c(
    paste0("L(dl_fin_SA, 1:4)", 1:4, " = 0"),
    paste0("L(dl_ng_SA, 1:4)", 1:4, " = 0")))
# P value is 0.298
# Fail to reject H0 at 5%.
# Insufficient evidence of overall short-run joint significance.

# ==============================================================================
# 7. VAR, Granger Causality & IRFs — ONLY for NON-Cointegrated Pairs (Wf 3) ====
# ==============================================================================
# Execute / report a pair below ONLY if cointegration is NOT found!
# All variables are first-differenced (stationary I(0)).
# Cholesky ordering: cbind(dl_ng_SA, dl_*_SA) -> EU gas does NOT react contemporaneously
#   to a single country's electricity shock; electricity reacts contemporaneously to EU gas.
# INTERPRETATION CRITERIA:
#   - VARselect: note preferred lag p under AIC, HQ, SC (BIC), FPE.
#   - lrtest(longer, shorter): H0: excluded higher lag(s) jointly 0 (shorter VAR sufficient).
#     Reject if p < 0.05 -> keep longer VAR. Effective sample MUST match (5:141 = 137 obs).
#   - Stability (summary): ALL "Roots of the characteristic polynomial" must be < 1.
#   - Residual diagnostics: equation-by-equation bgtest (order = 12) & serial.test (lags.pt = 12).
#     H0: no serial correlation (want p > 0.05).
#   - causality(..., cause = X): read ONLY the $Granger section.
#     H0: X does NOT Granger-cause other variable (reject if p < 0.05).
#   - car::linearHypothesis: H0: listed lagged coefficients jointly 0 (reject if p < 0.05).
#   - irf plot: response is significant at horizon h if 95% band does NOT contain 0.
#   (If VARselect/lrtest picks p != 2, swap *_var2 and the lag list in linearHypothesis.)

library(vars)

### Finland - EU Gas VAR -------------------------------------------------------
finng_VAR <- cbind(dl_ng_SA, dl_fin_SA)
VARselect(finng_VAR, lag.max = 4)

finng_var1 <- VAR(finng_VAR[4:141, ], p = 1, type = "const")
finng_var2 <- VAR(finng_VAR[3:141, ], p = 2, type = "const")
finng_var3 <- VAR(finng_VAR[2:141, ], p = 3, type = "const")
finng_var4 <- VAR(finng_VAR[1:141, ], p = 4, type = "const")
lrtest(finng_var2, finng_var1)
lrtest(finng_var3, finng_var2)
lrtest(finng_var4, finng_var3)
# INTERPRET: choose optimal p using VARselect + lrtest (reject restricted if p < 0.05)

summary(finng_var2)
# INTERPRET: verify all characteristic polynomial roots < 1

errorterm_finng <- as.data.frame(resid(finng_var2))
lapply(errorterm_finng, function(x) { bgtest(x ~ 1, order = 12) })
serial.test(finng_var2, lags.pt = 12, type = "PT.asymptotic")
# INTERPRET: want p > 0.05 in both equation-by-equation BG and system Portmanteau tests

causality(finng_var2, cause = "dl_ng_SA")   # Read ONLY $Granger
causality(finng_var2, cause = "dl_fin_SA")  # Read ONLY $Granger
eq_fin_finng <- finng_var2$varresult$dl_fin_SA
car::linearHypothesis(eq_fin_finng, c("dl_ng_SA.l1", "dl_ng_SA.l2"))
eq_ng_finng <- finng_var2$varresult$dl_ng_SA
car::linearHypothesis(eq_ng_finng, c("dl_fin_SA.l1", "dl_fin_SA.l2"))
# INTERPRET: H0 = no Granger causality; reject if p < 0.05

fin_ng.irf <- irf(finng_var2, impulse = "dl_ng_SA", response = "dl_fin_SA")
plot(fin_ng.irf)
ng_fin.irf <- irf(finng_var2, impulse = "dl_fin_SA", response = "dl_ng_SA")
plot(ng_fin.irf)
# INTERPRET: significant at horizon h where 95% CI band excludes 0

### Hungary - EU Gas VAR -------------------------------------------------------
hunng_VAR <- cbind(dl_ng_SA, dl_hun_SA)
VARselect(hunng_VAR, lag.max = 4)

hunng_var1 <- VAR(hunng_VAR[4:141, ], p = 1, type = "const")
hunng_var2 <- VAR(hunng_VAR[3:141, ], p = 2, type = "const")
hunng_var3 <- VAR(hunng_VAR[2:141, ], p = 3, type = "const")
hunng_var4 <- VAR(hunng_VAR[1:141, ], p = 4, type = "const")
lrtest(hunng_var2, hunng_var1)
lrtest(hunng_var3, hunng_var2)
lrtest(hunng_var4, hunng_var3)
# INTERPRET: choose optimal p using VARselect + lrtest (reject restricted if p < 0.05)

summary(hunng_var2)
# INTERPRET: verify all characteristic polynomial roots < 1

errorterm_hunng <- as.data.frame(resid(hunng_var2))
lapply(errorterm_hunng, function(x) { bgtest(x ~ 1, order = 12) })
serial.test(hunng_var2, lags.pt = 12, type = "PT.asymptotic")
# INTERPRET: want p > 0.05 in both BG and Portmanteau tests

causality(hunng_var2, cause = "dl_ng_SA")   # Read ONLY $Granger
causality(hunng_var2, cause = "dl_hun_SA")  # Read ONLY $Granger
eq_hun_hunng <- hunng_var2$varresult$dl_hun_SA
car::linearHypothesis(eq_hun_hunng, c("dl_ng_SA.l1", "dl_ng_SA.l2"))
eq_ng_hunng <- hunng_var2$varresult$dl_ng_SA
car::linearHypothesis(eq_ng_hunng, c("dl_hun_SA.l1", "dl_hun_SA.l2"))
# INTERPRET: H0 = no Granger causality; reject if p < 0.05

hun_ng.irf <- irf(hunng_var2, impulse = "dl_ng_SA", response = "dl_hun_SA")
plot(hun_ng.irf)
ng_hun.irf <- irf(hunng_var2, impulse = "dl_hun_SA", response = "dl_ng_SA")
plot(ng_hun.irf)
# INTERPRET: significant at horizon h where 95% CI band excludes 0

### Italy - EU Gas VAR ---------------------------------------------------------
itang_VAR <- cbind(dl_ng_SA, dl_ita_SA)
VARselect(itang_VAR, lag.max = 4)
# All criterion values support lag 1, which makes a compelling case for it.

itang_var1 <- VAR(itang_VAR[4:141, ], p = 1, type = "const")
itang_var2 <- VAR(itang_VAR[3:141, ], p = 2, type = "const")
itang_var3 <- VAR(itang_VAR[2:141, ], p = 3, type = "const")
itang_var4 <- VAR(itang_VAR[1:141, ], p = 4, type = "const")
lrtest(itang_var2, itang_var1)
# lrtest suggests that lag 1 is enough, it has a p-value of 0.4557
lrtest(itang_var3, itang_var2)
lrtest(itang_var4, itang_var3)
lrtest(itang_var3, itang_var1)
# lag 3 could have a case with 10% significance value, however we will consider that too low
# because of criterion values as well
# INTERPRET: choose optimal p using VARselect + lrtest (reject restricted if p < 0.05)

summary(itang_var1)
# INTERPRET: verify all characteristic polynomial roots < 1
# All characteristic polynomials are below 1, namely 0.1435 0.1036

errorterm_itang <- as.data.frame(resid(itang_var1))
lapply(errorterm_itang, function(x) { bgtest(x ~ 1, order = 12) })
# There may be some residual autocorrelation left in the function of the 
# natural gas equation.However we can reject it only at 10%, not at 5% so we'll take it
# p-values: dl_ng_SA = 0.06313, dl_ita_SA = 0.1557 
serial.test(itang_var1, lags.pt = 12, type = "PT.asymptotic")
# INTERPRET: want p > 0.05 in both BG and Portmanteau tests
# p-value is 0.1441 --> no rejection, no autocorrelation left

causality(itang_var1, cause = "dl_ng_SA")   # Read ONLY $Granger
# p-value = 0.2981, we keep H0: dl_ng_SA do not Granger-cause dl_ita_SA
causality(itang_var1, cause = "dl_ita_SA")  # Read ONLY $Granger
# p-value = 0.6224, we keep H0: dl_ita_SA do not Granger-cause dl_ng_SA
eq_ita_itang <- itang_var1$varresult$dl_ita_SA
car::linearHypothesis(eq_ita_itang, c("dl_ng_SA.l1"))
eq_ng_itang <- itang_var1$varresult$dl_ng_SA
car::linearHypothesis(eq_ng_itang, c("dl_ita_SA.l1"))
# INTERPRET: H0 = no Granger causality; reject if p < 0.05
# p-values are very similar: 0.299 and 0.6228 respectively

ita_ng.irf <- irf(itang_var1, impulse = "dl_ng_SA", response = "dl_ita_SA", seed = 2026)
plot(ita_ng.irf)
ng_ita.irf <- irf(itang_var1, impulse = "dl_ita_SA", response = "dl_ng_SA", seed = 2026)
plot(ng_ita.irf)
# INTERPRET: significant at horizon h where 95% CI band excludes 0
# The impulse response is only significant at the instantenous step, 
# a positive increase in the change in natural gas causes a positive change
# in the change of italian prices, however this is most likely because of 
# the setup of the irf direction

#### Reversed Cholesky ordering (robustness check) ------------------------------
# Same VAR(1) and sample, but Italy is ordered FIRST: now Italian electricity does NOT
# react to a gas shock within the same month, while gas can react to an Italian shock.
# Ordering does not change coefficients, roots, residuals or Granger tests, only the IRFs.
itang_VAR_rev  <- cbind(dl_ita_SA, dl_ng_SA)
itang_var1_rev <- VAR(itang_VAR_rev[4:141, ], p = 1, type = "const")

ita_ng_rev.irf <- irf(itang_var1_rev, impulse = "dl_ng_SA", response = "dl_ita_SA", seed = 2026)
plot(ita_ng_rev.irf)
ng_ita_rev.irf <- irf(itang_var1_rev, impulse = "dl_ita_SA", response = "dl_ng_SA", seed = 2026)
plot(ng_ita_rev.irf)
# INTERPRET: the significant month-0 response switches direction with the ordering:
#   gas first:   gas -> Italy = 0.118 at h = 0 (significant), Italy -> gas = 0 by construction
#   Italy first: Italy -> gas = 0.143 at h = 0 (significant), gas -> Italy = 0 by construction
# From month 1 onward nothing is significant in either ordering.
# So the strong same-month co-movement (residual corr. = 0.78) is robust, but its DIRECTION
# is not identified by the data; it comes from the ordering assumption.
# Gas first is preferred on economic grounds (one country is unlikely to move the EU gas price).