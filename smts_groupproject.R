setwd("~/corvinus/semester5/Statistical Methods for Time Series Analysis/groupproject")
#setwd("C:/Users/david/OneDrive - Corvinus University of Budapest/Class documents/5. Semester/Statistical methods for Time Series/timeseries-project-main")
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
View(eu_wholesale_electricity)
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
p1 <- ggAcf(dl_hun_SA)
p2 <- ggPacf(dl_hun_SA)
grid.arrange(p1,p2,ncol=2)
# not sure

ar1 <- Arima(dl_hun_SA, c(1,0,0))
ar2 <- Arima(dl_hun_SA, c(2,0,0))
ma1 <- Arima(dl_hun_SA, c(0,0,1))
ma2 <- Arima(dl_hun_SA, c(0,0,2))
arma11 <- Arima(dl_hun_SA, c(1,0,1))
arma12 <- Arima(dl_hun_SA, c(1,0,2))
arma21 <- Arima(dl_hun_SA, c(2,0,1))
arma22 <- Arima(dl_hun_SA, c(2,0,2))

cbind(AIC(ar1,ar2,ma1,ma2,arma11,arma12,arma21,arma22),
      BIC(ar1,ar2,ma1,ma2,arma11,arma12,arma21,arma22))

# AIC and BIC both select AR(2)

library(lmtest)
library(tseries)

coeftest(ar2) # coefs significant
bgtest(resid(ar2) ~ 1, order = 8)
# Cannot reject H0 of no autocorrelation

jarque.bera.test(resid(ar2))
hist(resid(ar2))
# Jarque bera denies normality, however the plot suggests otherwise

### Italy ----------------------------------------------------------------------
p1 <- ggAcf(dl_ita_SA)
p2 <- ggPacf(dl_ita_SA)
grid.arrange(p1,p2,ncol=2)
# maybe ar2 or ma2?

ar1 <- Arima(dl_ita_SA, c(1,0,0))
ar2 <- Arima(dl_ita_SA, c(2,0,0))
ma1 <- Arima(dl_ita_SA, c(0,0,1))
ma2 <- Arima(dl_ita_SA, c(0,0,2))
arma11 <- Arima(dl_ita_SA, c(1,0,1))
arma12 <- Arima(dl_ita_SA, c(1,0,2))
arma21 <- Arima(dl_ita_SA, c(2,0,1))
arma22 <- Arima(dl_ita_SA, c(2,0,2))

cbind(AIC(ar1,ar2,ma1,ma2,arma11,arma12,arma21,arma22),
      BIC(ar1,ar2,ma1,ma2,arma11,arma12,arma21,arma22))

# AIC chooses arma22, ar1 or ma1, BIC chooses ar1 and ma1

coeftest(ar1) # coef not significant
bgtest(resid(ar1)~1, order = 8)
# no remaining autocorrelation
jarque.bera.test(resid(ar1))
hist(resid(ar1)) # jarque bera rejects because of some outliers, but residuals normal

coeftest(ma1) # coef not significant
bgtest(resid(ma1)~1, order = 8)
# no remaining autocorrelation
jarque.bera.test(resid(ma1))
hist(resid(ma1)) # same as before

coeftest(arma22) # all coefs significant
bgtest(resid(arma22)~1, order = 8)
# no remaining autocorr
jarque.bera.test(resid(arma22))
hist(resid(arma22)) # once again looks normal, jb test only fails because of some outliers
# --> go with arma22

### Finland --------------------------------------------------------------------
p1 <- ggAcf(dl_fin_SA)
p2 <- ggPacf(dl_fin_SA)
grid.arrange(p1,p2,ncol=2)
# ar2,ma2,arma22 or some combination of these

ar1 <- Arima(dl_fin_SA, c(1,0,0))
ar2 <- Arima(dl_fin_SA, c(2,0,0))
ma1 <- Arima(dl_fin_SA, c(0,0,1))
ma2 <- Arima(dl_fin_SA, c(0,0,2))
arma11 <- Arima(dl_fin_SA, c(1,0,1))
arma12 <- Arima(dl_fin_SA, c(1,0,2))
arma21 <- Arima(dl_fin_SA, c(2,0,1))
arma22 <- Arima(dl_fin_SA, c(2,0,2))

cbind(AIC(ar1,ar2,ma1,ma2,arma11,arma12,arma21,arma22),
      BIC(ar1,ar2,ma1,ma2,arma11,arma12,arma21,arma22))
# AIC suggests ar2, arma22 or arma21, BIC indicates ar2 or ma1

coeftest(ar2) # all coefs signif
bgtest(resid(ar2)~1, order = 8)
# no remaining autocorr
jarque.bera.test(resid(ar2))
hist(resid(ar2)) # jb rejects, but histogram looks okay (maybe kurtosis a bit large)

coeftest(ma1) # coef signif
bgtest(resid(ma1)~1, order = 8)
# bgtest rejects --> remaining autocorrelation
jarque.bera.test(resid(ma1))
hist(resid(ma1)) # jb rejects once again, but histogram okay

coeftest(arma21) # only ar2 coef significant
bgtest(resid(arma21)~1, order = 8)
# no remaining autocorrelation
jarque.bera.test(resid(arma21))
hist(resid(arma21)) # same as before

coeftest(arma22) # all coefs significant
bgtest(resid(arma22)~1, order = 8)
# no autocorr
jarque.bera.test(resid(arma22))
hist(resid(arma22)) # jb rejects still, because of outliers

# --> go with ar2 since both ICs suggested it and it is a simpler model

### Natural gas ----------------------------------------------------------------
p1 <- ggAcf(dl_ng_SA)
p2 <- ggPacf(dl_ng_SA)
grid.arrange(p1,p2,ncol=2)
# not sure, only large lags significant

ar1 <- Arima(dl_ng_SA, c(1,0,0))
ar2 <- Arima(dl_ng_SA, c(2,0,0))
ma1 <- Arima(dl_ng_SA, c(0,0,1))
ma2 <- Arima(dl_ng_SA, c(0,0,2))
arma11 <- Arima(dl_ng_SA, c(1,0,1))
arma12 <- Arima(dl_ng_SA, c(1,0,2))
arma21 <- Arima(dl_ng_SA, c(2,0,1))
arma22 <- Arima(dl_ng_SA, c(2,0,2))

cbind(AIC(ar1,ar2,ma1,ma2,arma11,arma12,arma21,arma22),
      BIC(ar1,ar2,ma1,ma2,arma11,arma12,arma21,arma22))

# AIC: arma11, ma1, ma2; BIC: ma1, ar1

coeftest(ar1) # coef not signif
bgtest(resid(ar1)~1, order = 8)
# no remaining autocorrelaiton
jarque.bera.test(resid(ar1))
hist(resid(ar1)) # similar result as before, jb rejection but okay by hist

coeftest(ma1) # coef not signif
bgtest(resid(ma1)~1, order = 8)
# no remaining autocorrelation
jarque.bera.test(resid(ma1))
hist(resid(ma1)) # same result as ar1

coeftest(arma11) # both coefs significant
bgtest(resid(arma11)~1, order = 8)
# no remaining autocorr
jarque.bera.test(resid(arma11))
hist(resid(arma11)) # same jb rejection with okay histogram

# --> go with arma11

## Forecast ====================================================================

# ezt valaki csinalja meg xd

# Cointegration ================================================================
coint_hunng <- lm(l_hun ~ 1 + l_ng)
summary(coint_hunng)
# great fit (R^2 = 0.825)
resid_hunng <- resid(coint_hunng)
plot(resid_hunng)

coint_itang <- lm(l_ita ~ 1 + l_ng)
summary(coint_itang)
# incredible fit (R^2 = 0.914)

coint_finng <- lm(l_fin ~ 1 + l_ng)
summary(coint_finng)
# not that great of a fit (R^2 = 0.452)

## Engle-Granger test (Phillips-Ouilaris) ======================================

eg_hunng <- ca.po(cbind(l_hun, l_ng), demean = "constant", lag = "short")
summary(eg_hunng)
# we reject H0 of residual non-stationarity at 5% and almost at 1% 
# --> there is cointegration !!

eg_itang <- ca.po(cbind(l_ita, l_ng), demean = "constant", lag = "short")
summary(eg_itang)
# we barely reject H0 of residual non-stationarity at 5%
# --> there may be a smaller cointegraiton !!

eg_finng <- ca.po(cbind(l_fin, l_ng), demean = "constant", lag = "short")
summary(eg_finng)
# interestingly the strongest rejection of non-stationarity
# --> there is cointegration ???