setwd("~/corvinus/semester5/Statistical Methods for Time Series Analysis/groupproject")
rm(list = ls())    # delete all variables from memory
cat("\014")    # clean result window (Ctrl + L

# Data reading =================================================================

library(readr)
eu_natural_gas <- read_csv('PNGASEUUSDM.csv')
eu_natural_gas <- eu_natural_gas[277:418,]
eu_wholesale_electricity <- read_csv('european_wholesale_electricity_price_data_monthly.csv')
View(eu_wholesale_electricity)

finland_elec <- eu_wholesale_electricity[eu_wholesale_electricity$Country == "Finland",]
finland_elec <- finland_elec[,3:4]

hungary_elec <- eu_wholesale_electricity[eu_wholesale_electricity$Country == "Hungary",]
hungary_elec <- hungary_elec[,3:4]

italy_elec <- eu_wholesale_electricity[eu_wholesale_electricity$Country == "Italy",]
italy_elec <- italy_elec[,3:4]

# Time Series Plots ============================================================

hun_elec_ts <- ts(hungary_elec, start = c(2015,1),frequency = 12)
fin_elec_ts <- ts(finland_elec, start = c(2015,1),frequency = 12)
ita_elec_ts <- ts(italy_elec, start = c(2015,1),frequency = 12)
eu_ng_ts <- ts(eu_natural_gas, start = c(2015,1), frequency = 12)

par(mfrow = c(2, 2))

plot(hun_elec_ts[,2])
plot(fin_elec_ts[,2])
plot(ita_elec_ts[,2])
plot(eu_ng_ts[,2])

par(mfrow = c(1,1))

#

