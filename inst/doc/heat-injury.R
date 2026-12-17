## ----include=FALSE------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 7,
                      fig.height = 4.5, dpi = 96)

## ----fit----------------------------------------------------------------------
library(freqTLS)
data("zebrafish_o2")
zebrafish_normoxia <- subset(
  zebrafish_o2,
  ploidy == "diploid" & oxygen == "normoxia"
)
# The assay duration, reference time, and scenario trace below are all minutes.
# `tref = 60` therefore defines CTmax at one hour.
fit <- fit_tls(
  zebrafish_normoxia,
  y = n_surv, n = n_total, time = duration_min, temp = temp,
  family = "beta_binomial", tref = 60, quiet = TRUE
)
diagnose_tdt_fit(fit)

## ----trace--------------------------------------------------------------------
trace <- data.frame(
  time = seq(0, 180, by = 5)
)
trace$temp <- ifelse(trace$time <= 60, 38,
                     ifelse(trace$time <= 120, 39, 40))

## ----prediction---------------------------------------------------------------
injury <- predict_heat_injury(fit, trace)
head(injury)

## ----plot, fig.cap = "The line shows predicted survival for the staged heat exposure. The shading gives a 95% pointwise parametric-bootstrap confidence band. This example requests 50 refits.", fig.alt = "Predicted survival starts near 100 percent, falls steeply during the 39 degrees Celsius stage and levels off near 37 percent. A shaded 95 percent pointwise parametric-bootstrap confidence band surrounds the trajectory."----
plot_heat_injury(fit, trace, nboot = 50, seed = 42, xlab = "Time (minutes)") +
  ggplot2::labs(caption = NULL)

