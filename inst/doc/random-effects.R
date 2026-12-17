## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 6,
  fig.height = 3.6,
  dpi = 96
)

## ----setup--------------------------------------------------------------------
library(freqTLS)

## ----crossed-data-------------------------------------------------------------
set.seed(81)
crossed <- expand.grid(
  plant = factor(sprintf("P%02d", 1:12)),
  meas_day = factor(sprintf("D%02d", 1:8)),
  temp = c(33, 35, 37, 39),
  duration = c(30, 60, 120, 240),
  KEEP.OUT.ATTRS = FALSE
)
crossed$ctmax_i <- 36 + rnorm(12, 0, 0.8)[crossed$plant] +
  rnorm(8, 0, 0.35)[crossed$meas_day]
mid <- log10(60) - (crossed$temp - crossed$ctmax_i) / 4
crossed$prob <- 0.04 + 0.92 * plogis(-5 * (log10(crossed$duration) - mid))
crossed$total <- 12L
crossed$survived <- rbinom(nrow(crossed), crossed$total, crossed$prob)

crossed_fit <- fit_tls(
  tls_bf(survived | trials(total) ~ time(duration) + temp(temp),
         CTmax ~ 1 + (1 | plant) + (1 | meas_day)),
  data = crossed, family = "binomial", tref = 60, quiet = TRUE
)
check_tls(crossed_fit)
crossed_fit$estimates[
  crossed_fit$estimates$parameter %in% c("CTmax", "sigma_CTmax:plant",
                                          "sigma_CTmax:meas_day"),
  c("parameter", "estimate", "std.error")
]

## ----crossed-prediction-------------------------------------------------------
new_crossed <- data.frame(
  temp = 36, duration = 60,
  plant = as.character(crossed$plant[1]),
  meas_day = as.character(crossed$meas_day[1])
)
crossed_predictions <- data.frame(
  prediction = c("population", "plant and day conditional"),
  survival = c(
    predict(crossed_fit, new_crossed, type = "survival", re.form = "population"),
    predict(crossed_fit, new_crossed, type = "survival", re.form = "conditional")
  )
)
crossed_predictions

## ----ctmax-re-----------------------------------------------------------------
set.seed(1)
d <- simulate_tls(family = "binomial", CTmax = 36, z = 4,
                  times = c(0.5, 1, 2, 4, 8), tref = 1,
                  re_sd = 1.5, n_re_groups = 14, re_group_name = "colony", seed = 1)
fit <- fit_tls(
  tls_bf(survived | trials(total) ~ time(duration) + temp(temp),
         CTmax ~ 1 + (1 | colony)),
  data = d, family = "binomial", tref = 1, quiet = TRUE)

# The estimates table carries the population CTmax / z and the between-colony SD.
est <- fit$estimates
est[est$parameter %in% c("CTmax", "z", "sigma_CTmax"),
    c("parameter", "estimate", "std.error")]

## ----re-recovery, echo = FALSE------------------------------------------------
rr_path <- system.file("extdata", "re_recovery_results.rds", package = "freqTLS")
if (nzchar(rr_path) && file.exists(rr_path)) {
  rr <- readRDS(rr_path)
  knitr::kable(
    rr$re_recovery[, c("n_groups", "mean_sigma", "rel_bias", "CTmax_wald_coverage")],
    col.names = c("n groups", "mean sigma_CTmax", "rel. bias", "CTmax 95% coverage"),
    caption = sprintf(
      paste("Random-intercept recovery vs number of groups (true sigma_CTmax = %.1f;",
            "%d sims/cell). The ML SD and fixed-effect CTmax Wald coverage are",
            "shown for this simulation design."),
      rr$meta$truth_sigma, rr$meta$nsim),
    digits = 3)
}

## ----ranef--------------------------------------------------------------------
head(ranef(fit), 4)

## ----re-predict---------------------------------------------------------------
colony_1 <- as.character(ranef(fit)$group[1])
new_colony <- data.frame(temp = 36, duration = 2, colony = colony_1)
data.frame(
  target = c("population", "colony"),
  survival = c(
    predict(fit, new_colony, re.form = "population"),
    predict(fit, new_colony, re.form = "conditional")
  )
)

## ----ctmax-ci-----------------------------------------------------------------
confint(fit, c("sigma_CTmax", "CTmax"), method = "wald")[
  , c("parameter", "conf.low", "conf.high", "method")]

## ----ctmax-profile, eval = FALSE----------------------------------------------
# confint(fit, "CTmax", method = "profile", npoints = 8)

## ----eye, fig.cap = "The lens spans the 95% Wald confidence interval for population CTmax at one minute. The hollow circle marks the estimate in degrees Celsius.", fig.alt = "A pale lens spans the population CTmax Wald confidence interval around a hollow estimate near 36 degrees Celsius."----
suppressMessages(plot_confidence_eye(fit, parm = "CTmax")) +
  ggplot2::labs(subtitle = "Population CTmax, Wald interval", caption = NULL)

## ----logz-re------------------------------------------------------------------
set.seed(2)
dz <- simulate_tls(family = "binomial", CTmax = 36, z = 4,
                   times = c(30, 60, 120, 240, 480), tref = 60,
                   re_sd_z = 0.3, n_re_groups = 14, re_group_name = "colony", seed = 2)
fit_z <- fit_tls(
  tls_bf(survived | trials(total) ~ time(duration) + temp(temp),
         log_z ~ 1 + (1 | colony)),
  data = dz, family = "binomial", tref = 60, quiet = TRUE)
sg <- fit_z$estimates$estimate[fit_z$estimates$parameter == "sigma_logz"]
c(sigma_logz = round(sg, 3),
  approx_fold_spread_in_z = round(exp(sg), 3))

## ----combined-----------------------------------------------------------------
set.seed(3)
db <- simulate_tls(family = "binomial", CTmax = 36, z = 4,
                   times = c(30, 60, 120, 240, 480), tref = 60,
                   re_sd = 1.2, re_sd_z = 0.3, n_re_groups = 14, re_group_name = "colony", seed = 3)
# Both random intercepts on the same `colony` grouping. This fits, but emits a
# warning that the two variances are independent (no correlation term); we pass
# `quiet = TRUE` to silence it here and discuss it below.
fit_both <- fit_tls(
  tls_bf(survived | trials(total) ~ time(duration) + temp(temp),
         CTmax ~ 1 + (1 | colony), log_z ~ 1 + (1 | colony)),
  data = db, family = "binomial", tref = 60, quiet = TRUE)
fit_both$estimates$parameter[grepl("^sigma", fit_both$estimates$parameter)]

## ----matrix-backed-intercepts-------------------------------------------------
set.seed(812)
species <- sprintf("species_%02d", seq_len(12))
distance <- abs(outer(seq_along(species), seq_along(species), "-"))
A <- 0.5 ^ distance
dimnames(A) <- list(species, species)
L <- t(chol(A))
b_ct <- drop(L %*% rnorm(length(species), sd = 0.9))
b_logz <- drop(L %*% rnorm(length(species), sd = 0.2))

related <- expand.grid(
  species = species, temp = seq(30, 42, by = 3),
  duration = c(15, 30, 60, 120, 240, 480)
)
i <- match(related$species, species)
ct <- 36 + b_ct[i]
z <- 4 * exp(b_logz[i])
eta <- 5 * (log10(related$duration / 60) + (related$temp - ct) / z)
related$total <- 48L
related$survived <- rbinom(nrow(related), related$total, 0.04 + 0.92 * plogis(-eta))

related_fit <- fit_tls(
  tls_bf(
    survived | trials(total) ~ time(duration) + temp(temp),
    CTmax ~ 1 + (1 | gr(species, cov = A)),
    log_z ~ 1 + (1 | gr(species, cov = A))
  ),
  data = related, family = "binomial", tref = 60,
  data2 = list(A = A), quiet = TRUE
)
check_tls(related_fit)

## ----conditional-related------------------------------------------------------
scenarios <- data.frame(
  species = species[1:3], temp = 36, duration = 60
)
data.frame(
  species = scenarios$species,
  population = predict(related_fit, scenarios, re.form = "population"),
  conditional = predict(related_fit, scenarios, re.form = "conditional")
)

