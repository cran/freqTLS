## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 6,
  fig.height = 4,
  dpi = 96
)

## ----install, eval = FALSE----------------------------------------------------
# install.packages("freqTLS_1.4.0.tar.gz", repos = NULL, type = "source")

## ----setup--------------------------------------------------------------------
packageVersion("freqTLS")
library(freqTLS)

## ----simulate-----------------------------------------------------------------
set.seed(1)
dat <- simulate_tls(
  temps  = seq(30, 42, by = 2),
  times  = c(30, 60, 120, 240, 480),
  reps   = 3,
  n      = 20,
  CTmax  = 36,
  z      = 4,
  phi    = 50,
  family = "beta_binomial",
  tref   = 60,
  seed   = 1
)
head(dat)

## ----truth--------------------------------------------------------------------
attr(dat, "truth")[c("CTmax", "z", "phi")]

## ----standardize--------------------------------------------------------------
std <- standardize_data(
  dat,
  temp     = "temp",
  duration = "duration",
  n_total  = "total",
  n_surv   = "survived",
  duration_unit = "minutes"
)

## ----fit----------------------------------------------------------------------
fit <- fit_4pl(std, family = "beta_binomial")
fit
diagnostic_codes <- check_tls(fit)
diagnostic_codes

## ----fit-formula--------------------------------------------------------------
fit_f <- fit_tls(
  tls_bf(survived | trials(total) ~ time(duration) + temp(temp)),
  data   = dat,
  family = "beta_binomial",
  tref   = 60
)
stopifnot(isTRUE(all.equal(coef(fit_f), coef(fit), tolerance = 1e-8)))

## ----summary------------------------------------------------------------------
summary(fit)

## ----beta-censoring-----------------------------------------------------------
beta_raw <- simulate_tls(
  family = "beta", times = c(30, 60, 120, 240, 480), reps = 5,
  CTmax = 36, z = 4, phi = 35, tref = 60, seed = 22
)
detection_limit <- 0.02
beta_raw$limit <- detection_limit
beta_raw$below_limit <- beta_raw$prop <= detection_limit
beta_raw$recorded_prop <- ifelse(beta_raw$below_limit, detection_limit,
                                 beta_raw$prop)
stopifnot(any(beta_raw$below_limit))

beta_std <- standardize_data(
  beta_raw, temp = "temp", duration = "duration", proportion = "recorded_prop",
  left_censored = "below_limit", censor_limit = "limit",
  duration_unit = "minutes"
)
beta_fit <- fit_4pl(beta_std, family = "beta", t_ref = 60, quiet = TRUE)
beta_fit

## ----tidy---------------------------------------------------------------------
tidy_parameters(fit)
get_ctmax(fit)
get_z(fit)

## ----confint------------------------------------------------------------------
confint(fit, parm = "CTmax", method = "profile")
confint(fit, parm = "z", method = "profile")

## ----wald---------------------------------------------------------------------
confint(fit, parm = c("CTmax", "z"), method = "wald")

## ----survival-curves, fig.width = 7, fig.height = 6.5, message = FALSE, fig.cap = "Lines show fitted survival and points show observed proportions. Panels are labelled by assay temperature. Exposure duration is in minutes on a log scale.", fig.alt = "Seven panels labelled 30 to 42 degrees Celsius show fitted survival lines and observed proportions. Survival drops at shorter exposure durations in the warmer panels."----
plot_survival_curves(fit) +
  ggplot2::facet_wrap(
    ggplot2::vars(temp_f), ncol = 3,
    labeller = ggplot2::as_labeller(function(labels) paste0(labels, " °C"))
  ) +
  ggplot2::scale_colour_manual(
    values = rep("#005E61", length(unique(dat$temp))), guide = "none"
  ) +
  ggplot2::labs(x = "Exposure duration (minutes, log scale)", caption = NULL)

## ----confidence-eye, fig.cap = "Hollow circles mark the estimates. Lenses span 95% profile-likelihood intervals for CTmax in degrees Celsius and z in degrees Celsius per tenfold change in duration.", fig.alt = "Confidence Eyes for CTmax and z. Each pale outlined lens spans the profile-likelihood interval around a hollow point estimate."----
plot_confidence_eye(fit, parm = c("CTmax", "z"), method = "profile") +
  ggplot2::labs(caption = NULL)
profile_ci <- confint(fit, parm = c("CTmax", "z"), method = "profile")
profile_ci[c("parameter", "method", "conf.status")]

## ----grouped------------------------------------------------------------------
dat_grp <- simulate_tls(
  temps = seq(30, 42, by = 2), times = c(30, 60, 120, 240, 480), reps = 3, n = 20,
  group = c("cool", "warm"), CTmax = c(34, 38), z = c(3, 5),
  phi = 50, family = "beta_binomial", tref = 60, seed = 2
)
fit_grp <- fit_tls(
  tls_bf(
    survived | trials(total) ~ time(duration) + temp(temp),
    CTmax ~ group,
    log_z ~ group
  ),
  data = dat_grp, family = "beta_binomial", tref = 60
)
tidy_parameters(fit_grp)
confint(fit_grp, c("CTmax:cool", "z:cool"),
        method = "profile")

## ----random-effect------------------------------------------------------------
dat_re <- simulate_tls(
  temps = seq(30, 42, by = 2), times = c(30, 60, 120, 240, 480), reps = 2, n = 20,
  CTmax = 36, z = 4, phi = 50, family = "beta_binomial",
  re_sd = 1.2, n_re_groups = 10, re_group_name = "colony", tref = 60, seed = 3
)
fit_re <- fit_tls(
  tls_bf(
    survived | trials(total) ~ time(duration) + temp(temp),
    CTmax ~ (1 | colony)
  ),
  data = dat_re, family = "beta_binomial", tref = 60
)
fit_re
head(ranef(fit_re))

## ----function-map, echo = FALSE, results = "asis"-----------------------------
# Inline the SVG rather than include_graphics() so the figure does not depend on
# pkgdown copying a co-located static asset. The Pandoc raw-HTML fence is
# essential: without it, wildcard labels such as get_*_summary() are parsed as
# Markdown emphasis, which breaks the SVG namespace. Accessibility is provided
# by the SVG's <title>/<desc>.
svg_candidates <- c(
  "freqTLS_function_map.svg",
  system.file("doc", "freqTLS_function_map.svg", package = "freqTLS")
)
svg_path <- svg_candidates[nzchar(svg_candidates) & file.exists(svg_candidates)][1]
if (is.na(svg_path)) {
  stop("The installed freqTLS function-map SVG is missing.")
}
svg_lines <- readLines(svg_path, warn = FALSE)
cat(
  "```{=html}\n",
  paste(svg_lines, collapse = "\n"),
  "\n```\n",
  sep = ""
)

