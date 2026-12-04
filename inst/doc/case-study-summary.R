## ----include=FALSE------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## ----cases--------------------------------------------------------------------
cases <- data.frame(
  Case = c(
    "Zebrafish oxygen", "Cereal aphids", "Snow-gum PSII",
    "D. suzukii mortality", "D. suzukii awake/coma"
  ),
  Dataset = c("zebrafish_o2", "aphid_tdt", "snowgum_psii",
              "dsuzukii", "dsuzukii"),
  Endpoint = c("survival", "survival", "retained PSII",
               "mortality/survival", "awake/coma"),
  Family = c("beta-binomial", "beta-binomial", "Beta",
             "beta-binomial", "beta-binomial"),
  Threshold = c("relative midpoint", "relative midpoint", "relative midpoint",
                "relative CTmax/z; absolute LT50 point check", "relative midpoint"),
  `t_ref (min)` = c(60, 60, 60, 240, 60),
  Report = rep("CTmax and z (not Tcrit)", 5),
  check.names = FALSE
)
knitr::kable(cases)

