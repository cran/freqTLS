## ----include=FALSE------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## ----cases--------------------------------------------------------------------
cases <- data.frame(
  Case = c(
    '<a href="case-study-zebrafish.html">Zebrafish oxygen</a>',
    '<a href="case-study-li-aphids.html">Cereal aphids</a>',
    '<a href="case-study-snowgum.html">Snow-gum PSII</a>',
    '<a href="case-study-suzukii.html">D. suzukii mortality</a>',
    '<a href="case-study-suzukii-coma.html">D. suzukii awake/coma</a>'
  ),
  Dataset = c("zebrafish_o2", "aphid_tdt", "snowgum_psii",
              "dsuzukii", "dsuzukii"),
  Endpoint = c("survival", "survival", "retained PSII",
               "mortality/survival", "awake/coma"),
  Family = c("beta-binomial", "beta-binomial", "Beta",
             "beta-binomial", "beta-binomial"),
  Threshold = c("relative midpoint", "relative midpoint", "relative midpoint",
                "relative midpoint and 50% absolute survival",
                "relative midpoint"),
  `t_ref (min)` = c(60, 60, 60, 240, 60),
  Report = c(rep("CTmax and z", 3),
             "CTmax, z, and the four-hour 50% survival temperature",
             "CTmax and z"),
  check.names = FALSE
)
knitr::kable(cases, format = "html", escape = FALSE)

