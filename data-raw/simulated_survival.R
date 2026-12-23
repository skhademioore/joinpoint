# Simulated life tables for the examples of jp_survival(). Not real data.
set.seed(2009)
one <- function(stage, n, hazard, trend, expected) {
  do.call(rbind, lapply(1990:2017, function(x) {
    # Variation of the hazard between years of diagnosis, 3%
    year_effect <- rnorm(1, 0, 0.03)
    at_risk <- round(n * 1.01^(x - 1990) * runif(1, 0.97, 1.03))
    # Follow-up to the end of 2018: patients of year x complete 2018 - x intervals
    out <- NULL
    for (j in seq_len(min(5, 2018 - x))) {
      e <- round(expected - 0.0015 * (j - 1) + 0.0004 * (x - 1990), 4)
      losses <- rbinom(1, at_risk, 0.012)
      q <- 1 - e * exp(-exp(log(hazard[j]) + trend(x) + year_effect))
      # Losses are at risk for half of the interval, as the model assumes
      deaths <- min(rbinom(1, round(at_risk - losses / 2), q), at_risk - losses)
      out <- rbind(out, data.frame(stage = stage, year = x, interval = j,
                                   at_risk = at_risk, deaths = deaths,
                                   losses = losses, expected = e))
      at_risk <- at_risk - losses - deaths
    }
    out
  }))
}
simulated_survival <- rbind(
  one("Local", 1500, c(0.040, 0.045, 0.040, 0.034, 0.030),
      function(x) -0.02 * (x - 1990), 0.972),
  one("Distant", 700, c(0.95, 0.62, 0.45, 0.33, 0.25),
      function(x) -0.005 * (x - 1990) - 0.055 * pmax(x - 2004, 0), 0.965)
)
simulated_survival$stage <- factor(simulated_survival$stage,
                                   c("Local", "Distant"))
save(simulated_survival, file = "data/simulated_survival.rda", compress = "xz",
     version = 2)
