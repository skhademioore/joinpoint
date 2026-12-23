# Stored Bayesian fits, so that the examples, the tests and the vignette run
# without Stan. Needs cmdstanr with CmdStan (or rstan) and posterior.
library(joinpoint)

tb <- subset(us_mortality, cause == "Cancer" & year >= 1969)
fit <- jp_bayes(tb, year, rate, kmax = 3, seed = 1, iter_sampling = 500)
sensitivity <- jp_sensitivity(fit)

dir.create("inst/extdata", showWarnings = FALSE)
saveRDS(fit, "inst/extdata/bayes_cancer.rds", version = 2, compress = "xz")
saveRDS(sensitivity, "inst/extdata/bayes_sensitivity.rds", version = 2)
