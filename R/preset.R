# Presets of jp_control(). "nci" holds the settings that public sources give
# for the NCI Joinpoint software, also those that equal the defaults of this
# package, so that the preset does not change with them. Its help pages are
# at https://surveillance.cancer.gov/help/joinpoint. Sources:
# - min_obs_end, min_obs_between, n_grid: "New default settings for Grid
#   Search"; the search is described in "Grid Search Method - Details".
# - alpha, n_perm: "Permutation Test Details", "Number of Permuted Data Sets".
# - early_stop: "Early Stopping Options", not available for the grid search.
# - perm_seed, eq_seed, other significance levels: "Preferences".
# - n_resample, eq_support: "Empirical Quantile Confidence Interval", which
#   refers to Kim et al. (2022).
# - aapc_variance: "Average Annual Percent Change (AAPC) and Confidence
#   Interval".
# - tau_limits: "Estimated Joinpoint (Estimated Tau) and Confidence Interval".
# - tau_interval: equation 6 of Lerman (1980), which the same page cites. The
#   formula printed there differs; it is available as "literal".
jp_presets <- list(nci = list(
  min_obs_end = 2, min_obs_between = 2, n_grid = 0, alpha = 0.05,
  n_perm = 4499, perm_seed = 7160, early_stop = "none", n_resample = 5001,
  eq_seed = 10000, eq_support = "kim2022", alpha_apc = 0.05,
  alpha_aapc = 0.05, alpha_joinpoint = 0.05, alpha_jump = 0.05,
  aapc_variance = "nci", tau_interval = "lerman", tau_limits = "nci"
))

# Whether a set of control settings uses the preset (settings saved before
# presets existed have none).
jp_is_nci <- function(control) identical(control$preset, "nci")

# The settings of a fit under its preset, as text: `used`, those that differ
# from the defaults of the package, and `changed`, those given otherwise in
# the call. NULL without a preset. `s` holds the settings of the fit.
jp_preset_text <- function(s) {
  ctl <- s$control
  if (!jp_is_nci(ctl)) {
    return(NULL)
  }
  pre <- jp_presets$nci
  same <- function(a, b) isTRUE(all.equal(a, b))
  default <- lapply(formals(jp_control)[names(pre)], function(d) eval(d)[1L])
  kept <- vapply(names(pre), function(nm) same(ctl[[nm]], pre[[nm]]), NA)
  own <- vapply(names(pre), function(nm) !same(pre[[nm]], default[[nm]]), NA)
  used <- pre[kept & own]
  changed <- ctl[names(pre)[!kept]]
  if (!is.null(ctl$n_exceed)) changed$n_exceed <- ctl$n_exceed
  if (!is.null(s$comparability_ratio)) {
    if (s$cr_covariance == "nci") {
      used$cr_covariance <- "nci"
    } else {
      changed$cr_covariance <- s$cr_covariance
    }
  }
  if (identical(s$autocorrelation, "estimate")) {
    changed$autocorrelation <- "estimate"
  }
  show <- function(v) {
    if (!length(v)) {
      return(NULL)
    }
    val <- vapply(v, function(e) paste(deparse(e), collapse = ""), "")
    paste(names(v), "=", val, collapse = ", ")
  }
  list(used = show(used), changed = show(changed))
}
