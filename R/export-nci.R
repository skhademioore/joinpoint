# Result tables in the layout of the text files that the NCI Joinpoint
# software exports. The names of the files and what each holds are described
# in its help system (Exporting Results to Text); the names, order and
# meaning of the columns are those of exported files that users of the
# software have published with their analyses. Tables whose columns no public
# source shows are not written.

# `flags`: "joinpoint" and "final" keep the columns that mark the joinpoints
# and the final model. `num` writes the APC of the data as text, which has a
# mark in the same column.
jp_nci_tables <- function(object, model, flags, num) {
  s <- object$settings
  if (s$family != "gaussian" || !is.null(s$covariates)) {
    stop("The NCI layout is for least squares fits without covariates; its ",
         "tables have no columns for likelihood fits or covariates.",
         call. = FALSE)
  }
  # The level is part of the column names "APC 95% LCL" and "Joinpoint 95%
  # LCL", and no public source shows them for another level.
  level <- c(alpha_apc = s$control$alpha_apc,
             alpha_joinpoint = s$control$alpha_joinpoint)
  other <- names(level)[abs(level - 0.05) > 1e-8]
  if (length(other)) {
    stop("The NCI layout names its intervals of APCs and joinpoints 95% ",
         "limits, which is wrong for this fit: ",
         paste(other, "=", level[other], collapse = ", "),
         ". Fit with 0.05, or use layout = \"joinpoint\".", call. = FALSE)
  }
  per_model <- function(fun) {
    jp_collect(object, function(f, m) {
      ms <- if (is.null(m)) f$models else list(m)
      do.call(rbind, lapply(ms, function(mm) fun(f, mm)))
    }, model)
  }
  flag <- function(p, alpha) as.integer(!is.na(p) & p < alpha)
  ctl <- s$control
  out <- list(
    Data = per_model(function(f, m) jp_nci_data(f, m, s, flags, num)),
    APC = per_model(function(f, m) {
      a <- m$apc
      data.frame(
        Model = m$k, Segment = a$segment - 1L, `Segment Start` = a$start,
        `Segment End` = a$end, APC = a$estimate, `APC 95% LCL` = a$lower,
        `APC 95% UCL` = a$upper, `APC Significant` = as.integer(a$significant),
        `Test Statistic` = a$statistic, `P-Value` = a$p_value,
        check.names = FALSE
      )
    }),
    AAPC = per_model(function(f, m) {
      a <- m$aapc
      if (is.null(a)) return(NULL)
      data.frame(
        `Joinpoint Model` = m$k,
        `AAPC Index` = sub("^(Full Range) .*$", "\\1", a$range),
        `Start Obs` = a$start, `End Obs` = a$end, AAPC = a$estimate,
        `AAPC C.I. Low` = a$lower, `AAPC C.I. High` = a$upper,
        `Statistically Significant (0=No  1=Yes)` = as.integer(a$significant),
        `Test Statistic` = a$statistic, `P-Value` = a$p_value,
        check.names = FALSE
      )
    }),
    Model.Estimates = per_model(jp_nci_estimates),
    Model.Selection = if (s$method == "permutation") {
      jp_collect(object, function(f, m) jp_nci_tests(f, ctl))
    } else {
      jp_collect(object, function(f, m) jp_nci_criteria(f))
    },
    Jump.Model = per_model(function(f, m) {
      j <- m$jump_table
      # A supplied comparability ratio has one row and no jump.
      if (is.null(j) || nrow(j) != 2L) return(NULL)
      a <- j[1L, ]
      b <- j[2L, ]
      data.frame(
        Joinpoint = m$k, `Jump Location` = f$jump_at,
        `Jump Value` = a$estimate, `Jump Standard Error` = a$se,
        `Jump Lower CI` = a$lower, `Jump Upper CI` = a$upper,
        `Jump Statistically Significant (0=No  1=Yes)` =
          flag(a$p_value, ctl$alpha_jump),
        `Jump Test Statistic (t)` = a$test_statistic,
        `Jump Prob > |t|` = a$p_value,
        `Comparability Ratio (CR)` = b$estimate,
        `Comparability Ratio Standard Error of CR` = b$se,
        `Comparability Ratio Lower CI` = b$lower,
        `Comparability Ratio Upper CI` = b$upper,
        `Comparability Ratio Statistically Significant (0=No  1=Yes)` =
          flag(b$p_value, ctl$alpha_jump),
        `Comparability Ratio Test Statistic` = b$test_statistic,
        `Comparability Ratio P-Value` = b$p_value, check.names = FALSE
      )
    }),
    Final.Selected.Model = jp_collect(object, function(f, m) {
      data.frame(Model = f$k_selected)
    })
  )
  # Standard errors are a column of the data only when the model uses them.
  if (!is.null(out$Data) && all(is.na(out$Data[["Standard Error"]]))) {
    out$Data[["Standard Error"]] <- NULL
  }
  out
}

# Observed and modeled values. An observation on a joinpoint belongs to two
# segments: it is flagged and has no APC. An asterisk marks an APC that
# differs significantly from zero.
jp_nci_data <- function(f, m, s, flags, num) {
  d <- f$data
  at <- match(d$x, m$tau)
  seg <- findInterval(d$x, m$tau, left.open = TRUE) + 1L
  out <- data.frame(d$x, d$r, f$fitted[[as.character(m$k)]],
                    if (s$variance == "se") d$se else NA_real_)
  # A response calculated from counts has no column in the user's data; it
  # has the name that as.data.frame() gives it.
  names(out) <- c(s$x, s$y %||% "observed", "Model", "Standard Error")
  if ("joinpoint" %in% flags) {
    out$Flag <- ifelse(is.na(at), NA, paste("Joinpoint", at))
  }
  apc <- m$apc$estimate[seg]
  out$APC <- ifelse(is.na(at) & !is.na(apc),
                    paste0(num(apc), ifelse(m$apc$significant[seg] %in% TRUE,
                                            "*", "")), NA)
  out$Joinpoints <- m$k
  if ("final" %in% flags) out[["Final Selected Model"]] <- f$k_selected
  out
}

# One row per segment. The joinpoint, the slope change and their statistics
# belong to the start of the segment.
jp_nci_estimates <- function(f, m) {
  k <- m$k
  n_seg <- k + 1L
  i <- 2L * seq_len(n_seg) - 1L
  V <- m$vcov_gp
  first <- function(v) c(NA_real_, v)
  jp <- m$joinpoints
  chg <- diff(m$slopes)
  se_chg <- vapply(seq_len(k), function(j) {
    a <- i[j] + 1L
    b <- i[j + 1L] + 1L
    sqrt(V[a, a] + V[b, b] - 2 * V[a, b])
  }, numeric(1))
  p <- function(t) if (m$df > 0) 2 * stats::pt(-abs(t), m$df) else NA_real_
  # The parameters in the order of model_estimates().
  est <- c(m$intercepts, m$slopes, chg)
  none <- jp_untested_par(m, est, c(m$se_intercepts, m$se_slopes, se_chg))
  test <- ifelse(none, NA_real_, est / c(m$se_intercepts, m$se_slopes, se_chg))
  df <- jp_resid_df(m)
  vi <- V[cbind(i, i)]
  vs <- V[cbind(i + 1L, i + 1L)]
  cv <- V[cbind(i, i + 1L)]
  t_int <- test[seq_len(n_seg)]
  t_slope <- test[n_seg + seq_len(n_seg)]
  t_chg <- first(test[2L * n_seg + seq_len(k)])
  data.frame(
    Model = k, `#Obs` = m$n, `#Param` = m$n - df, DF = df, SSE = m$sse,
    MSE = if (df > 0) m$sse / df else NA_real_,
    `Auto Corr` = if (f$rho == 0) "Uncorrelated" else f$rho,
    Segment = seq_len(n_seg) - 1L, Joinpoint = first(m$tau),
    `Joinpoint 95% LCL` = first(if (k) jp$lower),
    `Joinpoint 95% UCL` = first(if (k) jp$upper),
    `Intercept Estimate` = m$intercepts,
    `Intercept Std Error` = m$se_intercepts,
    `Intercept Test Statistic` = t_int, `Intercept P-Value` = p(t_int),
    `Slope Estimate` = m$slopes, `Slope Std Error` = m$se_slopes,
    `Slope Test Statistic` = t_slope, `Slope P-Value` = p(t_slope),
    `SlopeChg Estimate` = first(chg), `SlopeChg Std Error` = first(se_chg),
    `SlopeChg Test Statistic` = t_chg, `SlopeChg P-Value` = p(t_chg),
    `Covar-Int vs Int` = vi, `Covar-Int vs Slope` = cv,
    `Covar-Slope vs Slope` = vs, `Corr-Int vs Int` = 1,
    `Corr-Int vs Slope` = cv / sqrt(vi * vs), `Corr-Slope vs Slope` = 1,
    check.names = FALSE
  )
}

# The sequence of permutation tests. The number of permutations counts the
# observed data set as the first one, so that p values are multiples of its
# inverse; a test that stopped early has only simulated ones.
jp_nci_tests <- function(f, ctl) {
  t <- f$permutation$table
  if (is.null(t) || !nrow(t)) return(NULL)
  n_par <- max(vapply(f$models, function(m) length(m$extra_names), 1L))
  stopped <- !is.null(ctl$n_exceed) &
    abs(t$p_value * t$simulations - (ctl$n_exceed %||% 0)) < 1e-6
  if (!is.null(ctl$early_stop) && ctl$early_stop != "none") {
    stopped <- t$simulations < ctl$n_perm
  }
  data.frame(
    `Test #` = seq_len(nrow(t)) - 1L, `Null Hypothesis` = t$null,
    `Alt Hypothesis` = t$alternative,
    `Selected Hypothesis` = ifelse(t$reject, t$alternative, t$null),
    `Numerator DF` = 2 * (t$alternative - t$null),
    `Denominator DF` = length(f$x) - 2 * (t$alternative + 1) - n_par,
    `# of Permutations` = t$simulations + !stopped, `P-Value` = t$p_value,
    `Significance level` = t$alpha, check.names = FALSE
  )
}

jp_nci_criteria <- function(f) {
  t <- f$criteria
  m <- f$models[as.character(t$joinpoints)]
  df <- vapply(m, jp_resid_df, numeric(1))
  col <- function(name) {
    if (is.null(t[[name]])) rep(NA_real_, nrow(t)) else t[[name]]
  }
  weight <- col("weight")
  # Without joinpoints nothing is penalized and the weight is written as 0.
  # The weight of another criterion is not the weight of the column WBIC.
  weight[is.na(col("wbic"))] <- NA
  weight[t$joinpoints == 0 & !is.na(col("wbic"))] <- 0
  data.frame(
    Model = seq_len(nrow(t)), `# Joinpoints` = t$joinpoints,
    `# Observations` = length(f$x), `# Parameters` = length(f$x) - df,
    D.F. = df, SSE = vapply(m, `[[`, numeric(1), "sse"), BIC = col("bic"),
    BIC3 = col("bic3"), Weight = weight, WBIC = col("wbic"),
    check.names = FALSE
  )
}

# Numbers as text: whole numbers and columns of positions as they are, others
# with a fixed number of decimals or, by default, 15 significant digits.
jp_num_text <- function(digits, dec) {
  function(x, exact = FALSE) {
    ok <- is.finite(x)
    out <- rep(NA_character_, length(x))
    out[ok] <- if (is.null(digits) || exact || all(x[ok] == round(x[ok]))) {
      formatC(x[ok], digits = 15, format = "g", width = 1)
    } else {
      formatC(x[ok], digits = digits, format = "f")
    }
    sub(".", dec, out, fixed = TRUE)
  }
}

# Columns that hold values of the time variable, which are never rounded. The
# limits of joinpoints are estimates between them.
jp_nci_exact <- function(x) {
  c(x, "Segment Start", "Segment End", "Start Obs", "End Obs", "Joinpoint",
    "Jump Location")
}

# Writes a table as the NCI software does: names always in quotes, labels
# only on request, everything else as it is.
jp_write_nci <- function(tab, path, by, x, num, sep, missing, eol,
                         quote_labels, repeat_header) {
  header <- paste0("\"", names(tab), "\"", collapse = sep)
  cells <- lapply(names(tab), function(nm) {
    v <- tab[[nm]]
    label <- nm %in% c(by, "AAPC Index") && !is.numeric(v)
    v <- if (is.numeric(v)) num(v, nm %in% jp_nci_exact(x)) else as.character(v)
    if (label && quote_labels) {
      v[!is.na(v)] <- paste0("\"", gsub("\"", "\"\"", v[!is.na(v)]), "\"")
    } else if (any(grepl(sep, v, fixed = TRUE) & !is.na(v))) {
      stop("A label or number contains the field separator; use another ",
           "`sep` or `quote_labels = TRUE`.", call. = FALSE)
    }
    v[is.na(v)] <- missing
    v
  })
  lines <- do.call(paste, c(cells, sep = sep))
  lines <- if (repeat_header && length(by)) {
    g <- jp_key_factor(tab[by])
    unlist(lapply(split(lines, factor(g, unique(g))), function(l) c(header, l)),
           use.names = FALSE)
  } else {
    c(header, lines)
  }
  con <- file(path, "wb")
  on.exit(close(con))
  writeLines(enc2utf8(lines), con, sep = eol, useBytes = TRUE)
}
