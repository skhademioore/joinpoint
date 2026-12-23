# Sampling with Stan through rstan or cmdstanr. No Stan code is compiled when
# the package is installed: the programs in inst/stan are compiled on first
# use and kept for the session.

jp_stan_cache <- new.env(parent = emptyenv())

jp_stan_install <- paste0(
  "Install one of them:\n",
  # A binary rstan does not bring the headers it compiles models with.
  "  install.packages(c(\"rstan\", \"BH\", \"RcppEigen\"))\n",
  "or\n",
  "  install.packages(\"cmdstanr\", repos = c(\"https://stan-dev.r-universe.dev\",\n",
  "                                       getOption(\"repos\")))\n",
  "  cmdstanr::install_cmdstan()\n",
  "Both need a C++ toolchain; see https://mc-stan.org/install/."
)

jp_has_cmdstan <- function() {
  requireNamespace("cmdstanr", quietly = TRUE) &&
    !is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))
}

# Why a backend cannot be used.
jp_stan_missing <- function(backend) {
  if (!nzchar(system.file(package = backend))) {
    return(paste0("The ", backend, " package is not installed. ",
                  jp_stan_install))
  }
  why <- tryCatch({
    loadNamespace(backend)
    NULL
  }, error = conditionMessage)
  if (!is.null(why)) {
    return(paste0("The ", backend, " package is installed but cannot be ",
                  "loaded; reinstall it and the packages it needs. ", why))
  }
  "cmdstanr finds no CmdStan installation; run cmdstanr::install_cmdstan()."
}

# The backend to use: the requested one, else cmdstanr when CmdStan is
# installed, else rstan.
jp_stan_backend <- function(backend = NULL) {
  if (!is.null(backend)) backend <- match.arg(backend, c("rstan", "cmdstanr"))
  has <- c(cmdstanr = jp_has_cmdstan(),
           rstan = requireNamespace("rstan", quietly = TRUE))
  if (is.null(backend)) {
    if (!any(has)) {
      # An installed package that does not work is the likelier problem.
      own <- names(has)[nzchar(vapply(names(has), function(p) {
        system.file(package = p)
      }, ""))]
      stop(if (length(own)) {
        paste(vapply(own, jp_stan_missing, ""), collapse = "\n")
      } else {
        paste0("Bayesian models are fitted with Stan, which needs the rstan ",
               "or the cmdstanr package. ", jp_stan_install)
      }, call. = FALSE)
    }
    backend <- names(has)[has][1L]
  } else if (!has[[backend]]) {
    stop(jp_stan_missing(backend), call. = FALSE)
  }
  jp_need("posterior", "Bayesian models")
  backend
}

# Compiled program, from this session, from `cache_dir`, or new.
jp_stan_model <- function(program, backend, cache_dir = NULL) {
  key <- paste(backend, program)
  if (!is.null(jp_stan_cache[[key]])) {
    return(jp_stan_cache[[key]])
  }
  file <- system.file("stan", paste0(program, ".stan"), package = "joinpoint",
                      mustWork = TRUE)
  dir <- cache_dir %||% file.path(tempdir(), "joinpoint-stan")
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE)) {
    stop("Cannot create the folder ", dir, ".", call. = FALSE)
  }
  message("Compiling the Stan program ", program, " (once per session",
          if (!is.null(cache_dir)) ", or read from `cache_dir`", ") ...")
  model <- if (backend == "cmdstanr") {
    # CmdStan compiles next to the program, which has to be writable. The
    # file keeps its date, so that an existing executable is used.
    own <- file.path(dir, basename(file))
    if (!file.exists(own) ||
        unname(tools::md5sum(own)) != unname(tools::md5sum(file))) {
      file.copy(file, own, overwrite = TRUE)
    }
    cmdstanr::cmdstan_model(own, quiet = TRUE)
  } else {
    rds <- file.path(dir, paste0(
      program, "-", tools::md5sum(file), "-", utils::packageVersion("rstan"),
      "-", R.version$major, ".", R.version$minor, ".rds"
    ))
    old <- if (file.exists(rds)) {
      tryCatch(readRDS(rds), error = function(e) NULL)
    }
    if (is.null(old)) {
      old <- rstan::stan_model(file, model_name = program, auto_write = FALSE,
                               save_dso = TRUE)
      if (!is.null(cache_dir)) saveRDS(old, rds)
    }
    old
  }
  jp_stan_cache[[key]] <- model
  model
}

# Runs the sampler. Returns the draws as an iterations x chains x variables
# array with the divergent transitions and the iterations that reached the
# maximum tree depth. Every failure is an error.
jp_stan_sample <- function(program, data, pars, opt, fixed = FALSE) {
  model <- jp_stan_model(program, opt$backend, opt$cache_dir)
  failed <- function(why) {
    stop("Stan did not finish sampling: ", why, call. = FALSE)
  }
  if (opt$backend == "cmdstanr") {
    # Messages of single iterations are kept back; chains that fail are not.
    log <- character(0)
    fit <- tryCatch({
      log <- utils::capture.output(
        f <- model$sample(
          data = data, seed = opt$seed, chains = opt$chains,
          parallel_chains = min(opt$cores, opt$chains),
          iter_warmup = opt$iter_warmup, iter_sampling = opt$iter_sampling,
          adapt_delta = if (!fixed) opt$adapt_delta, fixed_param = fixed,
          refresh = 0, show_messages = FALSE, show_exceptions = FALSE,
          diagnostics = NULL
        )
      )
      f
    }, error = function(e) failed(conditionMessage(e)))
    if (any(fit$return_codes() != 0)) {
      failed(paste(sum(fit$return_codes() != 0), "of", opt$chains,
                   "chains stopped with an error."))
    }
    draws <- fit$draws(c(if (!fixed) "lp__", pars), format = "draws_array")
    np <- if (!fixed) fit$sampler_diagnostics(format = "draws_array")
    div <- if (!fixed) sum(np[, , "divergent__"]) else 0
    deep <- if (!fixed) sum(np[, , "treedepth__"] >= 10) else 0
  } else {
    fit <- tryCatch(
      suppressWarnings(rstan::sampling(
        model, data = data, pars = pars, seed = opt$seed, chains = opt$chains,
        cores = min(opt$cores, opt$chains),
        iter = opt$iter_warmup + opt$iter_sampling, warmup = opt$iter_warmup,
        algorithm = if (fixed) "Fixed_param" else "NUTS",
        control = if (!fixed) list(adapt_delta = opt$adapt_delta),
        refresh = 0, show_messages = FALSE, open_progress = FALSE
      )),
      error = function(e) failed(conditionMessage(e))
    )
    if (fit@mode != 0L || length(fit@sim$samples) < opt$chains) {
      failed("a chain stopped with an error.")
    }
    draws <- posterior::as_draws_array(fit)
    np <- if (!fixed) rstan::get_sampler_params(fit, inc_warmup = FALSE)
    div <- sum(vapply(np, function(p) sum(p[, "divergent__"]), numeric(1)))
    deep <- sum(vapply(np, function(p) sum(p[, "treedepth__"] >= 10),
                       numeric(1)))
  }
  a <- unclass(draws)
  a <- array(as.numeric(a), dim(a), dimnames(a))
  if (dim(a)[2L] != opt$chains || !all(is.finite(a[, , setdiff(
    dimnames(a)[[3L]], "lp__")]))) {
    failed("some draws are not finite.")
  }
  list(draws = a, divergent = div, max_treedepth = deep)
}
