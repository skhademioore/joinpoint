# Series, pairs and groups analyzed by several processes.

# Runs `fun(prepare(x))` for every element of `X`, a function of the package
# applied to a list of its arguments, and returns a function of the index i
# that gives result i the way a loop would: it repeats the messages and
# warnings of task i, then returns its value or signals its error. With one
# process nothing is computed before result i is asked for, so the loop of
# the caller is an ordinary loop. With more, all tasks are computed first.
# `prepare` always runs in this process, where the objects that a formula
# refers to exist; its result must not carry environments, which would be
# copied to and from the other processes.
# `random` tells that the tasks draw from the current random number stream
# (a seed of NULL). Every task then depends on the ones before it.
jp_parallel <- function(X, prepare, fun, cores = 1, random = FALSE) {
  n <- length(X)
  cores <- min(cores %||% 1, n)
  if (cores > 1 && random) {
    message("One process is used: with a seed of NULL the results depend on ",
            "the order of the random numbers. Set the seeds to use `cores`.")
    cores <- 1
  }
  if (cores <= 1) {
    return(function(i) fun(prepare(X[[i]])))
  }
  prep <- lapply(X, function(x) jp_record(prepare(x)))
  todo <- which(vapply(prep, function(p) is.null(p$error), logical(1)))
  # Several tasks are sent at a time, so that short tasks are not outweighed
  # by the start of a process, but in many more parts than processes, so that
  # series of different length keep all processes busy.
  chunks <- unname(split(todo, seq_along(todo) %% (8 * cores)))
  tasks <- lapply(chunks, function(i) lapply(prep[i], `[[`, "value"))
  res <- if (!length(tasks)) {
    list()
  } else if (jp_can_fork()) {
    jp_run_forked(tasks, fun, cores)
  } else {
    jp_run_cluster(tasks, fun, cores)
  }
  done <- vector("list", n)
  for (j in seq_along(chunks)) {
    if (!is.list(res[[j]]) || length(res[[j]]) != length(chunks[[j]])) {
      stop("A parallel process ended without returning its results (it may ",
           "have run out of memory). Use fewer `cores`.", call. = FALSE)
    }
    done[chunks[[j]]] <- res[[j]]
  }
  function(i) {
    jp_replay(prep[[i]])
    jp_replay(done[[i]])
  }
}

# Forking is unsafe on Windows (not available) and inside graphical front
# ends such as RStudio (see the help page of parallel::mclapply()).
jp_can_fork <- function() {
  .Platform$OS.type == "unix" &&
    .Platform$GUI %in% c("X11", "none", "unknown")
}

# mclapply() ends its processes when it is interrupted. The random number
# state is left alone: every task sets its own seed. Inside a process that
# the user forked, the tasks run in that process.
jp_run_forked <- function(tasks, fun, cores) {
  # The only warning mclapply() can give here is about lost processes, which
  # the caller reports as an error.
  suppressWarnings(parallel::mclapply(
    tasks, jp_run_tasks, task_fun = fun, mc.cores = cores, mc.preschedule = FALSE,
    mc.set.seed = FALSE, mc.allow.recursive = FALSE
  ))
}

jp_run_cluster <- function(tasks, fun, cores) {
  # Starting a cluster can draw a random number.
  old <- get0(".Random.seed", globalenv(), inherits = FALSE)
  cl <- parallel::makePSOCKcluster(min(cores, length(tasks)),
                                   rscript_args = "--vanilla")
  if (is.null(old)) {
    suppressWarnings(rm(".Random.seed", envir = globalenv()))
  } else {
    assign(".Random.seed", old, envir = globalenv())
  }
  pids <- NULL
  finished <- FALSE
  on.exit({
    # An interrupted worker would first complete its tasks.
    if (!finished) tools::pskill(unlist(pids))
    try(parallel::stopCluster(cl), silent = TRUE)
  })
  # The workers use the library, random number generators and number format
  # of this process. The function must not refer to the package, which the
  # workers cannot find before their library is set.
  start <- function(lib, kind, opts) {
    .libPaths(lib)
    loadNamespace("joinpoint")
    suppressWarnings(RNGkind(kind[1L], kind[2L], kind[3L]))
    options(opts)
    Sys.getpid()
  }
  environment(start) <- baseenv()
  pids <- parallel::clusterCall(
    cl, start, c(dirname(getNamespaceInfo("joinpoint", "path")), .libPaths()),
    RNGkind(), options()[c("OutDec", "digits", "scipen")]
  )
  out <- parallel::clusterApplyLB(cl, tasks, jp_run_tasks, task_fun = fun)
  finished <- TRUE
  out
}

# `fun` is an argument of the functions that call this one.
jp_run_tasks <- function(tasks, task_fun) {
  lapply(tasks, function(a) jp_record(task_fun(a)))
}

# The value or error of an expression, with its messages and warnings in
# order; jp_replay() signals them again.
jp_record <- function(expr) {
  conditions <- list()
  error <- NULL
  value <- tryCatch(
    withCallingHandlers(expr, warning = function(w) {
      conditions[[length(conditions) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }, message = function(m) {
      conditions[[length(conditions) + 1L]] <<- m
      invokeRestart("muffleMessage")
    }),
    error = function(e) {
      error <<- e
      NULL
    }
  )
  list(value = value, error = error, conditions = conditions)
}

jp_replay <- function(r) {
  for (cond in r$conditions) {
    if (inherits(cond, "warning")) warning(cond) else message(cond)
  }
  if (!is.null(r$error)) stop(r$error)
  r$value
}
