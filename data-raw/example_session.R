# Writes inst/extdata/example.jps and example.txt: a synthetic session file
# with made-up rates for the example of read_jps(). Run from the root of the
# package.

int <- function(x, size = 4L) {
  writeBin(as.integer(x), raw(), size = size, endian = "little")
}
text <- function(x) {
  b <- charToRaw(x)
  c(int(length(b) + 1L), b, as.raw(0))
}
variable <- function(name, column, format = NULL) {
  c(text(name), int(column, 2L),
    if (is.null(format)) as.raw(0) else c(as.raw(1), charToRaw("I"),
                                          text(format)))
}

years <- 2000:2019
v <- numeric(75)
set <- function(i, x) v[i + 1L] <<- x
set(c(4:6, 9), c(2, 2, 2, 1))
set(c(2, 15, 17, 26, 33, 44), c(2, 2, 6, 4, 3, 2))
set(12:14, c(0.05, 4499, 7160))
set(c(22:24, 47, 48), 0.05)
set(c(28:30, 38, 60, 71, 72), -1)
set(c(34, 37, 40, 49, 51), c(1e5, 5001, 10, 4499, 10000))
set(c(41, 50, 65), 1)
set(73, length(years) - 1)

strings <- c("C:\\Data\\example.txt", "V5.3.0.0", "5.300",
             "Synthetic example", "", "", "", "Annual", "Age-Adjusted Rate",
             "Standard Error", rep("", 6))
vars <- list(
  variable("Sex", 1, "1=Male\n2=Female\n"),
  variable("Year of diagnosis", 2,
           paste0(seq_along(years), "=", years, "\n", collapse = "")),
  variable("Age-Adjusted Rate", 3), variable("Standard Error", 4)
)
bytes <- c(
  text("JoinPointSession"), int(75, 2L),
  writeBin(v, raw(), endian = "little"),
  int(length(strings), 2L), unlist(lapply(strings, text)),
  int(length(vars), 2L), unlist(vars), int(1, 2L), int(1),
  int(12, 2L), int(c(2, 3, 4, 0, 0, 0, 0, 3, 0, 0, 0, 0)),
  int(1, 2L), int(1), int(10), raw(14), int(2), as.raw(c(1, 1)), raw(25)
)
dir.create("inst/extdata", showWarnings = FALSE)
writeBin(bytes, "inst/extdata/example.jps")

set.seed(20)
d <- expand.grid(year = seq_along(years), sex = 1:2)
slope <- -0.01 * d$year - 0.03 * pmax(d$year - 9, 0)
d$rate <- c(60, 45)[d$sex] * exp(slope + rnorm(nrow(d), sd = 0.008))
d$se <- d$rate * 0.01
con <- file("inst/extdata/example.txt", "wb")
writeLines(sprintf("%d\t%d\t%.3f\t%.4f", d$sex, d$year, d$rate, d$se), con)
close(con)
