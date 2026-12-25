######### Setup #########
# The simulations of Section 5 in Internship.pdf. Run all three, or some of them by name:
#   Rscript hill_simulate.R [rate] [threshold] [direction]
# Every simulation prints its table and writes it to results/<name>.csv
source("hill_functions.R")
library(parallel)

reps    <- 1000           # independent samples per setting
dims    <- c(2, 3, 5)     # dimensions d
n_cores <- 10             # does not change the numbers: sample r always uses seed r
if (.Platform$OS.type == "windows") n_cores <- 1

dir.create("results", showWarnings = FALSE)
run <- commandArgs(trailingOnly = TRUE)
if (length(run) == 0) run <- c("rate", "threshold", "direction")

######### One setting #########

# The two errors of Section 5 for one example, d, n and t; returns one row of a table
errors <- function(name, d, n, t) {
  ex <- examples[[name]]
  set.seed(d)
  U <- fixed_directions(d, ex)

  one_sample <- function(r) {
    set.seed(r)
    X <- ex$gen(n, d)
    H <- hill(X, U, t)
    list(H = H, worst = worst_error(X, U, H, t, ex))
  }
  samples <- mclapply(1:reps, one_sample, mc.cores = n_cores)
  H     <- sapply(samples, function(s) s$H)        # directions x samples
  worst <- sapply(samples, function(s) s$worst)    # one number per sample

  # Error of Theorem 4.8: average over samples first, then the worst direction.
  # Samples with N_t(u) = 0 (NaN) add 0, as in E[ ... ; N_t(u) >= 1]
  mse <- rowSums((H - 1 / alpha)^2, na.rm = TRUE) / reps

  row <- data.frame(
    example = name, d = d, n = n, t = t,
    rmse       = sqrt(max(mse)),                   # Theorem 4.8
    worst_mean = mean(worst),                      # Theorem 4.11, mean over samples
    worst_q95  = quantile(worst, 0.95, names = FALSE),   # Theorem 4.11, 95% quantile
    bias_limit = max(abs(apply(U, 2, B_limit, ex = ex))) * t^(-ex$sigma),   # Theorem 4.6, ||B|| t^(-sigma)
    empty      = mean(is.nan(H)))                  # share of sample-direction pairs with N_t(u) = 0
  print(row, digits = 3, row.names = FALSE)
  row
}

######### 1. Is the rate right? #########
# At t_n all errors should fall like n^(-sigma / (alpha + 2 sigma)) (Theorems 4.8 and 4.11)

if ("rate" %in% run) {
  tab <- NULL
  for (name in names(examples)) for (d in dims) for (n in 10^(3:6))
    tab <- rbind(tab, errors(name, d, n, t_n(n, examples[[name]])))
  write.csv(tab, "results/rate.csv", row.names = FALSE)

  # Slope of log(error) on log(n)
  slopes <- NULL
  for (name in names(examples)) for (d in dims) {
    z <- tab[tab$example == name & tab$d == d, ]
    slope <- function(error) coef(lm(log(error) ~ log(z$n)))[[2]]
    sigma <- examples[[name]]$sigma
    slopes <- rbind(slopes, data.frame(example = name, d = d, theory = -sigma / (alpha + 2 * sigma),
                                       rmse = slope(z$rmse), worst_mean = slope(z$worst_mean),
                                       worst_q95 = slope(z$worst_q95)))
  }
  print(slopes, digits = 3, row.names = FALSE)
  write.csv(slopes, "results/slopes.csv", row.names = FALSE)
}

######### 2. Is t_n a good threshold? #########
# Small t: the bias dominates. Large t: few points exceed t and the variance dominates (Remark 4.9)

if ("threshold" %in% run) {
  n <- 1e5
  tab <- NULL
  for (name in names(examples)) for (d in dims) for (factor in c(0.5, 0.75, 1, 1.25, 1.5, 2))
    tab <- rbind(tab, errors(name, d, n, factor * t_n(n, examples[[name]])))
  write.csv(tab, "results/threshold.csv", row.names = FALSE)
}

######### 3. What is the role of the direction? #########
# The mean error in direction u should be close to B(u) t^(-sigma) (Theorem 4.6)
# Directions: from the first axis (0 degrees) to (0, 1, ..., 1) / sqrt(d - 1) (90 degrees)

if ("direction" %in% run) {
  n <- 1e6
  angle <- seq(0, 90, by = 15)
  tab <- NULL
  for (name in names(examples)) for (d in dims) {
    ex <- examples[[name]]
    t  <- t_n(n, ex)
    a  <- angle * pi / 180
    U  <- rbind(cos(a), matrix(sin(a) / sqrt(d - 1), d - 1, length(a), byrow = TRUE))

    one_sample <- function(r) {
      set.seed(r)
      hill(ex$gen(n, d), U, t) - 1 / alpha
    }
    E <- do.call(rbind, mclapply(1:reps, one_sample, mc.cores = n_cores))   # samples x directions

    rows <- data.frame(example = name, d = d, n = n, t = t, angle = angle,
                       mean_error = colMeans(E), se = apply(E, 2, sd) / sqrt(reps),
                       bias_limit = apply(U, 2, B_limit, ex = ex) * t^(-ex$sigma))
    print(rows, digits = 3, row.names = FALSE)
    tab <- rbind(tab, rows)
  }
  write.csv(tab, "results/direction.csv", row.names = FALSE)
}
