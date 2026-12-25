######### Setup #########
# The three figures of Section 5, drawn from results/*.csv (run hill_simulate.R first):
#   Rscript hill_figures.R
source("hill_functions.R")

dims   <- c(2, 3, 5)
colour <- c("#0072B2", "#C55A00", "#009E73")     # d = 2, 3, 5
shape  <- c(16, 17, 15)
title  <- c(student = "Student", pareto = "Pareto")

rate      <- read.csv("results/rate.csv")
threshold <- read.csv("results/threshold.csv")
direction <- read.csv("results/direction.csv")

# Points and lines of column y against column x, one colour and shape for every d
add_dims <- function(tab, x, y) {
  for (i in 1:3) {
    z <- tab[tab$d == dims[i], ]
    lines(z[[x]], z[[y]], type = "b", col = colour[i], pch = shape[i])
  }
}

add_legend <- function(where, dashed) {
  legend(where, legend = c(paste("d =", dims), dashed), col = c(colour, "grey40"),
         pch = c(shape, NA), lty = c(1, 1, 1, 2), bty = "n")
}

######### Figure 1: the errors at t_n against n #########
# Dashed: a line with the slope of the theory, -sigma / (alpha + 2 sigma) (Theorems 4.8 and 4.11)

pdf("figure1_rate.pdf", width = 8, height = 7)
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1), las = 1)
label <- c(rmse = "RMSE, worst direction", worst_q95 = "95% quantile of worst error")
for (error in names(label)) for (name in names(title)) {
  tab <- rate[rate$example == name, ]
  plot(tab$n, tab[[error]], log = "xy", type = "n", main = title[name], xaxt = "n", xlab = "n", ylab = label[error],
       ylim = range(tab[[error]]) * c(0.6, 1.2))
  axis(1, at = 10^(3:6), labels = expression(10^3, 10^4, 10^5, 10^6))
  add_dims(tab, "n", error)

  sigma <- examples[[name]]$sigma
  slope <- -sigma / (alpha + 2 * sigma)
  n <- c(1e3, 1e6)
  lines(n, 0.8 * min(tab[[error]]) * (n / 1e6)^slope, lty = 2, col = "grey40")
  add_legend("topright", sprintf("slope %.3f", slope))
}
dev.off()

######### Figure 2: the worst error against t, n = 10^5 #########
# Dashed: the bias alone, ||B|| t^(-sigma) (Theorem 4.6). Vertical line: t_n

pdf("figure2_threshold.pdf", width = 8, height = 4)
par(mfrow = c(1, 2), mar = c(4, 5, 2, 1), las = 1)
for (name in names(title)) {
  tab <- threshold[threshold$example == name, ]
  plot(tab$t, tab$worst_q95, log = "xy", type = "n", main = title[name], xlab = "t",
       ylab = "", ylim = range(tab$worst_q95, tab$bias_limit) * c(0.3, 1))
  title(ylab = label["worst_q95"], line = 4)
  add_dims(tab, "t", "worst_q95")
  for (i in 1:3) {
    z <- tab[tab$d == dims[i], ]
    lines(z$t, z$bias_limit, lty = 2, col = colour[i])     # Student: the same line for every d
  }
  abline(v = t_n(1e5, examples[[name]]), col = "grey70")
  add_legend("bottomleft", "bias only")
}
dev.off()

######### Figure 3: the mean error against the direction, n = 10^6 #########
# Points: mean of H_t(u) - 1/alpha. Dashed: B(u) t^(-sigma) (Theorem 4.6)

pdf("figure3_direction.pdf", width = 8, height = 4)
par(mfrow = c(1, 2), mar = c(4, 5, 2, 1), las = 1)
for (name in names(title)) {
  tab <- direction[direction$example == name, ]
  plot(tab$angle, tab$mean_error, type = "n", main = title[name], xaxt = "n",
       xlab = "angle from the first axis (degrees)", ylab = "", ylim = range(0, tab$mean_error, tab$bias_limit))
  title(ylab = "mean error", line = 4)
  axis(1, at = seq(0, 90, by = 15))
  for (i in 1:3) {
    z <- tab[tab$d == dims[i], ]
    points(z$angle, z$mean_error, col = colour[i], pch = shape[i])
    lines(z$angle, z$bias_limit, lty = 2, col = colour[i])
  }
  legend(if (name == "student") "topright" else "bottomleft", legend = c(paste("d =", dims), "formula"),
         col = c(colour, "grey40"), pch = c(shape, NA), lty = c(NA, NA, NA, 2), bty = "n")
}
dev.off()
