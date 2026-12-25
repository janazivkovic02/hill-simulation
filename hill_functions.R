######### Examples, Hill estimator and directions #########
# Numbers of theorems and sections refer to Internship.pdf. Base R only.

alpha <- 3      # tail index of both examples, so the target is 1/alpha = 1/3 in all directions

######### Example 1: Pareto (Section 5) #########
# Independent coordinates with P(X_i > x) = x^(-3), x >= 1

gen_pareto <- function(n, d) {
  V <- matrix(runif(n * d), n, d)
  V^(-1 / alpha)                            # P(V^(-1/3) > x) = P(V < x^(-3)) = x^(-3)
}

# l_infinity(u) = sum_i (u_i^+)^3
l_inf_pareto <- function(u) sum(pmax(u, 0)^3)

# g(u) = lim t (l(t)(u) - l_infinity(u)). One coordinate is large, the others add their mean 3/2:
# P(u'X > t) is about sum_i (u_i^+)^3 (t - m_i)^(-3), with m_i = (3/2) sum_{j != i} u_j,
# and (t - m_i)^(-3) is about t^(-3) (1 + 3 m_i / t)
g_pareto <- function(u) {
  m <- 3 / 2 * (sum(u) - u)                 # vector (m_1, ..., m_d)
  sum(pmax(u, 0)^3 * 3 * m)
}

######### Example 2: Student (Section 5) #########
# Multivariate t with 3 degrees of freedom, scatter matrix diag(4, 1, ..., 1)

gen_student <- function(n, d) {
  Z <- matrix(rnorm(n * d), n, d)
  Z[, 1] <- 2 * Z[, 1]                      # variance 4 on the first axis
  W <- rchisq(n, df = 3)                    # one chi-square per row, shared by all coordinates
  Z / sqrt(W / 3)
}

# u'X = s(u) T with T ~ t_3 and s(u)^2 = 4 u_1^2 + u_2^2 + ... + u_d^2.
# P(T > x) = C x^(-3) (1 - 3.6 x^(-2) + ...), C = 2 sqrt(3) / pi (-3.6 is D in Table 1); put x = t / s(u)
s_student     <- function(u) sqrt(4 * u[1]^2 + sum(u[-1]^2))
l_inf_student <- function(u) 2 * sqrt(3) / pi * s_student(u)^3
g_student     <- function(u) -3.6 * s_student(u)^2 * l_inf_student(u)

######### Both examples in one list #########
# sigma: rate of l(t) - l_infinity (Theorem 3.1);  level: c in U_c = {u : l_infinity(u) >= c} (Section 3)

examples <- list(
  student = list(gen = gen_student, l_inf = l_inf_student, g = g_student, sigma = 2, level = 1),
  pareto  = list(gen = gen_pareto,  l_inf = l_inf_pareto,  g = g_pareto,  sigma = 1, level = 0.4)
)

# Limit of the bias: b(t)(u) is about B(u) t^(-sigma) (Theorem 4.6)
B_limit <- function(u, ex) {
  -ex$sigma / (alpha * (alpha + ex$sigma)) * ex$g(u) / ex$l_inf(u)
}

# Threshold t_n = n^(1 / (alpha + 2 sigma)) (Theorem 4.8)
t_n <- function(n, ex) n^(1 / (alpha + 2 * ex$sigma))

######### Hill estimator #########

# H_t(u) = average of log(u'X_i / t) over the points with u'X_i > t (Section 4.3)
# One value for every column u of U; NaN if N_t(u) = 0
hill <- function(X, U, t) {
  # u'X_i <= |X_i| because |u| = 1, so points with |X_i| <= t never count (this only saves time)
  X <- X[rowSums(X^2) > t^2, , drop = FALSE]
  H <- numeric(ncol(U))
  for (j in seq_len(ncol(U))) {
    y <- X %*% U[, j]                       # projections u'X_i
    H[j] <- mean(log(y[y > t] / t))
  }
  H
}

######### Directions (columns of a matrix U) #########

# Divide every column by its length
unit <- function(U) sweep(U, 2, sqrt(colSums(U^2)), "/")

# Keep only the columns in U_c
keep_Uc <- function(U, ex) U[, apply(U, 2, ex$l_inf) >= ex$level, drop = FALSE]

# Fixed directions (Section 5): 360 equally spaced for d = 2, 1000 random for d = 3, 3000 random for d = 5.
# For d = 3, 5 the first axis and the diagonal are included: |B(u)| is largest there (Student, Pareto)
fixed_directions <- function(d, ex) {
  if (d == 2) {
    angle <- 2 * pi * (1:360) / 360
    return(keep_Uc(rbind(cos(angle), sin(angle)), ex))
  }
  m <- if (d == 3) 1000 else 3000
  U <- cbind(c(1, rep(0, d - 1)), rep(1, d), matrix(rnorm(d * 50 * m), d))
  U <- keep_Uc(unit(U), ex)
  stopifnot(ncol(U) >= m)                   # enough of the candidates were in U_c
  U[, 1:m]
}

# Worst error max_u |H_t(u) - 1/alpha| in one sample (Section 5): start from the ten worst fixed
# directions, move each by 40 small random steps, keep the ten worst, repeat with smaller steps
worst_error <- function(X, U, H, t, ex) {
  error <- abs(H - 1 / alpha)
  for (step in c(0.2, 0.1, 0.05, 0.02, 0.01)) {
    ten <- order(-error)[1:10]
    U <- U[, ten]
    error <- error[ten]
    moved <- U[, rep(1:10, each = 40)]
    moved <- moved + step * rnorm(length(moved))
    moved <- keep_Uc(unit(moved), ex)
    U <- cbind(U, moved)
    error <- c(error, abs(hill(X, moved, t) - 1 / alpha))
  }
  max(error, na.rm = TRUE)
}
