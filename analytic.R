# Exact Type I error for normal errors (Imhof 1961), conditional on the covariate, then averaged over draws.
# Table 6, the centering check, Table 7, and the independent check. Table 6 takes 10-20 minutes.

Sys.setenv(SIM_RUN = "0", SIM_MODE = "full", SIM_SEED = "8419", SIM_OUTPUT_ROOT = tempdir())
source("explore_ancova.R")   # design generator only

# projection matrix onto the columns of X
proj <- function(X) {
  q <- qr.Q(qr(X))
  tcrossprod(q)
}

imhof <- function(S, w) {
  ev <- eigen(S, symmetric = TRUE)
  keep <- abs(ev$values) > 1e-9 * max(abs(ev$values))
  lam <- ev$values[keep]
  del <- drop(crossprod(ev$vectors[, keep, drop = FALSE], w))
  f <- function(u) sapply(u, function(v) {
    th <- 0.5 * sum(atan(lam * v) + del^2 * lam * v / (1 + lam^2 * v^2))
    lr <- 0.25 * sum(log1p(lam^2 * v^2)) + 0.5 * sum(del^2 * lam^2 * v^2 / (1 + lam^2 * v^2))
    sin(th) / (v * exp(lr))
  })
  0.5 + integrate(f, 0, Inf, subdivisions = 2000L, rel.tol = 1e-8, abs.tol = 1e-10, stop.on.error = FALSE)$value / pi
}

# P(F > critical value) for F = (y'Pn y / df1) / (y'(I - Pd) y / df2), y ~ N(mu, diag(sd^2))
exact_p <- function(Pn, Pd, df1, df2, mu, sdv) {
  N <- length(mu)
  B <- Pn - qf(1 - ALPHA, df1, df2) * df1 / df2 * (diag(N) - Pd)
  imhof((sdv * B) * rep(sdv, each = N), w = mu / sdv)
}

# exact errors of the classical tests for one draw of the covariate
draw_errors <- function(gr, a, pop = FALSE) {
  A <- rep(gr$g, gr$n)
  N <- length(A)
  dA <- a - 1
  sA <- contr.sum(a)[A, , drop = FALSE]
  one <- rep(1, N)
  sdv <- rep(gr$sd, gr$n)
  x0 <- rep(gr$mx, gr$n) + rnorm(N)
  xr <- gr$L[1] + x0
  xc <- xr - mean(xr)
  mu <- rep(gr$beta, gr$n) * x0
  Pf <- proj(cbind(one, sA, xc, sA * xc))
  P1 <- proj(one)
  PA <- proj(cbind(one, sA))
  PX <- proj(cbind(one, xc))
  Padd <- proj(cbind(one, xc, sA))
  df <- N - 2 * a
  e <- c(Oneway = exact_p(PA - P1, PA, dA, N - a, mu, sdv),
         R_default = exact_p(PA - P1, Pf, dA, df, mu, sdv),
         TypeII = exact_p(Padd - PX, Pf, dA, df, mu, sdv),
         ANCOVA = exact_p(Padd - PX, Padd, dA, N - a - 1, mu, sdv),
         TypeIII_raw = exact_p(Pf - proj(cbind(one, xr, sA * xr)), Pf, dA, df, mu, sdv),
         TypeIII_ctr = exact_p(Pf - proj(cbind(one, xc, sA * xc)), Pf, dA, df, mu, sdv))
  if (pop) {   # centered at the true grand mean instead of the sample mean
    Pp <- proj(cbind(one, sA, x0, sA * x0))
    e["TypeIII_pop"] <- exact_p(Pp - proj(cbind(one, x0, sA * x0)), Pp, dA, df, mu, sdv)
  }
  e
}

res <- read.csv("output/ancova_full/ancova_results.csv")

# Table 6: 40 null designs with normal errors, 300 covariate draws each
sel <- subset(res, shape == "normal" & a_effect == 0)
set.seed(1)
sel <- sel[sample(nrow(sel), 40), ]
ex <- do.call(rbind, parallel::mclapply(seq_len(nrow(sel)), function(i) {
  d <- draw_design(sel$design_id[i], sel$seed[i])
  gr <- build_groups(d)
  set.seed(d$seed + 99L)
  colMeans(t(replicate(300, draw_errors(gr, d$a, pop = TRUE))))
}, mc.cores = max(1L, parallel::detectCores() - 1L)))
nm <- colnames(ex)[1:6]
sim <- as.matrix(sel[paste0("rej_", nm)])
print(round(data.frame(mean_abs_diff = colMeans(abs(ex[, nm] - sim)),
                       corr = diag(cor(ex[, nm], sim)), row.names = nm), 3))
cat("largest difference:", round(max(abs(ex[, nm] - sim)), 3), "\n")
write.csv(data.frame(design_id = sel$design_id, round(ex, 5)), "output/analytic_designs.csv", row.names = FALSE)

# centering at the sample mean versus the true grand mean
par_slopes <- sel$slope_range == 0
cat(sprintf("sample-centered %.4f, true-centered %.4f, largest difference %.4f, parallel slopes %.5f\n",
            mean(ex[, "TypeIII_ctr"]), mean(ex[, "TypeIII_pop"]),
            max(abs(ex[, "TypeIII_ctr"] - ex[, "TypeIII_pop"])),
            max(abs(ex[par_slopes, "TypeIII_ctr"] - ex[par_slopes, "TypeIII_pop"]))))

# Table 7: one two-level design per scaling set, group sizes x1 to x8, 60 draws each
ok <- res$shape == "normal" & res$a_effect == 0 & res$N_target < 70 & res$a == 2
pick <- function(k) {
  r <- res[ok & k, ][1, ]
  draw_design(r$design_id, r$seed)
}
sets <- list(
  interaction = pick(res$slope_range > 0 & res$d0 >= 2 & res$sd_ratio == 1),
  imbalance = pick(res$slope_range == 0 & res$cov_imbalance > 0.5 & res$sd_ratio == 1),
  variance = pick(res$sd_ratio >= 2 & res$pairing == -1 & res$imbalance >= .4))
t7 <- list()
for (s in names(sets)) {
  d <- sets[[s]]
  tab <- sapply(c(1, 2, 4, 8), function(m) {
    gr <- build_groups(d)
    gr$n <- gr$n * m
    set.seed(d$seed + 7)
    e <- t(replicate(60, draw_errors(gr, d$a)))
    c(colMeans(e), se_max = max(apply(e, 2, sd) / sqrt(60)))
  })
  colnames(tab) <- paste0("x", c(1, 2, 4, 8))
  cat("\n", s, "( N =", sum(build_groups(d)$n), "at x1 )\n")
  print(round(tab, 3))
  t7[[s]] <- data.frame(set = s, analysis = rownames(tab), round(tab, 4))
}
write.csv(do.call(rbind, t7), "output/analytic_scaling.csv", row.names = FALSE)

# Independent check
set.seed(11)

# (a) the Type II contrast equals the difference of the group lines at t
n <- c(14, 22)
g <- rep(1:2, n)
x <- c(rnorm(n[1], 0.5), rnorm(n[2], -0.3))
al <- c(1, 0.4)
be <- c(1.2, 0.2)
fit <- lm(al[g] + be[g] * x ~ x + factor(g))
Sxx <- tapply(x, g, function(v) sum((v - mean(v))^2))
wt <- Sxx / sum(Sxx)
xb <- tapply(x, g, mean)
tpt <- wt[2] * xb[1] + wt[1] * xb[2]
formula_diff <- -(al[1] - al[2] + (be[1] - be[2]) * tpt)
cat("\nType II difference", round(unname(coef(fit)[3]), 6), "formula", round(formula_diff, 6), "\n")

# (b) exact errors against direct simulation from least-squares fits
# (three levels, N = 54, unequal variances and slopes)
n <- c(10, 16, 28)
N <- sum(n)
a <- 3
g <- rep(1:3, n)
sdv <- c(2.2, 1, 0.6)[g]
x0 <- rnorm(N) + c(.6, 0, -.5)[g]
xr <- x0 + 2
xc <- xr - mean(xr)
be <- c(1.0, 0.2, -0.6)
mu <- be[g] * x0
sA <- contr.sum(a)[g, ]
one <- rep(1, N)
df <- N - 2 * a
Pf <- proj(cbind(one, sA, xc, sA * xc))
ex3 <- c(TypeII = exact_p(proj(cbind(one, xc, sA)) - proj(cbind(one, xc)), Pf, a - 1, df, mu, sdv),
         raw = exact_p(Pf - proj(cbind(one, xr, sA * xr)), Pf, a - 1, df, mu, sdv),
         ctr = exact_p(Pf - proj(cbind(one, xc, sA * xc)), Pf, a - 1, df, mu, sdv))
R <- 40000
Y <- mu + sdv * matrix(rnorm(N * R), N, R)
rss <- function(X) colSums(qr.resid(qr(X), Y)^2)
rf <- rss(cbind(1, sA, xc, sA * xc))
cr <- qf(.95, a - 1, df)
Fs <- function(r0) ((r0 - rf) / (a - 1)) / (rf / df)
mc <- c(TypeII = mean(((rss(cbind(1, xc)) - rss(cbind(1, xc, sA))) / (a - 1)) / (rf / df) > cr),
        raw = mean(Fs(rss(cbind(1, xr, sA * xr))) > cr),
        ctr = mean(Fs(rss(cbind(1, xc, sA * xc))) > cr))
print(round(rbind(exact = ex3, simulated = mc, mc_se = sqrt(mc * (1 - mc) / R)), 4))
