# Checks the tests in explore_ancova.R against base R, car::Anova, and (via validate_python_ancova.py) statsmodels.

Sys.setenv(SIM_RUN = "0", SIM_MODE = "pilot", SIM_OUTPUT_ROOT = tempdir())
source("explore_ancova.R")

one_dataset <- function() {
  d <- designs[sample(nrow(designs), 1), ]
  gr <- build_groups(d)
  A <- rep(gr$g, gr$n)
  N <- length(A)
  x0 <- rep(gr$mx, gr$n) + rnorm(N)
  xr <- gr$L[1] + x0
  y <- rep(gr$tau, gr$n) + rep(gr$beta, gr$n) * x0 + rep(gr$sd, gr$n) * draw_err(N, d$shape)
  list(d = d, A = A, xr = xr, y = y)
}

# base R nested-model comparisons
set.seed(1)
diffs <- t(replicate(300, {
  s <- one_dataset()
  y <- s$y
  xr <- s$xr
  f <- factor(s$A)
  xc <- xr - mean(xr)
  p <- test_all(y, s$A, xr, s$d$a)
  full <- lm(y ~ f * xc)
  ref <- c(Oneway = anova(lm(y ~ f))[1, "Pr(>F)"], R_default = anova(full)[1, "Pr(>F)"],
           TypeII = anova(lm(y ~ xc + f * xc))[2, "Pr(>F)"], ANCOVA = anova(lm(y ~ xc + f))[2, "Pr(>F)"],
           TypeIII_raw = anova(lm(y ~ xr + f:xr), full)[2, "Pr(>F)"],
           TypeIII_ctr = anova(lm(y ~ xc + f:xc), full)[2, "Pr(>F)"])
  abs(p[names(ref)] - ref)
}))
cat("base R, largest difference in p:", signif(max(diffs), 3), "\n")

# car::Anova, including HC3
set.seed(2)
diffs <- t(replicate(300, {
  s <- one_dataset()
  y <- s$y
  xr <- s$xr
  a <- s$d$a
  f <- factor(s$A)
  xc <- xr - mean(xr)
  fs <- f
  contrasts(fs) <- contr.sum(a)
  p <- test_all(y, s$A, xr, a)
  pr <- function(tab, row) tab[row, "Pr(>F)"]
  suppressMessages({
  ref <- c(TypeII = pr(car::Anova(lm(y ~ f * xc), type = 2, test.statistic = "F"), "f"),
           TypeIII_raw = pr(car::Anova(lm(y ~ fs * xr), type = 3, test.statistic = "F"), "fs"),
           TypeIII_ctr = pr(car::Anova(lm(y ~ fs * xc), type = 3, test.statistic = "F"), "fs"),
           TypeIII_ctr_HC3 = pr(car::Anova(lm(y ~ fs * xc), type = 3, white.adjust = "hc3"), "fs"))
  })
  abs(p[names(ref)] - ref)
}))
cat("car::Anova, largest difference in p:", signif(max(diffs), 3), "\n")

# 100 data sets for validate_python_ancova.py
set.seed(11)
dat <- list()
pv <- list()
for (i in 1:100) {
  s <- one_dataset()
  dat[[i]] <- data.frame(case = i, A = s$A, x = s$xr, y = s$y)
  pv[[i]] <- data.frame(case = i, t(test_all(s$y, s$A, s$xr, s$d$a)))
}
dir.create("check", showWarnings = FALSE)
write.csv(do.call(rbind, dat), "check/datasets.csv", row.names = FALSE)
write.csv(do.call(rbind, pv), "check/r_pvalues.csv", row.names = FALSE)
