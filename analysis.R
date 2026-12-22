# Results reported in the paper (Tables 3-5 and the numbers in the text), from the saved CSV files.

M <- c("Oneway", "R_default", "TypeII", "ANCOVA", "TypeIII_raw", "TypeIII_ctr", "TypeIII_ctr_HC3", "Drop_int")
w <- c(`2` = .40, `3` = .35, `4` = .25)   # level shares of the confirmatory run, used to weight the extension

harm <- function(d, m, cut = .10) 100 * mean(d[[paste0("rej_", m)]] > cut)
wharm <- function(d, m) sum(sapply(names(w), function(a) harm(d[d$a == as.integer(a), ], m)) * w)
wflip <- function(d) sum(sapply(names(w), function(a) 100 * mean(d$flip_any[d$a == as.integer(a)])) * w)

full <- read.csv("output/ancova_full/ancova_results.csv")
ext <- read.csv("output/ancova_ext/ancova_results.csv")
sc <- read.csv("output/ancova_scaling/scaling_results.csv")

fn <- subset(full, a_effect == 0)
en <- subset(ext, a_effect == 0)
e24 <- subset(en, a <= 4)
fv <- subset(fn, design_id %% 4 == 0)   # validation subsets
ev <- subset(e24, design_id %% 4 == 0)

# Table 3
t3 <- data.frame(
  confirmatory = c(sapply(M, harm, d = fn), 100 * mean(fn$flip_any)),
  extension = c(sapply(M, wharm, d = e24), wflip(e24)),
  ext_validation = c(sapply(M, wharm, d = ev), wflip(ev)),
  row.names = c(M, "disagreement"))
print(round(t3, 1))
cat("n:", nrow(fn), nrow(e24), nrow(ev), "\n")
cat("threshold .075 / .15:\n")
print(round(sapply(c(.075, .15), function(k) sapply(M, harm, d = fn, cut = k)), 1))

# Table 4: H1-H7 against the prespecified criteria
check <- function(d, sh, fl) {
  r <- function(x) round(x, 1)   # leads are taken from the rounded shares, as in the table
  s <- r(sapply(M, sh, d = d))
  imb <- subset(d, slope_range == 0 & cov_imbalance > 0)
  far <- subset(d, slope_range > 0 & d0 >= 2)
  eqv <- subset(d, sd_ratio == 1)
  uneq <- subset(d, sd_ratio > 1)
  v <- list(
    H1 = c(s["R_default"], s["R_default"] - max(s[M != "R_default"])),
    H2 = sapply(c("Oneway", "R_default", "TypeII", "ANCOVA"), sh, d = imb),
    H3 = c(r(sh(far, "TypeIII_raw")), r(sh(far, "TypeIII_raw")) - r(sh(far, "TypeIII_ctr"))),
    H4 = c(sh(eqv, "TypeIII_ctr"), sh(uneq, "TypeIII_ctr")),
    H5 = c(s["TypeIII_ctr_HC3"], min(s[M != "TypeIII_ctr_HC3"])),
    H6 = fl(d),
    H7 = s["Drop_int"])
  ok <- c(H1 = v$H1[1] >= 50 && v$H1[2] >= 10,
          H2 = all(v$H2[1:2] >= 50) && all(v$H2[3:4] <= 20),
          H3 = v$H3[1] >= 60 && v$H3[2] >= 30,
          H4 = v$H4[1] <= 5 && v$H4[2] >= 15,
          H5 = v$H5[1] <= 10 && v$H5[1] < v$H5[2],
          H6 = v$H6 >= 25, H7 = v$H7 >= 30)
  list(values = lapply(v, function(x) round(unname(x), 1)), supported = ok)
}
flip <- function(d) 100 * mean(d$flip_any)
for (s in list(list(fn, harm, flip), list(fv, harm, flip), list(e24, wharm, wflip), list(ev, wharm, wflip)))
  str(do.call(check, s))

# Table 5: scaling experiment, mean error by multiplier
agg <- aggregate(sc[paste0("rej_", M)], sc[c("set", "factor")], mean)
agg[-(1:2)] <- round(agg[-(1:2)] + 1e-10, 3)   # round half up
print(agg)

# Section 3.1 text: design conditions (Figure 2)
cond <- list(imbalance = with(fn, slope_range == 0 & cov_imbalance > 0),
             far = with(fn, slope_range > 0 & d0 >= 2),
             equal_var = fn$sd_ratio == 1, unequal_var = fn$sd_ratio > 1)
print(round(sapply(cond, function(k) sapply(M, harm, d = fn[k, ])), 1))
cat("interaction rejected (far designs):", round(mean(fn$rej_interaction[cond$far]), 3), "\n")

# Section 3.3 text: extension by number of levels, and HC3 by smallest group
print(round(t(sapply(2:5, function(a) sapply(M, harm, d = en[en$a == a, ]))), 1))
bins <- function(d) cut(d$min_group, c(0, 3, 5, 9, Inf), labels = c("3", "4-5", "6-9", "10+"))
for (d in list(fn, en))
  print(sapply(split(d, bins(d)), function(g) c(n = nrow(g), ctr = harm(g, "TypeIII_ctr"), hc3 = harm(g, "TypeIII_ctr_HC3"))))
small <- subset(fn, min_group <= 5 & sd_ratio > 1)
cat("smallest group 3-5, unequal variances:", nrow(small), "designs, lowest share",
    round(min(sapply(M, harm, d = small)), 1), "\n")
