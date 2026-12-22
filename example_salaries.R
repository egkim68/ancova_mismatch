# Applied example (Supplementary Material): the eight analyses on one real data set.
# Salaries of 397 faculty members (carData::Salaries); group = sex, covariate = years of service.

library(car)

d <- carData::Salaries
y <- d$salary / 1000              # nine-month salary in $1,000
A <- d$sex
x <- d$yrs.service
xc <- x - mean(x)                 # centered at the sample grand mean

As <- A
contrasts(As) <- contr.sum(2)

p_of <- function(tab, row) tab[row, "Pr(>F)"]
p <- c(
  Oneway      = p_of(anova(lm(y ~ A)), "A"),
  R_default   = p_of(anova(lm(y ~ A * x)), "A"),
  TypeII      = p_of(Anova(lm(y ~ A * xc), type = 2), "A"),
  ANCOVA      = p_of(Anova(lm(y ~ xc + A), type = 2), "A"),
  TypeIII_raw = p_of(Anova(lm(y ~ As * x), type = 3), "As"),
  TypeIII_ctr = p_of(Anova(lm(y ~ As * xc), type = 3), "As"),
  HC3         = p_of(suppressMessages(Anova(lm(y ~ As * xc), type = 3, white.adjust = "hc3")), "As"))
p_int <- p_of(anova(lm(y ~ xc + A), lm(y ~ A * xc)), 2)
p["Drop_int"] <- if (p_int > 0.05) p["ANCOVA"] else p["TypeIII_raw"]

# Group lines, and the covariate value at which each analysis compares them
b <- coef(lm(y ~ 0 + A + A:x))
gap <- function(at) unname((b[1] + b[3] * at) - (b[2] + b[4] * at))   # women minus men
xbar <- tapply(x, A, mean)
Sxx <- tapply(x, A, function(v) sum((v - mean(v))^2))
w <- Sxx / sum(Sxx)
t_point <- unname(w[2] * xbar[1] + w[1] * xbar[2])                     # Type II comparison point

raw_gap <- unname(diff(rev(tapply(y, A, mean))))
add_gap <- -unname(coef(lm(y ~ x + A))["AMale"])
at <- c(NA, NA, t_point, NA, 0, mean(x), mean(x), NA)
est <- c(raw_gap, raw_gap, gap(t_point), add_gap, gap(0), gap(mean(x)), gap(mean(x)), add_gap)

print(data.frame(analysis = names(p), compared_at = round(at, 1), difference = round(est, 1), p = round(p, 3)))
cat("n:", table(A), " interaction p:", round(p_int, 3), "\n")
cat("mean years of service:", round(xbar, 1), " residual SD:", round(tapply(resid(lm(y ~ A * x)), A, sd), 1), "\n")
