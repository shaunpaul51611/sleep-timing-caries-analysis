# FINAL (AUTHORITATIVE) ANALYSIS - all results reported in the manuscript come from this script.
# NHANES 2017-March 2020: weekday-weekend sleep midpoint difference and untreated caries, ages 20-39
# Complete analysis in R with the survey package. Written separately from the Python script (own data cleaning).
# Usage: Rscript nhanes_survey_analysis.R FOLDER   (FOLDER holds P_DEMO, P_SLQ, P_OHXDEN, P_OHQ, P_SMQ, P_DR1TOT, P_OCQ .xpt)
suppressPackageStartupMessages({library(survey); library(foreign)})
if (!exists("DIR")) DIR <- commandArgs(trailingOnly = TRUE)[1]
rd <- function(f) { x <- read.xport(file.path(DIR, paste0(f, ".xpt"))); names(x) <- toupper(names(x)); x }
keep <- function(x, v) x[, c("SEQN", v)]
teeth <- sprintf("%02d", c(2:15, 18:31))                       # 28 teeth, third molars left out
demo <- rd("P_DEMO"); ohx <- rd("P_OHXDEN")
ctc <- sapply(ohx[paste0("OHX", teeth, "CTC")], function(z) trimws(as.character(z)))
tc  <- as.matrix(ohx[paste0("OHX", teeth, "TC")])
o <- data.frame(SEQN = ohx$SEQN, OHDDESTS = ohx$OHDDESTS, dt = rowSums(ctc == "Z", na.rm = TRUE),
                dtj = rowSums(ctc == "Z" | ctc == "J", na.rm = TRUE), nt = rowSums(tc == 2 | tc == 5, na.rm = TRUE),
                ny = rowSums(ctc == "Y", na.rm = TRUE))             # ny: teeth present whose condition could not be assessed
d <- Reduce(function(a, b) merge(a, b, by = "SEQN", all.x = TRUE), list(demo,
  keep(rd("P_SLQ"), c("SLQ300","SLQ310","SLD012","SLQ320","SLQ330","SLD013")), o, keep(rd("P_OHQ"), "OHQ030"),
  keep(rd("P_SMQ"), c("SMQ020","SMQ040")), keep(rd("P_OCQ"), c("OCD150","OCQ670")),
  keep(rd("P_DR1TOT"), c("WTDRD1PP","DR1DRSTZ","DR1TSUGR","DR1TKCAL"))))
in_ <- function(x, v) !is.na(x) & x %in% v
clock <- function(s) { s <- trimws(as.character(s)); ok <- grepl("^([01][0-9]|2[0-3]):[0-5][0-9]$", s)
  h <- rep(NA_real_, length(s)); h[ok] <- as.numeric(substr(s[ok], 1, 2)) + as.numeric(substr(s[ok], 4, 5)) / 60; h }
circ <- function(x) { x <- x %% 24; pmin(x, 24 - x) }           # shorter way round the 24-hour clock
b1 <- clock(d$SLQ300); w1 <- clock(d$SLQ310); b2 <- clock(d$SLQ320); w2 <- clock(d$SLQ330)
ok <- !is.na(d$SLD012) & !is.na(d$SLD013)
d$len1 <- (w1 - b1) %% 24; d$len2 <- (w2 - b2) %% 24
d$sj <- ifelse(ok, circ((b2 + d$len2 / 2) - (b1 + d$len1 / 2)), NA)
d$signed <- ifelse(ok, ((b2 + d$len2 / 2) - (b1 + d$len1 / 2) + 12) %% 24 - 12, NA)   # above 0: later at weekends
d$onset <- circ(b2 - b1); d$wake <- circ(w2 - w1); d$dur <- (5 * d$len1 + 2 * d$len2) / 7
d$cat <- cut(d$sj, c(-Inf, 1, 2, Inf), right = FALSE, labels = c("<1","1-<2",">=2"))
d$ymax <- as.numeric(d$dt > 0 | d$ny > 0)                   # extreme case: every unassessable tooth counted as decayed
d$y <- as.numeric(d$dt > 0); d$yj <- as.numeric(d$dtj > 0)
d$age10 <- d$RIDAGEYR / 10; d$male <- as.numeric(d$RIAGENDR == 1)
d$race <- relevel(factor(d$RIDRETH3), ref = "3")
d$edu <- relevel(factor(c(1,1,2,3,4,NA,NA,NA,NA)[d$DMDEDUC2]), ref = "4")
d$pir <- relevel(factor(ifelse(is.na(d$INDFMPIR), "missing", ifelse(d$INDFMPIR < 1.3, "low", ifelse(d$INDFMPIR < 3.5, "mid", "high")))), ref = "high")
d$smk <- factor(ifelse(in_(d$SMQ020, 2), "never", ifelse(in_(d$SMQ020, 1) & in_(d$SMQ040, 3), "former", ifelse(in_(d$SMQ020, 1) & in_(d$SMQ040, 1:2), "current", NA))), levels = c("never","former","current"))
d$novis <- ifelse(in_(d$OHQ030, 1:2), 0, ifelse(in_(d$OHQ030, 3:7), 1, NA))
d$shift <- ifelse(in_(d$OCQ670, c(7, 9)), NA, as.numeric(in_(d$OCQ670, c(2, 5))))   # refused/don't know = missing
d$emp <- as.numeric(in_(d$OCD150, 1:2))
d$sug <- d$DR1TSUGR / 50; d$kcal <- d$DR1TKCAL / 1000
d$A <- d$RIDSTATR == 2 & in_(d$RIDAGEYR, 20:39) & in_(d$OHDDESTS, 1) & !is.na(d$nt) & d$nt > 0 & !is.na(d$sj) & !is.na(d$edu) & !is.na(d$smk) & !is.na(d$novis)
d$sj[is.na(d$sj)] <- -99                                        # never used: outside the domain
d$Adiet <- d$A & in_(d$DR1DRSTZ, 1) & !is.na(d$WTDRD1PP) & d$WTDRD1PP > 0 & !is.na(d$DR1TSUGR)
mec <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMECPRP, nest = TRUE, data = d[d$RIDSTATR == 2 & d$WTMECPRP > 0, ])
diet <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDRD1PP, nest = TRUE, data = d[!is.na(d$WTDRD1PP) & d$WTDRD1PP > 0, ])
DF <- degf(mec); TC <- qt(.975, DF); A <- subset(mec, A); AD <- subset(diet, Adiet)
C1 <- "age10 + male + race"; C2 <- paste(C1, "+ edu + pir"); C3 <- paste(C2, "+ smk + novis + dur")
out <- list()
one <- function(name, m, term) { b <- coef(m)[term]; s <- SE(m)[match(term, names(coef(m)))]
  data.frame(model = name, term = term, n = length(m$y), b = b, se = s, ratio = exp(b), lo = exp(b - TC*s), hi = exp(b + TC*s), p = 2*pt(-abs(b/s), DF), row.names = NULL) }
fit <- function(rhs, des = A, y = "y", fam = quasipoisson()) svyglm(as.formula(paste(y, "~", rhs)), design = des, family = fam, control = glm.control(epsilon = 1e-12, maxit = 100))
both <- function(name, des = A, cov = C3, ...) rbind(one(name, fit(paste("sj +", cov), des, ...), "sj"),
  { m <- fit(paste("cat +", cov), des, ...); rbind(one(name, m, "cat1-<2"), one(name, m, "cat>=2")) })
res <- rbind(both("pr0", cov = "1"), both("pr1", cov = C1), both("pr2", cov = C2), both("pr3"),
  both("or", fam = quasibinomial()), both("count", y = "dt"), both("root", y = "yj"),
  both("noshift", subset(A, shift == 0)), both("le6", subset(A, sj <= 6)), both("age34", subset(A, RIDAGEYR <= 34)),
  both("pirobs", subset(A, pir != "missing")), both("diet0", AD), both("diet", AD, cov = paste(C3, "+ sug + kcal")),
  one("onset", fit(paste("onset +", C3)), "onset"), one("wake", fit(paste("wake +", C3)), "wake"),
  both("noY", subset(A, ny == 0)), both("noYneg", subset(A, !(ny > 0 & dt == 0))), both("Ymax", y = "ymax"))


# ---- Subgroups, interactions, work schedule (exploratory) -------------------------------------------------
full <- fit(paste("cat +", C3)); fullt <- do.call(rbind, lapply(names(coef(full)), function(k) one("full", full, k)))
sg <- list(men = quote(male == 1), women = quote(male == 0), short = quote(dur < 7), long = quote(dur >= 7), poor = quote(pir == "low"), nonpoor = quote(pir %in% c("mid","high")))
subs <- do.call(rbind, lapply(names(sg), function(k) { s <- eval(bquote(subset(A, .(sg[[k]])))); s$variables <- droplevels(s$variables)
  cc <- "age10 + race + edu + smk + novis + dur"; if (!k %in% c("men","women")) cc <- paste(cc, "+ male"); if (k != "poor") cc <- paste(cc, "+ pir")
  one(k, fit(paste("sj +", cc), s), "sj") }))
Ai <- subset(A, pir != "missing"); Ai$variables <- droplevels(Ai$variables)
As <- subset(A, !is.na(shift))                               # work-schedule analyses: known schedule only
ints <- rbind(one("ia_sex", fit(paste("sj*male +", C3)), "sj:male"), one("ia_dur", fit(paste("sj*I(dur<7) +", C3)), "sj:I(dur < 7)TRUE"),
  one("ia_pir", fit(paste("sj*I(pir=='low') +", C3), Ai), "sj:I(pir == \"low\")TRUE"), one("ia_shift", fit(paste("sj*shift +", C3), As), "sj:shift"),
  one("shift=0", fit(paste("sj*shift +", C3), As), "sj"), one("shift=1", fit(paste("sj*I(1-shift) +", C3), As), "sj"),
  one("adj shift+emp", fit(paste("sj + shift + emp +", C3), As), "sj"), one("ia_shift employed", fit(paste("sj*shift +", C3), subset(As, emp == 1)), "sj:shift"))
# ---- Shape of the association and influence of large differences (exploratory, added after the main results) ----
rcs <- function(x, k) { n <- length(k); p <- function(z) pmax(z, 0)^3
  sapply(1:(n-2), function(j) (p(x-k[j]) - p(x-k[n-1])*(k[n]-k[j])/(k[n]-k[n-1]) + p(x-k[n])*(k[n-1]-k[j])/(k[n]-k[n-1])) / (k[n]-k[1])^2) }
xx <- A$variables$sj; k4 <- as.numeric(quantile(xx, c(.05,.35,.65,.95))); k3 <- as.numeric(quantile(xx, c(.1,.5,.9)))
A <- update(A, q2 = sj^2, s41 = rcs(sj, k4)[,1], s42 = rcs(sj, k4)[,2], s31 = rcs(sj, k3)[,1], lg = log2(1 + sj),
  cap3 = pmin(sj, 3), cap4 = pmin(sj, 4), cap6 = pmin(sj, 6), gt6 = as.numeric(sj > 6), c5 = cut(sj, c(-Inf,1,2,3,4,Inf), right = FALSE), lt1 = pmin(sj, 1))
wald <- function(rhs, t) { r <- regTermTest(fit(paste(rhs, "+", C3)), as.formula(paste("~", t)), df = DF); c(F = r$Ftest, p = r$p) }
nl <- rbind(quadratic = wald("sj + q2", "q2"), spline3 = wald("sj + s31", "s31"), spline4_nonlinear = wald("sj + s41 + s42", "s41 + s42"), spline4_overall = wald("sj + s41 + s42", "sj + s41 + s42"), departure_categories_given_linear = wald("sj + cat", "cat"))
inf <- rbind(one("log2(1+h)", fit(paste("lg +", C3)), "lg"), one("capped at 6", fit(paste("cap6 +", C3)), "cap6"), one("capped at 4", fit(paste("cap4 +", C3)), "cap4"), one("capped at 3", fit(paste("cap3 +", C3)), "cap3"),
  one("<=6", fit(paste("sj +", C3), subset(A, sj <= 6)), "sj"), one("<=5", fit(paste("sj +", C3), subset(A, sj <= 5)), "sj"), one("<=4", fit(paste("sj +", C3), subset(A, sj <= 4)), "sj"), one("<=3", fit(paste("sj +", C3), subset(A, sj <= 3)), "sj"),
  one("slope with >6 h indicator", fit(paste("sj + gt6 +", C3)), "sj"), one("no dental visit adj", fit("sj + age10 + male + race + edu + pir + smk + dur"), "sj"), one("no sleep duration adj", fit("sj + age10 + male + race + edu + pir + smk + novis"), "sj"))
m5 <- fit(paste("c5 +", C3)); five <- do.call(rbind, lapply(grep("^c5", names(coef(m5)), value = TRUE), function(k) one("5 groups", m5, k)))
m3 <- fit(paste("sj +", C3)); X <- model.matrix(m3); w <- weights(A, "sampling"); w <- w / mean(w)
db <- as.numeric((X %*% solve(t(X) %*% (X * w * fitted(m3))))[, "sj"] * w * (A$variables$y - fitted(m3)))  # one-step change in b if removed (sign reversed)
psu <- unique(A$variables[c("SDMVSTRA","SDMVPSU")]); lopo <- sapply(seq_len(nrow(psu)), function(i) { v <- A$variables; k <- !(v$SDMVSTRA == psu[i,1] & v$SDMVPSU == psu[i,2])
  coef(glm(as.formula(paste("y ~ sj +", C3)), family = quasipoisson(), data = cbind(v, ww = w)[k, ], weights = ww))["sj"] })


infl <- rank(-abs(db), ties.method = "first"); A <- update(A, infl = infl)
drop_top <- do.call(rbind, lapply(c(5, 10), function(k) one(paste("drop", k, "most influential"), fit(paste("sj +", C3), eval(bquote(subset(A, infl > .(k))))), "sj")))
# spline and linear curves, relative to a difference of 0 hours
g <- seq(0, 8, .1); ms <- fit(paste("sj + s41 + s42 +", C3)); L <- cbind(g, rcs(g, k4)); L <- sweep(L, 2, c(0, rcs(c(0, 0), k4)[1, ])); ix <- c("sj", "s41", "s42")
est <- L %*% coef(ms)[ix]; se <- sqrt(rowSums((L %*% vcov(ms)[ix, ix]) * L)); bl <- coef(m3)["sj"]; sl <- SE(m3)["sj"]
curves <- data.frame(hours = g, spline = exp(est), spline_lo = exp(est - TC*se), spline_hi = exp(est + TC*se), linear = exp(bl*g), linear_lo = exp((bl - TC*sl)*g), linear_hi = exp((bl + TC*sl)*g))
write.csv(curves, "nhanes_R_curves.csv", row.names = FALSE)
write.csv(rbind(res, fullt[-1, ], subs, ints, inf, five, drop_top), "nhanes_R_results.csv", row.names = FALSE)
write.csv(data.frame(test = rownames(nl), nl), "nhanes_R_shape_tests.csv", row.names = FALSE)

# ---- Descriptive results: participant flow, Table 1, Figure 2, and the check against CDC's published estimate ------
steps <- list("All participants" = rep(TRUE, nrow(d)), "Aged 20-39 years" = in_(d$RIDAGEYR, 20:39), "Examined" = d$RIDSTATR == 2,
  "Complete dentition examination" = in_(d$OHDDESTS, 1), "Natural permanent tooth" = !is.na(d$nt) & d$nt > 0, "Valid sleep times" = d$sj != -99,
  "Analytic sample" = !is.na(d$edu) & !is.na(d$smk) & !is.na(d$novis))
flow <- data.frame(step = names(steps), n = colSums(apply(sapply(steps, identity), 1, cumprod) |> t()), row.names = NULL)
A <- update(A, sexf = factor(male), nov = factor(novis), shf = factor(ifelse(is.na(shift), "unknown", shift), levels = c("0", "1", "unknown")), empf = factor(emp), one = 1,
  half = factor(pmin(floor(sj * 2) / 2, 6), levels = seq(0, 6, .5)))
groups <- c(list(All = A), lapply(split(seq_len(nrow(A)), A$variables$cat), function(i) A[i, ]))
t1 <- do.call(rbind, lapply(c("sexf","race","edu","pir","smk","nov","shf","empf"), function(v) { f <- as.formula(paste("~", v))
  cbind(variable = v, level = levels(A$variables[[v]]), do.call(cbind, lapply(names(groups), function(k) { x <- groups[[k]]
    setNames(data.frame(as.vector(table(x$variables[[v]])), 100 * as.vector(prop.table(svytable(f, x)))), paste(k, c("n", "weighted_pct"))) })),
    untreated_caries_pct = 100 * svyby(~y, f, A, svymean)$y) }))
means <- do.call(rbind, lapply(c("RIDAGEYR","len1","len2","dur","sj"), function(v) do.call(rbind, lapply(names(groups), function(k) {
  m <- svymean(as.formula(paste("~", v)), groups[[k]]); data.frame(variable = v, group = k, mean = coef(m), se = as.numeric(SE(m)), row.names = NULL) }))))
pr1 <- function(label, f, x) { p <- svyciprop(f, x, method = "logit", df = DF); ci <- confint(p)
  data.frame(estimate = label, n = nrow(x), pct = 100 * as.numeric(p), se = 100 * as.numeric(SE(p)), lo = 100 * ci[1], hi = 100 * ci[2], row.names = NULL) }
prev <- rbind(pr1("Untreated caries, all", ~y, A), do.call(rbind, lapply(names(groups)[-1], function(k) pr1(paste("Untreated caries,", k, "h"), ~y, groups[[k]]))),
  do.call(rbind, lapply(names(groups)[-1], function(k) pr1(paste("Share of adults,", k, "h"), as.formula(paste0("~I(cat=='", k, "')")), A))),
  pr1("CDC check: dentate adults aged 20-34", ~y, subset(mec, in_(RIDAGEYR, 20:34) & in_(OHDDESTS, 1) & !is.na(nt) & nt > 0)))
hist <- data.frame(start_hour = seq(0, 6, .5), n = as.vector(table(A$variables$half)), weighted_pct = 100 * as.vector(prop.table(svytable(~half, A))))
write.csv(flow, "nhanes_R_flow.csv", row.names = FALSE); write.csv(t1, "nhanes_R_table1.csv", row.names = FALSE)
write.csv(means, "nhanes_R_table1_means.csv", row.names = FALSE); write.csv(prev, "nhanes_R_prevalence.csv", row.names = FALSE)
write.csv(hist, "nhanes_R_histogram.csv", row.names = FALSE)
cat("Sum of weights, analytic sample:", sum(weights(A)), "| all examined aged 20-39:", sum(d$WTMECPRP[in_(d$RIDAGEYR, 20:39) & d$RIDSTATR == 2]), "\n")
o1 <- A$variables[order(A$variables$sj), ]; cat("Weighted median difference:", o1$sj[which(cumsum(o1$WTMECPRP) >= sum(o1$WTMECPRP) / 2)[1]], "| maximum:", max(o1$sj), "\n")
cat("Later at weekends, %:", 100 * coef(svymean(~I(signed > 0), A))[2], "| earlier, %:", 100 * coef(svymean(~I(signed < 0), A))[2], "| difference of 3 h or more, %:", 100 * coef(svymean(~I(sj >= 3), A))[2], "\n")
cat("Above 6 h: n =", sum(A$variables$gt6), "| evening, night or variable:", sum(A$variables$gt6 * A$variables$shift, na.rm = TRUE), "| weighted %:", 100 * coef(svymean(~gt6, A)), "| share of total influence:", sum(abs(db)[A$variables$gt6 == 1]) / sum(abs(db)), "\n")
cat("Joint test of the two categories, p:", sapply(c("1", C1, C2, C3), function(k) regTermTest(fit(paste("cat +", k)), ~cat, df = DF)$p), "\n")
cat("Any unassessable tooth: n =", sum(A$variables$ny > 0), "| with no untreated caries recorded:", sum(A$variables$ny > 0 & A$variables$dt == 0), "| refused or unknown work schedule:", sum(is.na(A$variables$shift)), "\n")
cat("Joint test of the two categories after removing people with unassessable teeth, p:", regTermTest(fit(paste("cat +", C3), subset(A, ny == 0)), ~cat, df = DF)$p, "\n")
cat("Primary model with the package's default degrees of freedom:", m3$df.residual, "| CI:", exp(confint(m3)["sj", ]), "| p:", summary(m3)$coefficients["sj", 4], "\n")
cat("survey", as.character(packageVersion("survey")), "| design df", DF, "| n", nrow(A), "| cases", sum(A$variables$y), "\n"); print(cbind(res[1:3], round(res[6:9], 4)), row.names = FALSE)
