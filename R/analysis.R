# BME 335 Final Project, Group 5
# Cervical cancer screening: test accuracy, skipped history questions, STD history
# Run from the project folder:  Rscript R/analysis.R  [path/to/data.csv]
# Outputs: out/results.txt (all numbers on the poster), fig/*.png (poster figures)

suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
data_path <- if (length(args) >= 1) args[1] else "data/risk_factors_cervical_cancer.csv"
dir.create("out", showWarnings = FALSE); dir.create("fig", showWarnings = FALSE)
sink("out/results.txt", split = TRUE)

cat("BME 335 Group 5 results\nData file:", data_path, "\n\n")

# ---------------------------------------------------------------- 1. Cleaning
# The raw file codes unanswered items as "?". Read them as NA.
d <- read.csv(data_path, na.strings = "?", check.names = FALSE)
cat("== Cleaning ==\nRecords:", nrow(d), " Columns:", ncol(d), "\n")
key <- c("Age", "Number of sexual partners", "Hormonal Contraceptives", "STDs",
         "Hinselmann", "Schiller", "Citology", "Biopsy")
cat("Missing values in key variables:\n"); print(colSums(is.na(d[key])))
cat("Age range:", range(d$Age), "  Partners range:",
    range(d$`Number of sexual partners`, na.rm = TRUE), "\n")
cat("Rows with age < 13 or > 90:", sum(d$Age < 13 | d$Age > 90), "\n")
cat("Decision: no records removed. Missing answers stay NA (never recoded as 'no');",
    "each analysis uses complete cases for its own variables.\n\n")

d$cyt <- d$Citology; d$sch <- d$Schiller; d$hin <- d$Hinselmann; d$bx <- d$Biopsy
cat("Biopsy positive:", sum(d$bx), "of", nrow(d),
    sprintf("(%.1f%%)\n\n", 100 * mean(d$bx)))

# helpers
cp_ci <- function(x, n) binom.test(x, n)$conf.int            # exact Clopper-Pearson
wilson <- function(x, n, z = qnorm(.975)) {
  p <- x / n; den <- 1 + z^2 / n
  c((p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / den,
    (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / den)
}
# Newcombe (1998) method 10: CI for a difference of paired proportions
newcombe_paired <- function(a, b, c, dd) {
  n <- a + b + c + dd
  p1 <- (a + b) / n; p2 <- (a + c) / n
  w1 <- wilson(a + b, n); w2 <- wilson(a + c, n)
  den <- sqrt((a + b) * (c + dd) * (a + c) * (b + dd))
  phi <- if (den == 0) 0 else (a * dd - b * c) / den
  delta <- p1 - p2
  lo <- delta - sqrt((p1 - w1[1])^2 - 2 * phi * (p1 - w1[1]) * (w2[2] - p2) + (w2[2] - p2)^2)
  hi <- delta + sqrt((p2 - w2[1])^2 - 2 * phi * (p2 - w2[1]) * (w1[2] - p1) + (w1[2] - p1)^2)
  c(delta, lo, hi)
}

# ---------------------------------------------------------------- 2. RQ1
cat("== RQ1: Screening tests vs biopsy (paired) ==\n")
pos <- d[d$bx == 1, ]; neg <- d[d$bx == 0, ]
acc <- do.call(rbind, lapply(c(Hinselmann = "hin", Schiller = "sch", Cytology = "cyt"), function(v) {
  se_x <- sum(pos[[v]]); sp_x <- sum(neg[[v]] == 0)
  data.frame(sens = se_x / nrow(pos), sens_lo = cp_ci(se_x, nrow(pos))[1], sens_hi = cp_ci(se_x, nrow(pos))[2],
             sens_x = se_x, n_pos = nrow(pos),
             spec = sp_x / nrow(neg), spec_lo = cp_ci(sp_x, nrow(neg))[1], spec_hi = cp_ci(sp_x, nrow(neg))[2],
             spec_x = sp_x, n_neg = nrow(neg))
}))
acc$test <- rownames(acc); print(acc, digits = 3)

tab <- table(Cytology = factor(pos$cyt, 1:0, c("+", "-")), Schiller = factor(pos$sch, 1:0, c("+", "-")))
cat("\nBiopsy-positive records (n =", nrow(pos), "): cytology x Schiller\n"); print(tab)
a <- tab["+", "+"]; b <- tab["+", "-"]; c_ <- tab["-", "+"]; dd <- tab["-", "-"]
cat("Cytology+ only (b):", b, "  Schiller+ only (c):", c_, "\n")
nd <- newcombe_paired(a, b, c_, dd)
cat(sprintf("Sensitivity difference (cytology - Schiller): %.3f, 95%% CI %.3f to %.3f (Newcombe paired)\n", nd[1], nd[2], nd[3]))
mc_exact <- binom.test(b, b + c_, 0.5)
cat(sprintf("Exact McNemar test: %d vs %d discordant pairs, p = %.2e\n", b, c_, mc_exact$p.value))
mc_chi <- mcnemar.test(tab)
cat(sprintf("(Chi-square McNemar with continuity correction: X2 = %.2f, p = %.2e)\n\n", mc_chi$statistic, mc_chi$p.value))

# ---------------------------------------------------------------- 3. RQ2
cat("== RQ2: Skipped history questions vs biopsy ==\n")
m_hc <- is.na(d$`Hormonal Contraceptives`); m_std <- is.na(d$STDs)
cat("Skipped contraceptive item:", sum(m_hc), " Skipped STD item:", sum(m_std),
    " Both:", sum(m_hc & m_std), " Either:", sum(m_hc | m_std), "\n")
d$skipped <- factor(ifelse(m_hc | m_std, "Skipped either", "Answered both"),
                    levels = c("Answered both", "Skipped either"))   # reference = Answered both
g <- aggregate(bx ~ skipped, d, function(x) c(pos = sum(x), n = length(x)))
g <- data.frame(group = g$skipped, pos = g$bx[, "pos"], n = g$bx[, "n"])
g$pct <- g$pos / g$n
g <- cbind(g, t(mapply(cp_ci, g$pos, g$n))); names(g)[5:6] <- c("lo", "hi"); print(g, digits = 3)
ft <- fisher.test(table(d$skipped, d$bx)[, c("1", "0")][c("Skipped either", "Answered both"), ])
cat(sprintf("Odds ratio (skipped vs answered both, reference = answered both): %.2f, 95%% CI %.2f to %.2f, Fisher exact p = %.3f\n",
            ft$estimate, ft$conf.int[1], ft$conf.int[2], ft$p.value))
rd <- g$pct[2] - g$pct[1]
cat(sprintf("Difference in %% positive (skipped - answered): %.1f percentage points\n", 100 * rd))
wt <- wilcox.test(Age ~ skipped, d, exact = FALSE)
cat("Median age: answered", median(d$Age[d$skipped == "Answered both"]),
    " skipped", median(d$Age[d$skipped == "Skipped either"]),
    sprintf("; Wilcoxon rank-sum W = %.0f, p = %.1e\n\n", wt$statistic, wt$p.value))

# ---------------------------------------------------------------- 4. RQ3
cat("== RQ3: Adjusted logistic regression ==\n")
x <- d[complete.cases(d[c("STDs", "Age", "Number of sexual partners", "bx")]),
       c("STDs", "Age", "Number of sexual partners", "bx")]
names(x) <- c("std", "age", "partners", "bx")
cat("Complete records:", nrow(x), " Biopsy-positive:", sum(x$bx),
    " Events per predictor:", round(sum(x$bx) / 3, 1), "\n")
cat("STD history yes:", sum(x$std), " Biopsy+ among STD yes:", sum(x$bx[x$std == 1]),
    " among STD no:", sum(x$bx[x$std == 0]), "\n")
fit <- glm(bx ~ std + age + partners, family = binomial, data = x)
print(summary(fit)$coefficients, digits = 3)
ci <- suppressMessages(confint(fit))   # profile-likelihood CIs
or <- data.frame(term = c("STD history (yes vs no)", "Age (per 1 year)", "Partners (per 1 partner)"),
                 or = exp(coef(fit))[-1], lo = exp(ci[-1, 1]), hi = exp(ci[-1, 2]),
                 p = summary(fit)$coefficients[-1, 4])
cat("\nAdjusted odds ratios (profile 95% CI):\n"); print(or, digits = 3, row.names = FALSE)
cat(sprintf("Age per 10 years: OR %.2f (%.2f to %.2f)\n", exp(10 * coef(fit)["age"]),
            exp(10 * ci["age", 1]), exp(10 * ci["age", 2])))

# Linearity check 1: likelihood-ratio test of linear vs natural-spline term (3 df)
lin_age <- anova(fit, glm(bx ~ std + splines::ns(age, 3) + partners, binomial, x), test = "LRT")
lin_par <- anova(fit, glm(bx ~ std + age + splines::ns(partners, 3), binomial, x), test = "LRT")
cat(sprintf("\nLinearity (spline vs linear, LRT): age p = %.3f; partners p = %.3f\n",
            lin_age$`Pr(>Chi)`[2], lin_par$`Pr(>Chi)`[2]))
# Linearity check 2: empirical log-odds by group
emp <- function(v, br, lab) {
  grp <- cut(x[[v]], br, right = TRUE, include.lowest = TRUE)
  r <- aggregate(x$bx, list(grp = grp), function(z) c(pos = sum(z), n = length(z), mid = NA))
  out <- data.frame(var = lab, grp = r$grp, pos = r$x[, "pos"], n = r$x[, "n"])
  out$mid <- tapply(x[[v]], grp, median)[as.character(out$grp)]
  out$logit <- log((out$pos + 0.5) / (out$n - out$pos + 0.5))   # +0.5 avoids log(0)
  out$se <- sqrt(1 / (out$pos + 0.5) + 1 / (out$n - out$pos + 0.5))
  out
}
e_age <- emp("age", quantile(x$age, seq(0, 1, .2)), "Age (years)")
e_par <- emp("partners", c(0, 1, 2, 3, 4, 28), "Partners (5 = 5+)")
cat("Empirical log-odds by age quintile:\n"); print(e_age[, c("grp", "pos", "n", "logit")], digits = 3, row.names = FALSE)
cat("Empirical log-odds by partner count (5 = 5 or more):\n"); print(e_par[, c("grp", "pos", "n", "logit")], digits = 3, row.names = FALSE)
# Other checks
X <- model.matrix(fit)[, -1]
vif <- sapply(seq_len(ncol(X)), function(j) 1 / (1 - summary(lm(X[, j] ~ X[, -j]))$r.squared))
names(vif) <- colnames(X); cat("VIF:", round(vif, 2), "\n")
cd <- cooks.distance(fit); cat(sprintf("Max Cook's distance: %.3f (record with %d partners)\n", max(cd), x$partners[which.max(cd)]))
fit_trim <- glm(bx ~ std + age + partners, binomial, x[x$partners <= 10, ])
cat(sprintf("Sensitivity check, partners <= 10 (n = %d): STD OR %.2f\n\n",
            sum(x$partners <= 10), exp(coef(fit_trim)["std"])))
sink()

# ---------------------------------------------------------------- 5. Figures
# The poster used Carlito. It is not installed everywhere (notably on Windows and bare CI
# images), so fall back to the device default rather than failing or silently substituting.
PLOT_FONT <- {
  installed <- tryCatch(as.character(systemfonts::system_fonts()$family),
                        error = function(e) character(0))
  if (length(installed) == 0) {
    installed <- tryCatch(names(grDevices::postscriptFonts()), error = function(e) character(0))
  }
  pick <- ""
  for (candidate in c("Carlito", "Calibri", "DejaVu Sans", "Arial", "Helvetica")) {
    if (candidate %in% installed) { pick <- candidate; break }
  }
  if (!identical(pick, "Carlito")) {
    message("Carlito not found; drawing figures with: ",
            if (nzchar(pick)) pick else "the device default font")
  }
  pick
}
# Sized for a 36 x 24 in poster; text >= 24 pt when printed at this size
NAVY <- "#203D5B"; ORANGE <- "#D9541B"; GREY <- "#5A6068"
theme_poster <- theme_minimal(base_size = 24, base_family = PLOT_FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        axis.title = element_text(face = "bold"), axis.text = element_text(colour = "#1C2B39", size = 22),
        strip.text = element_text(face = "bold", size = 26, hjust = 0),
        legend.position = "none", plot.margin = margin(10, 20, 10, 10))

# Fig 1: sensitivity (n = 55 biopsy+) and specificity (n = 803 biopsy-), horizontal dot plot
W <- 8.2; H <- 5.3   # placement size on the 36 x 24 in poster
f1 <- rbind(data.frame(test = acc$test, measure = sprintf("Sensitivity\nbiopsy+ (n = %d)", nrow(pos)),
                       est = acc$sens, lo = acc$sens_lo, hi = acc$sens_hi, lab = sprintf("%.0f%% (%d/%d)", 100*acc$sens, acc$sens_x, acc$n_pos)),
            data.frame(test = acc$test, measure = sprintf("Specificity\nbiopsy\u2212 (n = %d)", nrow(neg)),
                       est = acc$spec, lo = acc$spec_lo, hi = acc$spec_hi, lab = sprintf("%.0f%%", 100*acc$spec)))
f1$test <- factor(f1$test, rev(c("Hinselmann", "Schiller", "Cytology")))
p1 <- ggplot(f1, aes(100 * est, test, colour = test)) +
  geom_errorbarh(aes(xmin = 100 * lo, xmax = 100 * hi), height = .25, linewidth = 1.2) +
  geom_point(size = 5) +
  geom_text(aes(x = ifelse(est > .7, 100, 100 * est), hjust = ifelse(est > .7, 1, .5), label = lab),
            nudge_y = .38, size = 7.2, family = PLOT_FONT, fontface = "bold") +
  facet_wrap(~measure) + scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  scale_colour_manual(values = c(Hinselmann = GREY, Schiller = NAVY, Cytology = ORANGE)) +
  labs(y = NULL, x = "Percent of records (95% exact CI)") + theme_poster +
  theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "#E1E4E7"),
        panel.spacing = unit(1.2, "lines"))
ggsave("fig/fig1_accuracy.png", p1, width = W, height = H, dpi = 300, bg = "white")

# Fig 2: % biopsy-positive by response group
p2 <- ggplot(g, aes(group, 100 * pct, fill = group)) +
  geom_col(width = .55) +
  geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi), width = .15, linewidth = 1.2) +
  geom_text(aes(y = 100 * hi + 0.9, label = sprintf("%d/%d (%.1f%%)", pos, n, 100 * pct)),
            size = 8, family = PLOT_FONT, fontface = "bold") +
  scale_fill_manual(values = c(NAVY, ORANGE)) +
  scale_x_discrete(labels = c(sprintf("Answered both (n = %d)\n[reference]", g$n[1]), sprintf("Skipped either (n = %d)", g$n[2]))) +
  scale_y_continuous(limits = c(0, 11), breaks = seq(0, 10, 2), expand = c(0, 0)) +
  labs(x = "Contraceptive and STD history questions", y = "Biopsy-positive (%, 95% CI)") + theme_poster
ggsave("fig/fig2_skipped.png", p2, width = W, height = H, dpi = 300, bg = "white")

# Fig 3: adjusted odds ratios
or$lab <- sprintf("%s\nOR %.2f (%.2f to %.2f)", or$term, or$or, or$lo, or$hi)
or$lab <- factor(or$lab, rev(or$lab))
p3 <- ggplot(or, aes(or, lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 1) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = .2, linewidth = 1.3, colour = NAVY) +
  geom_point(size = 5.5, colour = NAVY) +
  annotate("text", x = 1.06, y = 3.6, label = "OR = 1: no association", hjust = 0, size = 6.5, family = PLOT_FONT) +
  scale_x_log10(breaks = c(.5, 1, 2, 4), limits = c(.45, 6)) +
  scale_y_discrete(expand = expansion(add = c(.5, .8))) +
  labs(x = "Adjusted odds ratio (log scale), n = 739", y = NULL) + theme_poster +
  theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "#E1E4E7"))
ggsave("fig/fig3_logistic.png", p3, width = W, height = H, dpi = 300, bg = "white")

# Fig S1 (report): linearity check, empirical log-odds vs predictor
emp_all <- rbind(e_age, e_par)
p3b <- ggplot(emp_all, aes(mid, logit)) +
  geom_errorbar(aes(ymin = logit - 1.96 * se, ymax = logit + 1.96 * se), width = 0, linewidth = 1, colour = GREY) +
  geom_point(size = 4.5, colour = NAVY) + geom_line(colour = NAVY, linewidth = 1) +
  facet_wrap(~var, scales = "free_x") +
  labs(x = "Group median", y = "Log-odds of positive biopsy") + theme_poster + theme(strip.text = element_text(size = 24), axis.title.y = element_text(size = 22))
ggsave("fig/figS1_linearity.png", p3b, width = 7.2, height = 4.2, dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), "out/sessionInfo.txt")
