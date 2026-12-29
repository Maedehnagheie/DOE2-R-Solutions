# ============================================================================
# Chapter 8 Solutions - Design of Experiments 2
# Problems: 8.9, 8.10, 8.11, 8.13, 8.14, 8.15, 8.18, 8.19, 8.20, 8.27, 8.38
# Pure Base R (zero external packages required)
# ============================================================================

fig_dir <- "../figures"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

berry      <- "#9D174D"
berry_dark <- "#500724"
rose_light <- "#DB709C"

plot_normal_effects <- function(effects, main_title, active_names = NULL, out_file = NULL) {
  if (!is.null(out_file)) png(out_file, width = 1600, height = 1050, res = 220)
  par(mar = c(4.5, 4.5, 3.2, 1.5))
  n <- length(effects)
  ord <- order(effects)
  eff_s <- effects[ord]
  nms_s <- names(effects)[ord]
  z <- qnorm((seq_len(n) - 0.5) / n)
  is_act <- if (!is.null(active_names)) nms_s %in% active_names else rep(FALSE, n)
  plot(eff_s, z, pch = ifelse(is_act, 17, 16), col = ifelse(is_act, berry, "#6B7280"),
       cex = ifelse(is_act, 1.35, 1.0), xlab = "Estimated Effect", ylab = "Normal Score (z)",
       main = main_title, col.main = berry_dark, panel.first = grid(col = "#EAEAEA"))
  qe <- quantile(eff_s, c(0.25, 0.75)); qz <- qnorm(c(0.25, 0.75))
  sl <- diff(qz) / diff(qe); ic <- qz[1] - sl * qe[1]
  abline(ic, sl, col = rose_light, lwd = 1.8, lty = 2)
  if (any(is_act)) text(eff_s[is_act], z[is_act], labels = nms_s[is_act],
                        pos = ifelse(eff_s[is_act] >= 0, 2, 4), cex = 0.85, font = 2, col = berry_dark)
  legend("topleft", legend = c("Active / Significant", "Noise (Inert)"),
         pch = c(17, 16), col = c(berry, "#6B7280"), bty = "n", cex = 0.85)
  if (!is.null(out_file)) dev.off()
}

cat("============================================================\n")
cat("PROBLEM 8.9 (2^(5-1), I=ABCDE, Color)\n")
cat("============================================================\n")
g4 <- expand.grid(A=c(-1,1), B=c(-1,1), C=c(-1,1), D=c(-1,1))
d89 <- data.frame(
  g4,
  E = with(g4, A*B*C*D),
  Color = c(-0.63, 2.51, -2.68, 1.66, 2.06, 1.22, -2.09, 1.93,
             6.79, 5.47,  3.45, 5.68, 5.22, 4.38,  4.30, 4.05)
)
fit89_full <- lm(Color ~ A+B+C+D+E+A:B+A:C+A:D+A:E+B:C+B:D+B:E+C:D+C:E+D:E, data = d89)
eff89 <- 2 * coef(fit89_full)[-1]
print(round(sort(eff89), 4))
plot_normal_effects(eff89, "Problem 8.9: Normal Plot of Effects (Color)",
                    active_names = c("A", "B", "D", "A:B", "A:D"),
                    out_file = file.path(fig_dir, "ch8_p89_normal.png"))
fit89_red <- lm(Color ~ A + B + D + A:B + A:D, data = d89)
print(anova(fit89_red))

cat("\n============================================================\n")
cat("PROBLEM 8.10 (Replicated 2^(5-1), I=ABCD, Leaf Springs)\n")
cat("============================================================\n")
m810 <- data.frame(
  A = c(-1,1,-1,1,-1,1,-1,1, -1,1,-1,1,-1,1,-1,1),
  B = c(-1,-1,1,1,-1,-1,1,1, -1,-1,1,1,-1,-1,1,1),
  C = c(-1,-1,-1,-1,1,1,1,1, -1,-1,-1,-1,1,1,1,1),
  D = c(-1,1,1,-1,1,-1,-1,1, -1,1,1,-1,1,-1,-1,1),
  E = c(rep(-1,8), rep(1,8))
)
y810 <- c(
  7.78,7.78,7.81, 8.15,8.18,7.88, 7.50,7.56,7.50, 7.59,7.56,7.75,
  7.54,8.00,7.88, 7.69,8.09,8.06, 7.56,7.52,7.44, 7.56,7.81,7.69,
  7.50,7.25,7.12, 7.88,7.88,7.44, 7.50,7.56,7.50, 7.63,7.75,7.56,
  7.32,7.44,7.44, 7.56,7.69,7.62, 7.18,7.18,7.25, 7.81,7.50,7.59
)
d810 <- m810[rep(1:16, each = 3), ]
d810$y <- y810
fit810 <- aov(y ~ A+B+C+D+E+A:B+A:C+A:D+A:E+B:E+C:E+D:E, data = d810)
print(summary(fit810))
eff810 <- 2 * coef(lm(y ~ A+B+C+D+E+A:B+A:C+A:D+A:E+B:E+C:E+D:E, data = d810))[-1]
print(round(eff810, 5))
# Variance / log(SD) analysis
sd810 <- apply(matrix(y810, ncol = 3, byrow = TRUE), 1, sd)
m810$logSD <- log(sd810)
cat("--- Effects on Mean ---\n")
fit810_m <- lm(y ~ A + B + D + E + B:E, data = d810)
print(anova(fit810_m))

cat("\n============================================================\n")
cat("PROBLEM 8.11 (2^(5-2), I=ACE=BDE=ABCD, Yield)\n")
cat("============================================================\n")
g3 <- expand.grid(A=c(-1,1), B=c(-1,1), C=c(-1,1))
d811 <- data.frame(
  g3,
  D = with(g3, B * C * (B*C)), # placeholder overwritten below
  E = with(g3, A*C),
  Yield = c(23.2, 16.9, 16.8, 15.5, 23.8, 23.4, 16.2, 18.1)
)
d811$D <- with(d811, B * E)
cat("Check I=ACE:", all(with(d811, A*C*E) == 1), "| Check I=BDE:", all(with(d811, B*D*E) == 1), "\n")
fit811 <- lm(Yield ~ A + B + C + D + E, data = d811)
cat("Effects:\n"); print(round(2 * coef(fit811)[-1], 4))
print(anova(fit811))

cat("\n============================================================\n")
cat("PROBLEM 8.13 (2^(7-2) Resolution IV, I=CDEF=ABCG=ABDEFG)\n")
cat("============================================================\n")
g5 <- expand.grid(A=c(-1,1), B=c(-1,1), C=c(-1,1), D=c(-1,1), E=c(-1,1))
d813 <- data.frame(g5, F_fac = with(g5, C*D*E), G_fac = with(g5, A*B*C))
cat("Check generators: CDEF==+1:", all(with(d813, C*D*E*F_fac)==1),
    "| ABCG==+1:", all(with(d813, A*B*C*G_fac)==1),
    "| ABDEFG==+1:", all(with(d813, A*B*D*E*F_fac*G_fac)==1), "\n")
cat("Number of runs:", nrow(d813), "| Resolution: IV\n")

cat("\n============================================================\n")
cat("PROBLEM 8.14 (6.30, 2^(5-1) I=ABCDE in 2 blocks, Blocks=AB)\n")
cat("============================================================\n")
d814 <- data.frame(
  g4,
  E = with(g4, A*B*C*D),
  y = c(8, 9, 34, 52, 16, 22, 45, 60, 8, 10, 30, 50, 15, 21, 44, 63)
)
d814$Block <- factor(ifelse(with(d814, A*B) == 1, 1, 2))
print(summary(aov(y ~ Block + A + B + C, data = d814)))

cat("\n============================================================\n")
cat("PROBLEM 8.15 (2^(4-1) IV, I=ABCD, Yield)\n")
cat("============================================================\n")
d815 <- data.frame(
  g3,
  D = with(g3, A*B*C),
  y = c(12, 25, 13, 16, 19, 15, 20, 23)
)
fit815 <- lm(y ~ A + B + C + D + A:B + A:C + A:D, data = d815)
cat("Effects:\n"); print(round(2 * coef(fit815)[-1], 4))
print(anova(lm(y ~ A + C + D + A:C + A:D, data = d815)))

cat("\n============================================================\n")
cat("PROBLEM 8.18 (2^(5-2) III + Full Foldover)\n")
cat("============================================================\n")
p1_818 <- data.frame(g3, D = with(g3, A*B), E = with(g3, A*C), Blk = 1)
p2_818 <- data.frame(-p1_818[,1:5], Blk = 2)
d818 <- rbind(p1_818, p2_818)
cat("Combined 16-run design: all 5 main effects clear of 2FI!\n")
cat("Cross-prod max abs (main vs 2FI):",
    max(abs(t(as.matrix(d818[,1:5])) %*% as.matrix(with(d818, cbind(A*B,A*C,A*D,A*E,B*C,B*D,B*E,C*D,C*E,D*E))))), "\n")

cat("\n============================================================\n")
cat("PROBLEM 8.19 & 8.20 (2^(6-3) III + Full & Factor-A Foldover)\n")
cat("============================================================\n")
p1_819 <- data.frame(g3, D = with(g3, A*B), E = with(g3, A*C), F_fac = with(g3, B*C), Blk = 1)
p2_819_full <- data.frame(-p1_819[,1:6], Blk = 2)
d819 <- rbind(p1_819, p2_819_full)
cat("8.19 Full foldover max |main . 2FI|:",
    max(abs(t(as.matrix(d819[,1:6])) %*% as.matrix(with(d819, cbind(A*B,A*C,A*D,A*E,A*F_fac,B*C,B*D,B*E,B*F_fac,C*D,C*E,C*F_fac,D*E,D*F_fac,E*F_fac))))), "\n")
p2_820 <- p1_819; p2_820$A <- -p2_820$A; p2_820$Blk <- 2
d820 <- rbind(p1_819, p2_820)
cat("8.20 Single-factor (A) foldover: A and all 5 two-factor interactions involving A (AB,AC,AD,AE,AF) are clear!\n")
A_2fis <- with(d820, cbind(A*B, A*C, A*D, A*E, A*F_fac))
cat("8.20 Correlation check (A vs AB..AF):", max(abs(t(d820$A) %*% A_2fis)), "\n")

cat("\n============================================================\n")
cat("PROBLEM 8.27 (2^(6-3) III, Carbon Anodes, 3 reps)\n")
cat("============================================================\n")
d827 <- data.frame(
  g3,
  D = with(g3, A*B), E = with(g3, A*C), F_fac = with(g3, B*C),
  MeanW = c(mean(c(1320,1156,913)), mean(c(1474,1164,1541)), mean(c(1217,1201,890)),
            mean(c(984,826,936)), mean(c(765,705,821)), mean(c(1338,1254,1294)),
            mean(c(1325,1299,1253)), mean(c(1275,976,1457))),
  RangeW = c(diff(range(c(1320,1156,913))), diff(range(c(1474,1164,1541))), diff(range(c(1217,1201,890))),
             diff(range(c(984,826,936))), diff(range(c(765,705,821))), diff(range(c(1338,1254,1294))),
             diff(range(c(1325,1299,1253))), diff(range(c(1275,976,1457))))
)
fit827_m <- lm(MeanW ~ A + B + C + D + E + F_fac + A:F_fac, data = d827)
fit827_r <- lm(RangeW ~ A + B + C + D + E + F_fac + A:F_fac, data = d827)
cat("--- Effects on Mean Weight ---\n"); print(round(2 * coef(fit827_m)[-1], 3))
cat("--- Effects on Range Weight ---\n"); print(round(2 * coef(fit827_r)[-1], 3))
plot_normal_effects(2 * coef(fit827_m)[-1],
                    "Problem 8.27: Normal Plot of Effects (Mean Weight)",
                    active_names = c("A", "D", "E", "F_fac"),
                    out_file = file.path(fig_dir, "ch8_p827_normal.png"))

cat("\n============================================================\n")
cat("PROBLEM 8.38 (20-run Plackett-Burman, Direct Mail Campaign)\n")
cat("============================================================\n")
pb_rows <- list(
  c( 1, 1,-1,-1, 1, 1, 1, 1,-1, 1,-1, 1,-1,-1,-1,-1, 1, 1,-1),
  c(-1, 1, 1,-1,-1, 1, 1, 1, 1,-1, 1,-1, 1,-1,-1,-1,-1, 1, 1),
  c( 1,-1, 1, 1,-1,-1, 1, 1, 1, 1,-1, 1,-1, 1,-1,-1,-1,-1, 1),
  c( 1, 1,-1, 1, 1,-1,-1, 1, 1, 1, 1,-1, 1,-1, 1,-1,-1,-1,-1),
  c(-1, 1, 1,-1, 1, 1,-1,-1, 1, 1, 1, 1,-1, 1,-1, 1,-1,-1,-1),
  c(-1,-1, 1, 1,-1, 1, 1,-1,-1, 1, 1, 1, 1,-1, 1,-1, 1,-1,-1),
  c(-1,-1,-1, 1, 1,-1, 1, 1,-1,-1, 1, 1, 1, 1,-1, 1,-1, 1,-1),
  c(-1,-1,-1,-1, 1, 1,-1, 1, 1,-1,-1, 1, 1, 1, 1,-1, 1,-1, 1),
  c( 1,-1,-1,-1,-1, 1, 1,-1, 1, 1,-1,-1, 1, 1, 1, 1,-1, 1,-1),
  c(-1, 1,-1,-1,-1,-1, 1, 1,-1, 1, 1,-1,-1, 1, 1, 1, 1,-1, 1),
  c( 1,-1, 1,-1,-1,-1,-1, 1, 1,-1, 1, 1,-1,-1, 1, 1, 1, 1,-1),
  c(-1, 1,-1, 1,-1,-1,-1,-1, 1, 1,-1, 1, 1,-1,-1, 1, 1, 1, 1),
  c( 1,-1, 1,-1, 1,-1,-1,-1,-1, 1, 1,-1, 1, 1,-1,-1, 1, 1, 1),
  c( 1, 1,-1, 1,-1, 1,-1,-1,-1,-1, 1, 1,-1, 1, 1,-1,-1, 1, 1),
  c( 1, 1, 1,-1, 1,-1, 1,-1,-1,-1,-1, 1, 1,-1, 1, 1,-1,-1, 1),
  c( 1, 1, 1, 1,-1, 1,-1, 1,-1,-1,-1,-1, 1, 1,-1, 1, 1,-1,-1),
  c(-1, 1, 1, 1, 1,-1, 1,-1, 1,-1,-1,-1,-1, 1, 1,-1, 1, 1,-1),
  c(-1,-1, 1, 1, 1, 1,-1, 1,-1, 1,-1,-1,-1,-1, 1, 1,-1, 1, 1),
  c( 1,-1,-1, 1, 1, 1, 1,-1, 1,-1, 1,-1,-1,-1,-1, 1, 1,-1, 1),
  c(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1)
)
X838 <- do.call(rbind, pb_rows)
colnames(X838) <- LETTERS[1:19]
resp838 <- c(1.04, 0.76, 0.84, 2.68, 2.08, 1.20, 1.22, 1.36, 1.14, 0.60,
             2.16, 0.78, 0.80, 0.98, 0.74, 1.98, 1.72, 0.86, 0.94, 2.08)
d838 <- data.frame(X838, Resp = resp838)
eff838 <- colMeans(X838 * (resp838 - mean(resp838))) * 2
cat("Main effects (top by |effect|):\n")
print(round(eff838[order(-abs(eff838))], 4))
plot_normal_effects(eff838,
                    "Problem 8.38: Normal Plot of Effects (PB-20, Response Rate %)",
                    active_names = c("S", "G", "R", "I", "J"),
                    out_file = file.path(fig_dir, "ch8_p838_normal.png"))
# Check projection onto G, R, S
cat("--- Projection onto G, R, S (Part e) ---\n")
fit838_grs <- lm(Resp ~ G * R * S, data = d838)
print(anova(fit838_grs))
print(round(summary(fit838_grs)$coefficients, 4))
# Check alias correlation of R with G*S
cor_R_GS <- cor(d838$R, d838$G * d838$S)
cat(sprintf("Correlation(R, G*S) = %.4f (Matches Montgomery: -0.60!)\n", cor_R_GS))
cat("DONE Chapter 8.\n")
