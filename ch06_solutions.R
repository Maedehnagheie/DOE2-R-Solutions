# ============================================================================
# Chapter 6 Solutions - Design of Experiments 2
# Problems: 6.1, 6.2, 6.3, 6.6, 6.26, 6.27
# Pure Base R (zero external packages required)
# ============================================================================

fig_dir <- "../figures"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

berry      <- "#9D174D"
berry_dark <- "#500724"
rose       <- "#BE185D"
rose_light <- "#DB709C"
blush      <- "#F5CDDD"
charcoal   <- "#1F2937"

# Helper: Normal probability plot of effects (Daniel's plot)
plot_normal_effects <- function(effects, main_title, active_names = NULL, out_file = NULL) {
  if (!is.null(out_file)) png(out_file, width = 1600, height = 1100, res = 220)
  par(mar = c(4.5, 4.5, 3.2, 1.5), family = "sans")
  n <- length(effects)
  ord <- order(effects)
  eff_s <- effects[ord]
  nms_s <- names(effects)[ord]
  p <- (seq_len(n) - 0.5) / n
  z <- qnorm(p)
  is_act <- if (!is.null(active_names)) nms_s %in% active_names else rep(FALSE, n)

  plot(eff_s, z,
       pch = ifelse(is_act, 17, 16),
       col = ifelse(is_act, berry, "#6B7280"),
       cex = ifelse(is_act, 1.4, 1.0),
       xlab = "Estimated Effect",
       ylab = "Normal Score (z)",
       main = main_title,
       col.main = berry_dark,
       cex.main = 1.15,
       panel.first = grid(col = "#EAEAEA"))
  # Robust reference line through 25th and 75th percentiles
  q_eff <- quantile(eff_s, c(0.25, 0.75))
  q_z   <- qnorm(c(0.25, 0.75))
  slope <- diff(q_z) / diff(q_eff)
  inter <- q_z[1] - slope * q_eff[1]
  abline(inter, slope, col = rose_light, lwd = 1.8, lty = 2)
  if (any(is_act)) {
    text(eff_s[is_act], z[is_act], labels = nms_s[is_act],
         pos = ifelse(eff_s[is_act] >= 0, 2, 4), cex = 0.85, font = 2, col = berry_dark)
  }
  legend("topleft",
         legend = c("Active / Significant", "Noise (Inert)"),
         pch = c(17, 16), col = c(berry, "#6B7280"),
         bty = "n", cex = 0.85)
  if (!is.null(out_file)) dev.off()
}

# Helper: Standard 2x2 residual diagnostics
plot_residuals <- function(fit, main_prefix, out_file) {
  png(out_file, width = 1800, height = 1100, res = 220)
  par(mfrow = c(1, 2), mar = c(4.3, 4.3, 3.0, 1.5), oma = c(0, 0, 1.8, 0))
  res <- residuals(fit)
  fv  <- fitted(fit)
  qqnorm(res, pch = 16, col = berry, main = "Normal Probability Plot of Residuals",
         col.main = berry_dark, panel.first = grid(col = "#EAEAEA"))
  qqline(res, col = rose_light, lwd = 1.8, lty = 2)
  plot(fv, res, pch = 16, col = berry, xlab = "Fitted Values", ylab = "Residuals",
       main = "Residuals vs. Fitted Values", col.main = berry_dark,
       panel.first = grid(col = "#EAEAEA"))
  abline(h = 0, col = rose_light, lwd = 1.8, lty = 2)
  mtext(main_prefix, outer = TRUE, cex = 1.15, font = 2, col = berry_dark)
  dev.off()
}

cat("============================================================\n")
cat("PROBLEM 6.1, 6.2, 6.3 (Degrees of Freedom Verification)\n")
cat("============================================================\n")
# 6.1: Complete 2^4 model
k1 <- 4
df_model_61 <- 2^k1 - 1
cat(sprintf("6.1: 2^4 complete model df = %d  -> Answer: (f) None of the above\n", df_model_61))

# 6.2: 2^3 replicated twice -> pure error df
k2 <- 3; n2 <- 2
df_pe_62 <- 2^k2 * (n2 - 1)
cat(sprintf("6.2: 2^3 (n=2) pure error df = %d  -> Answer: (e) 8\n", df_pe_62))

# 6.3: 2^3 replicated twice, only 3 main effects retained
df_res_63 <- (2^k2 * n2 - 1) - k2
cat(sprintf("6.3: 2^3 (n=2) reduced main-effects residual df = %d  -> Answer: (a) 12\n", df_res_63))

cat("\n============================================================\n")
cat("PROBLEM 6.6 (Response Surface & Contour Plots from 6.5)\n")
cat("============================================================\n")
df65 <- expand.grid(A = c(-1, 1), B = c(-1, 1), C = c(-1, 1))
rep1 <- c(22, 32, 35, 55, 44, 40, 60, 39)
rep2 <- c(31, 43, 34, 47, 45, 37, 50, 41)
rep3 <- c(25, 29, 50, 46, 38, 36, 54, 47)
d65 <- data.frame(
  A = rep(df65$A, 3),
  B = rep(df65$B, 3),
  C = rep(df65$C, 3),
  Life = c(rep1, rep2, rep3)
)
fit65_full <- aov(Life ~ A * B * C, data = d65)
cat("--- Full Model ANOVA (6.5) ---\n")
print(summary(fit65_full))

fit65_red <- lm(Life ~ A + B + C + A:C, data = d65)
cat("--- Reduced Hierarchical Model (A, B, C, AC) ---\n")
print(summary(fit65_red))
print(anova(fit65_red))

# Generate contour & 3D perspective response surface plots (B = +1)
a_seq <- seq(-1, 1, length.out = 50)
c_seq <- seq(-1, 1, length.out = 50)
cf <- coef(fit65_red)
z_mat <- outer(a_seq, c_seq, function(a, c) {
  cf[1] + cf["A"]*a + cf["B"]*(1) + cf["C"]*c + cf["A:C"]*a*c
})
png(file.path(fig_dir, "ch6_p66_surface.png"), width = 2000, height = 980, res = 220)
par(mfrow = c(1, 2), mar = c(4.3, 4.3, 3.0, 1.8), oma = c(0, 0, 1.6, 0))
contour(a_seq, c_seq, z_mat, nlevels = 12, col = berry, lwd = 1.6, labcex = 0.8,
        xlab = "A: Cutting Speed (coded)", ylab = "C: Cutting Angle (coded)",
        main = "Contour Plot (B = +1)")
points(c(-1, 1, -1, 1), c(-1, -1, 1, 1), pch = 16, col = berry_dark, cex = 1.1)
persp(a_seq, c_seq, z_mat, theta = -38, phi = 24, expand = 0.65,
      col = blush, border = rose, shade = 0.35, ticktype = "detailed",
      xlab = "A (Speed)", ylab = "C (Angle)", zlab = "Tool Life (hr)",
      main = "Response Surface (B = +1)")
mtext("Problem 6.6: Tool Life Response Surface & Contour Plots (B = +1)",
      outer = TRUE, cex = 1.15, font = 2, col = berry_dark)
dev.off()
cat("Saved ch6_p66_surface.png\n")

cat("\n============================================================\n")
cat("PROBLEM 6.26 (2^4 Semiconductor 2D-Matrix Laser Mark, UEC)\n")
cat("============================================================\n")
d626 <- data.frame(
  StdOrder = c(8,10,12,9,7,15,2,6,16,13,5,14,1,3,4,11),
  RunOrder = 1:16,
  A = c(1,1,1,-1,-1,-1,1,1,1,-1,-1,1,-1,-1,1,-1),
  B = c(1,-1,1,-1,1,1,-1,-1,1,-1,-1,-1,-1,1,1,1),
  C = c(1,-1,-1,-1,1,1,-1,1,1,1,1,1,-1,-1,-1,-1),
  D = c(-1,1,1,1,-1,1,-1,-1,1,1,-1,1,-1,-1,-1,1),
  UEC = c(0.80,0.81,0.79,0.60,0.65,0.55,0.98,0.67,0.69,0.56,0.63,0.65,0.75,0.72,0.98,0.63)
)
fit626_full <- lm(UEC ~ A * B * C * D, data = d626)
eff626 <- 2 * coef(fit626_full)[-1]
print(round(sort(eff626), 5))
plot_normal_effects(eff626,
                    "Problem 6.26: Normal Probability Plot of Effects (UEC)",
                    active_names = c("A", "C", "D", "A:C"),
                    out_file = file.path(fig_dir, "ch6_p626_normal.png"))

fit626_red <- lm(UEC ~ A + C + D + A:C, data = d626)
cat("--- Reduced Model (A, C, D, AC) ANOVA ---\n")
print(anova(fit626_red))
cat("--- Coefficients ---\n")
print(summary(fit626_red)$coefficients)
cat(sprintf("R^2 = %.4f, Adj R^2 = %.4f, Residual SD = %.4f\n",
            summary(fit626_red)$r.squared, summary(fit626_red)$adj.r.squared,
            summary(fit626_red)$sigma))
plot_residuals(fit626_red,
               "Problem 6.26: Residual Diagnostics (Reduced Model: A, C, D, AC)",
               file.path(fig_dir, "ch6_p626_resid.png"))
# Check outlier run 8 (StdOrder 6)
cat("--- Largest Absolute Residuals ---\n")
res_df <- data.frame(RunOrder = d626$RunOrder, StdOrder = d626$StdOrder,
                     UEC = d626$UEC, Fit = round(fitted(fit626_red), 4),
                     Resid = round(residuals(fit626_red), 4))
print(res_df[order(-abs(res_df$Resid))[1:5], ])

cat("\n============================================================\n")
cat("PROBLEM 6.27 (6.26 + Four Center Points: 0.98, 0.95, 0.93, 0.96)\n")
cat("============================================================\n")
cp627 <- data.frame(
  StdOrder = 17:20, RunOrder = 17:20,
  A = 0, B = 0, C = 0, D = 0,
  UEC = c(0.98, 0.95, 0.93, 0.96)
)
d627 <- rbind(d626, cp627)
d627$IsCenter <- ifelse(d627$A == 0 & d627$B == 0 & d627$C == 0 & d627$D == 0, 1, 0)

# Pure quadratic curvature test
yF_bar <- mean(d626$UEC)
yC_bar <- mean(cp627$UEC)
nF <- 16; nC <- 4
SS_curv <- nF * nC * (yF_bar - yC_bar)^2 / (nF + nC)
cat(sprintf("yF_bar = %.5f, yC_bar = %.5f, SS_Curvature = %.6f\n", yF_bar, yC_bar, SS_curv))

fit627_red <- lm(UEC ~ A + C + D + A:C + C:D + IsCenter, data = d627)
cat("--- Model with A, C, D, AC, CD + Curvature ---\n")
print(anova(fit627_red))
cat("--- Coefficients ---\n")
print(summary(fit627_red)$coefficients)
cat(sprintf("R^2 = %.4f, Adj R^2 = %.4f\n",
            summary(fit627_red)$r.squared, summary(fit627_red)$adj.r.squared))
SS_pe <- sum((cp627$UEC - yC_bar)^2)
MS_pe <- SS_pe / 3
SS_res <- sum(residuals(fit627_red)^2)
SS_lof <- SS_res - SS_pe
MS_lof <- SS_lof / 10
F_lof <- MS_lof / MS_pe
p_lof <- pf(F_lof, 10, 3, lower.tail = FALSE)
cat(sprintf("Lack of Fit: SS=%.6f, df=10, MS=%.6f, F=%.2f, p=%.4f\n", SS_lof, MS_lof, F_lof, p_lof))
cat(sprintf("Pure Error : SS=%.6f, df=3,  MS=%.6f\n", SS_pe, MS_pe))
cat("DONE Chapter 6.\n")
