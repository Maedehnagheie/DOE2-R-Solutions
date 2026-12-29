# ============================================================================
# Chapter 7 Solutions - Design of Experiments 2
# Problems: 7.2, 7.5, 7.7, 7.8, 7.9, 7.11, 7.16, 7.21, 7.24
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

# Helper to print treatment combination label from coded vector
tc_label <- function(row_vec, letters_vec) {
  pos <- letters_vec[row_vec == 1]
  if (length(pos) == 0) "(1)" else tolower(paste(pos, collapse = ""))
}

cat("============================================================\n")
cat("PROBLEM 7.2 (6.9 with 4 replicates as blocks)\n")
cat("============================================================\n")
g69 <- expand.grid(A = c(-1, 1), B = c(-1, 1))
d72 <- data.frame(
  A = rep(g69$A, 4),
  B = rep(g69$B, 4),
  Block = factor(rep(1:4, each = 4)),
  Vibration = c(18.2, 27.2, 15.9, 41.0,
                18.9, 24.0, 14.5, 43.9,
                12.9, 22.4, 15.1, 36.3,
                14.4, 22.5, 14.2, 39.9)
)
print(summary(aov(Vibration ~ Block + A * B, data = d72)))

cat("\n============================================================\n")
cat("PROBLEM 7.5 (6.11 rep I, 2^4 in 2 blocks, ABCD confounded)\n")
cat("============================================================\n")
g4 <- expand.grid(A = c(-1, 1), B = c(-1, 1), C = c(-1, 1), D = c(-1, 1))
d75 <- data.frame(
  g4,
  y = c(90, 74, 81, 83, 77, 81, 88, 73, 98, 72, 87, 85, 99, 79, 87, 80)
)
d75$Block <- factor(ifelse(d75$A * d75$B * d75$C * d75$D == 1, 1, 2))
cat("Block 1:", paste(apply(d75[d75$Block==1, 1:4], 1, tc_label, c("A","B","C","D")), collapse=", "), "\n")
cat("Block 2:", paste(apply(d75[d75$Block==2, 1:4], 1, tc_label, c("A","B","C","D")), collapse=", "), "\n")
fit75_full <- lm(y ~ A * B * C * D, data = d75)
eff75 <- 2 * coef(fit75_full)[-1]
eff75 <- eff75[names(eff75) != "A:B:C:D"]
print(round(sort(eff75), 4))
plot_normal_effects(eff75, "Problem 7.5: Normal Plot of Effects (ABCD Confounded)",
                    active_names = c("A", "D", "A:B", "A:D", "A:B:C", "A:B:D"),
                    out_file = file.path(fig_dir, "ch7_p75_normal.png"))
print(summary(aov(y ~ Block + A + B + C + D + A:B + A:C + A:D + B:C + B:D + A:B:C + A:B:D, data = d75)))

cat("\n============================================================\n")
cat("PROBLEM 7.7 (6.30, 2^5 in 2 blocks, ABCDE confounded)\n")
cat("============================================================\n")
g5 <- expand.grid(A = c(-1, 1), B = c(-1, 1), C = c(-1, 1), D = c(-1, 1), E = c(-1, 1))
y630 <- c(
  7, 9, 34, 55, 16, 20, 40, 60,
  8, 10, 32, 50, 18, 21, 44, 61,
  8, 12, 35, 52, 15, 22, 45, 65,
  6, 10, 30, 53, 15, 20, 41, 63
)
d77 <- data.frame(g5, y = y630)
d77$Block <- factor(ifelse(with(d77, A*B*C*D*E) == -1, 1, 2))
print(summary(aov(y ~ Block + A + B + C + A:B, data = d77)))

cat("\n============================================================\n")
cat("PROBLEM 7.8 (6.30, 2^5 in 4 blocks, ABC & CDE & ABDE)\n")
cat("============================================================\n")
d78 <- data.frame(g5, y = y630)
s1 <- with(d78, A*B*C)
s2 <- with(d78, C*D*E)
d78$Block <- factor(ifelse(s1==-1 & s2==-1, 1,
                    ifelse(s1== 1 & s2==-1, 2,
                    ifelse(s1==-1 & s2== 1, 3, 4))))
print(summary(aov(y ~ Block + A + B + C + A:B, data = d78)))

cat("\n============================================================\n")
cat("PROBLEM 7.9 (6.30, 2^5 in 4 blocks, ACDE & BCD & ABE)\n")
cat("============================================================\n")
d79 <- data.frame(g5, y = y630)
s1_79 <- with(d79, A*C*D*E)
s2_79 <- with(d79, B*C*D)
d79$Block <- factor(ifelse(s1_79== 1 & s2_79==-1, 1,
                    ifelse(s1_79==-1 & s2_79==-1, 2,
                    ifelse(s1_79==-1 & s2_79== 1, 3, 4))))
print(summary(aov(y ~ Block + A + B + C + A:B, data = d79)))

cat("\n============================================================\n")
cat("PROBLEM 7.11 (6.24, partial confounding: ABC in R1, AC in R2)\n")
cat("============================================================\n")
g3 <- expand.grid(A = c(-1, 1), B = c(-1, 1), C = c(-1, 1))
d711 <- data.frame(
  A = rep(g3$A, 2), B = rep(g3$B, 2), C = rep(g3$C, 2),
  Rep = factor(rep(1:2, each = 8)),
  y = c(-3, 0, -1, 2, -1, 2, 1, 6,
        -1, 1, 0, 3, 0, 1, 1, 5)
)
d711$Blk <- factor(ifelse(d711$Rep == 1,
                          ifelse(with(d711, A*B*C) == -1, "R1B1", "R1B2"),
                          ifelse(with(d711, A*C) == -1, "R2B1", "R2B2")))
cat("--- Type-III / Partial Confounding Sequential Check ---\n")
print(summary(aov(y ~ Blk + A + B + C + A:B, data = d711)))
# Unconfounded AC from Rep 1 only, ABC from Rep 2 only
SS_AC_r1  <- sum(with(d711[d711$Rep==1,], A*C*y))^2 / 8
SS_ABC_r2 <- sum(with(d711[d711$Rep==2,], A*B*C*y))^2 / 8
cat(sprintf("Unconfounded SS_AC (from Rep 1) = %.4f, SS_ABC (from Rep 2) = %.4f\n", SS_AC_r1, SS_ABC_r2))

cat("\n============================================================\n")
cat("PROBLEM 7.16 (6.43, 2^5 in 4 blocks, ABC, BDE, ACDE)\n")
cat("============================================================\n")
y643 <- c(8.11, 5.56, 5.77, 5.82, 9.17, 7.80, 3.23, 5.69,
          8.82, 14.23, 9.20, 8.94, 8.68, 11.49, 6.25, 9.12,
          7.93, 5.00, 7.47, 12.00, 9.86, 3.65, 6.40, 11.61,
          12.43, 17.55, 8.87, 25.38, 13.06, 18.85, 11.78, 26.05)
d716 <- data.frame(g5, y = y643)
s1_16 <- with(d716, A*B*C)
s2_16 <- with(d716, B*D*E)
d716$Block <- factor(ifelse(s1_16==-1 & s2_16== 1, 1,
                     ifelse(s1_16== 1 & s2_16==-1, 2,
                     ifelse(s1_16==-1 & s2_16==-1, 3, 4))))
print(summary(aov(y ~ Block + A + B + D + E + A:B + A:D + A:E + B:E + D:E + A:B:E + A:D:E, data = d716)))

cat("\n============================================================\n")
cat("PROBLEM 7.21 (2^6 in 8 blocks, ABCD, ACE, ABEF)\n")
cat("============================================================\n")
g6 <- expand.grid(A=c(-1,1), B=c(-1,1), C=c(-1,1), D=c(-1,1), E=c(-1,1), F=c(-1,1))
# Compute generalized interactions mod 2
mod2_prod <- function(v1, v2) {
  x <- (v1 + v2) %% 2
  paste(c("A","B","C","D","E","F")[x == 1], collapse = "")
}
w1 <- c(1,1,1,1,0,0) # ABCD
w2 <- c(1,0,1,0,1,0) # ACE
w3 <- c(1,1,0,0,1,1) # ABEF
cat("Confounded effects (7 total):\n")
cat(" ", mod2_prod(w1, rep(0,6)), mod2_prod(w2, rep(0,6)), mod2_prod(w3, rep(0,6)),
    mod2_prod(w1, w2), mod2_prod(w1, w3), mod2_prod(w2, w3),
    mod2_prod((w1+w2)%%2, w3), "\n")
c1 <- with(g6, A*B*C*D); c2 <- with(g6, A*C*E); c3 <- with(g6, A*B*E*F)
g6$Block <- factor(paste0(ifelse(c1==-1,"-", "+"), ifelse(c2==-1,"-", "+"), ifelse(c3==-1,"-", "+")))
cat("Block sizes:\n"); print(table(g6$Block))

cat("\n============================================================\n")
cat("PROBLEM 7.24 (6.5 partial confounding: ABC in R1, AB in R2, BC in R3)\n")
cat("============================================================\n")
d724 <- data.frame(
  A = rep(g3$A, 3), B = rep(g3$B, 3), C = rep(g3$C, 3),
  Rep = factor(rep(1:3, each = 8)),
  Life = c(22,32,35,55,44,40,60,39,
           31,43,34,47,45,37,50,41,
           25,29,50,46,38,36,54,47)
)
SS_eff <- function(sub, col_sign) {
  sum(col_sign * sub$Life)^2 / nrow(sub)
}
r1 <- d724[d724$Rep==1,]; r2 <- d724[d724$Rep==2,]; r3 <- d724[d724$Rep==3,]
SS_A  <- SS_eff(d724, d724$A)
SS_B  <- SS_eff(d724, d724$B)
SS_C  <- SS_eff(d724, d724$C)
SS_AC <- SS_eff(d724, d724$A*d724$C)
SS_AB <- SS_eff(d724[d724$Rep %in% c(1,3),], with(d724[d724$Rep %in% c(1,3),], A*B))
SS_BC <- SS_eff(d724[d724$Rep %in% c(1,2),], with(d724[d724$Rep %in% c(1,2),], B*C))
SS_ABC<- SS_eff(d724[d724$Rep %in% c(2,3),], with(d724[d724$Rep %in% c(2,3),], A*B*C))
SS_blk_r1 <- SS_eff(r1, with(r1, A*B*C))
SS_blk_r2 <- SS_eff(r2, with(r2, A*B))
SS_blk_r3 <- SS_eff(r3, with(r3, B*C))
SS_blk <- SS_blk_r1 + SS_blk_r2 + SS_blk_r3
rep_totals <- tapply(d724$Life, d724$Rep, sum)
SS_rep <- sum(rep_totals^2)/8 - sum(d724$Life)^2/24
SS_tot <- sum((d724$Life - mean(d724$Life))^2)
SS_err <- SS_tot - (SS_A+SS_B+SS_C+SS_AB+SS_AC+SS_BC+SS_ABC+SS_blk+SS_rep)
MS_err <- SS_err / 11
tab724 <- data.frame(
  Source = c("A","B","C","AB (R1,R3)","AC","BC (R1,R2)","ABC (R2,R3)","Blocks(Rep)","Replicates","Error","Total"),
  DF = c(1,1,1,1,1,1,1,3,2,11,23),
  SS = round(c(SS_A,SS_B,SS_C,SS_AB,SS_AC,SS_BC,SS_ABC,SS_blk,SS_rep,SS_err,SS_tot), 2),
  MS = round(c(SS_A,SS_B,SS_C,SS_AB,SS_AC,SS_BC,SS_ABC,SS_blk/3,SS_rep/2,MS_err,NA), 2),
  F0 = round(c(SS_A,SS_B,SS_C,SS_AB,SS_AC,SS_BC,SS_ABC,NA,NA,NA,NA)/MS_err, 2)
)
print(tab724)
cat("DONE Chapter 7.\n")
