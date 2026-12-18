# =============================================================================
# A tutorial on exploring and testing response patterns in categorical data:
# Multiple correspondence analysis (MCA) and configural frequency analysis (CFA)
# in R. Companion script.
#
# Data: bfi (SAPA project, IPIP Big Five items), distributed with 'psych'.
# Design: random split-half.
#   Part I  (half A, exploration): MCA, adjusted inertia, interpretation,
#           supplementary variables, bootstrap stability, profiles (HCPC),
#           sensitivity to coding, and written-down hypotheses.
#   Part II (half B, confirmation): CFA of the a-priori configurations.
# Run: Rscript mca_cfa_combined.R  (writes tables/ and figures/)
# =============================================================================

pkgs <- c("psych", "FactoMineR", "factoextra", "ggplot2", "ggrepel")
invisible(lapply(pkgs, library, character.only = TRUE))
set.seed(2026)
dir.create("tables", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)
theme_set(theme_minimal(base_size = 11) +
          theme(plot.background = element_rect(fill = "white", colour = NA)))
# Full set of MCA eigenvalues computed directly from the indicator matrix.
# Recent FactoMineR versions return only the first 'ncp' eigenvalues in $eig,
# but the adjusted inertia needs all of them, so we compute them ourselves.
mca_eigen <- function(d) {
  Z <- do.call(cbind, lapply(d, function(x) { x <- droplevels(factor(x)); sapply(levels(x), function(l) as.numeric(x == l)) }))
  P <- Z / sum(Z); r <- rowSums(P); cm <- colSums(P)
  S <- (P - outer(r, cm)) / sqrt(outer(r, cm))
  ev <- svd(S, nu = 0, nv = 0)$d^2
  ev[ev > 1e-10]
}
save_fig <- function(p, f, w, h) ggsave(file.path("figures", f), p, width = w, height = h, dpi = 300, bg = "white")

## ---- Step 1. Data, recoding and split -----------------------------------------
data(bfi, package = "psych")
items <- c(paste0("N", 1:5), paste0("E", 1:5))
bfi[c("E1", "E2")] <- 7 - bfi[c("E1", "E2")]            # reverse-key
cat("Raw n =", nrow(bfi), "\n")
dat <- bfi[complete.cases(bfi[c(items, "gender", "age")]), ]
n <- nrow(dat); cat("Analysed n =", n, "\n")

recode3 <- function(x) factor(cut(x, c(0, 2, 4, 6), labels = c("lo", "mid", "hi")),
                              levels = c("lo", "mid", "hi"))
act <- as.data.frame(lapply(dat[items], recode3))
for (v in items) levels(act[[v]]) <- paste(v, levels(act[[v]]), sep = "_")
act6 <- as.data.frame(lapply(dat[items], function(x) factor(paste0("c", x), levels = paste0("c", 1:6))))
for (v in items) levels(act6[[v]]) <- paste(v, levels(act6[[v]]), sep = "_")

dat$Gender   <- factor(dat$gender, 1:2, c("Male", "Female"))
dat$AgeGroup <- cut(dat$age, c(0, 19, 29, 39, Inf), labels = c("<20", "20-29", "30-39", "40+"))
dat$Education <- factor(ifelse(is.na(dat$education), "Edu_missing",
                  c("Edu_someHS", "Edu_HS", "Edu_someColl", "Edu_College", "Edu_Graduate")[dat$education]),
                  levels = c("Edu_someHS", "Edu_HS", "Edu_someColl", "Edu_College", "Edu_Graduate", "Edu_missing"))
dat$N_score <- rowSums(dat[paste0("N", 1:5)]); dat$E_score <- rowSums(dat[paste0("E", 1:5)])

idxA <- sort(sample(n, floor(n / 2)))
idxB <- setdiff(seq_len(n), idxA)
cat("Half A:", length(idxA), " Half B:", length(idxB), "\n")

Q <- length(items); J <- sum(sapply(act, nlevels))
freqA <- do.call(rbind, lapply(items, function(v) { tb <- table(act[idxA, v])
  data.frame(item = v, category = names(tb), n = as.integer(tb), pct = round(100 * as.numeric(tb) / sum(tb), 1)) }))
write.csv(freqA, "tables/T01_halfA_category_frequencies.csv", row.names = FALSE)
cat("Smallest category share (3 cat, half A):", min(freqA$pct), "% ->",
    freqA$category[which.min(freqA$pct)], "\n")
cat("Smallest category share (6 cat, half A):",
    round(min(sapply(act6[idxA, ], function(x) 100 * min(table(x)) / length(x))), 1), "%\n")

#                              PART I. EXPLORATION (half A)
## ---- Step 2. MCA with supplementary variables ----------------------------------
dfA <- cbind(act[idxA, ], dat[idxA, c("Gender", "Education", "AgeGroup", "N_score", "E_score")])
resA <- MCA(dfA, ncp = 4,
            quali.sup = which(names(dfA) %in% c("Gender", "Education", "AgeGroup")),
            quanti.sup = which(names(dfA) %in% c("N_score", "E_score")), graph = FALSE)

## ---- Step 3. Number of dimensions: raw vs adjusted inertia ---------------------
lam <- mca_eigen(act[idxA, ])
stopifnot(isTRUE(all.equal(lam[1:4], unname(resA$eig[1:4, 1]), tolerance = 1e-6)))
cat("Number of non-trivial eigenvalues:", length(lam), "(J - Q =", J - Q, ")\n")
benz <- ifelse(lam > 1/Q, ((Q/(Q-1)) * (lam - 1/Q))^2, 0)
grT  <- (Q/(Q-1)) * (sum(lam^2) - (J-Q)/Q^2)
eig <- data.frame(dim = seq_along(lam), eigenvalue = round(lam, 3),
                  raw_pct = round(100 * lam / sum(lam), 1),
                  benzecri_pct = round(100 * benz / sum(benz), 1),
                  greenacre_pct = round(100 * benz / grT, 1))
write.csv(eig, "tables/T02_halfA_eigenvalues.csv", row.names = FALSE)
print(head(eig, 6))
scree <- rbind(data.frame(dim = eig$dim, pct = eig$raw_pct, type = "Raw (% of total inertia)"),
               data.frame(dim = eig$dim, pct = eig$greenacre_pct, type = "Greenacre-adjusted"))
p <- ggplot(subset(scree, dim <= 10), aes(factor(dim), pct, fill = type)) +
  geom_col(position = position_dodge(width = .75), width = .7) +
  scale_fill_manual(values = c("#1F6FB2", "#B8BEC6")) +
  labs(x = "Dimension", y = "Percentage of inertia", fill = NULL) + theme(legend.position = "top")
save_fig(p, "Fig1_scree.png", 6.5, 3.8)
axlab <- function(k) sprintf("Dim %d (%.1f%% adjusted)", k, eig$greenacre_pct[k])

## ---- Step 4. Interpret the dimensions ------------------------------------------
eta2 <- round(resA$var$eta2[, 1:3], 3); write.csv(eta2, "tables/T03_halfA_eta2.csv"); print(eta2)
cat_tab <- data.frame(category = rownames(resA$var$coord),
  coord1 = round(resA$var$coord[, 1], 2), coord2 = round(resA$var$coord[, 2], 2), coord3 = round(resA$var$coord[, 3], 2),
  ctr1 = round(resA$var$contrib[, 1], 2), ctr2 = round(resA$var$contrib[, 2], 2), ctr3 = round(resA$var$contrib[, 3], 2),
  cos2_1 = round(resA$var$cos2[, 1], 2), cos2_2 = round(resA$var$cos2[, 2], 2))
write.csv(cat_tab, "tables/T04_halfA_categories.csv", row.names = FALSE)
cat("Average contribution 100/J =", round(100/J, 2), "\n")
qcor <- round(resA$quanti.sup$coord[, 1:3], 3); write.csv(qcor, "tables/T05_halfA_quanti_sup.csv"); print(qcor)

p <- fviz_mca_var(resA, choice = "var.cat", repel = TRUE, invisible = "quali.sup",
                  col.var = "contrib", gradient.cols = c("#B8BEC6", "#6FA8DC", "#0B3C6F"), title = "") +
  labs(x = axlab(1), y = axlab(2))
save_fig(p, "Fig2_categories_dim12.png", 7, 5.5)

coordA <- resA$var$coord
is_mid <- grepl("_mid$", rownames(coordA))
mid_score <- sapply(1:4, function(k) { s <- coordA[is_mid, k]; if (all(s > 0) || all(s < 0)) mean(abs(s)) else 0 })
dim_mid <- which.max(mid_score); cat("Middle-vs-extreme dimension: Dim", dim_mid, "\n")
cd <- data.frame(cat = rownames(coordA), x = coordA[, 1], y = coordA[, dim_mid]); cd$level <- sub(".*_", "", cd$cat)
p <- ggplot(cd, aes(x, y, colour = level)) +
  geom_hline(yintercept = 0, linetype = 3) + geom_vline(xintercept = 0, linetype = 3) + geom_point(size = 2) +
  geom_text_repel(aes(label = cat), size = 2.6, show.legend = FALSE, max.overlaps = 40) +
  scale_colour_manual(values = c(lo = "#1F6FB2", mid = "#C0504D", hi = "#2E8B57"), breaks = c("lo", "mid", "hi")) +
  labs(x = axlab(1), y = axlab(dim_mid), colour = "Response") + theme(legend.position = "top")
save_fig(p, "Fig3_categories_dim13.png", 7, 5.3)

## ---- Step 5. Supplementary categories ------------------------------------------
supcat <- data.frame(category = rownames(resA$quali.sup$coord),
  coord1 = round(resA$quali.sup$coord[, 1], 3), coord2 = round(resA$quali.sup$coord[, 2], 3),
  vtest1 = round(resA$quali.sup$v.test[, 1], 2), vtest2 = round(resA$quali.sup$v.test[, 2], 2))
write.csv(supcat, "tables/T06_halfA_supplementary.csv", row.names = FALSE); print(supcat)
supeta <- round(resA$quali.sup$eta2[, 1:3], 4); write.csv(supeta, "tables/T06b_halfA_supp_eta2.csv"); print(supeta)
sp <- supcat; sp$variable <- c(rep("Gender", 2), rep("Education", 6), rep("Age group", 4))
p <- ggplot(sp, aes(coord1, coord2, colour = variable)) +
  geom_hline(yintercept = 0, linetype = 3) + geom_vline(xintercept = 0, linetype = 3) + geom_point(size = 2.2) +
  geom_text_repel(aes(label = sprintf("%s (v1=%.1f, v2=%.1f)", category, vtest1, vtest2)), size = 2.7, show.legend = FALSE) +
  scale_colour_manual(values = c(Gender = "#C0504D", Education = "#1F6FB2", "Age group" = "#2E8B57")) +
  labs(x = axlab(1), y = axlab(2), colour = NULL) + theme(legend.position = "top")
save_fig(p, "Fig4_supplementary.png", 7, 5)

## ---- Step 6. Bootstrap stability (Procrustes in 3D) ----------------------------
B <- 1000; D <- 3; actA <- act[idxA, ]
ref <- resA$var$coord[, 1:D]
bc <- array(NA, c(nrow(ref), D, B)); braw <- bc
for (b in seq_len(B)) {
  rb <- MCA(actA[sample(nrow(actA), replace = TRUE), ], ncp = D, graph = FALSE)
  cb <- rb$var$coord[rownames(ref), 1:D, drop = FALSE]
  braw[, , b] <- sweep(cb, 2, sign(colSums(cb * ref)), `*`)
  s <- svd(t(cb) %*% ref); bc[, , b] <- cb %*% (s$u %*% t(s$v))
}
tuck <- function(arr) t(sapply(seq_len(B), function(b) sapply(1:D, function(k) {
  x <- arr[, k, b]; y <- ref[, k]; sum(x * y) / sqrt(sum(x^2) * sum(y^2)) })))
c0 <- tuck(braw); c1 <- tuck(bc)
cong <- data.frame(dim = 1:D, signflip_median = round(apply(c0, 2, median), 3), signflip_min = round(apply(c0, 2, min), 3),
                   procrustes_median = round(apply(c1, 2, median), 3), procrustes_min = round(apply(c1, 2, min), 3))
write.csv(cong, "tables/T07_halfA_bootstrap_congruence.csv", row.names = FALSE); print(cong)
ci <- data.frame(category = rownames(ref), coord1 = round(ref[, 1], 2),
  lo1 = round(apply(bc[, 1, ], 1, quantile, .025), 2), hi1 = round(apply(bc[, 1, ], 1, quantile, .975), 2),
  coord2 = round(ref[, 2], 2),
  lo2 = round(apply(bc[, 2, ], 1, quantile, .025), 2), hi2 = round(apply(bc[, 2, ], 1, quantile, .975), 2))
ci$w1 <- ci$hi1 - ci$lo1; ci$w2 <- ci$hi2 - ci$lo2
write.csv(ci, "tables/T07b_halfA_bootstrap_CI.csv", row.names = FALSE)
print(ci[order(ci$w1), ][c(1, nrow(ci)), ]); print(ci[order(ci$w2), ][c(1, nrow(ci)), ])
bd <- do.call(rbind, lapply(seq_len(B), function(b) data.frame(category = rownames(ref), d1 = bc[, 1, b], d2 = bc[, 2, b])))
bd$scale <- substr(bd$category, 1, 1)
rd <- data.frame(category = rownames(ref), d1 = ref[, 1], d2 = ref[, 2])
p <- ggplot(bd, aes(d1, d2, colour = scale)) + geom_point(alpha = .06, size = .5) +
  geom_point(data = rd, size = 1.8, colour = "black") +
  geom_text_repel(data = rd, aes(label = category), size = 2.6, colour = "black", max.overlaps = 40) +
  geom_hline(yintercept = 0, linetype = 3) + geom_vline(xintercept = 0, linetype = 3) +
  scale_colour_manual(values = c(E = "#E69F00", N = "#1F6FB2"), labels = c(E = "Extraversion items", N = "Neuroticism items")) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2))) +
  labs(x = "Dim 1", y = "Dim 2", colour = NULL) + theme(legend.position = "top")
save_fig(p, "Fig5_bootstrap.png", 7, 5.5)

## ---- Step 7. Sensitivity: 6 vs 3 categories ------------------------------------
r6 <- MCA(act6[idxA, ], ncp = 4, graph = FALSE)
l6 <- mca_eigen(act6[idxA, ]); J6 <- sum(sapply(act6, nlevels))
b6 <- ifelse(l6 > 1/Q, ((Q/(Q-1)) * (l6 - 1/Q))^2, 0); g6 <- (Q/(Q-1)) * (sum(l6^2) - (J6-Q)/Q^2)
sens <- data.frame(coding = c("3 categories", "6 categories"), J = c(J, J6),
  raw_dim1 = round(c(eig$raw_pct[1], 100 * l6[1] / sum(l6)), 1), adj_dim1 = round(c(eig$greenacre_pct[1], 100 * b6[1] / g6), 1),
  r_dim1 = c(1, round(abs(cor(resA$ind$coord[, 1], r6$ind$coord[, 1])), 3)),
  r_dim2 = c(1, round(abs(cor(resA$ind$coord[, 2], r6$ind$coord[, 2])), 3)),
  r_dim3 = c(1, round(abs(cor(resA$ind$coord[, 3], r6$ind$coord[, 3])), 3)))
write.csv(sens, "tables/T08_halfA_sensitivity.csv", row.names = FALSE); print(sens)

## ---- Step 8. Respondent profiles (HCPC) ----------------------------------------
# The number of profiles is fixed at 3. HCPC's automatic cut (nb.clust = -1)
# chose 3 with FactoMineR 2.9, but the automatic rule depends on the package
# version, so we set it explicitly and print the inertia gains for reporting.
hcA <- HCPC(resA, nb.clust = 3, consol = TRUE, graph = FALSE)
gains <- tryCatch(round(hcA$call$t$inert.gain[1:6], 4), error = function(e) NA)
cat("Inertia gains of the first six merges (largest first):", gains, "\n")
clA <- hcA$data.clust$clust; K <- nlevels(clA)
NA_ <- dat$N_score[idxA]; EA <- dat$E_score[idxA]
midshare <- rowMeans(sapply(actA, function(x) grepl("_mid$", x)))
prof <- data.frame(cluster = levels(clA), n = as.integer(table(clA)),
  meanN = round(tapply(NA_, clA, mean), 1), meanE = round(tapply(EA, clA, mean), 1),
  pct_mid = round(100 * tapply(midshare, clA, mean), 1))
lab <- character(K); i_mid <- which.max(prof$pct_mid); lab[i_mid] <- "Midpoint"
rest <- setdiff(seq_len(K), i_mid); lab[rest[which.min(prof$meanN[rest])]] <- "Stable-extravert"
lab[lab == ""] <- "Distressed-introvert"; prof$label <- lab
write.csv(prof, "tables/T09_halfA_profiles.csv", row.names = FALSE); print(prof)
capture.output(hcA$desc.var, file = "tables/T09b_halfA_profile_description.txt")

## ---- Step 9. Write down hypotheses (descriptive only, half A) ------------------
eta_mid <- sort(resA$var$eta2[, dim_mid], decreasing = TRUE)
topN <- names(eta_mid)[grepl("^N", names(eta_mid))][1]
topE <- names(eta_mid)[grepl("^E", names(eta_mid))][1]
h1_items <- c(topN, topE, setdiff(names(eta_mid), c(topN, topE))[1])
cat("H1 items:", h1_items, " eta2:", round(eta_mid[h1_items], 3), "\n")
cfa <- function(tab, base, cells = NULL, alpha = 0.05, adjust = "holm") {
  df <- as.data.frame(tab, responseName = "O")
  fit <- glm(update(base, O ~ .), family = poisson, data = df)
  df$E <- fitted(fit)
  N <- sum(df$O)
  df$config <- apply(df[, names(dimnames(tab)), drop = FALSE], 1, paste, collapse = ".")
  df$ratio <- df$O / df$E
  df$z <- (df$O - df$E) / sqrt(df$E)
  df$p <- ifelse(df$O >= df$E,
                 pbinom(df$O - 1, N, df$E / N, lower.tail = FALSE),
                 pbinom(df$O, N, df$E / N))
  tested <- if (is.null(cells)) rep(TRUE, nrow(df)) else df$config %in% cells
  df$p_adj <- NA
  df$p_adj[tested] <- p.adjust(df$p[tested], method = adjust)
  df$result <- ifelse(!tested, "not tested",
               ifelse(df$p_adj < alpha & df$O > df$E, "Type",
               ifelse(df$p_adj < alpha & df$O < df$E, "Antitype", "-")))
  attr(df, "G2") <- deviance(fit); attr(df, "df") <- df.residual(fit)
  attr(df, "minE") <- min(df$E)
  df
}
fmt <- function(r) {
  r$E <- round(r$E, 1); r$ratio <- round(r$ratio, 2); r$z <- round(r$z, 2)
  r$p <- signif(r$p, 3); r$p_adj <- signif(r$p_adj, 3); r }


mk3 <- function(idx) {
  t3 <- table(sub(".*_", "", act[idx, h1_items[1]]), sub(".*_", "", act[idx, h1_items[2]]), sub(".*_", "", act[idx, h1_items[3]]))
  names(dimnames(t3)) <- h1_items
  t3[c("lo", "mid", "hi"), c("lo", "mid", "hi"), c("lo", "mid", "hi")]
}
f1 <- as.formula(paste("~", paste(h1_items, collapse = " + ")))
f2 <- as.formula(paste("~ (", paste(h1_items, collapse = " + "), ")^2"))
h1_cells <- "mid.mid.mid"
h1A1 <- cfa(mk3(idxA), f1); h1A2 <- cfa(mk3(idxA), f2)
cat("Half A mid.mid.mid: O =", h1A1$O[h1A1$config == h1_cells], " O/E first =",
    round(h1A1$ratio[h1A1$config == h1_cells], 2), " O/E second =", round(h1A2$ratio[h1A2$config == h1_cells], 2), "\n")

tA <- table(Profile = factor(lab[clA], levels = lab), Gender = dat$Gender[idxA], Age = dat$AgeGroup[idxA])
h2A1 <- cfa(tA, ~ Profile + Gender + Age); okA <- h2A1[h2A1$E >= 10, ]
h2_cells <- c(okA$config[which.max(okA$ratio)], okA$config[which.min(okA$ratio)])
cat("H2 cells:", h2_cells, " O/E in A:", round(okA$ratio[match(h2_cells, okA$config)], 2), "\n")

#                              PART II. CONFIRMATION (half B)
## ---- Step 10. Carry the profiles to half B -------------------------------------
resAB <- MCA(act[c(idxA, idxB), ], ncp = 4, ind.sup = (length(idxA) + 1):n, graph = FALSE)
cent <- t(sapply(levels(clA), function(k) colMeans(resAB$ind$coord[clA == k, , drop = FALSE])))
d2 <- sapply(seq_len(K), function(k) rowSums(sweep(resAB$ind.sup$coord, 2, cent[k, ])^2))
clB <- factor(lab[apply(d2, 1, which.min)], levels = lab)
profB <- data.frame(label = lab, n = as.integer(table(clB)), pct = round(100 * as.numeric(table(clB)) / length(clB), 1),
  meanN = round(tapply(dat$N_score[idxB], clB, mean), 1), meanE = round(tapply(dat$E_score[idxB], clB, mean), 1))
write.csv(profB, "tables/T10_halfB_profiles.csv", row.names = FALSE); print(profB)

## ---- Step 11. Confirmatory CFA of H1 and H2 ------------------------------------
h1B1 <- cfa(mk3(idxB), f1); h1B2 <- cfa(mk3(idxB), f2)
h1B1c <- cfa(mk3(idxB), f1, cells = h1_cells); h1B2c <- cfa(mk3(idxB), f2, cells = h1_cells)
cat("H1 B first-order: G2 =", round(attr(h1B1, "G2"), 1), "df =", attr(h1B1, "df"),
    " exploratory types/antitypes =", sum(h1B1$result == "Type"), "/", sum(h1B1$result == "Antitype"), "\n")
cat("H1 B second-order: G2 =", round(attr(h1B2, "G2"), 1), "df =", attr(h1B2, "df"), " p =",
    signif(pchisq(attr(h1B2, "G2"), attr(h1B2, "df"), lower.tail = FALSE), 3),
    " exploratory types/antitypes =", sum(h1B2$result == "Type"), "/", sum(h1B2$result == "Antitype"), "\n")
tB <- table(Profile = clB, Gender = dat$Gender[idxB], Age = dat$AgeGroup[idxB])
h2B1 <- cfa(tB, ~ Profile + Gender + Age); h2B2 <- cfa(tB, ~ (Profile + Gender + Age)^2)
h2B1c <- cfa(tB, ~ Profile + Gender + Age, cells = h2_cells); h2B2c <- cfa(tB, ~ (Profile + Gender + Age)^2, cells = h2_cells)
cat("H2 B first-order: G2 =", round(attr(h2B1, "G2"), 1), "df =", attr(h2B1, "df"), " min E =", round(attr(h2B1, "minE"), 1), "\n")
cat("H2 B second-order: G2 =", round(attr(h2B2, "G2"), 1), "df =", attr(h2B2, "df"), " p =",
    signif(pchisq(attr(h2B2, "G2"), attr(h2B2, "df"), lower.tail = FALSE), 3), " min E =", round(attr(h2B2, "minE"), 1), "\n")
sel <- function(r, hyp, base) { r <- fmt(r)[r$result != "not tested", c("config", "O", "E", "ratio", "z", "p", "p_adj", "result")]
  cbind(hyp = hyp, base = base, r) }
conf <- rbind(sel(h1B1c, "H1", "first"), sel(h1B2c, "H1", "second"), sel(h2B1c, "H2", "first"), sel(h2B2c, "H2", "second"))
write.csv(conf, "tables/T11_halfB_confirmatory_CFA.csv", row.names = FALSE); print(conf)
cat("H2 exploratory first-order flags:\n"); print(fmt(h2B1)[h2B1$result != "-", c("config", "O", "E", "ratio", "p_adj", "result")])
cat("H2 exploratory second-order flags:", sum(h2B2$result != "-"), "\n")
for (f in list(c("Profile", "Gender"), c("Profile", "Age"), c("Gender", "Age"))) {
  m <- margin.table(tB, match(f, names(dimnames(tB)))); ct <- suppressWarnings(chisq.test(m))
  cat(f, ": chi2 =", round(ct$statistic, 1), "df =", ct$parameter, "p =", signif(ct$p.value, 3),
      "V =", round(sqrt(ct$statistic / (sum(m) * (min(dim(m)) - 1))), 3), "\n") }
print(round(prop.table(margin.table(tB, c(1, 3)), 2), 2)); print(round(prop.table(margin.table(tB, c(2, 3)), 2), 2))

oe_plot <- function(r1, r2, cells, ylab, file, h) {
  d <- rbind(data.frame(r1[, c("config", "ratio", "result")], base = "First-order (independence)"),
             data.frame(r2[, c("config", "ratio", "result")], base = "Second-order (all two-way associations)"))
  d$result[d$result == "-"] <- "Not significant"
  d$config <- factor(d$config, levels = r1$config[order(r1$ratio)]); d$apriori <- d$config %in% cells
  p <- ggplot(d, aes(ratio, config, colour = result)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_point(aes(size = apriori), show.legend = c(size = FALSE)) + scale_size_manual(values = c(`FALSE` = 1.8, `TRUE` = 3.6)) +
    facet_wrap(~ base) + scale_x_log10() +
    scale_colour_manual(values = c(Type = "#C0504D", Antitype = "#1F6FB2", "Not significant" = "#B8BEC6")) +
    labs(x = "Observed / expected (log scale; exploratory Holm-adjusted tests)", y = ylab, colour = NULL) +
    theme(legend.position = "top", axis.text.y = element_text(size = 7))
  save_fig(p, file, 8.5, h)
}
oe_plot(h1B1, h1B2, h1_cells, paste0(paste(h1_items, collapse = "."), " (large point = a-priori)"), "Fig6_H1_CFA.png", 6)
oe_plot(h2B1, h2B2, h2_cells, "Profile.Gender.Age (large points = a-priori)", "Fig7_H2_CFA.png", 7)

writeLines(capture.output(sessionInfo()), "tables/sessionInfo.txt")
cat("Done.\n")
