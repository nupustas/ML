paketai <- c("cluster", "aricode", "Rtsne")
truksta <- paketai[!vapply(paketai, requireNamespace, logical(1), quietly = TRUE)]
if (length(truksta)) {
  stop("Truksta R paketu: ", paste(truksta, collapse = ", "),
       ". Pirma karta paleisk: install.packages(c('cluster','aricode','Rtsne'))")
}

failai <- c(
  "bendras_meta_id_class.csv", "erdve_originali.csv",
  "erdve_pca_5d.csv", "erdve_pca_2d.csv", "erdve_tsne_2d.csv",
  "stabilumo_imtys_80proc.rds"
)
trukstami_failai <- failai[!file.exists(failai)]
if (length(trukstami_failai)) {
  stop("Failu nerasta darbo aplanke ", getwd(), ": ",
       paste(trukstami_failai, collapse = ", "))
}

meta      <- read.csv("bendras_meta_id_class.csv", stringsAsFactors = FALSE)
X_orig    <- as.matrix(read.csv("erdve_originali.csv"))
X_pca_5d  <- as.matrix(read.csv("erdve_pca_5d.csv"))
X_pca_2d  <- as.matrix(read.csv("erdve_pca_2d.csv"))
X_tsne_2d <- as.matrix(read.csv("erdve_tsne_2d.csv"))
imtys_80  <- readRDS("stabilumo_imtys_80proc.rds")


stopifnot(nrow(meta) == 3957L,
          ncol(X_orig) == 28L,
          ncol(X_pca_5d) == 5L,
          ncol(X_pca_2d) == 2L,
          ncol(X_tsne_2d) == 2L,
          all(c("object_id", "class") %in% names(meta)),
          !anyDuplicated(meta$object_id),
          all(vapply(list(X_orig, X_pca_5d, X_pca_2d, X_tsne_2d),
                     nrow, integer(1)) == nrow(meta)))

erdves <- list(
  Originali = X_orig,
  PCA_5D = X_pca_5d,
  PCA_2D = X_pca_2d,
  tSNE_2D = X_tsne_2d
)
print(lapply(erdves, dim))

# ------------------------------------------------------------
# BENDROS FUNKCIJOS
# ------------------------------------------------------------


vidiniai_matai <- function(X, zymos) {
  valid <- zymos > 0
  Xv <- X[valid, , drop = FALSE]
  zv <- as.integer(factor(zymos[valid]))
  k <- length(unique(zv))
  n <- nrow(Xv)
  if (k < 2 || k >= n) {
    return(data.frame(Klasteriu_sk = k,
                      Triuksmo_proc = round(100 * mean(!valid), 2),
                      Silhouette = NA_real_, CH = NA_real_, DB = NA_real_))
  }
  sil <- mean(cluster::silhouette(zv, dist(Xv))[, 3])
  bendras_centras <- colMeans(Xv)
  centrai <- rowsum(Xv, zv) / as.vector(table(zv))
  dydziai <- as.vector(table(zv))
  S_i <- numeric(k)
  W <- 0
  for (i in seq_len(k)) {
    pts <- Xv[zv == i, , drop = FALSE]
    diffs <- sweep(pts, 2, centrai[i, ])
    sq_dists <- rowSums(diffs^2)
    W <- W + sum(sq_dists)
    S_i[i] <- mean(sqrt(sq_dists))
  }
  B <- sum(dydziai * rowSums(sweep(centrai, 2, bendras_centras)^2))
  CH <- (B / (k - 1)) / (W / (n - k))
  M_ij <- as.matrix(dist(centrai))
  diag(M_ij) <- Inf
  R_ij <- outer(S_i, S_i, "+") / M_ij
  DB <- mean(apply(R_ij, 1, max))
  data.frame(
    Klasteriu_sk = k,
    Triuksmo_proc = round(100 * mean(!valid), 2),
    Silhouette = round(sil, 4),
    CH = round(CH, 2),
    DB = round(DB, 4)
  )
}


jaccard_greitas <- function(z1, z2) {
  lentele <- table(z1, z2)
  poros <- function(n) sum(n * (n - 1) / 2)
  bendros <- poros(lentele)
  p1 <- poros(rowSums(lentele))
  p2 <- poros(colSums(lentele))
  vardiklis <- p1 + p2 - bendros
  if (vardiklis == 0) return(NA_real_)
  bendros / vardiklis
}
jaccard_index <- jaccard_greitas


robust_scale_mat <- function(M) {
  apply(M, 2, function(col) {
    s <- IQR(col)
    if (s == 0) col - median(col) else (col - median(col)) / s
  })
}

vertinti_stabiluma <- function(erdves_pav, klasterizavimo_fn) {
  N <- length(imtys_80)
  rez <- vector("list", N)
  for (i in seq_len(N)) {
    idx <- imtys_80[[i]]
    X_sub <- robust_scale_mat(X_orig[idx, , drop = FALSE])
    if (erdves_pav == "PCA_5D") {
      X_sub <- prcomp(X_sub, center = TRUE, scale. = FALSE)$x[, 1:5]
    } else if (erdves_pav == "PCA_2D") {
      X_sub <- prcomp(X_sub, center = TRUE, scale. = FALSE)$x[, 1:2]
    } else if (erdves_pav == "tSNE_2D") {
      set.seed(145042)
      X_sub <- Rtsne::Rtsne(
        X_sub, dims = 2, perplexity = 30, max_iter = 1000,
        theta = 0.5, pca = FALSE, check_duplicates = FALSE, verbose = FALSE
      )$Y
    }
    rez[[i]] <- data.frame(id = meta$object_id[idx], cl = klasterizavimo_fn(X_sub))
  }
  ari_v <- nmi_v <- jac_v <- c()
  for (a in seq_len(N - 1)) {
    for (b in (a + 1):N) {
      bendri <- merge(rez[[a]], rez[[b]], by = "id")
      ari_v <- c(ari_v, aricode::ARI(bendri$cl.x, bendri$cl.y))
      nmi_v <- c(nmi_v, aricode::NMI(bendri$cl.x, bendri$cl.y))
      jac_v <- c(jac_v, jaccard_index(bendri$cl.x, bendri$cl.y))
    }
  }
  list(
    suvestine = data.frame(
      Stab_ARI_vid = round(mean(ari_v), 4), Stab_ARI_sd = round(sd(ari_v), 4),
      Stab_NMI_vid = round(mean(nmi_v), 4), Stab_NMI_sd = round(sd(nmi_v), 4),
      Stab_Jac_vid = round(mean(jac_v), 4), Stab_Jac_sd = round(sd(jac_v), 4)
    ),
    visos_poros_ari = ari_v
  )
}

hierarchinis_k3 <- function(X) {
  hc <- hclust(dist(X), method = "ward.D2")
  cutree(hc, k = 3)
}
hierarchinis_k5 <- function(X) {
  hc <- hclust(dist(X), method = "ward.D2")
  cutree(hc, k = 5)
}
hierarchinis_k6 <- function(X) {
  hc <- hclust(dist(X), method = "ward.D2")
  cutree(hc, k = 6)
}
hierarchinis_average_k3 <- function(X) {
  hc <- hclust(dist(X), method = "average")
  cutree(hc, k = 3)
}

# ============================================================
# 1 SKYRIUS - ORIGINALI 28D ERDVE, WARD.D2, k=2..10
# ============================================================
D_orig <- dist(X_orig, method = "euclidean")
hc_orig <- hclust(D_orig, method = "ward.D2")
set.seed(42)
sil_idx <- sample(seq_len(nrow(X_orig)), 1200)
D_sil <- dist(X_orig[sil_idx, , drop = FALSE])

rez_orig_ward <- data.frame()
for (k in 2:10) {
  zymos <- cutree(hc_orig, k = k)
  zymos_sil <- zymos[sil_idx]
  sil <- if (length(unique(zymos_sil)) < 2) {
    NA_real_
  } else {
    mean(cluster::silhouette(as.integer(factor(zymos_sil)), D_sil)[, "sil_width"])
  }
  dydziai <- paste(sort(as.integer(table(zymos)), decreasing = TRUE),
                   collapse = " / ")
  rez_orig_ward <- rbind(rez_orig_ward, data.frame(
    k = k, Silhouette = round(sil, 4), Klasteriu_dydziai = dydziai
  ))
}
cat("\n=== 1. WARD ORIGINALI ===\n")
print(rez_orig_ward)
write.csv(rez_orig_ward, "rez_orig_ward.csv", row.names = FALSE)

# ============================================================
# 2 SKYRIUS - LINKAGE METODAI ORIGINALIOJE ERDVEJE
# ============================================================
metodai <- c("single", "complete", "average", "ward.D2")
rez_linkage <- data.frame()
for (metodas in metodai) {
  hc <- hclust(D_orig, method = metodas)
  for (k in 2:10) {
    zymos <- cutree(hc, k = k)
    dydziai <- sort(as.integer(table(zymos)), decreasing = TRUE)
    zymos_sil <- zymos[sil_idx]
    k_imtyje <- length(unique(zymos_sil))
    if (k_imtyje != k) {
      sil <- NA_real_
    } else {
      sil <- mean(cluster::silhouette(as.integer(factor(zymos_sil)),
                                      D_sil)[, "sil_width"])
    }
    rez_linkage <- rbind(rez_linkage, data.frame(
      Metodas = metodas, k = k, Silhouette = round(sil, 4),
      Didziausias = dydziai[1], Maziausias = min(dydziai),
      Klasteriai_imtyje = k_imtyje
    ))
  }
}
cat("\n=== 2. LINKAGE ===\n")
print(rez_linkage, row.names = FALSE)
write.csv(rez_linkage, "rez_linkage.csv", row.names = FALSE)


D_manhattan <- dist(X_orig, method = "manhattan")
D_sil_manhattan <- dist(X_orig[sil_idx, , drop = FALSE], method = "manhattan")
metodai_m <- c("single", "complete", "average")
rez_manhattan <- data.frame()
for (metodas in metodai_m) {
  hc <- hclust(D_manhattan, method = metodas)
  for (k in 2:6) {
    zymos <- cutree(hc, k = k)
    zymos_sil <- as.integer(factor(zymos[sil_idx]))
    if (length(unique(zymos_sil)) != k) {
      sil <- NA_real_
    } else {
      sil <- mean(cluster::silhouette(zymos_sil,
                                      D_sil_manhattan)[, "sil_width"])
    }
    dydziai <- sort(as.integer(table(zymos)), decreasing = TRUE)
    rez_manhattan <- rbind(rez_manhattan, data.frame(
      Metodas = metodas, Atstumas = "manhattan", k = k,
      Silhouette = round(sil, 4), Didziausias = dydziai[1],
      Maziausias = min(dydziai)
    ))
  }
}
cat("\n=== 2. MANHATTAN ===\n")
print(rez_manhattan, row.names = FALSE)
write.csv(rez_manhattan, "rez_manhattan.csv", row.names = FALSE)

# ============================================================
# 3 SKYRIUS - PCA 5D, PCA 2D, t-SNE 2D (4 METODAI, k=2..10)
# ============================================================
tirti_sumazinta <- function(X, sil_idx, metodai = c("single", "complete", "average", "ward.D2")) {
  D <- dist(X, method = "euclidean")
  D_sil_X <- dist(X[sil_idx, , drop = FALSE])
  rezultatai <- data.frame()
  for (metodas in metodai) {
    hc <- hclust(D, method = metodas)
    for (k in 2:10) {
      zymos <- cutree(hc, k = k)
      zymos_sil <- zymos[sil_idx]
      k_imtyje <- length(unique(zymos_sil))
      if (k_imtyje != k) {
        sil <- NA_real_
      } else {
        sil <- mean(cluster::silhouette(as.integer(factor(zymos_sil)),
                                        D_sil_X)[, "sil_width"])
      }
      dydziai <- sort(as.integer(table(zymos)), decreasing = TRUE)
      rezultatai <- rbind(rezultatai, data.frame(
        Metodas = metodas, k = k, Silhouette = round(sil, 4),
        Didziausias = dydziai[1], Maziausias = min(dydziai),
        Klasteriai_imtyje = k_imtyje
      ))
    }
  }
  rezultatai
}

rez_pca5 <- tirti_sumazinta(X_pca_5d, sil_idx)
cat("\n=== 3.1 PCA 5D ===\n")
print(rez_pca5, row.names = FALSE)
write.csv(rez_pca5, "rez_pca5.csv", row.names = FALSE)

rez_pca2 <- tirti_sumazinta(X_pca_2d, sil_idx)
cat("\n=== 3.2 PCA 2D ===\n")
print(rez_pca2, row.names = FALSE)
write.csv(rez_pca2, "rez_pca2.csv", row.names = FALSE)

rez_tsne <- tirti_sumazinta(X_tsne_2d, sil_idx)
cat("\n=== 3.3 t-SNE 2D ===\n")
print(rez_tsne, row.names = FALSE)
write.csv(rez_tsne, "rez_tsne.csv", row.names = FALSE)

# ============================================================
# 4.1 SKYRIUS - 8 MODELIU VIDINIAI MATAI (VISI 3957 OBJEKTAI)
# ============================================================
kandidatai <- data.frame(
  Erdve = c("Originali", "Originali", "PCA_5D", "PCA_5D",
            "PCA_2D", "PCA_2D", "tSNE_2D", "tSNE_2D"),
  Metodas = c("ward.D2", "ward.D2", "ward.D2", "ward.D2",
              "ward.D2", "ward.D2", "average", "ward.D2"),
  k = c(3, 6, 3, 6, 5, 6, 3, 3)
)
rez_kokybe <- data.frame()
for (i in seq_len(nrow(kandidatai))) {
  pav <- kandidatai$Erdve[i]
  metodas <- kandidatai$Metodas[i]
  k <- kandidatai$k[i]
  X <- erdves[[pav]]
  hc <- hclust(dist(X), method = metodas)
  zymos <- cutree(hc, k = k)
  matai <- vidiniai_matai(X, zymos)
  rez_kokybe <- rbind(rez_kokybe, data.frame(
    Erdve = pav, Metodas = metodas, k = k,
    Silhouette = matai$Silhouette, CH = matai$CH, DB = matai$DB
  ))
}
cat("\n=== 4.1 KOKYBE ===\n")
print(rez_kokybe, row.names = FALSE)
write.csv(rez_kokybe, "rez_kokybe.csv", row.names = FALSE)

# ============================================================
# 4.2 SKYRIUS - ISORINIAI MATAI, ATSKAITOS ORIGINALI k3 IR k6
# ============================================================
hc_ref <- hclust(dist(X_orig), method = "ward.D2")
ref_k3 <- cutree(hc_ref, k = 3)
ref_k6 <- cutree(hc_ref, k = 6)
rez_isoriniai <- data.frame()
for (i in seq_len(nrow(kandidatai))) {
  pav <- kandidatai$Erdve[i]
  metodas <- kandidatai$Metodas[i]
  k <- kandidatai$k[i]
  hc <- hclust(dist(erdves[[pav]]), method = metodas)
  zymos <- cutree(hc, k = k)
  rez_isoriniai <- rbind(rez_isoriniai, data.frame(
    Erdve = pav, Metodas = metodas, k = k,
    ARI_k3 = round(aricode::ARI(ref_k3, zymos), 4),
    NMI_k3 = round(aricode::NMI(ref_k3, zymos), 4),
    Jaccard_k3 = round(jaccard_greitas(ref_k3, zymos), 4),
    ARI_k6 = round(aricode::ARI(ref_k6, zymos), 4),
    NMI_k6 = round(aricode::NMI(ref_k6, zymos), 4),
    Jaccard_k6 = round(jaccard_greitas(ref_k6, zymos), 4)
  ))
}
cat("\n=== 4.2 ISORINIAI MATAI ===\n")
print(rez_isoriniai, row.names = FALSE)
write.csv(rez_isoriniai, "rez_isoriniai.csv", row.names = FALSE)

# ============================================================
# 5 SKYRIUS - 10 x 80 % IMCIU STABILUMO TYRIMAS
# ============================================================
SKAICIUOTI_STABILUMA <- TRUE

if (SKAICIUOTI_STABILUMA) {
  cat("\n=== 5. STABILUMAS - gali ilgai uztrukti ===\n")
  stab_orig_k3 <- vertinti_stabiluma("Originali", hierarchinis_k3)
  print(stab_orig_k3$suvestine)
  stab_orig_k6 <- vertinti_stabiluma("Originali", hierarchinis_k6)
  print(stab_orig_k6$suvestine)
  stab_pca5 <- vertinti_stabiluma("PCA_5D", hierarchinis_k6)
  stab_pca2_k5 <- vertinti_stabiluma("PCA_2D", hierarchinis_k5)
  stab_pca2_k6 <- vertinti_stabiluma("PCA_2D", hierarchinis_k6)
  stab_tsne_avg <- vertinti_stabiluma("tSNE_2D", hierarchinis_average_k3)
  stab_tsne_ward <- vertinti_stabiluma("tSNE_2D", hierarchinis_k3)
  stab_pca5_k3 <- vertinti_stabiluma("PCA_5D", hierarchinis_k3)
  
  
  rez_stabilumas <- rbind(
    data.frame(Modelis = "PCA5_Ward_k6", stab_pca5$suvestine),
    data.frame(Modelis = "PCA2_Ward_k5", stab_pca2_k5$suvestine),
    data.frame(Modelis = "PCA2_Ward_k6", stab_pca2_k6$suvestine),
    data.frame(Modelis = "tSNE_Average_k3", stab_tsne_avg$suvestine),
    data.frame(Modelis = "tSNE_Ward_k3", stab_tsne_ward$suvestine)
  )
  cat("\n=== 5. STABILUMO SUVESTINE ===\n")
  print(rez_stabilumas, row.names = FALSE)
  write.csv(rez_stabilumas, "rez_stabilumas.csv", row.names = FALSE)
  
  
  rez_stabilumas_visi <- rbind(
    data.frame(Modelis = "Originali_Ward_k3", stab_orig_k3$suvestine),
    data.frame(Modelis = "Originali_Ward_k6", stab_orig_k6$suvestine),
    data.frame(Modelis = "PCA5_Ward_k3", stab_pca5_k3$suvestine),
    rez_stabilumas
  )
  print(rez_stabilumas_visi, row.names = FALSE)
  write.csv(rez_stabilumas_visi,
            "rez_stabilumas_visi.csv", row.names = FALSE)
}

# ============================================================
# 6 SKYRIUS - 9 GRAFIKAI
# ============================================================
dir.create("grafikai", showWarnings = FALSE)

# 6.1 Originalios 28D erdves dendrograma
png("grafikai/dendrograma_originali.png", width = 2000, height = 1100, res = 160)
plot(hc_orig, labels = FALSE, hang = -1,
     main = "Hierarchinis klasterizavimas - originali 28D",
     xlab = "Objektai", ylab = "Jungimo aukstis", sub = "")
rect.hclust(hc_orig, k = 6, border = 2:7)
dev.off()

# 6.2 PCA 5D dendrograma
hc_pca5 <- hclust(dist(X_pca_5d), method = "ward.D2")
png("grafikai/dendrograma_pca5.png", width = 2000, height = 1100, res = 160)
plot(hc_pca5, labels = FALSE, hang = -1,
     main = "Hierarchinis klasterizavimas - PCA 5D",
     xlab = "Objektai", ylab = "Jungimo aukstis", sub = "")
rect.hclust(hc_pca5, k = 6, border = 2:7)
dev.off()

# 6.3 PCA 2D dendrograma
hc_pca2 <- hclust(dist(X_pca_2d), method = "ward.D2")
png("grafikai/dendrograma_pca2.png", width = 2000, height = 1100, res = 160)
plot(hc_pca2, labels = FALSE, hang = -1,
     main = "Hierarchinis klasterizavimas - PCA 2D",
     xlab = "Objektai", ylab = "Jungimo aukstis", sub = "")
rect.hclust(hc_pca2, k = 5, border = 2:6)
dev.off()

# 6.4 t-SNE 2D dendrograma
hc_tsne <- hclust(dist(X_tsne_2d), method = "average")
png("grafikai/dendrograma_tsne.png", width = 2000, height = 1100, res = 160)
plot(hc_tsne, labels = FALSE, hang = -1,
     main = "Hierarchinis klasterizavimas - t-SNE 2D",
     xlab = "Objektai", ylab = "Jungimo aukstis", sub = "")
rect.hclust(hc_tsne, k = 3, border = 2:4)
dev.off()


zymos_orig <- cutree(hc_orig, k = 6)
zymos_pca5 <- cutree(hc_pca5, k = 6)
zymos_pca2 <- cutree(hc_pca2, k = 5)
zymos_tsne <- cutree(hc_tsne, k = 3)


braizyti_pca_projekcija <- function(zymos, vardas, failas) {
  n <- length(unique(zymos))
  spalvos <- grDevices::hcl.colors(n, "Dark 3")
  tasku_spalvos <- grDevices::adjustcolor(spalvos[zymos], alpha.f = 0.5)
  png(failas, width = 2000, height = 900, res = 150)
  par(mfrow = c(1, 2))
  plot(X_pca_2d[, 1], X_pca_2d[, 2], col = tasku_spalvos,
       pch = 16, cex = 0.5, main = paste(vardas, "- visi objektai"),
       xlab = "PC1", ylab = "PC2")
  plot(X_pca_2d[, 1], X_pca_2d[, 2], col = tasku_spalvos,
       pch = 16, cex = 0.5,
       xlim = quantile(X_pca_2d[, 1], c(0.01, 0.99)),
       ylim = quantile(X_pca_2d[, 2], c(0.01, 0.99)),
       main = paste(vardas, "- priartinta"),
       xlab = "PC1", ylab = "PC2")
  par(mfrow = c(1, 1))
  dev.off()
}


braizyti_pca_projekcija(zymos_orig, "Originali 28D",
                        "grafikai/klasteriai_originali.png")


braizyti_pca_projekcija(zymos_pca5, "PCA 5D",
                        "grafikai/klasteriai_pca5.png")


braizyti_pca_projekcija(zymos_pca2, "PCA 2D",
                        "grafikai/klasteriai_pca2.png")


spalvos_tsne <- grDevices::hcl.colors(3, "Dark 3")
tasku_spalvos_tsne <- grDevices::adjustcolor(
  spalvos_tsne[zymos_tsne], alpha.f = 0.6
)
dydziai_tsne <- table(zymos_tsne)
png("grafikai/klasteriai_tsne.png", width = 2000, height = 900, res = 150)
par(mfrow = c(1, 2))
plot(X_tsne_2d[, 1], X_tsne_2d[, 2], col = tasku_spalvos_tsne,
     pch = 16, cex = 0.6, main = "t-SNE 2D - klasteriai",
     xlab = "t-SNE 1", ylab = "t-SNE 2")
legend("topright",
       legend = paste0("Klasteris ", 1:3,
                       " (n=", as.integer(dydziai_tsne), ")"),
       col = spalvos_tsne, pch = 16, cex = 0.8, bg = "white")
plot(X_pca_2d[, 1], X_pca_2d[, 2], col = tasku_spalvos_tsne,
     pch = 16, cex = 0.6,
     xlim = quantile(X_pca_2d[, 1], c(0.01, 0.99)),
     ylim = quantile(X_pca_2d[, 2], c(0.01, 0.99)),
     main = "t-SNE klasteriai - PCA 2D projekcija",
     xlab = "PC1", ylab = "PC2")
par(mfrow = c(1, 1))
dev.off()

# 6.9 Silhouette ir stabilumo ARI grafikas
pavadinimai <- c("Originali\nWard k=6", "PCA 5D\nWard k=6",
                 "PCA 2D\nWard k=5", "t-SNE 2D\nAverage k=3")
sil_reiksmes <- c(0.0936, 0.1807, 0.9842, 0.4786)
ari_reiksmes <- c(0.8784, 0.3299, 1.0000, 0.9339)
spalvos <- c("#4477AA", "#66CCEE", "#228833", "#CC6677")
png("grafikai/modeliu_palyginimas.png", width = 2000, height = 900, res = 150)
par(mfrow = c(1, 2), mar = c(7, 4, 4, 1))
bp1 <- barplot(sil_reiksmes, names.arg = pavadinimai, col = spalvos,
               ylim = c(0, 1.1), main = "Silhouette palyginimas",
               ylab = "Silhouette", las = 2, cex.names = 0.8)
text(bp1, sil_reiksmes, labels = round(sil_reiksmes, 4), pos = 3)
bp2 <- barplot(ari_reiksmes, names.arg = pavadinimai, col = spalvos,
               ylim = c(0, 1.1), main = "Klasteriu stabilumas",
               ylab = "Vidutinis ARI", las = 2, cex.names = 0.8)
text(bp2, ari_reiksmes, labels = round(ari_reiksmes, 4), pos = 3)
dev.off()

# ============================================================
# 7.1 SKYRIUS - KLASTERIU IR KLASIU PALYGINIMAS
# ============================================================
modeliu_zymos <- list(
  Originali_Ward_k6 = zymos_orig,
  PCA5_Ward_k6 = zymos_pca5,
  PCA2_Ward_k5 = zymos_pca2,
  tSNE_Average_k3 = zymos_tsne
)
print(names(meta))
print(table(meta$class))
stopifnot(nrow(meta) == nrow(X_orig))
for (pav in names(modeliu_zymos)) {
  cat("\n========================\n")
  cat("MODELIS:", pav, "\n")
  lentele <- table(Klasteris = modeliu_zymos[[pav]], Klase = meta$class)
  print(lentele)
  cat("\nKlasiu procentai klasteriuose:\n")
  print(round(prop.table(lentele, 1) * 100, 2))
}

# ============================================================
# 7.2 SKYRIUS - ARI, NMI, PURITY SU TIKROSIOMIS KLASEMIS
# ============================================================
tikros_klases <- as.integer(factor(meta$class))
rez_klases <- data.frame()
for (pav in names(modeliu_zymos)) {
  zymos <- modeliu_zymos[[pav]]
  lentele <- table(zymos, tikros_klases)
  purity <- sum(apply(lentele, 1, max)) / length(zymos)
  rez_klases <- rbind(rez_klases, data.frame(
    Modelis = pav,
    ARI = round(aricode::ARI(zymos, tikros_klases), 4),
    NMI = round(aricode::NMI(zymos, tikros_klases), 4),
    Purity = round(purity, 4)
  ))
}
cat("\n=== 7.2 KLASIU ATITIKIMAS ===\n")
print(rez_klases, row.names = FALSE)
write.csv(rez_klases, "rez_klases.csv", row.names = FALSE)

# ============================================================
# 7.3 SKYRIUS - t-SNE AVERAGE k=3 KLASTERIU POZYMIAI
# ============================================================
klasteriai <- factor(zymos_tsne)
X <- X_orig
eta2 <- sapply(seq_len(ncol(X)), function(j) {
  x <- X[, j]
  bendras_vidurkis <- mean(x)
  grupiu_vidurkiai <- tapply(x, klasteriai, mean)
  grupiu_dydziai <- table(klasteriai)
  SS_tarp <- sum(as.numeric(grupiu_dydziai) *
                   (grupiu_vidurkiai - bendras_vidurkis)^2)
  SS_viso <- sum((x - bendras_vidurkis)^2)
  if (SS_viso == 0) return(NA_real_)
  SS_tarp / SS_viso
})
rez_pozymiai <- data.frame(Pozymis = colnames(X), Eta2 = round(eta2, 4))
rez_pozymiai <- rez_pozymiai[order(-rez_pozymiai$Eta2), ]
cat("\n=== 7.3 TOP 10 POZYMIU ===\n")
print(head(rez_pozymiai, 10))
write.csv(rez_pozymiai, "rez_pozymiai_tsne.csv", row.names = FALSE)
top5 <- head(rez_pozymiai$Pozymis, 5)
profiliai <- aggregate(
  as.data.frame(X[, top5, drop = FALSE]),
  by = list(Klasteris = klasteriai), FUN = median
)
profiliai[, -1] <- round(profiliai[, -1], 3)
cat("\n=== 7.3 KLASTERIU MEDIANOS (MASTELIUOTOS) ===\n")
print(profiliai)
write.csv(profiliai, "rez_klasteriu_profiliai.csv", row.names = FALSE)

# ============================================================
# 7.4 SKYRIUS - VISU OBJEKTU GALUTINES ZYMOS
# ============================================================
galutiniai_klasteriai <- data.frame(
  object_id = meta$object_id,
  class = meta$class,
  Originali_Ward_k6 = zymos_orig,
  PCA5_Ward_k6 = zymos_pca5,
  PCA2_Ward_k5 = zymos_pca2,
  tSNE_Average_k3 = zymos_tsne
)
stopifnot(nrow(galutiniai_klasteriai) == 3957,
          !anyDuplicated(galutiniai_klasteriai$object_id))
write.csv(galutiniai_klasteriai,
          "hierarchinis_galutiniai_klasteriai.csv", row.names = FALSE)
cat("\n=== 7.4 GALUTINIAI KLASTERIAI ===\n")
print(dim(galutiniai_klasteriai))
print(head(galutiniai_klasteriai))
cat("\nBAIGTA: CSV failai ir 9 PNG grafikai kataloge grafikai/.\n")