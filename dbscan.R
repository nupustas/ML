library(dbscan)
library(cluster)
library(aricode)
library(Rtsne)

# 1. Duomenu ikelimas
meta      <- read.csv("bendras_meta_id_class.csv", stringsAsFactors = FALSE)
X_orig    <- as.matrix(read.csv("erdve_originali.csv"))
X_pca_5d  <- as.matrix(read.csv("erdve_pca_5d.csv"))
X_pca_2d  <- as.matrix(read.csv("erdve_pca_2d.csv"))
X_tsne_2d <- as.matrix(read.csv("erdve_tsne_2d.csv"))
imtys_80  <- readRDS("stabilumo_imtys_80proc.rds")

erdves <- list(
  "Originali (28D)" = X_orig,
  "PCA 5D"          = X_pca_5d,
  "PCA 2D"          = X_pca_2d,
  "t-SNE 2D"        = X_tsne_2d
)

# 2. Kelio (knee) grafikai ir parametru perrinkimas
bazinis_eps <- sapply(erdves, function(X) {
  round(as.numeric(quantile(kNNdist(X, k = 10), probs = 0.7857)), 3)
})

par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
for (pav in names(erdves)) {
  d <- sort(kNNdist(erdves[[pav]], k = 10))
  y_riba <- quantile(d, 0.97)
  plot(d, type = "l", ylim = c(0, y_riba), lwd = 1.5,
       main = paste("Kelio grafikas (k=10):", pav),
       xlab = "Taškai (surikiuoti)", ylab = "10-NN atstumas")
  abline(h = bazinis_eps[pav], col = "red", lty = 2, lwd = 1.5)
  legend("topleft", legend = paste("Bazinis eps =", bazinis_eps[pav]), col = "red", lty = 2, bty = "n")
  grid()
}
par(mfrow = c(1, 1))

daugikliai <- c(0.50, 0.65, 0.80, 1.00, 1.25)
minPts_sarasas <- c(5, 10, 15, 20)

visas_tinklelis <- do.call(rbind, lapply(names(erdves), function(pav) {
  X <- erdves[[pav]]
  do.call(rbind, lapply(minPts_sarasas, function(mp) {
    do.call(rbind, lapply(daugikliai, function(m) {
      ep <- round(bazinis_eps[pav] * m, 3)
      cl <- dbscan(X, eps = ep, minPts = mp)$cluster
      dydziai_vec <- as.numeric(sort(table(cl[cl > 0]), decreasing = TRUE))
      k_sk <- length(dydziai_vec)
      antras_dydis <- if (k_sk >= 2) dydziai_vec[2] else 0
      triuksmas <- round(100 * mean(cl == 0), 1)
      dydz <- if (k_sk == 0) "0" else paste(head(dydziai_vec, 3), collapse = "/")
      
      data.frame(Erdve = pav, minPts = mp, eps = ep,
                 Klasteriai = k_sk, Triuksmas_proc = triuksmas,
                 Antras_klasteris = antras_dydis, Top3_dydziai = dydz)
    }))
  }))
}))

print(visas_tinklelis[, -6], row.names = FALSE)

geriausi_deriniai <- do.call(rbind, lapply(names(erdves), function(pav) {
  sub <- subset(visas_tinklelis, Erdve == pav & Klasteriai >= 2 & Klasteriai <= 12 & Triuksmas_proc < 45)
  if (nrow(sub) == 0) sub <- subset(visas_tinklelis, Erdve == pav & Klasteriai >= 2)
  sub <- sub[order(-sub$Antras_klasteris, sub$Triuksmas_proc), ]
  sub[1, -6]
}))

print(geriausi_deriniai, row.names = FALSE)

spalvos <- c("5" = "black", "10" = "steelblue", "15" = "darkorange", "20" = "firebrick")
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
for (pav in names(erdves)) {
  sub <- subset(visas_tinklelis, Erdve == pav)
  plot(NULL, xlim = range(sub$eps), ylim = c(0, max(c(50, sub$Triuksmas_proc + 5))),
       main = paste("Triukšmas pagal eps ir minPts:", pav),
       xlab = "Spindulys (eps)", ylab = "Triukšmo dalis (%)")
  grid()
  for (mp in minPts_sarasas) {
    s_mp <- subset(sub, minPts == mp)
    lines(s_mp$eps, s_mp$Triuksmas_proc, type = "b", pch = 19, lwd = 1.5, col = spalvos[as.character(mp)])
  }
  legend("topright", legend = paste("minPts =", minPts_sarasas),
         col = spalvos, lty = 1, pch = 19, cex = 0.8, bty = "n")
}
par(mfrow = c(1, 1))

# 3. Kokybes matu ir stabilumo funkcijos
vidiniai_matai <- function(X, zymos) {
  valid <- zymos > 0
  Xv <- X[valid, , drop = FALSE]
  zv <- as.integer(factor(zymos[valid]))
  k <- length(unique(zv))
  n <- nrow(Xv)
  
  if (k < 2 || k >= n) {
    return(data.frame(Klasteriu_sk = k, Triuksmo_proc = round(100 * mean(!valid), 2),
                      Silhouette = NA, CH = NA, DB = NA))
  }
  
  sil <- mean(silhouette(zv, dist(Xv))[, 3])
  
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
    Klasteriu_sk  = k,
    Triuksmo_proc = round(100 * mean(!valid), 2),
    Silhouette    = round(sil, 4),
    CH            = round(CH, 2),
    DB            = round(DB, 4)
  )
}

jaccard_index <- function(c1, c2) {
  same1 <- outer(c1, c1, "==")
  same2 <- outer(c2, c2, "==")
  idx <- upper.tri(same1)
  sum(same1[idx] & same2[idx]) / sum(same1[idx] | same2[idx])
}

isoriniai_matai <- function(zymos_orig, zymos_sumazinta) {
  data.frame(
    ARI     = round(ARI(zymos_orig, zymos_sumazinta), 4),
    NMI     = round(NMI(zymos_orig, zymos_sumazinta), 4),
    Jaccard = round(jaccard_index(zymos_orig, zymos_sumazinta), 4)
  )
}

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
    
    if (erdves_pav == "PCA 5D") {
      X_sub <- prcomp(X_sub, center = TRUE, scale. = FALSE)$x[, 1:5]
    } else if (erdves_pav == "PCA 2D") {
      X_sub <- prcomp(X_sub, center = TRUE, scale. = FALSE)$x[, 1:2]
    } else if (erdves_pav == "t-SNE 2D") {
      set.seed(145042)
      X_sub <- Rtsne(X_sub, dims = 2, perplexity = 30, max_iter = 1000,
                     theta = 0.5, pca = FALSE, check_duplicates = FALSE, verbose = FALSE)$Y
    }
    
    rez[[i]] <- data.frame(id = meta$object_id[idx], cl = klasterizavimo_fn(X_sub))
  }
  
  ari_v <- nmi_v <- jac_v <- c()
  for (a in 1:(N - 1)) {
    for (b in (a + 1):N) {
      bendri <- merge(rez[[a]], rez[[b]], by = "id")
      ari_v <- c(ari_v, ARI(bendri$cl.x, bendri$cl.y))
      nmi_v <- c(nmi_v, NMI(bendri$cl.x, bendri$cl.y))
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

# 4. Galutinis klasterizavimas ir kokybes matai
dbscan_params <- list(
  "Originali (28D)" = list(eps = 2.773, minPts = 20),
  "PCA 5D"          = list(eps = 0.900, minPts = 10),
  "PCA 2D"          = list(eps = 0.157, minPts = 20),
  "t-SNE 2D"        = list(eps = 1.974, minPts = 5)
)

klasteriai_visose <- lapply(names(erdves), function(pav) {
  p <- dbscan_params[[pav]]
  dbscan(erdves[[pav]], eps = p$eps, minPts = p$minPts)$cluster
})
names(klasteriai_visose) <- names(erdves)

lentele_kokybe <- do.call(rbind, lapply(names(erdves), function(pav) {
  p <- dbscan_params[[pav]]
  vid <- vidiniai_matai(erdves[[pav]], klasteriai_visose[[pav]])
  isor <- if (pav == "Originali (28D)") {
    data.frame(ARI = 1, NMI = 1, Jaccard = 1)
  } else {
    isoriniai_matai(klasteriai_visose[["Originali (28D)"]], klasteriai_visose[[pav]])
  }
  cbind(Erdve = pav, eps = p$eps, minPts = p$minPts, vid, isor)
}))

print(lentele_kokybe, row.names = FALSE)

# 5. Klasteriu vizualizacija
palete <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628", "#F781BF", "#1B9E77", "#D95F02")
pav_antrastes <- c(
  "Originali (28D)" = "Originali (28D) [PCA 2D proj.]",
  "PCA 5D"          = "PCA 5D [PCA 2D proj.]",
  "PCA 2D"          = "PCA 2D",
  "t-SNE 2D"        = "t-SNE 2D"
)

pca_xlim <- quantile(X_pca_2d[, 1], probs = c(0.015, 0.985))
pca_ylim <- quantile(X_pca_2d[, 2], probs = c(0.015, 0.985))

par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
for (pav in names(erdves)) {
  cl <- klasteriai_visose[[pav]]
  koord <- if (pav == "t-SNE 2D") X_tsne_2d else X_pca_2d
  x_lim <- if (pav == "t-SNE 2D") range(koord[, 1]) else pca_xlim
  y_lim <- if (pav == "t-SNE 2D") range(koord[, 2]) else pca_ylim
  x_lab <- if (pav == "t-SNE 2D") "t-SNE 1" else "PC 1"
  y_lab <- if (pav == "t-SNE 2D") "t-SNE 2" else "PC 2"
  
  sil_val <- lentele_kokybe$Silhouette[lentele_kokybe$Erdve == pav]
  k_val   <- lentele_kokybe$Klasteriu_sk[lentele_kokybe$Erdve == pav]
  sub_title <- paste0(pav_antrastes[pav], "\nk=", k_val, ", Sil=", sil_val)
  
  plot(koord[cl == 0, 1], koord[cl == 0, 2], pch = 4, cex = 0.5, col = "grey70",
       xlim = x_lim, ylim = y_lim,
       main = sub_title, xlab = x_lab, ylab = y_lab, cex.main = 0.95)
  grid()
  
  kl_id <- sort(unique(cl[cl > 0]))
  for (j in seq_along(kl_id)) {
    idx <- cl == kl_id[j]
    spalva <- palete[(j - 1) %% length(palete) + 1]
    points(koord[idx, 1], koord[idx, 2], pch = 16, cex = 0.65, col = spalva)
  }
}
par(mfrow = c(1, 1))

# 6. Stabilumo vertinimas
stab_rezultatai <- lapply(names(erdves), function(pav) {
  p <- dbscan_params[[pav]]
  fn <- function(X_sub) dbscan(X_sub, eps = p$eps, minPts = p$minPts)$cluster
  vertinti_stabiluma(pav, fn)
})
names(stab_rezultatai) <- names(erdves)

lentele_stabilumas <- do.call(rbind, lapply(names(erdves), function(pav) {
  cbind(Erdve = pav, stab_rezultatai[[pav]]$suvestine)
}))

print(lentele_stabilumas, row.names = FALSE)

ari_matrica <- sapply(stab_rezultatai, function(x) x$visos_poros_ari)
boxplot(ari_matrica, col = c("#AED6F1", "#A9DFBF", "#F9E79F", "#F5B7B1"),
        main = "DBSCAN klasterių stabilumas (ARI pasiskirstymas, 80% imtys)",
        ylab = "Adjusted Rand Index (ARI)", xlab = "Erdvė", ylim = c(0, 1))
grid()
