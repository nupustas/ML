#install.packages(c("aricode", "Rtsne", "dbscan"))
library(cluster)
library(aricode)
library(Rtsne)

meta       <- read.csv("bendras_meta_id_class.csv", stringsAsFactors = FALSE)
X_orig     <- as.matrix(read.csv("erdve_originali.csv"))
X_pca_5d   <- as.matrix(read.csv("erdve_pca_5d.csv"))
X_pca_2d   <- as.matrix(read.csv("erdve_pca_2d.csv"))
X_tsne_2d  <- as.matrix(read.csv("erdve_tsne_2d.csv"))
imtys_80   <- readRDS("stabilumo_imtys_80proc.rds")

erdves <- list(
  Originali = X_orig,
  PCA_5D    = X_pca_5d,
  PCA_2D    = X_pca_2d,
  tSNE_2D   = X_tsne_2d
)

# 1. BENDROS KOKYBĖS MATŲ FUNKCIJOS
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
  
  # Silhouette
  sil <- mean(silhouette(zv, dist(Xv))[, 3])
  
  # Calinski-Harabasz ir Davies-Bouldin
  bendras_centras <- colMeans(Xv)
  centrai <- rowsum(Xv, zv) / as.vector(table(zv))
  dydziai <- as.vector(table(zv))
  
  # Sklaida klasterių viduje ir tarp klasterių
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
  
  # Davies-Bouldin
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

# Jaccard indeksas dviem suskirstymams
jaccard_index <- function(c1, c2) {
  same1 <- outer(c1, c1, "==")
  same2 <- outer(c2, c2, "==")
  idx <- upper.tri(same1)
  sum(same1[idx] & same2[idx]) / sum(same1[idx] | same2[idx])
}

# Išoriniai matai (lyginant su originalios erdvės suskirstymu)
isoriniai_matai <- function(zymos_orig, zymos_sumazinta) {
  data.frame(
    ARI     = round(ARI(zymos_orig, zymos_sumazinta), 4),
    NMI     = round(NMI(zymos_orig, zymos_sumazinta), 4),
    Jaccard = round(jaccard_index(zymos_orig, zymos_sumazinta), 4)
  )
}

# 2. BENDRA STABILUMO FUNKCIJA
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

# ============================================================
# K-MEANS KLASTERIZAVIMAS
# ============================================================

# 0. NUSTATYMAI IR PATIKRA

stopifnot(exists("erdves"), exists("meta"), exists("imtys_80"),
          exists("vidiniai_matai"), exists("isoriniai_matai"),
          exists("vertinti_stabiluma"))

kmeans_katalogas <- "Kmeans_rezultatai"
dir.create(kmeans_katalogas, showWarnings = FALSE)
km_saugoti <- function(x, f) write.csv(x, file.path(kmeans_katalogas, f), row.names = FALSE)

km_erdviu_vardai <- c("Originali", "PCA_5D", "PCA_2D", "tSNE_2D")
km_n <- nrow(erdves$Originali)

stopifnot(all(km_erdviu_vardai %in% names(erdves)),
          all(vapply(erdves[km_erdviu_vardai], nrow, integer(1)) == nrow(meta)),
          !anyDuplicated(meta$object_id),
          length(imtys_80) == 10,
          all(unlist(imtys_80) %in% seq_len(km_n)))

cat("\nK-MEANS TYRIMAS | Objektai:", km_n, "\n")
print(sapply(erdves, dim))


# ============================================================
# 1. KLASTERIU SKAICIAUS TYRIMAS: ELBOW IR SILUETAS
# ============================================================

km_k_reiksmes <- 2:10
set.seed(2026)
km_silueto_indeksai <- sample(seq_len(km_n), min(1200L, km_n))
km_elbow_siluetas <- list()

for (erdve in km_erdviu_vardai) {
  X <- erdves[[erdve]]
  D_sil <- dist(X[km_silueto_indeksai, , drop = FALSE])
  rez <- list()
  
  for (k in km_k_reiksmes) {
    set.seed(42)
    mod <- kmeans(X, centers = k, nstart = 25, iter.max = 100,
                  algorithm = "Hartigan-Wong")
    z <- mod$cluster[km_silueto_indeksai]
    
    sil <- if (length(unique(z)) >= 2) {
      mean(cluster::silhouette(as.integer(factor(z)), D_sil)[, "sil_width"])
    } else NA_real_
    
    rez[[as.character(k)]] <- data.frame(
      Erdve = erdve, k = k, WSS = mod$tot.withinss,
      Silhouette = sil, Min_klasteris = min(table(mod$cluster))
    )
    cat(erdve, "| k =", k, "| WSS =", round(mod$tot.withinss, 2),
        "| Silhouette =", round(sil, 4), "\n")
  }
  km_elbow_siluetas[[erdve]] <- do.call(rbind, rez)
}

km_k_tyrimo_lentele <- do.call(rbind, km_elbow_siluetas)
rownames(km_k_tyrimo_lentele) <- NULL
km_saugoti(km_k_tyrimo_lentele, "kmeans_elbow_siluetas.csv")


# ============================================================
# 2. ELBOW IR SILUETO GRAFIKAI
# ============================================================

png(file.path(kmeans_katalogas, "kmeans_elbow_siluetas_grafikai.png"),
    width = 1800, height = 1800, res = 160)
par(mfrow = c(4, 2), mar = c(4, 4, 3, 1))

for (erdve in km_erdviu_vardai) {
  d <- km_elbow_siluetas[[erdve]]
  
  plot(d$k, d$WSS, type = "b", pch = 19, col = "steelblue",
       xlab = "Klasteriu skaicius k", ylab = "WSS",
       main = paste(erdve, "– Elbow"))
  grid()
  
  plot(d$k, d$Silhouette, type = "b", pch = 19, col = "tomato",
       xlab = "Klasteriu skaicius k", ylab = "Vidutinis Silhouette",
       main = paste(erdve, "– Silhouette"))
  grid()
}
dev.off()


# ============================================================
# 3. OPTIMALAUS k PARINKIMAS
# ============================================================

# Didziausias Silhouette, atmetant klasterius su maziau nei 1 % objektu.

km_parinkti_k <- setNames(integer(length(km_erdviu_vardai)), km_erdviu_vardai)

for (erdve in km_erdviu_vardai) {
  d <- km_elbow_siluetas[[erdve]]
  tinkami <- which(d$Min_klasteris >= ceiling(0.01 * km_n) &
                     is.finite(d$Silhouette))
  if (!length(tinkami)) tinkami <- which(is.finite(d$Silhouette))
  km_parinkti_k[erdve] <- d$k[tinkami[which.max(d$Silhouette[tinkami])]]
}

cat("\nSIULOMI KLASTERIU SKAICIAI:\n")
print(km_parinkti_k)

# Prireikus koreguoti pagal Elbow ir empirini vertinima:
# km_parinkti_k["Originali"] <- 3


# ============================================================
# 4. K-MEANS PARAMETRU TYRIMAS
# ============================================================

km_parametru_tyrimas <- km_modeliai <- km_parametrai <- list()

for (erdve in km_erdviu_vardai) {
  X <- erdves[[erdve]]
  k <- as.integer(km_parinkti_k[erdve])
  kombinacijos <- expand.grid(
    nstart = c(10, 25, 50), iter_max = c(100, 300),
    seed = c(42, 123, 2026), KEEP.OUT.ATTRS = FALSE
  )
  
  modeliai <- rez <- vector("list", nrow(kombinacijos))
  
  for (i in seq_len(nrow(kombinacijos))) {
    ns <- kombinacijos$nstart[i]
    it <- kombinacijos$iter_max[i]
    s <- kombinacijos$seed[i]
    
    set.seed(s)
    mod <- kmeans(X, centers = k, nstart = ns, iter.max = it,
                  algorithm = "Hartigan-Wong")
    
    modeliai[[i]] <- mod
    rez[[i]] <- data.frame(
      Erdve = erdve, k = k, nstart = ns, iter_max = it,
      seed = s, WSS = mod$tot.withinss,
      Iteracijos = mod$iter, ifault = mod$ifault
    )
  }
  
  lentele <- do.call(rbind, rez)
  galimi <- which(is.na(lentele$ifault) | lentele$ifault == 0)
  if (!length(galimi)) stop("Nekonvergavo K-means: ", erdve)
  
  geriausias <- galimi[which.min(lentele$WSS[galimi])]
  lentele$Pasirinktas <- seq_len(nrow(lentele)) == geriausias
  
  km_parametru_tyrimas[[erdve]] <- lentele
  km_modeliai[[erdve]] <- modeliai[[geriausias]]
  km_parametrai[[erdve]] <- lentele[geriausias, , drop = FALSE]
}

km_parametru_lentele <- do.call(rbind, km_parametru_tyrimas)
rownames(km_parametru_lentele) <- NULL
km_saugoti(km_parametru_lentele, "kmeans_parametru_tyrimas.csv")
km_saugoti(do.call(rbind, km_parametrai), "kmeans_pasirinkti_parametrai.csv")


# ============================================================
# 5. GALUTINIAI KLASTERIAI IR JU DYDZIAI
# ============================================================

km_klasteriai <- lapply(km_modeliai, function(x) x$cluster)
km_zymos <- meta[, c("object_id", "class")]

for (erdve in km_erdviu_vardai) {
  km_zymos[[paste0("Kmeans_", erdve)]] <- km_klasteriai[[erdve]]
}
km_saugoti(km_zymos, "kmeans_klasteriai.csv")

km_dydziai <- do.call(rbind, lapply(km_erdviu_vardai, function(erdve) {
  t <- table(km_klasteriai[[erdve]])
  data.frame(
    Erdve = erdve, Klasteris = names(t),
    Objektu_sk = as.integer(t),
    Dalis_proc = round(100 * as.integer(t) / km_n, 2)
  )
}))
km_saugoti(km_dydziai, "kmeans_klasteriu_dydziai.csv")


# ============================================================
# 6. KOKYBES METRIKOS
# ============================================================

# Greitesnis porinio Jaccard skaiciavimas.

jaccard_index <- function(c1, c2) {
  stopifnot(length(c1) == length(c2))
  tab <- table(c1, c2)
  poros <- function(x) sum(as.numeric(x) * (as.numeric(x) - 1) / 2)
  bendros <- poros(tab)
  bent_viename <- poros(rowSums(tab)) + poros(colSums(tab)) - bendros
  if (bent_viename == 0) return(1)
  bendros / bent_viename
}

km_D_originali <- dist(erdves$Originali)

km_kokybe <- do.call(rbind, lapply(km_erdviu_vardai, function(erdve) {
  X <- erdves[[erdve]]
  z <- km_klasteriai[[erdve]]
  vid <- vidiniai_matai(X, z)
  
  isor <- if (erdve == "Originali") {
    data.frame(ARI = 1, NMI = 1, Jaccard = 1)
  } else {
    isoriniai_matai(km_klasteriai$Originali, z)
  }
  
  sil_28d <- mean(cluster::silhouette(
    as.integer(factor(z)), km_D_originali
  )[, "sil_width"])
  
  cbind(
    Erdve = erdve, k = km_parinkti_k[erdve], vid,
    Silhouette_28D = round(sil_28d, 4), isor,
    WSS = km_modeliai[[erdve]]$tot.withinss
  )
}))

rownames(km_kokybe) <- NULL
km_saugoti(km_kokybe, "kmeans_kokybes_suvestine.csv")
cat("\nKOKYBES REZULTATAI:\n")
print(km_kokybe, row.names = FALSE)
rm(km_D_originali)
gc(verbose = FALSE)


# ============================================================
# 7. KLASTERIU SUTAPIMAS SU ORIGINALIA ERDVE
# ============================================================

for (erdve in setdiff(km_erdviu_vardai, "Originali")) {
  sutapimas <- as.data.frame.matrix(table(
    Originali = km_klasteriai$Originali,
    Sumazinta = km_klasteriai[[erdve]]
  ))
  sutapimas <- cbind(
    Originalus_klasteris = rownames(sutapimas), sutapimas
  )
  rownames(sutapimas) <- NULL
  km_saugoti(sutapimas, paste0(
    "kmeans_sutapimas_Originali_", erdve, ".csv"
  ))
}


# ============================================================
# 8. KLASTERIU IR TIKRU KLASIU PALYGINIMAS
# ============================================================

# Klases naudojamos tik interpretacijai, ne klasterizavimui.

km_klasiu_sudetis <- do.call(rbind, lapply(km_erdviu_vardai, function(erdve) {
  t <- as.data.frame(table(
    Klasteris = km_klasteriai[[erdve]], Klase = meta$class
  ))
  t$Erdve <- erdve
  t
}))
km_saugoti(km_klasiu_sudetis, "kmeans_klasteriu_klasiu_sudetis.csv")


# ============================================================
# 9. KLASTERIU VIZUALIZACIJOS (2 x 2)
# ============================================================

# 28D ir PCA 5D klasteriai rodomi PCA 2D koordinatese.

km_koord <- list(
  Originali = erdves$PCA_2D, PCA_5D = erdves$PCA_2D,
  PCA_2D = erdves$PCA_2D, tSNE_2D = erdves$tSNE_2D
)

png(file.path(kmeans_katalogas, "kmeans_4_erdviu_grafikai.png"),
    width = 1800, height = 1400, res = 160)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

for (erdve in km_erdviu_vardai) {
  Y <- km_koord[[erdve]]
  z <- km_klasteriai[[erdve]]
  spalvos <- grDevices::hcl.colors(length(unique(z)), "Dark 3")
  
  plot(Y[, 1], Y[, 2],
       col = spalvos[as.integer(factor(z))], pch = 16, cex = 0.4,
       xlim = quantile(Y[, 1], c(0.01, 0.99)),
       ylim = quantile(Y[, 2], c(0.01, 0.99)),
       xlab = if (erdve == "tSNE_2D") "t-SNE 1" else "PC1",
       ylab = if (erdve == "tSNE_2D") "t-SNE 2" else "PC2",
       main = paste(erdve, "| K-means k =", km_parinkti_k[erdve]))
  
  legend("topright", legend = sort(unique(z)), col = spalvos,
         pch = 16, cex = 0.7, title = "Klasteris", bty = "n")
}
dev.off()


# ============================================================
# 10. STABILUMAS: 10 IMCIU, 45 PALYGINIMAI
# ============================================================

km_stabilumas <- km_stabilumo_lenteles <- km_ari_poros <- list()

for (erdve in km_erdviu_vardai) {
  p <- km_parametrai[[erdve]]
  
  km_funkcija <- local({
    kk <- as.integer(p$k)
    nn <- as.integer(p$nstart)
    ii <- as.integer(p$iter_max)
    ss <- as.integer(p$seed)
    
    function(X) {
      set.seed(ss)
      kmeans(X, centers = kk, nstart = nn, iter.max = ii,
             algorithm = "Hartigan-Wong")$cluster
    }
  })
  
  cat("\nStabilumas:", erdve, "\n")
  stab <- vertinti_stabiluma(erdve, km_funkcija)
  
  km_stabilumas[[erdve]] <- stab
  km_stabilumo_lenteles[[erdve]] <- cbind(
    Erdve = erdve, k = as.integer(p$k), stab$suvestine
  )
  km_ari_poros[[erdve]] <- data.frame(
    Erdve = erdve, Poros_nr = seq_along(stab$visos_poros_ari),
    ARI = stab$visos_poros_ari
  )
}

km_stabilumo_suvestine <- do.call(rbind, km_stabilumo_lenteles)
km_ari_lentele <- do.call(rbind, km_ari_poros)
rownames(km_stabilumo_suvestine) <- NULL
rownames(km_ari_lentele) <- NULL

km_saugoti(km_stabilumo_suvestine, "kmeans_stabilumo_suvestine.csv")
km_saugoti(km_ari_lentele, "kmeans_stabilumo_ari_45poros.csv")
print(km_stabilumo_suvestine, row.names = FALSE)


# ============================================================
# 11. STABILUMO BOXPLOT
# ============================================================

png(file.path(kmeans_katalogas, "kmeans_stabilumo_boxplot.png"),
    width = 1300, height = 850, res = 160)

boxplot(lapply(km_stabilumas, function(x) x$visos_poros_ari),
        main = "K-means stabilumas (10 imciu, 45 poros)",
        xlab = "Erdve", ylab = "ARI",
        col = "lightblue", las = 1)
grid()
dev.off()


# ============================================================
# 12. GALUTINE SUVESTINE
# ============================================================

cat("\n========== K-MEANS TYRIMAS BAIGTAS ==========\n")
cat("\nParinkti klasteriu skaiciai:\n")
print(km_parinkti_k)

cat("\nKokybes metrikos:\n")
print(km_kokybe, row.names = FALSE)

cat("\nStabilumo metrikos:\n")
print(km_stabilumo_suvestine, row.names = FALSE)

cat("\nRezultatai:", normalizePath(kmeans_katalogas), "\n")


# ============================================================
# 3. K-MEANS KLASTERIZAVIMAS (po bendrosios dalies)
# ============================================================

stopifnot(exists("erdves"), exists("meta"), exists("imtys_80"),
          exists("vidiniai_matai"), exists("isoriniai_matai"),
          exists("vertinti_stabiluma"))

km_katalogas <- "Kmeans_rezultatai"
km_atidaryti_View <- TRUE  # FALSE: lenteles tik Console lange
dir.create(km_katalogas, showWarnings = FALSE)
km_erdviu_vardai <- c("Originali", "PCA_5D", "PCA_2D", "tSNE_2D")
km_n <- nrow(erdves$Originali)

stopifnot(all(km_erdviu_vardai %in% names(erdves)),
          all(vapply(erdves[km_erdviu_vardai], nrow, integer(1)) == nrow(meta)),
          all(c("object_id", "class") %in% names(meta)),
          !anyDuplicated(meta$object_id), length(imtys_80) == 10,
          all(unlist(imtys_80) %in% seq_len(km_n)))

# Lenteles: Console + RStudio Data Viewer + CSV
km_lentele <- function(x, vardas, failas, rodyti = 30) {
  write.csv(x, file.path(km_katalogas, failas), row.names = FALSE)
  cat("\n--- ", vardas, " (", nrow(x), " eil.) ---\n", sep = "")
  print(utils::head(x, rodyti), row.names = FALSE)
  if (nrow(x) > rodyti) cat("Visa lentele: View() arba CSV faile.\n")
  if (km_atidaryti_View && interactive() && Sys.getenv("RSTUDIO") == "1")
    utils::View(x, title = vardas)
  invisible(x)
}

# Grafikai: RStudio Plots + PNG
km_grafikas <- function(braizyti, failas, plotis = 1800, aukstis = 1200) {
  braizyti()
  png(file.path(km_katalogas, failas), width = plotis, height = aukstis, res = 150)
  tryCatch(braizyti(), finally = dev.off())
  invisible(NULL)
}

cat("\nK-MEANS: objektu skaicius =", km_n, "\n")
print(sapply(erdves, dim))

# ============================================================
# 1. ELBOW IR VIDUTINIO SILUETO TYRIMAS (k = 2...10)
# ============================================================

set.seed(2026)
km_sil_idx <- sample(seq_len(km_n), min(1200L, km_n))
km_k_tyrimas <- list()

for (e in km_erdviu_vardai) {
  X <- erdves[[e]]
  D <- dist(X[km_sil_idx, , drop = FALSE])
  rez <- lapply(2:10, function(k) {
    set.seed(42)
    m <- kmeans(X, centers = k, nstart = 25, iter.max = 100,
                algorithm = "Hartigan-Wong")
    z <- m$cluster[km_sil_idx]
    sil <- if (length(unique(z)) >= 2)
      mean(cluster::silhouette(as.integer(factor(z)), D)[, "sil_width"]) else NA_real_
    data.frame(Erdve = e, k = k, WSS = m$tot.withinss,
               Silhouette = sil, Min_klasteris = min(table(m$cluster)))
  })
  km_k_tyrimas[[e]] <- do.call(rbind, rez)
}

km_k_lentele <- do.call(rbind, km_k_tyrimas)
rownames(km_k_lentele) <- NULL
km_lentele(km_k_lentele, "Elbow ir silueto tyrimas", "kmeans_elbow_siluetas.csv", 36)

km_grafikas(function() {
  par(mfrow = c(4, 2), mar = c(4, 4, 3, 1))
  for (e in km_erdviu_vardai) {
    d <- km_k_tyrimas[[e]]
    plot(d$k, d$WSS, type = "b", pch = 19, col = "steelblue",
         xlab = "Klasteriu skaicius k", ylab = "WSS", main = paste(e, "– Elbow"))
    grid()
    plot(d$k, d$Silhouette, type = "b", pch = 19, col = "tomato",
         xlab = "Klasteriu skaicius k", ylab = "Silhouette", main = paste(e, "– Silhouette"))
    grid()
  }
}, "kmeans_elbow_siluetas_grafikai.png", 1800, 1800)

# ============================================================
# 2. k PARINKIMAS IR K-MEANS PARAMETRU BANDYMAI
# ============================================================

km_parinkti_k <- setNames(integer(length(km_erdviu_vardai)), km_erdviu_vardai)
for (e in km_erdviu_vardai) {
  d <- km_k_tyrimas[[e]]
  tinkami <- which(d$Min_klasteris >= ceiling(.01 * km_n) & is.finite(d$Silhouette))
  if (!length(tinkami)) {
    cat("Pastaba:", e, "– nei vienas k neatitinka 1 % dydzio kriterijaus.\n")
    tinkami <- which(is.finite(d$Silhouette))
  }
  km_parinkti_k[e] <- d$k[tinkami[which.max(d$Silhouette[tinkami])]]
}
cat("\nParinkti k (perziureti Elbow grafikus):\n")
print(km_parinkti_k)
# Jei reikia, koreguoti PRIES parametru tyrima:
# km_parinkti_k["Originali"] <- 3

km_modeliai <- km_parametrai <- km_parametru_tyrimas <- list()
for (e in km_erdviu_vardai) {
  X <- erdves[[e]]; k <- as.integer(km_parinkti_k[e])
  bandymai <- expand.grid(nstart = c(10, 25, 50), iter_max = c(100, 300),
                          seed = c(42, 123, 2026), KEEP.OUT.ATTRS = FALSE)
  modeliai <- rez <- vector("list", nrow(bandymai))
  for (i in seq_len(nrow(bandymai))) {
    b <- bandymai[i, ]; set.seed(b$seed)
    m <- kmeans(X, centers = k, nstart = b$nstart, iter.max = b$iter_max,
                algorithm = "Hartigan-Wong")
    modeliai[[i]] <- m
    rez[[i]] <- data.frame(Erdve = e, k = k, nstart = b$nstart,
                           iter_max = b$iter_max, seed = b$seed,
                           WSS = m$tot.withinss, Iteracijos = m$iter, ifault = m$ifault)
  }
  d <- do.call(rbind, rez)
  geri <- which(is.na(d$ifault) | d$ifault == 0)
  if (!length(geri)) stop("Nei vienas K-means bandymas nekonvergavo: ", e)
  best <- geri[which.min(d$WSS[geri])]
  d$Pasirinktas <- seq_len(nrow(d)) == best
  km_modeliai[[e]] <- modeliai[[best]]
  km_parametrai[[e]] <- d[best, , drop = FALSE]
  km_parametru_tyrimas[[e]] <- d
}
km_lentele(do.call(rbind, km_parametru_tyrimas), "Visi K-means parametru bandymai",
           "kmeans_parametru_tyrimas.csv", 72)
km_lentele(do.call(rbind, km_parametrai), "Pasirinkti K-means parametrai",
           "kmeans_pasirinkti_parametrai.csv", 4)

# ============================================================
# 3. GALUTINIAI KLASTERIAI IR DYDZIAI
# ============================================================

km_klasteriai <- lapply(km_modeliai, function(m) m$cluster)
km_zymos <- meta[, c("object_id", "class")]
for (e in km_erdviu_vardai) km_zymos[[paste0("Kmeans_", e)]] <- km_klasteriai[[e]]
km_lentele(km_zymos, "K-means klasteriu zymos", "kmeans_klasteriai.csv", 10)

km_dydziai <- do.call(rbind, lapply(km_erdviu_vardai, function(e) {
  t <- table(km_klasteriai[[e]])
  data.frame(Erdve = e, Klasteris = names(t), Objektu_sk = as.integer(t),
             Dalis_proc = round(100 * as.integer(t) / km_n, 2))
}))
km_lentele(km_dydziai, "Klasteriu dydziai", "kmeans_klasteriu_dydziai.csv", Inf)

# ============================================================
# 4. KOKYBES MATAI IR KLASTERIU SUTAPIMAS
# ============================================================

# Porinis Jaccard: identiskas rodiklis be dideliu n x n matricu
jaccard_index <- function(c1, c2) {
  stopifnot(length(c1) == length(c2))
  t <- table(c1, c2)
  C2 <- function(x) sum(as.numeric(x) * (as.numeric(x) - 1) / 2)
  a <- C2(t); b <- C2(rowSums(t)) + C2(colSums(t)) - a
  if (b == 0) 1 else a / b
}

km_D28 <- dist(erdves$Originali)
km_kokybe <- do.call(rbind, lapply(km_erdviu_vardai, function(e) {
  z <- km_klasteriai[[e]]
  vid <- vidiniai_matai(erdves[[e]], z)
  isor <- if (e == "Originali") data.frame(ARI = 1, NMI = 1, Jaccard = 1)
  else isoriniai_matai(km_klasteriai$Originali, z)
  sil28 <- mean(cluster::silhouette(as.integer(factor(z)), km_D28)[, "sil_width"])
  cbind(Erdve = e, k = km_parinkti_k[e], vid,
        Silhouette_28D = round(sil28, 4), isor, WSS = km_modeliai[[e]]$tot.withinss)
}))
rownames(km_kokybe) <- NULL
km_lentele(km_kokybe, "K-means kokybes rodikliai", "kmeans_kokybes_suvestine.csv", Inf)
rm(km_D28)

for (e in setdiff(km_erdviu_vardai, "Originali")) {
  t <- as.data.frame.matrix(table(Originali = km_klasteriai$Originali,
                                  Sumazinta = km_klasteriai[[e]]))
  t <- data.frame(Originalus_klasteris = rownames(t), t, row.names = NULL)
  km_lentele(t, paste("Klasteriu sutapimas: Originali ir", e),
             paste0("kmeans_sutapimas_Originali_", e, ".csv"), Inf)
}

km_klasiu_sudetis <- do.call(rbind, lapply(km_erdviu_vardai, function(e) {
  t <- as.data.frame(table(Klasteris = km_klasteriai[[e]], Klase = meta$class))
  t$Erdve <- e
  t
}))
km_lentele(km_klasiu_sudetis, "Klasteriu ir tikru klasiu sudetis",
           "kmeans_klasteriu_klasiu_sudetis.csv", Inf)

# ============================================================
# 5. GRAFIKU TINKLELIAI (KAIP SKAIDRESE)
# ============================================================

km_koord <- list(Originali = erdves$PCA_2D, PCA_5D = erdves$PCA_2D,
                 PCA_2D = erdves$PCA_2D, tSNE_2D = erdves$tSNE_2D)
km_pavadinimai <- c(Originali = "Originali (28D)", PCA_5D = "PCA 5D",
                    PCA_2D = "PCA 2D", tSNE_2D = "t-SNE 2D")
km_siluetai <- setNames(km_kokybe$Silhouette, km_kokybe$Erdve)

# Funkcija tinka ir veliau sujungti 3 algoritmus i viena 3 x 4 tinkleli.
# Klasteriai: sarasas, pvz. list("K-means" = km_klasteriai).
km_tinklelis <- function(klasteriai, priartinti = FALSE) {
  n_metodu <- length(klasteriai)
  par(mfrow = if (n_metodu == 1) c(2, 2) else c(n_metodu, 4),
      mar = c(3, 3, 2.4, 0.5), oma = c(1, 1, 3, 1))
  for (metodas in names(klasteriai)) for (e in km_erdviu_vardai) {
    Y <- km_koord[[e]]
    z <- klasteriai[[metodas]][[e]]
    if (length(z) != nrow(Y)) stop("Klasteriu zymu skaicius nesutampa: ", metodas, ", ", e)
    kl <- sort(unique(z))
    spalvos <- setNames(grDevices::hcl.colors(length(kl), "Dark 3"), kl)
    if ("0" %in% names(spalvos)) spalvos["0"] <- "grey75"
    # Didziausius klasterius piesti pirmiausia, mazuosius – virsuje
    dyd <- table(z)
    idx <- order(as.numeric(dyd[as.character(z)]), decreasing = TRUE)
    rx <- if (priartinti) quantile(Y[, 1], c(.01, .99)) else range(Y[, 1])
    ry <- if (priartinti) quantile(Y[, 2], c(.01, .99)) else range(Y[, 2])
    plot(Y[idx, 1], Y[idx, 2], col = spalvos[as.character(z[idx])],
         pch = 16, cex = .4, xlim = rx, ylim = ry,
         xlab = "", ylab = "", main = km_pavadinimai[e])
    etikete <- paste0("k=", length(setdiff(kl, 0)))
    if (metodas == "K-means")
      etikete <- sprintf("k=%d  Sil=%.2f", length(kl), km_siluetai[e])
    legend("topleft", legend = etikete, bty = "n", cex = .75, bg = "white")
    if (e == "Originali") mtext(metodas, side = 2, line = 2.3, cex = .8)
  }
  mtext("Klasterizavimo rezultatai skirtingose erdvese", outer = TRUE,
        side = 3, line = 1.2, cex = 1.2, font = 2)
}

# K-means 1 x 4, visos koordinates: matomi ir nutole objektai
km_grafikas(function() km_tinklelis(list("K-means" = km_klasteriai)),
            "kmeans_tinklelis_2x2_visi_taskai.png", 1800, 1400)

# K-means 1 x 4, priartintas vaizdas: lengviau matyti pagrindine mase
km_grafikas(function() km_tinklelis(list("K-means" = km_klasteriai), TRUE),
            "kmeans_tinklelis_1x4_priartintas.png", 2400, 680)

# Ankstesnis 2 x 2 K-means vaizdas
km_grafikas(function() {
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  for (e in km_erdviu_vardai) {
    Y <- km_koord[[e]]; z <- km_klasteriai[[e]]
    spalvos <- grDevices::hcl.colors(length(unique(z)), "Dark 3")
    plot(Y[, 1], Y[, 2], col = spalvos[as.integer(factor(z))], pch = 16, cex = .4,
         xlim = quantile(Y[, 1], c(.01, .99)),
         ylim = quantile(Y[, 2], c(.01, .99)),
         xlab = if (e == "tSNE_2D") "t-SNE 1" else "PC1",
         ylab = if (e == "tSNE_2D") "t-SNE 2" else "PC2",
         main = sprintf("%s | k=%d | Sil=%.2f", e, km_parinkti_k[e], km_siluetai[e]))
    legend("topright", legend = sort(unique(z)), col = spalvos,
           pch = 16, cex = .7, bty = "n", title = "Klasteris")
  }
}, "kmeans_4_erdviu_grafikai.png", 1800, 1400)

# ============================================================
# 6. STABILUMO TYRIMAS: 10 IMCIU, 45 POROS
# ============================================================

km_stabilumas <- km_stab_lenteles <- km_ari_poros <- list()
for (e in km_erdviu_vardai) {
  p <- km_parametrai[[e]]
  km_fn <- local({
    kk <- as.integer(p$k); nn <- as.integer(p$nstart)
    ii <- as.integer(p$iter_max); ss <- as.integer(p$seed)
    function(X) {
      set.seed(ss)
      kmeans(X, centers = kk, nstart = nn, iter.max = ii,
             algorithm = "Hartigan-Wong")$cluster
    }
  })
  cat("\nStabilumas:", e, "\n")
  stab <- vertinti_stabiluma(e, km_fn)
  km_stabilumas[[e]] <- stab
  km_stab_lenteles[[e]] <- cbind(Erdve = e, k = as.integer(p$k), stab$suvestine)
  km_ari_poros[[e]] <- data.frame(Erdve = e,
                                  Poros_nr = seq_along(stab$visos_poros_ari),
                                  ARI = stab$visos_poros_ari)
}
km_stab_suvestine <- do.call(rbind, km_stab_lenteles)
km_ari_lentele <- do.call(rbind, km_ari_poros)
rownames(km_stab_suvestine) <- rownames(km_ari_lentele) <- NULL
km_lentele(km_stab_suvestine, "K-means stabilumo suvestine",
           "kmeans_stabilumo_suvestine.csv", Inf)
km_lentele(km_ari_lentele, "K-means stabilumo ARI: 45 poros kiekvienai erdvei",
           "kmeans_stabilumo_ari_45poros.csv", 25)

km_grafikas(function() {
  boxplot(lapply(km_stabilumas, function(x) x$visos_poros_ari),
          main = "K-means stabilumas (10 imciu, 45 poros)",
          xlab = "Erdve", ylab = "ARI", col = "lightblue", las = 1)
  grid()
}, "kmeans_stabilumo_boxplot.png", 1400, 900)

cat("\nK-MEANS TYRIMAS BAIGTAS. Rezultatai:", normalizePath(km_katalogas), "\n")



# Atskiri Elbow ir Silhouette paveikslai (po 4 grafikus)

for (metodas in c("Elbow", "Silhouette")) {
  
  km_grafikas(function() {
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1),
        cex.main = 1.1, cex.lab = 1, cex.axis = 0.9)
    
    for (e in km_erdviu_vardai) {
      d <- km_k_tyrimas[[e]]
      y <- if (metodas == "Elbow") d$WSS else d$Silhouette
      
      plot(d$k, y, type = "b", pch = 19, lwd = 2,
           xlab = "Klasteriu skaicius k",
           ylab = if (metodas == "Elbow") "WSS" else "Silhouette",
           main = e, xaxt = "n")
      axis(1, at = 2:10)
      grid()
    }
  },
  paste0("kmeans_", tolower(metodas), "_2x2.png"),
  1800, 1250)
}


# Empirinis klasteriu skaiciaus vertinimas

km_empirinis <- do.call(rbind, lapply(km_erdviu_vardai, function(e) {
  do.call(rbind, lapply(2:10, function(k) {
    set.seed(42)
    m <- kmeans(erdves[[e]], centers = k, nstart = 25, iter.max = 100)
    dydziai <- sort(m$size, decreasing = TRUE)
    
    data.frame(
      Erdve = e,
      k = k,
      Klasteriu_dydziai = paste(dydziai, collapse = " / "),
      Didziausias_proc = round(100 * max(dydziai) / sum(dydziai), 2),
      Maziausias_proc = round(100 * min(dydziai) / sum(dydziai), 2),
      Klasteriu_maziau_1proc = sum(dydziai < 0.01 * sum(dydziai))
    )
  }))
}))

print(km_empirinis, row.names = FALSE)
View(km_empirinis)

write.csv(km_empirinis,
          "Kmeans_rezultatai/kmeans_empirinis_tyrimas.csv",
          row.names = FALSE)


