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

