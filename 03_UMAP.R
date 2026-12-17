# UMAP ANALIZĖ
# ==========================================================
(function() {
  kelias <- if (interactive()) file.choose() else {
    arg <- commandArgs(trailingOnly = TRUE)
    if (length(arg)) arg[1] else "A30.csv"
  }
  kelias <- normalizePath(kelias, mustWork = TRUE)
# ------------------------------------------------------------
# A AIBES IMPORTAVIMAS
  pozymiai <- sprintf("V%02d", 1:48)
  x <- read.csv(kelias, stringsAsFactors = FALSE, colClasses = "character",
                na.strings = c("", "NA", "unknown", "error", "not_measured", "?"))
  if (!all(c(pozymiai, "class") %in% names(x)) || nrow(x) != 4000L)
    stop("Pasirinkite originalią A30.csv lentelę (4000 eilučių, V01–V48 ir class).")
  x <- unique(x[, c(pozymiai, "class")])
  x$class <- factor(x$class)
  stopifnot(nrow(x) == 3960L, identical(levels(x$class), c("Class_7","Class_8")),
            all(table(x$class) == 1980L))
  x$V04 <- chartr("[]", "  ", x$V04)
  for (v in pozymiai) {
    y <- as.numeric(x[[v]])
    if (any(is.na(y) & !is.na(x[[v]]))) stop("Neatpažinta reikšmė: ", v)
    for (kl in levels(x$class)) {
      i <- x$class == kl
      y[i & is.na(y)] <- median(y[i], na.rm = TRUE)
    }
    plotis <- IQR(y)
    if (!is.finite(plotis) || plotis == 0) stop("Netinkamas IQR: ", v)
    x[[v]] <- (y - median(y)) / plotis
  }
  aibe_A <- data.frame(object_id = as.integer(rownames(x)), x, row.names = NULL)

  katalogas <- file.path(dirname(kelias), "ML2_A30_rezultatai", "03_UMAP")
  dir.create(katalogas, recursive = TRUE, showWarnings = FALSE)
  if (file.access(katalogas, 2) != 0) stop("Nėra teisės rašyti šalia CSV failo.")
  senas <- setwd(katalogas)
  on.exit(setwd(senas))
  rezultatu_katalogas <- "."
issaugoti <- function(x, vardas) write.csv(x, file.path(rezultatu_katalogas, vardas), row.names = FALSE)
stopifnot(all(c("object_id", pozymiai, "class") %in% names(aibe_A)),
          all(vapply(aibe_A[pozymiai], is.numeric, logical(1))),
          !anyNA(aibe_A), !anyDuplicated(aibe_A$object_id))
cat("A aibe:", nrow(aibe_A), "objektai;", length(pozymiai), "pozymiai\n")

# ------------------------------------------------------------
# B AIBE: stipriai koreliuojanciu pozymiu salinimas
koreliacijos <- cor(aibe_A[, pozymiai], method = "spearman")
slenkstis <- 0.95
indeksai <- which(abs(koreliacijos) >= slenkstis & upper.tri(koreliacijos), arr.ind = TRUE)
koreliuotos_poros <- data.frame(
  Pozymis_1 = rownames(koreliacijos)[indeksai[, 1]],
  Pozymis_2 = colnames(koreliacijos)[indeksai[, 2]],
  Koreliacija = koreliacijos[indeksai]
)
koreliuotos_poros <- koreliuotos_poros[order(abs(koreliuotos_poros$Koreliacija), decreasing = TRUE), ]
palikti_pozymiai <- pozymiai
for (pozymis in pozymiai) {
  if (!(pozymis %in% palikti_pozymiai)) next
  kiti <- setdiff(palikti_pozymiai, pozymis)
  salinti <- kiti[abs(koreliacijos[pozymis, kiti]) >= slenkstis]
  palikti_pozymiai <- setdiff(palikti_pozymiai, salinti)
}
pasalinti_pozymiai <- setdiff(pozymiai, palikti_pozymiai)
aibe_B <- aibe_A[, c("object_id", palikti_pozymiai, "class")]
cat("B aibe: pasalinta", length(pasalinti_pozymiai), "pozymiu; liko", length(palikti_pozymiai), "\n")
print(pasalinti_pozymiai)
issaugoti(koreliuotos_poros, "B_koreliuotos_poros.csv")

# ------------------------------------------------------------
# 3. C AIBE: 3 ekstremaliausiu objektu salinimas
X_A_df <- aibe_A[, pozymiai]
Q1 <- vapply(X_A_df, quantile, numeric(1), probs = 0.25)
Q3 <- vapply(X_A_df, quantile, numeric(1), probs = 0.75)
IQR_reiksmes <- Q3 - Q1
apatines_ribos <- Q1 - 1.5 * IQR_reiksmes
virsutines_ribos <- Q3 + 1.5 * IQR_reiksmes
ekstremalumo_matrica <- matrix(0, nrow(aibe_A), length(pozymiai), dimnames = list(NULL, pozymiai))
for (j in seq_along(pozymiai)) {
  if (IQR_reiksmes[j] == 0) next
  x <- X_A_df[[j]]
  ekstremalumo_matrica[, j] <- pmax(0, (apatines_ribos[j] - x) / IQR_reiksmes[j],
                                    (x - virsutines_ribos[j]) / IQR_reiksmes[j])
}
eiluciu_ekstremalumas <- apply(ekstremalumo_matrica, 1, max)
ekstremaliausios_eilutes <- order(eiluciu_ekstremalumas, decreasing = TRUE)[1:3]
pasalinti_objektai <- data.frame(
  object_id = aibe_A$object_id[ekstremaliausios_eilutes],
  Pozymis = apply(ekstremalumo_matrica[ekstremaliausios_eilutes, , drop = FALSE],
                  1, function(x) names(which.max(x))),
  Ekstremalumas = eiluciu_ekstremalumas[ekstremaliausios_eilutes],
  Klase = aibe_A$class[ekstremaliausios_eilutes]
)
aibe_C <- aibe_A[-ekstremaliausios_eilutes, ]
print(pasalinti_objektai)
stopifnot(setequal(aibe_A$object_id, aibe_B$object_id),
          all(aibe_C$object_id %in% aibe_A$object_id),
          !anyNA(aibe_B), !anyNA(aibe_C))
for (vardas in c("A", "B", "C")) issaugoti(get(paste0("aibe_", vardas)), paste0("aibe_", vardas, ".csv"))
issaugoti(pasalinti_objektai, "C_pasalinti_objektai.csv")

# ------------------------------------------------------------
# BENDROS FUNKCIJOS
# Masteliui invariantiskas normalizuotas atstumu neatitikimas.
# Tai su pradinemis distancijomis normuotas residualas,
# o ne automatiskai Kruskal Stress-1.
normalized_stress <- function(D, d) {
  s <- sum(D * d) / sum(d^2)
  sqrt(sum((D - s * d)^2) / sum(D^2))
}

# Artimiausi kaimynai ir visu kitu objektu rangai.
paruosti_kaimynus <- function(D, k_reiksmes) {
  n <- nrow(D)
  rangai <- matrix(0L, n, n)
  kaimynai <- matrix(0L, n, max(k_reiksmes))
  for (i in seq_len(n)) {
    v <- D[i, ]; v[i] <- Inf
    tvarka <- order(v)
    rangai[i, tvarka] <- seq_len(n)
    kaimynai[i, ] <- tvarka[seq_len(max(k_reiksmes))]
  }
  list(rangai = rangai, kaimynai = kaimynai)
}

# Trustworthiness, Continuity ir tiksliu k artimiausiu kaimynu sutapimas.
vertinti_projekcija <- function(koordinates, originalas, k_reiksmes) {
  n <- nrow(koordinates)
  D2 <- as.matrix(dist(koordinates))
  trust_baudos <- continuity_baudos <- knn_sutapimai <- numeric(length(k_reiksmes))
  for (i in seq_len(n)) {
    v <- D2[i, ]; v[i] <- Inf
    tvarka <- order(v)
    rangai_2d <- integer(n)
    rangai_2d[tvarka] <- seq_len(n)
    for (j in seq_along(k_reiksmes)) {
      k <- k_reiksmes[j]
      pradiniai <- originalas$kaimynai[i, seq_len(k)]
      nauji <- tvarka[seq_len(k)]
      knn_sutapimai[j] <- knn_sutapimai[j] + sum(nauji %in% pradiniai)
      netikri <- nauji[!(nauji %in% pradiniai)]
      prarasti <- pradiniai[!(pradiniai %in% nauji)]
      if (length(netikri)) trust_baudos[j] <- trust_baudos[j] + sum(originalas$rangai[i, netikri] - k)
      if (length(prarasti)) continuity_baudos[j] <- continuity_baudos[j] + sum(rangai_2d[prarasti] - k)
    }
  }
  koef <- 2 / (n * k_reiksmes * (2 * n - 3 * k_reiksmes - 1))
  data.frame(k = k_reiksmes,
             Trustworthiness = 1 - koef * trust_baudos,
             Continuity = 1 - koef * continuity_baudos,
             KNN_isaugojimas = knn_sutapimai / (n * k_reiksmes))
}


  stopifnot(length(palikti_pozymiai) == 28L,
            setequal(pasalinti_objektai$object_id, c(3197, 3084, 516)))
  paketai <- c("umap", "ggplot2", "gridExtra", "smacof", "Rtsne")
  truksta <- function() paketai[!vapply(paketai, requireNamespace, logical(1), quietly = TRUE)]
  if (length(truksta())) {
    lib <- .libPaths()[1]
    if (file.access(lib, 2) != 0) {
      lib <- path.expand(strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1]][1])
      dir.create(lib, recursive = TRUE, showWarnings = FALSE)
      .libPaths(c(lib, .libPaths()))
    }
    install.packages(truksta(), lib = lib, repos = "https://cloud.r-project.org")
  }
  if (length(truksta())) stop("Nepavyko įkelti paketų: ", paste(truksta(), collapse = ", "))
  for (pkg in paketai) library(pkg, character.only = TRUE)
  if (capabilities("cairo")) cairo_pdf("Grafikai.pdf", width = 12, height = 8, onefile = TRUE) else pdf("Grafikai.pdf", width = 12, height = 8)
  irenginys <- dev.cur()
  on.exit(dev.off(irenginys), add = TRUE, after = FALSE)
skaitiniai_pozymiai <- aibe_A[, paste0("V", sprintf("%02d", 1:48))]

plot_umap <- function(data, klases, n_neighbors, min_dist, seed) {
  custom.config <- umap.defaults
  custom.config$n_neighbors <- n_neighbors
  custom.config$min_dist <- min_dist
  custom.config$random_state <- seed
  
  set.seed(seed)
  rezultatas <- umap(data, config = custom.config)
  
  df_plot <- data.frame(
    UMAP1 = rezultatas$layout[, 1],
    UMAP2 = rezultatas$layout[, 2],
    Klase = klases
  )
  
  x_limits <- quantile(df_plot$UMAP1, c(0.005, 0.995))
  y_limits <- quantile(df_plot$UMAP2, c(0.005, 0.995))
  
  p <- ggplot(df_plot, aes(x = UMAP1, y = UMAP2, color = Klase)) +
    geom_point(alpha = 0.7, size = 1) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    theme_minimal() +
    labs(
      title = paste("n_neighbors =", n_neighbors),
      subtitle = paste("min_dist =", min_dist, "| seed =", seed)
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 10, face = "bold"),
      plot.subtitle = element_text(size = 9)
    )
  return(p)
}

# EKSPERIMENTAS 1: n_neighbors itaka
seed1 <- 145042 
p1 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 5, min_dist = 0.1, seed = seed1)
p2 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 15, min_dist = 0.1, seed = seed1)
p3 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 30, min_dist = 0.1, seed = seed1)
p4 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 50, min_dist = 0.1, seed = seed1)

grafikas1 <- grid.arrange(p1, p2, p3, p4, ncol = 2, top = paste("A aibės UMAP projekcijos (Seed =", seed1, ")"))
print(grafikas1) 

# EKSPERIMENTAS 2: min_dist itaka
p5 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 30, min_dist = 0.01, seed = seed1)
p6 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 30, min_dist = 0.5, seed = seed1)
p7 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 30, min_dist = 0.8, seed = seed1)

grafikas2 <- grid.arrange(p5, p6, p7, ncol = 3, top = "UMAP projekcijos su skirtingais min_dist (n_neighbors = 30)")
print(grafikas2)

# EKSPERIMENTAS 3: Metodo stabilumo patikrinimas su skirtingom seklomis
seed2 <- 615586
seed3 <- 123456
seed4 <- 987654
seed5 <- 424242

p8 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 30, min_dist = 0.5, seed = seed2)
p9 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 30, min_dist = 0.5, seed = seed3)
p10 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 30, min_dist = 0.5, seed = seed4)
p11 <- plot_umap(skaitiniai_pozymiai, aibe_A$class, n_neighbors = 30, min_dist = 0.5, seed = seed5)

grafikas3 <- grid.arrange(p8, p9, p10, p11, ncol = 2, top = "UMAP stabilumo patikrinimas su 4 skirtingomis sėklomis")
print(grafikas3)


# ==========================================================

nuskaityti <- function(f) {
  if (!file.exists(f)) return(NULL)
  d <- tryCatch(readRDS(f), error = function(e) NULL)
  if (identical(d$A, aibe_A)) d else NULL
}
ankstesni <- nuskaityti("../01_PCA_MDS/pca_mds_6.rds")
if (is.null(ankstesni)) {
  message("Atkuriami A aibės PCA ir MDS rezultatai 6 skyriui.")
k_reiksmes <- c(5L, 15L, 50L)
spalvos <- c(Class_7 = "steelblue", Class_8 = "tomato")
ivertinti_metodus <- function(projekcijos, D_matrica, k_reiksmes, vardas) {
  stopifnot(all(vapply(projekcijos, nrow, integer(1)) == nrow(D_matrica)))
  originalas <- paruosti_kaimynus(D_matrica, k_reiksmes)
  D_vec <- as.vector(as.dist(D_matrica))
  ats <- lapply(names(projekcijos), function(metodas) {
    cat("Metrikos:", vardas, metodas, "\n")
    koord <- projekcijos[[metodas]]
    d <- as.vector(dist(koord))
    cbind(Aibe = vardas, Metodas = metodas,
          vertinti_projekcija(koord, originalas, k_reiksmes),
          Spearman = cor(D_vec, d, method = "spearman"),
          Normalized_Stress = normalized_stress(D_vec, d))
  })
  do.call(rbind, ats)
}

braizyti_2d <- function(koord, klases, pavadinimas, priartinti = TRUE) {
  ribos_x <- if (priartinti) quantile(koord[, 1], c(.01, .99)) else range(koord[, 1])
  ribos_y <- if (priartinti) quantile(koord[, 2], c(.01, .99)) else range(koord[, 2])
  plot(koord[, 1], koord[, 2], col = spalvos[as.character(klases)],
       pch = 16, cex = .5, xlim = ribos_x, ylim = ribos_y, asp = 1,
       xlab = "Dimensija 1", ylab = "Dimensija 2", main = pavadinimas)
  legend("topright", legend = names(spalvos), col = spalvos, pch = 16, cex = .8)
}

# ------------------------------------------------------------
# PCA IR MDS SU VISOMIS AIBEMIS
aibes <- list(A = aibe_A)
modeliai <- list()
abc_rezultatai <- data.frame()
pca_dispersijos_palyginimas <- data.frame()

# A aibei atliekamas iteraciju tyrimas; B ir C iki 1000 iteraciju.
for (vardas in names(aibes)) {
  cat("\n===== AIBE", vardas, "=====\n")
  aibe <- aibes[[vardas]]
  poz <- grep("^V[0-9]{2}$", names(aibe), value = TRUE)
  X <- as.matrix(aibe[, poz, drop = FALSE])
  pca <- prcomp(X, center = TRUE, scale. = FALSE)
  dispersija <- pca$sdev^2 / sum(pca$sdev^2)
  pca_dispersijos_palyginimas <- rbind(pca_dispersijos_palyginimas,
                                       data.frame(Aibe = vardas, PC1_proc = 100 * dispersija[1],
                                                  PC2_proc = 100 * dispersija[2], PC1_PC2_proc = 100 * sum(dispersija[1:2])))
  if (vardas == "A") {
    pca_lentele <- data.frame(Komponente = seq_along(dispersija),
                              Paaiskinta_dispersija = 100 * dispersija,
                              Kaupiamoji_dispersija = 100 * cumsum(dispersija))
    print(head(pca_lentele, 15))
    print(data.frame(Slenkstis = c(80,90,95), Komponentes = sapply(c(.8,.9,.95),
                                                                   function(s) which(cumsum(dispersija) >= s)[1])))
    issaugoti(pca_lentele, "pca_dispersija_A.csv")
    plot(cumsum(dispersija) * 100, type = "b", pch = 19, col = "steelblue",
         xlab = "Komponenciu skaicius", ylab = "Kaupiamoji dispersija (%)",
         main = "A aibes PCA kaupiamoji dispersija", ylim = c(0,100))
    abline(h = c(80,90,95), lty = 2, col = "tomato")
    grid()
  }
  
  D_obj <- dist(X)
  D_matrica <- as.matrix(D_obj)
  mds_klasikinis <- cmdscale(D_obj, k = 2)
  projekcija_pca <- as.matrix(pca$x[, 1:2])
  
  if (vardas == "A") {
    # Nuo klasikines MDS pradines konfiguracijos nuosekliai
    # tesiama iki 20, 50, 100, 200, 300 ir daugiausia 1000 iteraciju.
    limitai <- c(20L, 50L, 100L, 200L, 300L, 1000L)
    pradzia <- mds_klasikinis
    pries_tai <- 0L
    parametru_rezultatai <- data.frame()
    smacof_modeliai <- list()
    D_vec <- as.vector(D_obj)
    for (limitas in limitai) {
      fit <- smacof::mds(delta = D_matrica, ndim = 2, type = "ratio",
                         init = pradzia, itmax = limitas - pries_tai,
                         verbose = FALSE)
      d <- as.vector(dist(fit$conf))
      parametru_rezultatai <- rbind(parametru_rezultatai,
                                    data.frame(Iteraciju_limitas = limitas,
                                               Normalized_Stress = normalized_stress(D_vec, d),
                                               Spearman = cor(D_vec, d, method = "spearman"),
                                               Paketo_Stress = fit$stress))
      smacof_modeliai[[as.character(limitas)]] <- fit
      pradzia <- fit$conf
      pries_tai <- limitas
    }
    geriausias_limitas <- parametru_rezultatai$Iteraciju_limitas[
      which.min(parametru_rezultatai$Normalized_Stress)]
    smacof_modelis <- smacof_modeliai[[as.character(geriausias_limitas)]]
    print(parametru_rezultatai)
    issaugoti(parametru_rezultatai, "mds_parametru_tyrimas.csv")
    plot(parametru_rezultatai$Iteraciju_limitas,
         parametru_rezultatai$Normalized_Stress, type = "b", pch = 19,
         col = "steelblue", xlab = "Bendras iteraciju limitas",
         ylab = "Normalized Stress", main = "A aibes SMACOF iteraciju tyrimas")
    grid()
  } else {
    smacof_modelis <- smacof::mds(delta = D_matrica, ndim = 2,
                                  type = "ratio", init = mds_klasikinis, itmax = 1000, verbose = FALSE)
  }
  
  projekcijos <- list(PCA = projekcija_pca,
                      Klasikinis_MDS = as.matrix(mds_klasikinis),
                      Metrinis_SMACOF = as.matrix(smacof_modelis$conf))
  modeliai[[vardas]] <- list(pca = pca, mds = mds_klasikinis,
                             smacof = smacof_modelis, projekcijos = projekcijos,
                             atstumai = D_matrica, object_id = aibe$object_id)
  
  # Nedubliuojama A SMACOF 100 iteraciju vizualizacija.
  braizyti_2d(projekcijos$PCA, aibe$class, paste("Aibe", vardas, "PCA 2D"))
  braizyti_2d(projekcijos$Metrinis_SMACOF, aibe$class,
              paste("Aibe", vardas, "SMACOF 2D (galutinis)"))
  
  for (metodas in names(projekcijos)) {
    koord <- projekcijos[[metodas]]
    issaugoti(data.frame(object_id = aibe$object_id,
                         Dimensija_1 = koord[, 1], Dimensija_2 = koord[, 2], class = aibe$class),
              paste0(vardas, "_", metodas, "_2d.csv"))
  }
  
  rez <- ivertinti_metodus(projekcijos, D_matrica, k_reiksmes, vardas)
  abc_rezultatai <- rbind(abc_rezultatai, rez)
  cat("Aibes", vardas, "kokybes rezultatai:\n")
  print(rez)
}

} else {
  abc_rezultatai <- ankstesni$metrikos
  modeliai <- list(A = list(atstumai = as.matrix(dist(skaitiniai_pozymiai))))
}
pasirinktas_perplexity <- 30
# Fiksuotos sėklos užtikrina atkuriamumą ir A/B/C palyginamumą.
set.seed(2026)
seed_reiksmes <- sample.int(1000000, 5)
paleisti_tsne <- function(X, perplexity, seed = NULL, Y_init = NULL) {
  if (!is.null(seed)) set.seed(seed)
  Rtsne::Rtsne(
    X, dims = 2, perplexity = perplexity, max_iter = 1000,
    theta = 0.5, pca = FALSE, Y_init = Y_init,
    stop_lying_iter = 250, mom_switch_iter = 250,
    check_duplicates = FALSE, verbose = FALSE
  )$Y
}

gauti_eilutes <- function(Y, aibe, p, s, inicializacija) {
  data.frame(
    object_id = aibe$object_id,
    class = aibe$class,
    tSNE1 = Y[, 1], tSNE2 = Y[, 2],
    perplexity = p, seed = s,
    inicializacija = inicializacija
  )
}

suderinti <- function(df, aibe) {
  stopifnot(nrow(df) == nrow(aibe), !anyDuplicated(df$object_id))
  idx <- match(as.character(aibe$object_id), as.character(df$object_id))
  stopifnot(!anyNA(idx))
  as.matrix(df[idx, c("tSNE1", "tSNE2"), drop = FALSE])
}

ankstesni <- nuskaityti("../02_tSNE/tsne_6.rds")
if (is.null(ankstesni)) {
  message("Atkuriamos penkios t-SNE projekcijos 6 skyriui.")
  tsne_visi <- do.call(rbind, lapply(seed_reiksmes, function(s) {
    Y <- paleisti_tsne(as.matrix(skaitiniai_pozymiai), pasirinktas_perplexity, seed = s)
    gauti_eilutes(Y, aibe_A, pasirinktas_perplexity, s, "Random")
  }))
} else {
  tsne_visi <- ankstesni$projekcijos
  seed_reiksmes <- ankstesni$seklos
}
# 6. METODŲ KOKYBĖ IR STABILUMAS
# ==========================================================

# t-SNE 5 Random projekcijos jau yra tsne_visi.
# UMAP čia skaičiuojamas su TUO PAČIU umap paketu kaip 5.4 skyriuje.

k_6 <- c(5L, 15L, 50L)
umap_seed_6 <- c(615586L, 123456L, 987654L, 424242L, 505050L)

# 6.1. Lokali struktūra
# Originalios A aibės kaimynai apskaičiuojami tik vieną kartą.
originalas_6 <- paruosti_kaimynus(modeliai$A$atstumai, k_6)

# PCA ir galutinio metrinio MDS (SMACOF) rezultatų NEPERSKAIČIUOJAME.
pagrindiniai_6 <- subset(
  abc_rezultatai,
  Aibe == "A" & Metodas %in% c("PCA", "Metrinis_SMACOF")
)
pagrindiniai_6$Metodas[pagrindiniai_6$Metodas == "Metrinis_SMACOF"] <- "MDS"
pagrindiniai_6$seed <- NA_integer_

lokalus_6 <- list()
globalus_6 <- list()
idx_6 <- 1L

# Visoms projekcijoms taikomi tie patys pradiniai atstumai.
# Globalios metrikos neturi kaimynų parametro k.
d_pradiniai_6 <- as.vector(as.dist(modeliai$A$atstumai))

ivertinti_6 <- function(Y, metodas, seed) {
  stopifnot(nrow(Y) == nrow(aibe_A), ncol(Y) == 2L, all(is.finite(Y)))
  lok <- vertinti_projekcija(Y, originalas_6, k_6)
  lok$Metodas <- metodas
  lok$seed <- seed
  
  d_Y <- as.vector(dist(Y))
  glob <- data.frame(
    Metodas = metodas,
    seed = seed,
    Normalizuotas_Stress = normalized_stress(d_pradiniai_6, d_Y),
    Spearman = cor(d_pradiniai_6, d_Y, method = "spearman")
  )
  list(lok = lok, glob = glob)
}

# t-SNE: tie patys penki A aibės Random paleidimai, perplexity = 30.
for (s in seed_reiksmes) {
  z <- subset(tsne_visi, perplexity == pasirinktas_perplexity &
                inicializacija == "Random" & seed == s)
  Y <- suderinti(z, aibe_A)
  cat("6 skyrius: t-SNE seed =", s, "\n")
  rez <- ivertinti_6(Y, "t-SNE", s)
  lokalus_6[[idx_6]] <- rez$lok
  globalus_6[[idx_6]] <- rez$glob
  idx_6 <- idx_6 + 1L
}

for (s in umap_seed_6) {
  cat("6 skyrius: UMAP seed =", s, "\n")
  cfg <- umap::umap.defaults
  cfg$n_neighbors <- 30
  cfg$min_dist <- 0.5
  cfg$random_state <- s
  set.seed(s)
  Y <- umap::umap(skaitiniai_pozymiai, config = cfg)$layout
  rez <- ivertinti_6(Y, "UMAP", s)
  lokalus_6[[idx_6]] <- rez$lok
  globalus_6[[idx_6]] <- rez$glob
  idx_6 <- idx_6 + 1L
}

# 6.1. Visų metodų lokalios metrikos (k = 5, 15, 50).
lokalios_6 <- rbind(
  data.frame(Metodas = pagrindiniai_6$Metodas,
             seed = pagrindiniai_6$seed,
             k = pagrindiniai_6$k,
             Trustworthiness = pagrindiniai_6$Trustworthiness,
             Continuity = pagrindiniai_6$Continuity,
             KNN_isaugojimas = pagrindiniai_6$KNN_isaugojimas),
  do.call(rbind, lokalus_6)[, c("Metodas", "seed", "k",
                                "Trustworthiness", "Continuity", "KNN_isaugojimas")]
)
rownames(lokalios_6) <- NULL
write.csv(lokalios_6, "6_1_lokalios_visi_paleidimai.csv", row.names = FALSE)

# 6.2. Globalios metrikos: PCA/SMACOF iš draugo rezultatų,
# t-SNE/UMAP iš tų pačių projekcijų kaip 6.1 skyriuje.
globalios_6 <- rbind(
  data.frame(Metodas = c("PCA", "MDS"), seed = NA_integer_,
             Normalizuotas_Stress = c(
               pagrindiniai_6$Normalized_Stress[pagrindiniai_6$Metodas == "PCA"][1],
               pagrindiniai_6$Normalized_Stress[pagrindiniai_6$Metodas == "MDS"][1]),
             Spearman = c(
               pagrindiniai_6$Spearman[pagrindiniai_6$Metodas == "PCA"][1],
               pagrindiniai_6$Spearman[pagrindiniai_6$Metodas == "MDS"][1])),
  do.call(rbind, globalus_6)
)
rownames(globalios_6) <- NULL
write.csv(globalios_6, "6_2_globalios_visi_paleidimai.csv", row.names = FALSE)

# 6.3. Stabilumas: penkių t-SNE ir UMAP paleidimų vidurkiai ir SD.
vid_sd_6 <- function(x) c(vid = mean(x), SD = if (length(x) > 1) sd(x) else NA_real_)

lokalios_suvestine_6 <- do.call(rbind, lapply(
  split(lokalios_6, list(lokalios_6$Metodas, lokalios_6$k), drop = TRUE),
  function(d) data.frame(
    Metodas = d$Metodas[1], k = d$k[1], N = nrow(d),
    T_vid = mean(d$Trustworthiness),
    T_SD = if (nrow(d) > 1) sd(d$Trustworthiness) else NA_real_,
    C_vid = mean(d$Continuity),
    C_SD = if (nrow(d) > 1) sd(d$Continuity) else NA_real_,
    KNN_proc_vid = 100 * mean(d$KNN_isaugojimas),
    KNN_proc_SD = if (nrow(d) > 1) 100 * sd(d$KNN_isaugojimas) else NA_real_
  )
))
rownames(lokalios_suvestine_6) <- NULL
lokalios_suvestine_6 <- lokalios_suvestine_6[
  order(match(lokalios_suvestine_6$Metodas, c("PCA", "MDS", "t-SNE", "UMAP")),
        lokalios_suvestine_6$k), ]
write.csv(lokalios_suvestine_6, "6_1_lokalios_suvestine.csv", row.names = FALSE)

globalios_suvestine_6 <- do.call(rbind, lapply(
  split(globalios_6, globalios_6$Metodas),
  function(d) data.frame(
    Metodas = d$Metodas[1], N = nrow(d),
    Stress_vid = mean(d$Normalizuotas_Stress),
    Stress_SD = if (nrow(d) > 1) sd(d$Normalizuotas_Stress) else NA_real_,
    Spearman_vid = mean(d$Spearman),
    Spearman_SD = if (nrow(d) > 1) sd(d$Spearman) else NA_real_
  )
))
rownames(globalios_suvestine_6) <- NULL
globalios_suvestine_6 <- globalios_suvestine_6[
  match(c("PCA", "MDS", "t-SNE", "UMAP"), globalios_suvestine_6$Metodas), ]
write.csv(globalios_suvestine_6, "6_2_globalios_suvestine.csv", row.names = FALSE)

cat("\n6.1. LOKALIOS METRIKOS (KNN %):\n")
print(lokalios_suvestine_6, row.names = FALSE)
cat("\n6.2. GLOBALIOS METRIKOS:\n")
print(globalios_suvestine_6, row.names = FALSE)
cat("\n6.3. Stabilumas: t-SNE ir UMAP SD pateikti abiejose suvestinėse.\n")

# ============================================================
# 7. SKYRIUS: UMAP JAUTRUMO DUOMENŲ PARUOŠIMUI TYRIMAS
stopifnot(exists("aibe_A"), exists("aibe_B"), exists("aibe_C"))
if (!requireNamespace("umap", quietly = TRUE)) stop("Reikia paketo umap")
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Reikia paketo ggplot2")

# DUOMENŲ MASYVŲ PARUOŠIMAS
pozymiai_A <- sprintf("V%02d", 1:48)
X_A <- as.matrix(aibe_A[, pozymiai_A, drop = FALSE])
X_B <- as.matrix(aibe_B[, grep("^V[0-9]{2}$", names(aibe_B), value = TRUE), drop = FALSE])
X_C <- as.matrix(aibe_C[, pozymiai_A, drop = FALSE])
stopifnot(all(is.finite(X_A)), all(is.finite(X_B)), all(is.finite(X_C)))

# UMAP PARAMETRAI IR SĖKLOS
n_neighbors_pasirinktas <- 30
min_dist_pasirinktas <- 0.5
seed_reiksmes <- c(145042, 615586, 123456, 987654, 424242)
naudoti_ankstesnius <- TRUE
k_tyrimo <- 15L

# PAGALBINĖS METRIKŲ FUNKCIJOS
paruosti_kaimynus <- function(X_ar_dist, k) {
  if (inherits(X_ar_dist, "dist")) {
    dX <- as.matrix(X_ar_dist)
  } else if (is.matrix(X_ar_dist) && nrow(X_ar_dist) == ncol(X_ar_dist) && isSymmetric(X_ar_dist)) {
    dX <- X_ar_dist
  } else {
    dX <- as.matrix(dist(X_ar_dist))
  }
  N <- nrow(dX)
  knn_X <- t(sapply(seq_len(N), function(i) {
    indeksai <- seq_len(N)[-i]
    indeksai[order(dX[i, indeksai], indeksai)][seq_len(k)]
  }))
  rank_X <- matrix(0, N, N)
  for (i in 1:N) {
    indeksai <- seq_len(N)[-i]
    tvarka <- indeksai[order(dX[i, indeksai], indeksai)]
    rank_X[i, tvarka] <- seq_len(N - 1)
  }
  list(dX = dX, knn_X = knn_X, rank_X = rank_X, N = N, k = k)
}

vertinti_projekcija <- function(Y, orig, k) {
  dY <- as.matrix(dist(Y))
  N <- orig$N
  knn_Y <- t(sapply(seq_len(N), function(i) {
    indeksai <- seq_len(N)[-i]
    indeksai[order(dY[i, indeksai], indeksai)][seq_len(k)]
  }))
  rank_Y <- matrix(0, N, N)
  for (i in 1:N) {
    indeksai <- seq_len(N)[-i]
    tvarka <- indeksai[order(dY[i, indeksai], indeksai)]
    rank_Y[i, tvarka] <- seq_len(N - 1)
  }
  
  t_sum <- c_sum <- knn_sum <- 0
  for (i in 1:N) {
    x_k <- orig$knn_X[i, ]
    y_k <- knn_Y[i, ]
    
    knn_sum <- knn_sum + length(intersect(x_k, y_k)) / k
    
    diff_y <- setdiff(y_k, x_k)
    if (length(diff_y) > 0) {
      t_sum <- t_sum + sum(orig$rank_X[i, diff_y] - k)
    }
    
    diff_x <- setdiff(x_k, y_k)
    if (length(diff_x) > 0) {
      c_sum <- c_sum + sum(rank_Y[i, diff_x] - k)
    }
  }
  
  denom <- N * k * (2 * N - 3 * k - 1)
  list(
    Trustworthiness = 1 - 2 * t_sum / denom,
    Continuity = 1 - 2 * c_sum / denom,
    KNN_isaugojimas = knn_sum / N
  )
}

vertinti_k15 <- function(Y, originalas) {
  x <- vertinti_projekcija(Y, originalas, k_tyrimo)
  data.frame(
    Trustworthiness = x$Trustworthiness,
    Continuity = x$Continuity,
    KNN_proc = 100 * x$KNN_isaugojimas
  )
}

paleisti_umap <- function(X, n_neighbors = 30, min_dist = 0.5, seed = NULL) {
  cfg <- umap::umap.defaults
  cfg$n_neighbors <- n_neighbors
  cfg$min_dist <- min_dist
  if (!is.null(seed)) cfg$random_state <- seed
  if (!is.null(seed)) set.seed(seed)
  umap::umap(X, config = cfg)$layout
}

gauti_eilutes <- function(Y, aibe, seed) {
  data.frame(
    object_id = aibe$object_id,
    class = aibe$class,
    UMAP1 = Y[, 1], UMAP2 = Y[, 2],
    seed = seed
  )
}

suderinti <- function(df, aibe) {
  stopifnot(nrow(df) == nrow(aibe), !anyDuplicated(df$object_id))
  idx <- match(as.character(aibe$object_id), as.character(df$object_id))
  stopifnot(!anyNA(idx))
  as.matrix(df[idx, c("UMAP1", "UMAP2"), drop = FALSE])
}

# PROJEKCIJŲ SKAIČIAVIMAS (A, B, C)
skaiciuoti_ar_nuskaityti_umap <- function(aibe, X, vardas) {
  failas <- paste0("umap_", vardas, "_visi_rezultatai.csv")
  tinka <- FALSE
  if (naudoti_ankstesnius && file.exists(failas)) {
    senas <- read.csv(failas, stringsAsFactors = FALSE)
    if (all(c("object_id", "UMAP1", "UMAP2", "seed") %in% names(senas))) {
      tinka <- nrow(senas) == nrow(aibe) * length(seed_reiksmes) &&
        setequal(as.character(senas$object_id), as.character(aibe$object_id)) &&
        setequal(unique(senas$seed), seed_reiksmes) &&
        all(table(senas$seed) == nrow(aibe)) &&
        all(is.finite(senas$UMAP1)) && all(is.finite(senas$UMAP2))
    }
  }
  if (tinka) {
    cat("UMAP", vardas, ": naudojamos anksčiau išsaugotos projekcijos.\n")
    return(senas)
  }
  ats <- vector("list", length(seed_reiksmes))
  for (j in seq_along(seed_reiksmes)) {
    s <- seed_reiksmes[j]
    cat("UMAP", vardas, ": seed =", s, "\n")
    Y <- paleisti_umap(X, n_neighbors_pasirinktas, min_dist_pasirinktas, seed = s)
    ats[[j]] <- gauti_eilutes(Y, aibe, s)
  }
  ats <- do.call(rbind, ats)
  rownames(ats) <- NULL
  write.csv(ats, failas, row.names = FALSE)
  ats
}

umap_A_visi <- skaiciuoti_ar_nuskaityti_umap(aibe_A, X_A, "A")
umap_B_visi <- skaiciuoti_ar_nuskaityti_umap(aibe_B, X_B, "B")
umap_C_visi <- skaiciuoti_ar_nuskaityti_umap(aibe_C, X_C, "C")

# 7.1 KORELIUOJANČIŲ POŽYMIŲ ŠALINIMO POVEIKIS (A PRIEŠ B)

originalas_A <- if (exists("modeliai") && !is.null(modeliai$A$atstumai)) {
  paruosti_kaimynus(modeliai$A$atstumai, k_tyrimo)
} else {
  paruosti_kaimynus(X_A, k_tyrimo)
}

jautrumas_AB <- list()
for (s in seed_reiksmes) {
  z_A <- subset(umap_A_visi, seed == s)
  z_B <- subset(umap_B_visi, seed == s)
  Y_A <- suderinti(z_A, aibe_A)
  Y_B <- suderinti(z_B, aibe_B)
  
  idx_B <- match(as.character(aibe_A$object_id), as.character(aibe_B$object_id))
  stopifnot(!anyNA(idx_B))
  Y_B <- Y_B[idx_B, , drop = FALSE]
  
  jautrumas_AB[[paste0("A_", s)]] <- cbind(Aibe = "A", seed = s, vertinti_k15(Y_A, originalas_A))
  jautrumas_AB[[paste0("B_", s)]] <- cbind(Aibe = "B", seed = s, vertinti_k15(Y_B, originalas_A))
}

AB_rezultatai <- do.call(rbind, jautrumas_AB)
rownames(AB_rezultatai) <- NULL
write.csv(AB_rezultatai, "umap_7_1_A_B_palyginimas.csv", row.names = FALSE)

rm(originalas_A)
gc(verbose = FALSE)

# 7.2 EKSTREMALIŲ IŠSKIRČIŲ ŠALINIMO POVEIKIS (A PRIEŠ C)

originalas_C <- if (exists("modeliai") && !is.null(modeliai$C$atstumai)) {
  paruosti_kaimynus(modeliai$C$atstumai, k_tyrimo)
} else {
  paruosti_kaimynus(X_C, k_tyrimo)
}

ind_C_is_A <- match(as.character(aibe_C$object_id), as.character(aibe_A$object_id))
stopifnot(!anyNA(ind_C_is_A))

jautrumas_AC <- list()
for (s in seed_reiksmes) {
  z_A <- subset(umap_A_visi, seed == s)
  z_C <- subset(umap_C_visi, seed == s)
  
  Y_A <- suderinti(z_A, aibe_A)[ind_C_is_A, , drop = FALSE]
  Y_C <- suderinti(z_C, aibe_C)
  
  jautrumas_AC[[paste0("A_", s)]] <- cbind(Aibe = "A_bendri_su_C", seed = s, vertinti_k15(Y_A, originalas_C))
  jautrumas_AC[[paste0("C_", s)]] <- cbind(Aibe = "C", seed = s, vertinti_k15(Y_C, originalas_C))
}

AC_rezultatai <- do.call(rbind, jautrumas_AC)
rownames(AC_rezultatai) <- NULL
write.csv(AC_rezultatai, "umap_7_2_A_C_palyginimas.csv", row.names = FALSE)

rm(originalas_C)
gc(verbose = FALSE)

# SUVESTINĖS SKAIČIAVIMAS

vid_sd <- function(d) {
  data.frame(
    N = nrow(d),
    T_vid = mean(d$Trustworthiness),
    T_sd = sd(d$Trustworthiness),
    C_vid = mean(d$Continuity),
    C_sd = sd(d$Continuity),
    KNN_proc_vid = mean(d$KNN_proc),
    KNN_proc_sd = sd(d$KNN_proc)
  )
}

suvesti_jautruma <- function(df, tyrimas) {
  dalys <- split(df, df$Aibe)
  out <- do.call(rbind, lapply(names(dalys), function(a) {
    cbind(Tyrimas = tyrimas, Aibe = a, vid_sd(dalys[[a]]))
  }))
  rownames(out) <- NULL
  out
}

jautrumo_suvestine <- rbind(
  suvesti_jautruma(AB_rezultatai, "7.1_A_B"),
  suvesti_jautruma(AC_rezultatai, "7.2_A_C")
)

print(jautrumo_suvestine, row.names = FALSE)
write.csv(jautrumo_suvestine, "umap_7_jautrumo_suvestine.csv", row.names = FALSE)

# GRAFIKŲ BRAIŽYMAS IR IŠSAUGOJIMAS
braizyti_jautruma <- function(duomenys, pavadinimas, failas, aibiu_tvarka) {
  
  grafiko_duomenys <- rbind(
    data.frame(
      Aibe = duomenys$Aibe,
      Metrika = "Trustworthiness",
      Vidurkis = duomenys$T_vid,
      SD = duomenys$T_sd
    ),
    data.frame(
      Aibe = duomenys$Aibe,
      Metrika = "Continuity",
      Vidurkis = duomenys$C_vid,
      SD = duomenys$C_sd
    ),
    data.frame(
      Aibe = duomenys$Aibe,
      Metrika = "KNN išsaugojimas (%)",
      Vidurkis = duomenys$KNN_proc_vid,
      SD = duomenys$KNN_proc_sd
    )
  )
  
  grafiko_duomenys$Aibe <- factor(
    grafiko_duomenys$Aibe,
    levels = aibiu_tvarka
  )
  
  grafiko_duomenys$Metrika <- factor(
    grafiko_duomenys$Metrika,
    levels = c("Trustworthiness", "Continuity", "KNN išsaugojimas (%)")
  )
  
  grafiko_duomenys$apatine <- grafiko_duomenys$Vidurkis - grafiko_duomenys$SD
  grafiko_duomenys$virsutine <- grafiko_duomenys$Vidurkis + grafiko_duomenys$SD
  
  grafikas <- ggplot2::ggplot(
    grafiko_duomenys,
    ggplot2::aes(x = Aibe, y = Vidurkis, color = Aibe)
  ) +
    ggplot2::geom_point(size = 3.5) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = apatine, ymax = virsutine),
      width = 0.12,
      linewidth = 0.8
    ) +
    ggplot2::facet_wrap(
      ~ Metrika,
      scales = "free_y",
      ncol = 3
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.25, 0.25))
    ) +
    ggplot2::labs(
      title = pavadinimas,
      subtitle = "UMAP | n_neighbors = 30 | min_dist = 0.5 | k = 15 | 5 paleidimų vidurkis ± SD",
      x = "Duomenų aibė",
      y = "Metrikos reikšmė"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      legend.position = "none",
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(size = 10),
      plot.title = ggplot2::element_text(face = "bold")
    )
  
  print(grafikas)
  
  ggplot2::ggsave(
    filename = failas,
    plot = grafikas,
    width = 12,
    height = 4.5,
    dpi = 300
  )
}

# 7.1. Stipriai koreliuojančių požymių pašalinimas
duomenys_71 <- subset(jautrumo_suvestine, Tyrimas == "7.1_A_B")
braizyti_jautruma(
  duomenys = duomenys_71,
  pavadinimas = "UMAP jautrumas koreliuojančių požymių pašalinimui",
  failas = "umap_7_1_trys_metrikos.png",
  aibiu_tvarka = c("A", "B")
)

# 7.2. Ekstremalių išskirčių pašalinimas
duomenys_72 <- subset(jautrumo_suvestine, Tyrimas == "7.2_A_C")
duomenys_72$Aibe[duomenys_72$Aibe == "A_bendri_su_C"] <- "A (bendri su C)"

braizyti_jautruma(
  duomenys = duomenys_72,
  pavadinimas = "UMAP jautrumas ekstremalių išskirčių pašalinimui",
  failas = "umap_7_2_trys_metrikos.png",
  aibiu_tvarka = c("A (bendri su C)", "C")
)

  message("Baigta. Rezultatai: ", getwd())
})()
