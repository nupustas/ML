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

  katalogas <- file.path(dirname(kelias), "ML2_A30_rezultatai", "01_PCA_MDS")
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
  paketai <- c("smacof")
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
aibes <- list(A = aibe_A, B = aibe_B, C = aibe_C)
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
issaugoti(abc_rezultatai, "ABC_visos_kokybes_metrikos.csv")
issaugoti(pca_dispersijos_palyginimas, "ABC_PCA_dispersijos_palyginimas.csv")

# ------------------------------------------------------------
# BENDRU ORIGINALIU OBJEKTU IR VIENODU ATSTUMU PALYGINIMAS

c_indeksai_A <- match(aibe_C$object_id, aibe_A$object_id)
stopifnot(!anyNA(c_indeksai_A))
a_bendros_projekcijos <- lapply(modeliai$A$projekcijos,
                                function(x) x[c_indeksai_A, , drop = FALSE])
ac_A <- ivertinti_metodus(a_bendros_projekcijos, modeliai$C$atstumai,
                          k_reiksmes, "A_bendri_su_C")
ac_C <- subset(abc_rezultatai, Aibe == "C")
ac_palyginimas <- rbind(ac_A, ac_C)
issaugoti(ac_palyginimas, "AC_bendru_objektu_palyginimas.csv")

# A ir B: abu turi 3960 vienodu objektu, bet skirtingus pozymius.
# Abu modelius papildomai matuojame pagal originalius A atstumus.
ab_A <- subset(abc_rezultatai, Aibe == "A")
ab_B <- ivertinti_metodus(modeliai$B$projekcijos, modeliai$A$atstumai,
                          k_reiksmes, "B_pagal_A_atstumus")
ab_palyginimas <- rbind(ab_A, ab_B)
issaugoti(ab_palyginimas, "AB_vienodu_atstumu_palyginimas.csv")

# ------------------------------------------------------------
# PCA KOMPONENCIU SVORIU TYRIMAS
gauti_top_pozymius <- function(pca_modelis, komponente, kiekis = 10L) {
  sv <- pca_modelis$rotation[, komponente]
  tab <- data.frame(Pozymis = names(sv), Svoris = as.numeric(sv),
                    Absoliutus_svoris = abs(as.numeric(sv)))
  head(tab[order(tab$Absoliutus_svoris, decreasing = TRUE), ], kiekis)
}
top_visi <- do.call(rbind, lapply(names(modeliai), function(vardas) {
  do.call(rbind, lapply(1:2, function(j) {
    tab <- gauti_top_pozymius(modeliai[[vardas]]$pca, j)
    cbind(Aibe = vardas, Komponente = paste0("PC", j), tab)
  }))
}))
rownames(top_visi) <- NULL
issaugoti(top_visi, "ABC_PCA_svarbiausi_pozymiai.csv")


sv_A <- modeliai$A$pca$rotation[, 1:2]
sv_C <- modeliai$C$pca$rotation[, 1:2]
ac_svoriai <- data.frame(Pozymis = rownames(sv_A),
                         A_PC1 = abs(sv_A[, 1]), C_PC1 = abs(sv_C[, 1]),
                         A_PC2 = abs(sv_A[, 2]), C_PC2 = abs(sv_C[, 2]))
ac_svoriai$PC1_pokytis <- ac_svoriai$C_PC1 - ac_svoriai$A_PC1
ac_svoriai$PC2_pokytis <- ac_svoriai$C_PC2 - ac_svoriai$A_PC2
issaugoti(ac_svoriai, "AC_PCA_svoriu_palyginimas.csv")

for (j in 1:2) {
  top <- gauti_top_pozymius(modeliai$C$pca, j)
  barplot(rev(top$Svoris), names.arg = rev(top$Pozymis),
          horiz = TRUE, las = 1, col = if (j == 1) "steelblue" else "tomato",
          main = paste("C aibe: svarbiausi PC", j, "svoriai"),
          xlab = "Komponentes svoris")
}

# ------------------------------------------------------------
# SUVESTINE
cat("\n===== PCA DISPERSIJA =====\n")
print(pca_dispersijos_palyginimas)
cat("\n===== A, B, C METRIKOS =====\n")
print(abc_rezultatai)
cat("\n===== A IR C: BENDRI OBJEKTAI =====\n")
print(ac_palyginimas)
cat("\n===== A IR B: A PRADINIAI ATSTUMAI =====\n")
print(ab_palyginimas)




cat("\nRezultatai issaugoti kataloge:", normalizePath(rezultatu_katalogas), "\n")

saveRDS(list(A = aibe_A, metrikos = abc_rezultatai), "pca_mds_6.rds")

  message("Baigta. Rezultatai: ", getwd())
})()
