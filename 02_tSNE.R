# ============================================================
# t-SNE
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

  katalogas <- file.path(dirname(kelias), "ML2_A30_rezultatai", "02_tSNE")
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
  paketai <- c("Rtsne", "ggplot2")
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
modeliai <- list(A = list(atstumai = as.matrix(dist(aibe_A[pozymiai]))),
                 C = list(atstumai = as.matrix(dist(aibe_C[pozymiai]))))
pozymiai_A <- sprintf("V%02d", 1:48)
X_A <- as.matrix(aibe_A[, pozymiai_A, drop = FALSE])
X_B <- as.matrix(aibe_B[, grep("^V[0-9]{2}$", names(aibe_B), value = TRUE), drop = FALSE])
X_C <- as.matrix(aibe_C[, pozymiai_A, drop = FALSE])
stopifnot(all(is.finite(X_A)), all(is.finite(X_B)), all(is.finite(X_C)))

perplexity_reiksmes <- c(5, 15, 30, 50)
pasirinktas_perplexity <- 30
# Fiksuotos sėklos užtikrina atkuriamumą ir A/B/C palyginamumą.
# Jei jau yra ankstesnis A rezultatų failas, naudojamos jame įrašytas seed
set.seed(2026)
seed_reiksmes <- sample.int(1000000, 5)

# kad nenaudoti anksčiau išsaugotų rezultatų, pakeisti į FALSE.
naudoti_ankstesnius <- TRUE

pca_pradine <- function(X) {
  Y <- prcomp(X, center = TRUE, scale. = FALSE)$x[, 1:2, drop = FALSE]
  Y / sd(as.vector(Y)) * 0.0001
}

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

# Patikrinti, ar A rezultatų faile yra visos 4 perplexity reikšmės,
# po penkis Random paleidimus ir PCA inicializacija kiekvienam p.
A_failas <- "tsne_A_visi_rezultatai.csv"
A_is_kesio <- FALSE
if (naudoti_ankstesnius && file.exists(A_failas)) {
  senas <- read.csv(A_failas, stringsAsFactors = FALSE)
  reikalingi <- c("object_id", "class", "tSNE1", "tSNE2", "perplexity", "seed", "inicializacija")
  if (all(reikalingi %in% names(senas))) {
    random <- subset(senas, inicializacija == "Random")
    pca <- subset(senas, inicializacija == "PCA")
    seni_seed <- unique(random$seed)
    A_is_kesio <- length(seni_seed) == 5 && !anyNA(seni_seed) &&
      all(vapply(perplexity_reiksmes, function(p) {
        z <- random[random$perplexity == p, ]
        all(seni_seed %in% z$seed) && nrow(z) == 5 * nrow(aibe_A) &&
          nrow(pca[pca$perplexity == p, ]) == nrow(aibe_A)
      }, logical(1))) &&
      setequal(as.character(senas$object_id), as.character(aibe_A$object_id))
    if (A_is_kesio) seed_reiksmes <- as.integer(seni_seed)
  }
}

if (A_is_kesio) {
  cat("t-SNE A: naudojamas jau išsaugotas failas; projekcijos nekartojamos.\n")
  tsne_visi <- senas
} else {
  cat("t-SNE A: skaičiuojamos 4 perplexity x 5 Random + 4 PCA projekcijos.\n")
  tsne_rezultatai <- list()
  indeksas <- 1L
  init_A <- pca_pradine(X_A)
  for (p in perplexity_reiksmes) {
    for (s in seed_reiksmes) {
      cat("A: perplexity =", p, ", Random seed =", s, "\n")
      Y <- paleisti_tsne(X_A, p, seed = s)
      tsne_rezultatai[[indeksas]] <- gauti_eilutes(Y, aibe_A, p, s, "Random")
      indeksas <- indeksas + 1L
    }
    cat("A: perplexity =", p, ", PCA inicializacija\n")
    Y <- paleisti_tsne(X_A, p, Y_init = init_A)
    tsne_rezultatai[[indeksas]] <- gauti_eilutes(Y, aibe_A, p, NA_integer_, "PCA")
    indeksas <- indeksas + 1L
  }
  tsne_visi <- do.call(rbind, tsne_rezultatai)
  rownames(tsne_visi) <- NULL
  write.csv(tsne_visi, A_failas, row.names = FALSE)
}

# Visada naudojamas tas pats penkių sėklų rinkinys A, B ir C.
cat("Naudojamos sėklos:", paste(seed_reiksmes, collapse = ", "), "\n")

# ------------------------------------------------------------
# INICIALIZACIJOS ĮTAKA
k_tyrimo <- 15L
originalas_A <- paruosti_kaimynus(modeliai$A$atstumai, k_tyrimo)
vertinti_k15 <- function(Y, originalas) {
  x <- vertinti_projekcija(Y, originalas, k_tyrimo)
  data.frame(Trustworthiness = x$Trustworthiness,
             Continuity = x$Continuity,
             KNN_proc = 100 * x$KNN_isaugojimas)
}

parametru_rezultatai <- list()
indeksas <- 1L
for (p in perplexity_reiksmes) {
  for (ini in c("Random", "PCA")) {
    z <- subset(tsne_visi, perplexity == p & inicializacija == ini)
    if (ini == "Random") z <- subset(z, seed == seed_reiksmes[1])
    Y <- suderinti(z, aibe_A)
    cat("t-SNE A parametrų vertinimas:", p, ini, "\n")
    parametru_rezultatai[[indeksas]] <- cbind(
      Perplexity = p, Inicializacija = ini,
      Seed = if (ini == "Random") seed_reiksmes[1] else NA_integer_,
      vertinti_k15(Y, originalas_A)
    )
    indeksas <- indeksas + 1L
  }
}

# Penki paleidimai su galutine perplexity=30 konfigūracija.
random_30 <- list()
for (s in seed_reiksmes) {
  z <- subset(tsne_visi, perplexity == pasirinktas_perplexity &
                inicializacija == "Random" & seed == s)
  random_30[[as.character(s)]] <- cbind(
    Perplexity = pasirinktas_perplexity,
    Inicializacija = "Random", Seed = s,
    vertinti_k15(suderinti(z, aibe_A), originalas_A)
  )
}
parametru_lentele <- do.call(rbind, parametru_rezultatai)
random_30_lentele <- do.call(rbind, random_30)
write.csv(parametru_lentele, "tsne_A_perplexity_inicializacijos_palyginimas.csv", row.names = FALSE)
write.csv(random_30_lentele, "tsne_A_30_penki_paleidimai.csv", row.names = FALSE)
print(parametru_lentele, row.names = FALSE)
print(random_30_lentele, row.names = FALSE)

# Palyginimo grafikas: kiekvieno perplexity Trustworthiness pagal inicializaciją.
g1 <- ggplot2::ggplot(parametru_lentele,
                      ggplot2::aes(x = Perplexity, y = Trustworthiness,
                                   color = Inicializacija, group = Inicializacija)) +
  ggplot2::geom_line() + ggplot2::geom_point(size = 2) +
  ggplot2::scale_x_continuous(breaks = perplexity_reiksmes) +
  ggplot2::labs(title = "t-SNE: perplexity ir inicializacijos įtaka",
                subtitle = "A aibė, Trustworthiness, k = 15",
                x = "Perplexity", y = "Trustworthiness") +
  ggplot2::theme_minimal()
print(g1)
ggplot2::ggsave("tsne_A_perplexity_inicializacija.png", g1,
                width = 8, height = 5, dpi = 300)

# Pasirinktos konfigūracijos Random ir PCA 2D projekcijų palyginimas.
seed_palyginimui <- seed_reiksmes[1]
duomenys_grafikui <- subset(
  tsne_visi, perplexity == pasirinktas_perplexity &
    (inicializacija == "PCA" |
       (inicializacija == "Random" & seed == seed_palyginimui))
)
g2 <- ggplot2::ggplot(duomenys_grafikui,
                      ggplot2::aes(tSNE1, tSNE2, color = class)) +
  ggplot2::geom_point(size = 0.7, alpha = 0.7) +
  ggplot2::facet_wrap(~ inicializacija, scales = "free") +
  ggplot2::labs(title = "t-SNE: Random ir PCA inicializacija",
                subtitle = "A aibė, perplexity = 30",
                x = "t-SNE 1", y = "t-SNE 2", color = "Klasė") +
  ggplot2::theme_minimal()
print(g2)
ggplot2::ggsave("tsne_A_random_ir_PCA.png", g2,
                width = 10, height = 5, dpi = 300)

# ------------------------------------------------------------
# B IR C AIBIŲ PROJEKCIJOS SU PASIRINKTA KONFIGŪRACIJA

skaiciuoti_ar_nuskaityti_BC <- function(aibe, X, vardas) {
  failas <- paste0("tsne_", vardas, "_visi_rezultatai.csv")
  tinka <- FALSE
  if (naudoti_ankstesnius && file.exists(failas)) {
    senas <- read.csv(failas, stringsAsFactors = FALSE)
    if (all(c("object_id", "tSNE1", "tSNE2", "perplexity", "seed", "inicializacija") %in% names(senas))) {
      tinka <- nrow(senas) == nrow(aibe) * length(seed_reiksmes) &&
        all(senas$perplexity == pasirinktas_perplexity) &&
        all(senas$inicializacija == "Random") &&
        setequal(as.character(senas$object_id), as.character(aibe$object_id)) &&
        setequal(unique(senas$seed), seed_reiksmes) &&
        all(table(senas$seed) == nrow(aibe))
    }
  }
  if (tinka) {
    cat("t-SNE", vardas, ": naudojamos anksčiau išsaugotos projekcijos.\n")
    return(senas)
  }
  ats <- vector("list", length(seed_reiksmes))
  for (j in seq_along(seed_reiksmes)) {
    s <- seed_reiksmes[j]
    cat("t-SNE", vardas, ": perplexity = 30, seed =", s, "\n")
    Y <- paleisti_tsne(X, pasirinktas_perplexity, seed = s)
    ats[[j]] <- gauti_eilutes(Y, aibe, pasirinktas_perplexity, s, "Random")
  }
  ats <- do.call(rbind, ats)
  rownames(ats) <- NULL
  write.csv(ats, failas, row.names = FALSE)
  ats
}

tsne_B_visi <- skaiciuoti_ar_nuskaityti_BC(aibe_B, X_B, "B")
tsne_C_visi <- skaiciuoti_ar_nuskaityti_BC(aibe_C, X_C, "C")

# ------------------------------------------------------------
# 7.1 KORELIUOJANČIŲ POŽYMIŲ ŠALINIMO POVEIKIS (A PRIEŠ B)

jautrumas_AB <- list()
for (s in seed_reiksmes) {
  z_A <- subset(tsne_visi, perplexity == pasirinktas_perplexity &
                  inicializacija == "Random" & seed == s)
  z_B <- subset(tsne_B_visi, seed == s)
  Y_A <- suderinti(z_A, aibe_A)
  Y_B <- suderinti(z_B, aibe_B)
  
  # Jei B objektų tvarka skiriasi, išdėstome pagal A object_id.
  idx_B <- match(as.character(aibe_A$object_id), as.character(aibe_B$object_id))
  stopifnot(!anyNA(idx_B))
  Y_B <- Y_B[idx_B, , drop = FALSE]
  
  jautrumas_AB[[paste0("A_", s)]] <- cbind(
    Aibe = "A",
    seed = s,
    vertinti_k15(Y_A, originalas_A)
  )
  
  jautrumas_AB[[paste0("B_", s)]] <- cbind(
    Aibe = "B",
    seed = s,
    vertinti_k15(Y_B, originalas_A)
  )
}

AB_rezultatai <- do.call(rbind, jautrumas_AB)
rownames(AB_rezultatai) <- NULL
write.csv(AB_rezultatai, "tsne_7_1_A_B_palyginimas.csv", row.names = FALSE)
print(AB_rezultatai, row.names = FALSE)

rm(originalas_A)
gc(verbose = FALSE)


# ------------------------------------------------------------
# 4. 7.2 EKSTREMALIŲ IŠSKIRČIŲ ŠALINIMO POVEIKIS (A PRIEŠ C)

originalas_C <- paruosti_kaimynus(modeliai$C$atstumai, k_tyrimo)
ind_C_is_A <- match(as.character(aibe_C$object_id), as.character(aibe_A$object_id))
stopifnot(!anyNA(ind_C_is_A))

jautrumas_AC <- list()
for (s in seed_reiksmes) {
  z_A <- subset(tsne_visi, perplexity == pasirinktas_perplexity &
                  inicializacija == "Random" & seed == s)
  z_C <- subset(tsne_C_visi, seed == s)
  
  Y_A <- suderinti(z_A, aibe_A)[ind_C_is_A, , drop = FALSE]
  Y_C <- suderinti(z_C, aibe_C)
  
  jautrumas_AC[[paste0("A_", s)]] <- cbind(
    Aibe = "A_bendri_su_C",
    seed = s,
    vertinti_k15(Y_A, originalas_C)
  )
  
  jautrumas_AC[[paste0("C_", s)]] <- cbind(
    Aibe = "C",
    seed = s,
    vertinti_k15(Y_C, originalas_C)
  )
}

AC_rezultatai <- do.call(rbind, jautrumas_AC)
rownames(AC_rezultatai) <- NULL
write.csv(AC_rezultatai, "tsne_7_2_A_C_palyginimas.csv", row.names = FALSE)
print(AC_rezultatai, row.names = FALSE)

rm(originalas_C)
gc(verbose = FALSE)


# Penkių paleidimų vidurkiai ir standartiniai nuokrypiai 7 skyriui.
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
write.csv(jautrumo_suvestine, "tsne_7_jautrumo_suvestine.csv", row.names = FALSE)



# GRAFIKAI 7.1 IR 7.2
# ------------------------------------------------------------

braizyti_jautruma <- function(duomenys, pavadinimas, failas, aibiu_tvarka) {
  
  # Trijų metrikų duomenys vienam grafikui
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
    levels = c(
      "Trustworthiness",
      "Continuity",
      "KNN išsaugojimas (%)"
    )
  )
  
  # Kiekvienai metrikai atskirai nustatomas priartintas Y intervalas
  # Taip matomi ir labai maži A bei C skirtumai
  grafiko_duomenys$apatine <- grafiko_duomenys$Vidurkis -
    grafiko_duomenys$SD
  
  grafiko_duomenys$virsutine <- grafiko_duomenys$Vidurkis +
    grafiko_duomenys$SD
  
  grafikas <- ggplot(
    grafiko_duomenys,
    aes(x = Aibe, y = Vidurkis, color = Aibe)
  ) +
    geom_point(size = 3.5) +
    geom_errorbar(
      aes(ymin = apatine, ymax = virsutine),
      width = 0.12,
      linewidth = 0.8
    ) +
    facet_wrap(
      ~ Metrika,
      scales = "free_y",
      ncol = 3
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.25, 0.25))
    ) +
    labs(
      title = pavadinimas,
      subtitle = "t-SNE | perplexity = 30 | k = 15 | 5 paleidimų vidurkis ± SD",
      x = "Duomenų aibė",
      y = "Metrikos reikšmė"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(size = 10),
      plot.title = element_text(face = "bold")
    )
  
  print(grafikas)
  
  ggsave(
    filename = failas,
    plot = grafikas,
    width = 12,
    height = 4.5,
    dpi = 300
  )
}

# 7.1. Stipriai koreliuojančių požymių pašalinimas
duomenys_71 <- subset(
  jautrumo_suvestine,
  Tyrimas == "7.1_A_B"
)

braizyti_jautruma(
  duomenys = duomenys_71,
  pavadinimas = "t-SNE jautrumas koreliuojančių požymių pašalinimui",
  failas = "tsne_7_1_trys_metrikos.png",
  aibiu_tvarka = c("A", "B")
)

# 7.2. Ekstremalių išskirčių pašalinimas
duomenys_72 <- subset(
  jautrumo_suvestine,
  Tyrimas == "7.2_A_C"
)

duomenys_72$Aibe[
  duomenys_72$Aibe == "A_bendri_su_C"
] <- "A (bendri su C)"

braizyti_jautruma(
  duomenys = duomenys_72,
  pavadinimas = "t-SNE jautrumas ekstremalių išskirčių pašalinimui",
  failas = "tsne_7_2_trys_metrikos.png",
  aibiu_tvarka = c("A (bendri su C)", "C")
)

cat("\nAbu t-SNE jautrumo grafikai išsaugoti.\n")

saveRDS(list(A = aibe_A, projekcijos = tsne_visi, seklos = seed_reiksmes), "tsne_6.rds")

  message("Baigta. Rezultatai: ", getwd())
})()
