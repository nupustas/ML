vietiniai_failai <- c("duomenys_4darbas_3960.csv", "train_test_indeksai.rds", "cv_folds_5.rds")
rasti_failai <- file.exists(vietiniai_failai)
if (!all(rasti_failai)) {
  if (any(rasti_failai)) {
    stop("Truksta bendru failu: ", paste(vietiniai_failai[!rasti_failai], collapse = ", "),
         ". Naudokite visa ta pati failu rinkini arba A30.csv atskirame kataloge.")
  }
  if (!file.exists("A30.csv")) stop("Darbo kataloge nerastas A30.csv: ", getwd())
  local({
    # Duomenu paruosimas
    duomenys <- read.csv("A30.csv", na.strings = c("", "NA"), stringsAsFactors = FALSE)
    pozymiai <- sprintf("V%02d", 1:48)
    klases <- c("Class_7", "Class_8")
    stopifnot(nrow(duomenys) == 4000L, all(c(pozymiai, "class") %in% names(duomenys)))

    duomenys$object_id <- seq_len(nrow(duomenys))
    duomenys$V04 <- trimws(gsub("\\[|\\]", "", duomenys$V04))
    duomenys$V18 <- trimws(duomenys$V18)
    duomenys$V18[tolower(duomenys$V18) %in%
      c("", "na", "unknown", "error", "not_measured", "?")] <- NA

    for (vardas in pozymiai) {
      reiksmes <- trimws(as.character(duomenys[[vardas]]))
      reiksmes[reiksmes %in% ""] <- NA
      skaiciai <- suppressWarnings(as.numeric(reiksmes))
      if (any(!is.na(reiksmes) & is.na(skaiciai))) {
        stop("Neatpazinta skaitine reiksme stulpelyje ", vardas)
      }
      duomenys[[vardas]] <- skaiciai
    }

    duomenys$class <- factor(trimws(duomenys$class), levels = klases)
    dublikatai <- duplicated(duomenys[c(pozymiai, "class")])
    duomenys <- duomenys[!dublikatai, c("object_id", pozymiai, "class")]
    stopifnot(
      !anyNA(duomenys$class),
      nrow(duomenys) == 3960L,
      all(table(duomenys$class) == 1980L),
      sum(is.na(duomenys[pozymiai])) == 160L
    )

    set.seed(2026, kind = "Mersenne-Twister", normal.kind = "Inversion",
             sample.kind = "Rejection")
    pagal_klase <- split(seq_len(nrow(duomenys)), duomenys$class)
    train_idx <- sort(unlist(lapply(pagal_klase, function(idx) {
      idx[sample.int(length(idx), size = floor(0.8 * length(idx)))]
    }), use.names = FALSE))
    test_idx <- setdiff(seq_len(nrow(duomenys)), train_idx)

    cv_eilutes <- unlist(lapply(split(train_idx, duomenys$class[train_idx]), function(idx) {
      idx[sample.int(length(idx))]
    }), use.names = FALSE)
    cv_folds <- split(cv_eilutes, rep_len(1:5, length(cv_eilutes)))
    names(cv_folds) <- paste0("fold_", 1:5)
    stopifnot(identical(sort(unlist(cv_folds, use.names = FALSE)), train_idx))

    write.csv(duomenys, "duomenys_4darbas_3960.csv", row.names = FALSE, na = "NA")
    saveRDS(list(train = train_idx, test = test_idx), "train_test_indeksai.rds")
    saveRDS(cv_folds, "cv_folds_5.rds")
  })
}



# 4 laboratorinis darbas. Atsitiktinio misko klasifikatorius.
t_visas_start <- proc.time()[["elapsed"]]

if (!requireNamespace("ranger", quietly = TRUE)) {
  stop('Idiekite paketa: install.packages("ranger")')
}

ivestis <- c("duomenys_4darbas_3960.csv", "train_test_indeksai.rds", "cv_folds_5.rds")
truksta <- ivestis[!file.exists(ivestis)]
if (length(truksta)) stop("Kataloge ", getwd(), " truksta: ", paste(truksta, collapse = ", "))

duomenys <- read.csv(ivestis[1], na.strings = c("", "NA"))
indeksai <- readRDS(ivestis[2])
cv_dalys <- readRDS(ivestis[3])
pozymiai <- sprintf("V%02d", 1:48)
klases <- c("Class_7", "Class_8")
sekla <- 2026L

stopifnot(all(c("object_id", pozymiai, "class") %in% names(duomenys)))
duomenys$class <- factor(duomenys$class, levels = klases)

stopifnot(
  !anyNA(duomenys$object_id),
  anyDuplicated(duomenys$object_id) == 0L,
  !anyNA(duomenys$class),
  all(vapply(duomenys[pozymiai], is.numeric, logical(1))),
  identical(sort(c(indeksai$train, indeksai$test)), seq_len(nrow(duomenys))),
  length(cv_dalys) == 5L,
  identical(sort(unlist(cv_dalys, use.names = FALSE)), sort(indeksai$train)),
  all(table(duomenys$class[indeksai$test]) > 0),
  all(vapply(cv_dalys, function(idx) all(table(duomenys$class[idx]) > 0), logical(1)))
)

# Duomenu paruosimas
paruosti_imtis <- function(mokymo_idx, vertinimo_idx) {
  mokymas <- duomenys[mokymo_idx, c(pozymiai, "class")]
  vertinimas <- duomenys[vertinimo_idx, pozymiai]
  
  for (vardas in pozymiai) {
    mediana <- median(mokymas[[vardas]], na.rm = TRUE)
    if (!is.finite(mediana)) {
      stop("Nepavyko apskaiciuoti medianos pozymiui ", vardas)
    }
    mokymas[[vardas]][is.na(mokymas[[vardas]])] <- mediana
    vertinimas[[vardas]][is.na(vertinimas[[vardas]])] <- mediana
  }
  list(mokymas = mokymas, vertinimas = vertinimas)
}

mokyti_miska <- function(mokymas, parametrai, modelio_sekla) {
  ranger::ranger(
    class ~ .,
    data = mokymas,
    mtry = parametrai$mtry,
    num.trees = parametrai$num.trees,
    min.node.size = parametrai$min.node.size,
    seed = modelio_sekla
  )
}

klaidu_matrica <- function(tikros, prognozuotos) {
  table(
    tikra = factor(tikros, levels = klases),
    prognozuota = factor(prognozuotos, levels = klases)
  )
}

macro_f1 <- function(matrica) {
  mean(2 * diag(matrica) / pmax(rowSums(matrica) + colSums(matrica), 1))
}

tinklelis <- expand.grid(
  mtry = c(3L, 6L, 12L),
  num.trees = c(100L, 300L, 500L),
  min.node.size = c(1L, 5L)
)

# 1. Pradinio modelio CV laiko matavimas
pradiniai_parametrai <- data.frame(
  mtry = 6L, num.trees = 500L, min.node.size = 1L
)

t0 <- proc.time()[["elapsed"]]
pradinio_cv_f1 <- numeric(length(cv_dalys))

for (i in seq_along(cv_dalys)) {
  validavimo_idx <- cv_dalys[[i]]
  mokymo_idx <- setdiff(indeksai$train, validavimo_idx)
  bazines_imtys <- paruosti_imtis(mokymo_idx, validavimo_idx)
  bazinis_modelis <- mokyti_miska(
    bazines_imtys$mokymas, pradiniai_parametrai, sekla + i
  )
  bazines_prognozes <- predict(
    bazinis_modelis, data = bazines_imtys$vertinimas
  )$predictions
  pradinio_cv_f1[i] <- macro_f1(klaidu_matrica(
    duomenys$class[validavimo_idx], bazines_prognozes
  ))
}
t_bazinis_cv <- proc.time()[["elapsed"]] - t0

# 2. Hiperparametru paieskos laiko matavimas
cv_validavimo <- matrix(NA_real_, nrow(tinklelis), length(cv_dalys))
cv_mokymo <- cv_validavimo

t0 <- proc.time()[["elapsed"]]

for (i in seq_along(cv_dalys)) {
  cat("CV dalis", i, "is", length(cv_dalys), "\n")
  validavimo_idx <- cv_dalys[[i]]
  mokymo_idx <- setdiff(indeksai$train, validavimo_idx)
  imtys <- paruosti_imtis(mokymo_idx, validavimo_idx)
  
  for (j in seq_len(nrow(tinklelis))) {
    modelis <- mokyti_miska(imtys$mokymas, tinklelis[j, ], sekla + i)
    validavimo_prognozes <- predict(modelis, data = imtys$vertinimas)$predictions
    mokymo_prognozes <- predict(modelis, data = imtys$mokymas[pozymiai])$predictions
    
    cv_validavimo[j, i] <- macro_f1(klaidu_matrica(
      duomenys$class[validavimo_idx], validavimo_prognozes
    ))
    cv_mokymo[j, i] <- macro_f1(klaidu_matrica(
      imtys$mokymas$class, mokymo_prognozes
    ))
  }
}

t_paieska_cv <- proc.time()[["elapsed"]] - t0

tinklelis$macro_f1_vid <- rowMeans(cv_validavimo)
tinklelis$macro_f1_sd <- apply(cv_validavimo, 1, sd)
tinklelis$mokymo_macro_f1_vid <- rowMeans(cv_mokymo)
tinklelis$mokymo_macro_f1_sd <- apply(cv_mokymo, 1, sd)

tvarka <- with(tinklelis, order(
  -macro_f1_vid, macro_f1_sd, num.trees, mtry, min.node.size
))
palyginimas <- tinklelis[tvarka, ]
geriausias <- palyginimas[1, , drop = FALSE]
pradinis <- subset(tinklelis, mtry == 6L & num.trees == 500L & min.node.size == 1L)

modeliu_cv <- rbind(
  cbind(modelis = "Pradinis", pradinis),
  cbind(modelis = "Parinktas", geriausias)
)
print(modeliu_cv, row.names = FALSE)

# 3. Galutinio modelio duomenu paruosimo laikas
t0 <- proc.time()[["elapsed"]]
imtys <- paruosti_imtis(indeksai$train, indeksai$test)
t_paruosimas <- proc.time()[["elapsed"]] - t0

# 4. Galutinio modelio mokymo laikas
t0 <- proc.time()[["elapsed"]]
galutinis <- mokyti_miska(imtys$mokymas, geriausias, sekla)
t_mokymas <- proc.time()[["elapsed"]] - t0

# 5. Galutinio modelio prognozavimo laikas
t0 <- proc.time()[["elapsed"]]
prognozuotos <- predict(galutinis, data = imtys$vertinimas)$predictions
balsai <- predict(
  galutinis, data = imtys$vertinimas, predict.all = TRUE
)$predictions
class8_kodas <- match("Class_8", levels(imtys$mokymas$class))
class8_ivertis <- rowMeans(balsai == class8_kodas)
t_prognozavimas <- proc.time()[["elapsed"]] - t0

# Testavimo metrikos
tikros <- duomenys$class[indeksai$test]
matrica <- klaidu_matrica(tikros, prognozuotos)

klasiu_rodikliai <- data.frame(
  klase = klases,
  objektu_sk = as.integer(rowSums(matrica)),
  precision = diag(matrica) / pmax(colSums(matrica), 1),
  recall = diag(matrica) / rowSums(matrica),
  f1 = 2 * diag(matrica) / (rowSums(matrica) + colSums(matrica)),
  row.names = NULL
)

rikiavimas <- order(class8_ivertis, decreasing = TRUE)
teigiami <- tikros[rikiavimas] == "Class_8"
slenksciu_idx <- cumsum(rle(class8_ivertis[rikiavimas])$lengths)
tp <- cumsum(teigiami)[slenksciu_idx]
fp <- cumsum(!teigiami)[slenksciu_idx]

tpr <- c(0, tp / sum(teigiami))
fpr <- c(0, fp / sum(!teigiami))
precision_pr <- c(1, tp / (tp + fp))

trapeciju_plotas <- function(x, y) {
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

testavimo_metrikos <- data.frame(
  mtry = geriausias$mtry,
  num.trees = geriausias$num.trees,
  min.node.size = geriausias$min.node.size,
  cv_macro_f1_vid = geriausias$macro_f1_vid,
  cv_macro_f1_sd = geriausias$macro_f1_sd,
  accuracy = sum(diag(matrica)) / sum(matrica),
  balanced_accuracy = mean(klasiu_rodikliai$recall),
  macro_f1 = macro_f1(matrica),
  roc_auc = trapeciju_plotas(fpr, tpr),
  pr_auc = trapeciju_plotas(tpr, precision_pr),
  klaidu_sk = sum(tikros != prognozuotos)
)

prognoziu_lentele <- data.frame(
  object_id = duomenys$object_id[indeksai$test],
  tikra_klase = tikros,
  prognozuota_klase = prognozuotos,
  tikimybe_Class_8 = class8_ivertis
)

cat("\nGalutinio modelio rezultatai\n")
print(matrica)
print(klasiu_rodikliai, row.names = FALSE)
print(testavimo_metrikos, row.names = FALSE)

# Rezultatu issaugojimas
rezultatu_katalogas <- "rf_rezultatai"
dir.create(rezultatu_katalogas, showWarnings = FALSE)

issaugoti_csv <- function(lentele, vardas) {
  write.csv(lentele, file.path(rezultatu_katalogas, vardas), row.names = FALSE)
}

issaugoti_csv(palyginimas, "rf_cv_palyginimas.csv")
issaugoti_csv(modeliu_cv, "rf_pradinis_ir_parinktas.csv")
issaugoti_csv(testavimo_metrikos, "rf_testavimo_metrikos.csv")
issaugoti_csv(klasiu_rodikliai, "rf_klasiu_rodikliai.csv")
issaugoti_csv(data.frame(tikra = rownames(matrica), as.data.frame.matrix(matrica)),
              "rf_klaidu_matrica.csv")
issaugoti_csv(prognoziu_lentele, "rf_testavimo_prognozes.csv")
issaugoti_csv(data.frame(fpr = fpr, tpr = tpr), "rf_roc_taskai.csv")
issaugoti_csv(data.frame(recall = tpr, precision = precision_pr), "rf_pr_taskai.csv")

# ROC ir PR grafikai
grDevices::cairo_pdf(
  file.path(rezultatu_katalogas, "rf_roc_pr.pdf"),
  width = 10, height = 5
)

par(mfrow = c(1, 2))
plot(fpr, tpr, type = "l", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "Klaidingai teigiamu dalis", ylab = "Jautrumas",
     main = sprintf("ROC (AUC = %.4f)", testavimo_metrikos$roc_auc))
abline(0, 1, lty = 2, col = "grey60")

plot(tpr, precision_pr, type = "l", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "Jautrumas", ylab = "Preciziskumas",
     main = sprintf("PR (AUC = %.4f)", testavimo_metrikos$pr_auc))
abline(h = mean(teigiami), lty = 2, col = "grey60")
invisible(dev.off())

writeLines(
  c(sprintf("Sekla: %d", sekla), capture.output(sessionInfo())),
  file.path(rezultatu_katalogas, "rf_aplinka.txt")
)

cat("\nRezultatai issaugoti kataloge", normalizePath(rezultatu_katalogas), "\n")

# Papildoma CV, pozymiu svarbos ir klasiu intervalu analize
local({
  stopifnot(
    nrow(cv_mokymo) == nrow(tinklelis),
    identical(dim(cv_mokymo), dim(cv_validavimo)),
    ncol(cv_mokymo) == length(cv_dalys)
  )
  
  j <- tvarka[1]
  dalys <- data.frame(
    dalis = seq_along(cv_dalys),
    validavimo_n = lengths(cv_dalys),
    mokymo_F1 = cv_mokymo[j, ],
    validavimo_F1 = cv_validavimo[j, ]
  )
  dalys$skirtumas <- dalys$mokymo_F1 - dalys$validavimo_F1
  issaugoti_csv(dalys, "rf_cv_dalys.csv")
  print(dalys, row.names = FALSE)
  
  medziai <- tinklelis[
    tinklelis$mtry == geriausias$mtry &
      tinklelis$min.node.size == geriausias$min.node.size, ]
  medziai$skirtumas <- medziai$mokymo_macro_f1_vid - medziai$macro_f1_vid
  issaugoti_csv(medziai, "rf_medziu_palyginimas.csv")
  print(medziai, row.names = FALSE)
  
  mok <- imtys$mokymas
  stopifnot(
    identical(mok$class, duomenys$class[indeksai$train]),
    setequal(names(mok), c(pozymiai, "class"))
  )
  
  diagnostika <- ranger::ranger(
    class ~ ., data = mok,
    mtry = geriausias$mtry,
    num.trees = geriausias$num.trees,
    min.node.size = geriausias$min.node.size,
    seed = sekla,
    importance = "permutation",
    write.forest = FALSE
  )
  
  v <- sort(diagnostika$variable.importance, decreasing = TRUE)
  svarba <- data.frame(pozymis = names(v), svarba = unname(v))
  issaugoti_csv(svarba, "rf_svarba.csv")
  print(head(svarba, 10), row.names = FALSE)
  
  top <- rev(head(v, 10))
  grDevices::cairo_pdf(
    file.path(rezultatu_katalogas, "rf_svarba.pdf"),
    width = 8, height = 5
  )
  tryCatch({
    par(mar = c(5, 5, 3, 2))
    barplot(
      top, horiz = TRUE, las = 1, col = "#216782",
      border = NA, xlim = range(0, top, 1e-6) * 1.08,
      main = "10 svarbiausiu atsitiktinio misko pozymiu",
      xlab = "Vidutinis OOB tikslumo sumazejimas sukeitus pozymio reiksmes"
    )
    abline(v = 0, col = "grey45")
  }, finally = grDevices::dev.off())
  
  ribos <- do.call(rbind, lapply(pozymiai, function(p) {
    a <- range(mok[[p]][mok$class == klases[1]])
    b <- range(mok[[p]][mok$class == klases[2]])
    data.frame(
      pozymis = p, min7 = a[1], max7 = a[2],
      min8 = b[1], max8 = b[2],
      atskiria = a[2] < b[1] || b[2] < a[1]
    )
  }))
  
  issaugoti_csv(ribos, "rf_klasiu_intervalai.csv")
  cat("Pozymiai, kuriu klasiu intervalai mokymo imtyje nesikerta:\n")
  print(subset(ribos, atskiria), row.names = FALSE)
})

# 11. Pozymiu pasalinimo eksperimento laiko matavimas
variantai <- list(
  "Visi pozymiai" = character(0),
  "Be V11" = c("V11"),
  "Be V12" = c("V12"),
  "Be V11 ir V12" = c("V11", "V12"),
  "Be V10, V11 ir V12" = c("V10", "V11", "V12")
)

abliacija <- data.frame()
t0 <- proc.time()[["elapsed"]]

for (vardas in names(variantai)) {
  cat("Analizuojama:", vardas, "\n")
  naudojami <- setdiff(pozymiai, variantai[[vardas]])
  f1_rez <- numeric(5)
  accuracy_rez <- numeric(5)
  
  for (i in seq_along(cv_dalys)) {
    val_idx <- cv_dalys[[i]]
    tr_idx <- setdiff(indeksai$train, val_idx)
    imtys_ab <- paruosti_imtis(tr_idx, val_idx)
    
    modelis_ab <- mokyti_miska(
      imtys_ab$mokymas[, c(naudojami, "class")],
      geriausias,
      sekla + i
    )
    
    prog <- predict(
      modelis_ab,
      data = imtys_ab$vertinimas[, naudojami]
    )$predictions
    
    cm <- klaidu_matrica(duomenys$class[val_idx], prog)
    f1_rez[i] <- macro_f1(cm)
    accuracy_rez[i] <- sum(diag(cm)) / sum(cm)
  }
  
  abliacija <- rbind(
    abliacija,
    data.frame(
      variantas = vardas,
      pozymiu_sk = length(naudojami),
      macro_f1_vid = mean(f1_rez),
      macro_f1_sd = sd(f1_rez),
      accuracy = mean(accuracy_rez)
    )
  )
}

t_be_v11_v12 <- proc.time()[["elapsed"]] - t0

print(abliacija, row.names = FALSE)
issaugoti_csv(abliacija, "rf_pozymiu_pasalinimas.csv")

# Papildoma duomenu patikra
df <- read.csv("duomenys_4darbas_3960.csv", na.strings = c("", "NA"))
pozymiai <- sprintf("V%02d", 1:48)

print(dim(df))
print(table(df$class))
print(sum(is.na(df[pozymiai])))
na_sk <- colSums(is.na(df[pozymiai]))
print(na_sk[na_sk > 0])
print(sum(duplicated(df[, c(pozymiai, "class")])))
print(table(sapply(df[pozymiai], class)))

# 7-10. Desimt pakartojimu: paruosimas, mokymas, prognozavimas
n_rep <- 10
t_prep_rep <- numeric(n_rep)
t_trn_rep <- numeric(n_rep)
t_pred_rep <- numeric(n_rep)

for (r_i in seq_len(n_rep)) {
  ts1 <- proc.time()[["elapsed"]]
  imtys_b <- paruosti_imtis(indeksai$train, indeksai$test)
  t_prep_rep[r_i] <- proc.time()[["elapsed"]] - ts1
  
  ts2 <- proc.time()[["elapsed"]]
  mod_b <- mokyti_miska(imtys_b$mokymas, geriausias, sekla)
  t_trn_rep[r_i] <- proc.time()[["elapsed"]] - ts2
  
  ts3 <- proc.time()[["elapsed"]]
  pred_b <- predict(mod_b, data = imtys_b$vertinimas)$predictions
  balsai_b <- predict(
    mod_b, data = imtys_b$vertinimas, predict.all = TRUE
  )$predictions
  class8_kodas_b <- match("Class_8", levels(imtys_b$mokymas$class))
  class8_ivertis_b <- rowMeans(balsai_b == class8_kodas_b)
  t_pred_rep[r_i] <- proc.time()[["elapsed"]] - ts3
}

t_viso_rep <- t_prep_rep + t_trn_rep + t_pred_rep

# 12. Visas skripto vykdymo laikas iki suvestines
t_visas <- proc.time()[["elapsed"]] - t_visas_start

# 12 eiluciu greicio suvestine
greicio_suvestine <- data.frame(
  Etapas = c(
    "1. Bazinis 5-fold CV (mtry=6, num.trees=500, min.node.size=1)",
    "2. Hiperparametru paieska 5-fold CV (18 deriniu)",
    "3. Galutinio modelio duomenu paruosimas (1 kartas)",
    "4. Galutinio modelio mokymas (1 kartas)",
    "5. Galutinio modelio prognozavimas n=792 (1 kartas)",
    "6. Galutinis vertinimas is viso (1 kartas)",
    "7. Galutinio modelio duomenu paruosimas (10 pakartojimu vidurkis)",
    "8. Galutinio modelio mokymas (10 pakartojimu vidurkis)",
    "9. Galutinio modelio prognozavimas n=792 (10 pakartojimu vidurkis)",
    "10. Galutinis vertinimas is viso (10 pakartojimu vidurkis)",
    "11. Papildomas pozymiu pasalinimo eksperimentas (5 variantai, 5-fold CV)",
    "12. Visas skripto vykdymo laikas iki suvestines"
  ),
  Laikas_s = round(c(
    t_bazinis_cv,
    t_paieska_cv,
    t_paruosimas,
    t_mokymas,
    t_prognozavimas,
    t_paruosimas + t_mokymas + t_prognozavimas,
    mean(t_prep_rep),
    mean(t_trn_rep),
    mean(t_pred_rep),
    mean(t_viso_rep),
    t_be_v11_v12,
    t_visas
  ), 4),
  SD_s = round(c(
    NA_real_, NA_real_, NA_real_, NA_real_, NA_real_, NA_real_,
    sd(t_prep_rep),
    sd(t_trn_rep),
    sd(t_pred_rep),
    sd(t_viso_rep),
    NA_real_, NA_real_
  ), 4)
)

cat("\n================ ATSITIKTINIO MISKO GREICIO SUVESTINE ================\n")
print(greicio_suvestine, row.names = FALSE, right = FALSE)

issaugoti_csv(greicio_suvestine, "rf_greicio_suvestine.csv")

cat("\nTYRIMAS BAIGTAS\n")
cat("CV Macro-F1:", geriausias$macro_f1_vid,
    "\nTest Macro-F1:", testavimo_metrikos$macro_f1,
    "\nKlaidos:", testavimo_metrikos$klaidu_sk,
    "\nRezultatai:", normalizePath(rezultatu_katalogas), "\n")
