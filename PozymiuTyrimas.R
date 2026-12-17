
# 5 skyriaus papildomas tyrimas
# Sprendimu medis: 48, 46 ir 45 pozymiu palyginimas

suppressPackageStartupMessages(library(rpart))

# 1. Duomenu ikelimas
base_dir <- getwd()
out_dir <- file.path(base_dir, "R_pozymiu_palyginimas")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

failai <- c("duomenys_4darbas_3960.csv", "train_test_indeksai.rds", "cv_folds_5.rds")
for (f in failai) {
  if (!file.exists(file.path(base_dir, f))) {
    stop("Nerastas failas: ", file.path(base_dir, f))
  }
}

dat <- read.csv(file.path(base_dir, failai[1]), check.names = FALSE)
ind <- readRDS(file.path(base_dir, failai[2]))
fold <- readRDS(file.path(base_dir, failai[3]))

visi_pozymiai <- sprintf("V%02d", 1:48)
dat$class <- factor(dat$class, levels = c("Class_7", "Class_8"))

train_idx <- as.integer(ind$train)
test_idx <- as.integer(ind$test)

stopifnot(
  nrow(dat) == 3960,
  all(visi_pozymiai %in% names(dat)),
  all(vapply(dat[visi_pozymiai], is.numeric, logical(1))),
  length(train_idx) == 3168,
  length(test_idx) == 792,
  !anyDuplicated(c(train_idx, test_idx)),
  setequal(c(train_idx, test_idx), seq_len(nrow(dat))),
  length(fold) == 5,
  setequal(unlist(fold, use.names = FALSE), train_idx),
  !anyNA(dat$class)
)

# Trys pozymiu rinkiniai
pozymiu_rinkiniai <- list(
  "48_pozymiai" = visi_pozymiai,
  "46_be_V11_V12" = setdiff(visi_pozymiai, c("V11", "V12")),
  "45_be_V10_V11_V12" = setdiff(visi_pozymiai, c("V10", "V11", "V12"))
)

# Trukstamu reiksmiu uzpildymas
gauti_medianas <- function(x, pozymiai) {
  sapply(x[pozymiai], function(z) median(z, na.rm = TRUE))
}

uzpildyti_na <- function(x, med, pozymiai) {
  for (p in pozymiai) {
    x[[p]][is.na(x[[p]])] <- med[[p]]
  }
  x
}

# Klasifikavimo metrikos
skaiciuoti_metrikas <- function(tikra, prognoze) {
  klases <- c("Class_7", "Class_8")
  cm <- table(
    Tikroji = factor(tikra, levels = klases),
    Prognozuota = factor(prognoze, levels = klases)
  )
  
  tp <- diag(cm)
  precision <- ifelse(colSums(cm) == 0, 0, tp / colSums(cm))
  recall <- ifelse(rowSums(cm) == 0, 0, tp / rowSums(cm))
  f1 <- ifelse(
    precision + recall == 0,
    0,
    2 * precision * recall / (precision + recall)
  )
  
  list(
    accuracy = sum(tp) / sum(cm),
    balanced_accuracy = mean(recall),
    macro_f1 = mean(f1),
    precision = precision,
    recall = recall,
    f1 = f1,
    confusion = cm,
    errors = sum(cm) - sum(tp)
  )
}

trapz <- function(x, y) {
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

skaiciuoti_auc <- function(tikra, prob) {
  pos <- tikra == "Class_8"
  np <- sum(pos)
  nn <- sum(!pos)
  slenksciai <- sort(unique(prob), decreasing = TRUE)
  
  tp <- fp <- numeric(length(slenksciai) + 1)
  
  for (i in seq_along(slenksciai)) {
    pasirinkta <- prob >= slenksciai[i]
    tp[i + 1] <- sum(pasirinkta & pos)
    fp[i + 1] <- sum(pasirinkta & !pos)
  }
  
  tpr <- tp / np
  fpr <- fp / nn
  precision <- rep(1, length(tp))
  yra_prognoziu <- (tp + fp) > 0
  precision[yra_prognoziu] <- tp[yra_prognoziu] /
    (tp[yra_prognoziu] + fp[yra_prognoziu])
  
  list(
    roc_auc = trapz(fpr, tpr),
    pr_auc = trapz(tpr, precision),
    roc = data.frame(FPR = fpr, TPR = tpr),
    pr = data.frame(Recall = tpr, Precision = precision)
  )
}

# Sprendimu medzio mokymas
mokyti_medi <- function(x, pozymiai, cp, minsplit, maxdepth) {
  rpart(
    class ~ .,
    data = x[, c(pozymiai, "class"), drop = FALSE],
    method = "class",
    parms = list(split = "gini"),
    control = rpart.control(
      cp = cp,
      minsplit = minsplit,
      maxdepth = maxdepth,
      xval = 0
    )
  )
}

# Kryzmine validacija
cv_modelis <- function(pozymiai, cp, minsplit, maxdepth) {
  rezultatai <- data.frame(
    fold = seq_along(fold),
    train_macro_f1 = NA_real_,
    valid_macro_f1 = NA_real_,
    valid_balanced_accuracy = NA_real_,
    leaves = NA_real_
  )
  
  for (j in seq_along(fold)) {
    val_id <- as.integer(fold[[j]])
    fit_id <- as.integer(unlist(fold[-j], use.names = FALSE))
    
    mokymas <- dat[fit_id, , drop = FALSE]
    validavimas <- dat[val_id, , drop = FALSE]
    
    med <- gauti_medianas(mokymas, pozymiai)
    mokymas <- uzpildyti_na(mokymas, med, pozymiai)
    validavimas <- uzpildyti_na(validavimas, med, pozymiai)
    
    medis <- mokyti_medi(mokymas, pozymiai, cp, minsplit, maxdepth)
    
    pred_train <- predict(medis, mokymas, type = "class")
    pred_valid <- predict(medis, validavimas, type = "class")
    
    met_train <- skaiciuoti_metrikas(mokymas$class, pred_train)
    met_valid <- skaiciuoti_metrikas(validavimas$class, pred_valid)
    
    rezultatai$train_macro_f1[j] <- met_train$macro_f1
    rezultatai$valid_macro_f1[j] <- met_valid$macro_f1
    rezultatai$valid_balanced_accuracy[j] <- met_valid$balanced_accuracy
    rezultatai$leaves[j] <- sum(medis$frame$var == "<leaf>")
  }
  
  rezultatai
}

# Hiperparametru tinklelis
tinklelis <- expand.grid(
  maxdepth = c(2, 3, 4, 5, 6, 8, 10, 12),
  cp = c(0, 0.0005, 0.001, 0.005, 0.01),
  minsplit = c(10, 20, 40)
)

cat("Hiperparametru deriniu:", nrow(tinklelis), "\n")
cat("CV daliu:", length(fold), "\n")
cat("Pozymiu rinkiniu:", length(pozymiu_rinkiniai), "\n\n")

# Visu triju variantu tyrimas
visu_rezultatai <- list()
visu_prognozes <- list()

for (pavadinimas in names(pozymiu_rinkiniai)) {
  
  pozymiai <- pozymiu_rinkiniai[[pavadinimas]]
  
  cat("\n========================================\n")
  cat("TYRIMAS:", pavadinimas, "\n")
  cat("Pozymiu skaicius:", length(pozymiai), "\n")
  cat("========================================\n")
  
  cv_suvestine <- vector("list", nrow(tinklelis))
  
  # Kiekvienam rinkiniui atliekama nauja CV paieska
  for (i in seq_len(nrow(tinklelis))) {
    cfg <- tinklelis[i, ]
    
    z <- cv_modelis(
      pozymiai,
      cfg$cp,
      cfg$minsplit,
      cfg$maxdepth
    )
    
    cv_suvestine[[i]] <- data.frame(
      cp = cfg$cp,
      minsplit = cfg$minsplit,
      maxdepth = cfg$maxdepth,
      train_macro_f1 = mean(z$train_macro_f1),
      cv_macro_f1 = mean(z$valid_macro_f1),
      cv_sd = sd(z$valid_macro_f1),
      cv_balanced_accuracy = mean(z$valid_balanced_accuracy),
      mean_leaves = mean(z$leaves)
    )
    
    if (i %% 20 == 0) {
      cat("Patikrinta:", i, "is", nrow(tinklelis), "\n")
    }
  }
  
  cv_suvestine <- do.call(rbind, cv_suvestine)
  
  write.csv(
    cv_suvestine,
    file.path(out_dir, paste0(pavadinimas, "_CV_tinklelis.csv")),
    row.names = FALSE
  )
  
  # Geriausi parametrai parenkami TIK pagal CV
  ord <- order(
    -cv_suvestine$cv_macro_f1,
    cv_suvestine$cv_sd,
    cv_suvestine$mean_leaves,
    cv_suvestine$maxdepth,
    -cv_suvestine$cp,
    cv_suvestine$minsplit
  )
  
  best <- cv_suvestine[ord[1], , drop = FALSE]
  
  cat("\nParinkti parametrai:\n")
  print(best)
  
  # Issaugomi kiekvienos CV dalies rezultatai
  best_folds <- cv_modelis(
    pozymiai,
    best$cp,
    best$minsplit,
    best$maxdepth
  )
  
  write.csv(
    best_folds,
    file.path(out_dir, paste0(pavadinimas, "_CV_dalys.csv")),
    row.names = FALSE
  )
  
  # Galutinis modelis mokomas is visu mokymo objektu
  mokymas <- dat[train_idx, , drop = FALSE]
  testavimas <- dat[test_idx, , drop = FALSE]
  
  med <- gauti_medianas(mokymas, pozymiai)
  mokymas <- uzpildyti_na(mokymas, med, pozymiai)
  testavimas <- uzpildyti_na(testavimas, med, pozymiai)
  
  galutinis <- mokyti_medi(
    mokymas,
    pozymiai,
    best$cp,
    best$minsplit,
    best$maxdepth
  )
  
  pred <- predict(galutinis, testavimas, type = "class")
  prob <- predict(galutinis, testavimas, type = "prob")[, "Class_8"]
  
  m <- skaiciuoti_metrikas(testavimas$class, pred)
  auc <- skaiciuoti_auc(testavimas$class, prob)
  
  # Rezultatai bendrai palyginimo lentelei
  visu_rezultatai[[pavadinimas]] <- data.frame(
    variantas = pavadinimas,
    pozymiu_skaicius = length(pozymiai),
    cp = best$cp,
    minsplit = best$minsplit,
    maxdepth = best$maxdepth,
    train_macro_f1 = best$train_macro_f1,
    cv_macro_f1 = best$cv_macro_f1,
    cv_sd = best$cv_sd,
    cv_balanced_accuracy = best$cv_balanced_accuracy,
    test_accuracy = m$accuracy,
    test_balanced_accuracy = m$balanced_accuracy,
    test_macro_f1 = m$macro_f1,
    test_roc_auc = auc$roc_auc,
    test_pr_auc = auc$pr_auc,
    test_errors = m$errors,
    final_leaves = sum(galutinis$frame$var == "<leaf>")
  )
  
  # Testavimo prognozes klaidu analizei
  prognozes <- data.frame(
    variantas = pavadinimas,
    object_id = testavimas$object_id,
    tikra_klase = as.character(testavimas$class),
    prognozuota_klase = as.character(pred),
    tikimybe_Class_8 = as.numeric(prob),
    klaida = as.character(pred) != as.character(testavimas$class)
  )
  
  visu_prognozes[[pavadinimas]] <- prognozes
  
  write.csv(
    prognozes,
    file.path(out_dir, paste0(pavadinimas, "_prognozes.csv")),
    row.names = FALSE
  )
  
  write.csv(
    prognozes[prognozes$klaida, , drop = FALSE],
    file.path(out_dir, paste0(pavadinimas, "_klaidos.csv")),
    row.names = FALSE
  )
  
  write.csv(
    as.data.frame.matrix(m$confusion),
    file.path(out_dir, paste0(pavadinimas, "_klaidu_matrica.csv"))
  )
  
  write.csv(
    data.frame(
      klase = c("Class_7", "Class_8"),
      precision = m$precision,
      recall = m$recall,
      F1 = m$f1
    ),
    file.path(out_dir, paste0(pavadinimas, "_klasiu_rodikliai.csv")),
    row.names = FALSE
  )
  
  write.csv(
    auc$roc,
    file.path(out_dir, paste0(pavadinimas, "_ROC.csv")),
    row.names = FALSE
  )
  
  write.csv(
    auc$pr,
    file.path(out_dir, paste0(pavadinimas, "_PR.csv")),
    row.names = FALSE
  )
  
  saveRDS(
    galutinis,
    file.path(out_dir, paste0(pavadinimas, "_modelis.rds"))
  )
  
  # Kiekvieno varianto medzio schema
  png(
    file.path(out_dir, paste0(pavadinimas, "_medis.png")),
    width = 1400,
    height = 900,
    res = 140
  )
  
  plot(galutinis, uniform = TRUE, margin = 0.1)
  text(galutinis, use.n = TRUE, all = TRUE, cex = 0.8)
  title(paste("Sprendimu medis:", pavadinimas))
  dev.off()
  
  cat("\nTestavimo klaidu matrica:\n")
  print(m$confusion)
  cat("Test Macro-F1:", m$macro_f1, "\n")
  cat("Test klaidos:", m$errors, "is 792\n")
}

palyginimas <- do.call(rbind, visu_rezultatai)
row.names(palyginimas) <- NULL

write.csv(
  palyginimas,
  file.path(out_dir, "BENDRAS_3_VARIANTU_PALYGINIMAS.csv"),
  row.names = FALSE
)

visos_prognozes <- do.call(rbind, visu_prognozes)

write.csv(
  visos_prognozes,
  file.path(out_dir, "BENDROS_TESTO_PROGNOZES.csv"),
  row.names = FALSE
)

png(
  file.path(out_dir, "BENDRAS_Macro_F1_PALYGINIMAS.png"),
  width = 1300,
  height = 850,
  res = 140
)

mat <- rbind(
  "CV Macro-F1" = palyginimas$cv_macro_f1,
  "Test Macro-F1" = palyginimas$test_macro_f1
)

barplot(
  mat,
  beside = TRUE,
  ylim = c(0, 1.08),
  names.arg = c("48 pozymiai", "46 pozymiai", "45 pozymiai"),
  col = c("steelblue", "orange"),
  main = "Sprendimu medzio kokybe pagal pozymiu rinkini",
  ylab = "Macro-F1"
)

legend(
  "bottomleft",
  legend = row.names(mat),
  fill = c("steelblue", "orange"),
  bty = "n"
)

dev.off()

png(
  file.path(out_dir, "BENDRAS_KLAIDU_PALYGINIMAS.png"),
  width = 1200,
  height = 750,
  res = 140
)

barplot(
  palyginimas$test_errors,
  names.arg = c("48 pozymiai", "46 pozymiai", "45 pozymiai"),
  col = "steelblue",
  main = "Klaidu skaicius testavimo imtyje",
  ylab = "Klaidu skaicius",
  ylim = c(0, max(1, palyginimas$test_errors) * 1.2)
)

dev.off()

# suvestine
cat("\n========================================\n")
cat("VISU VARIANTU PALYGINIMAS\n")
cat("========================================\n")

print(
  palyginimas[, c(
    "variantas",
    "pozymiu_skaicius",
    "cv_macro_f1",
    "cv_sd",
    "test_accuracy",
    "test_macro_f1",
    "test_roc_auc",
    "test_pr_auc",
    "test_errors"
  )],
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "R_sessionInfo.txt")
)

cat("\nRezultatai issaugoti aplanke:\n")
cat(out_dir, "\n")
