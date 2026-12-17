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



# 4 laboratorinis - 4.2 Gaussian Naive Bayes, 48 pozymiai
t_visas_start <- proc.time()[["elapsed"]]
set.seed(2026)

failai <- c("duomenys_4darbas_3960.csv", "train_test_indeksai.rds", "cv_folds_5.rds")
for (f in failai) if (!file.exists(f)) stop("Nerastas failas: ", f, "; getwd() = ", getwd())

out_dir <- file.path(getwd(), "NB_48_rezultatai")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
df <- read.csv(failai[1], check.names = FALSE)
ind <- readRDS(failai[2]); folds <- readRDS(failai[3])
pozymiai <- sprintf("V%02d", 1:48)
klases <- c("Class_7", "Class_8")
df$class <- factor(df$class, levels = klases)
train_idx <- as.integer(ind$train); test_idx <- as.integer(ind$test)

stopifnot(nrow(df) == 3960L, all(c(pozymiai, "object_id", "class") %in% names(df)),
          all(vapply(df[pozymiai], is.numeric, logical(1))), !anyNA(df$class),
          length(train_idx) == 3168L, length(test_idx) == 792L,
          !anyDuplicated(c(train_idx, test_idx)),
          setequal(c(train_idx, test_idx), seq_len(nrow(df))), length(folds) == 5L,
          setequal(unlist(folds, use.names = FALSE), train_idx))

# Trukstamu reiksmiu uzpildymas
medianos <- function(x) {
  m <- vapply(x[pozymiai], median, numeric(1), na.rm = TRUE)
  if (any(!is.finite(m))) stop("Yra pozymiu be tinkamu medianu")
  m
}
uzpildyti <- function(x, med) {
  for (p in pozymiai) x[[p]][is.na(x[[p]])] <- med[[p]]
  x
}

# Gaussian Naive Bayes modelis
mokyti_nb <- function(x, var_smoothing) {
  X <- as.matrix(x[, pozymiai, drop = FALSE]); y <- x$class
  mu <- sapply(klases, function(k) colMeans(X[y == k, , drop = FALSE]))
  vv <- sapply(klases, function(k) apply(X[y == k, , drop = FALSE], 2, var))
  global_var <- apply(X, 2, var)
  eps <- pmax(var_smoothing * global_var, .Machine$double.eps * pmax(1, global_var))
  vv <- sweep(vv, 1, eps, "+")
  prior <- as.numeric(table(y)[klases]) / length(y)
  list(mu = mu, vv = vv, prior = prior, var_smoothing = var_smoothing)
}
prognozuoti_nb <- function(model, x) {
  X <- as.matrix(x[, pozymiai, drop = FALSE]); score <- matrix(0, nrow(X), 2)
  for (j in 1:2) {
    centered <- sweep(X, 2, model$mu[, j], "-")
    scaled_sq <- sweep(centered^2, 2, model$vv[, j], "/")
    score[, j] <- log(model$prior[j]) -
      0.5 * sum(log(2 * pi * model$vv[, j])) - 0.5 * rowSums(scaled_sq)
  }
  score <- score - apply(score, 1, max)
  pp <- exp(score); pp <- pp / rowSums(pp)
  colnames(pp) <- klases
  pred <- factor(klases[max.col(pp, ties.method = "first")], levels = klases)
  list(class = pred, prob = pp[, "Class_8"])
}

# Klasifikavimo metrikos
metrikos <- function(y, pred) {
  cm <- table(Tikroji = factor(y, levels = klases),
              Prognozuota = factor(pred, levels = klases))
  tp <- diag(cm)
  precision <- ifelse(colSums(cm) == 0, 0, tp / colSums(cm))
  recall <- ifelse(rowSums(cm) == 0, 0, tp / rowSums(cm))
  f1 <- ifelse(precision + recall == 0, 0, 2 * precision * recall / (precision + recall))
  list(accuracy = sum(tp) / sum(cm), balanced_accuracy = mean(recall),
       macro_f1 = mean(f1), precision = precision, recall = recall, f1 = f1,
       support = rowSums(cm), confusion = cm, klaidos = sum(cm) - sum(tp))
}
trapz <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
roc_pr <- function(y, prob) {
  positive <- as.character(y) == "Class_8"
  thresholds <- sort(unique(prob), decreasing = TRUE)
  tp <- fp <- numeric(length(thresholds) + 1L)
  for (i in seq_along(thresholds)) {
    selected <- prob >= thresholds[i]
    tp[i + 1L] <- sum(selected & positive)
    fp[i + 1L] <- sum(selected & !positive)
  }
  tpr <- tp / sum(positive); fpr <- fp / sum(!positive)
  prec <- rep(1, length(tp)); good <- (tp + fp) > 0
  prec[good] <- tp[good] / (tp[good] + fp[good])
  list(roc_auc = trapz(fpr, tpr), pr_auc = trapz(tpr, prec),
       roc = data.frame(FPR = fpr, TPR = tpr),
       pr = data.frame(Recall = tpr, Precision = prec))
}

# Penkiu daliu kryzmine validacija
cv_nb <- function(smoothing) {
  out <- data.frame(fold = seq_along(folds), train_macro_f1 = NA_real_,
                    valid_macro_f1 = NA_real_, valid_accuracy = NA_real_,
                    valid_balanced_accuracy = NA_real_, valid_roc_auc = NA_real_, valid_pr_auc = NA_real_)
  for (j in seq_along(folds)) {
    va_id <- as.integer(folds[[j]])
    tr_id <- as.integer(unlist(folds[-j], use.names = FALSE))
    tr <- df[tr_id, , drop = FALSE]; va <- df[va_id, , drop = FALSE]
    med <- medianos(tr); tr <- uzpildyti(tr, med); va <- uzpildyti(va, med)
    fit <- mokyti_nb(tr, smoothing)
    p_tr <- prognozuoti_nb(fit, tr); p_va <- prognozuoti_nb(fit, va)
    m_tr <- metrikos(tr$class, p_tr$class); m_va <- metrikos(va$class, p_va$class)
    auc <- roc_pr(va$class, p_va$prob)
    out[j, -1] <- c(m_tr$macro_f1, m_va$macro_f1, m_va$accuracy,
                    m_va$balanced_accuracy, auc$roc_auc, auc$pr_auc)
  }
  out
}

# Pradinis modelis ir hiperparametru paieska
pradinis_parametras <- 1e-9
paieska <- c(1e-12, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6,
             1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1)

# Atskiras bazinio modelio 5-fold CV greicio matavimas
t0 <- proc.time()[["elapsed"]]
prad_cv_atskirai <- cv_nb(pradinis_parametras)
t_bazinis_cv <- proc.time()[["elapsed"]] - t0

cv_sarasas <- vector("list", length(paieska))
cv_dalys <- vector("list", length(paieska))
cat("Gaussian Naive Bayes: 48 pozymiai, ", length(paieska), " parametru, 5 CV dalys\n", sep = "")

# Visos hiperparametru paieskos laikas
t0 <- proc.time()[["elapsed"]]
for (i in seq_along(paieska)) {
  z <- cv_nb(paieska[i]); cv_dalys[[i]] <- z
  cv_sarasas[[i]] <- data.frame(var_smoothing = paieska[i],
                                train_macro_f1 = mean(z$train_macro_f1),
                                cv_macro_f1 = mean(z$valid_macro_f1), cv_sd = sd(z$valid_macro_f1),
                                cv_accuracy = mean(z$valid_accuracy),
                                cv_balanced_accuracy = mean(z$valid_balanced_accuracy),
                                cv_roc_auc = mean(z$valid_roc_auc), cv_pr_auc = mean(z$valid_pr_auc))
  cat(sprintf("%2d/%d: smoothing=%-8g  CV Macro-F1=%.4f +/- %.4f\n",
              i, length(paieska), paieska[i], mean(z$valid_macro_f1), sd(z$valid_macro_f1)))
}
t_paieska_cv <- proc.time()[["elapsed"]] - t0

cv_grid <- do.call(rbind, cv_sarasas)
ord <- order(-cv_grid$cv_macro_f1, cv_grid$cv_sd, cv_grid$var_smoothing)
best_i <- ord[1]; best <- cv_grid[best_i, , drop = FALSE]
prad_i <- which(paieska == pradinis_parametras)
prad_cv <- cv_dalys[[prad_i]]; best_cv <- cv_dalys[[best_i]]

pradinis_ir_parinktas <- data.frame(modelis = c("Pradinis", "Parinktas"),
                                    var_smoothing = c(pradinis_parametras, best$var_smoothing),
                                    train_macro_f1 = c(mean(prad_cv$train_macro_f1), mean(best_cv$train_macro_f1)),
                                    cv_macro_f1 = c(mean(prad_cv$valid_macro_f1), mean(best_cv$valid_macro_f1)),
                                    cv_sd = c(sd(prad_cv$valid_macro_f1), sd(best_cv$valid_macro_f1)),
                                    balanced_accuracy = c(mean(prad_cv$valid_balanced_accuracy), mean(best_cv$valid_balanced_accuracy)),
                                    roc_auc = c(mean(prad_cv$valid_roc_auc), mean(best_cv$valid_roc_auc)),
                                    pr_auc = c(mean(prad_cv$valid_pr_auc), mean(best_cv$valid_pr_auc)))
cv_penkios_dalys <- data.frame(fold = best_cv$fold,
                               pradinis_train_F1 = prad_cv$train_macro_f1,
                               pradinis_valid_F1 = prad_cv$valid_macro_f1,
                               parinktas_train_F1 = best_cv$train_macro_f1,
                               parinktas_valid_F1 = best_cv$valid_macro_f1,
                               accuracy = best_cv$valid_accuracy, balanced_accuracy = best_cv$valid_balanced_accuracy,
                               roc_auc = best_cv$valid_roc_auc, pr_auc = best_cv$valid_pr_auc)

# Galutinis testavimas - vienkartiniai greicio matavimai
t0 <- proc.time()[["elapsed"]]
tr <- df[train_idx, , drop = FALSE]; te <- df[test_idx, , drop = FALSE]
med <- medianos(tr); tr <- uzpildyti(tr, med); te <- uzpildyti(te, med)
t_paruosimas <- proc.time()[["elapsed"]] - t0

t0 <- proc.time()[["elapsed"]]
final <- mokyti_nb(tr, best$var_smoothing)
t_mokymas <- proc.time()[["elapsed"]] - t0

t0 <- proc.time()[["elapsed"]]
pred <- prognozuoti_nb(final, te)
t_prognozavimas <- proc.time()[["elapsed"]] - t0

m <- metrikos(te$class, pred$class); auc <- roc_pr(te$class, pred$prob)
testo_lentele <- data.frame(var_smoothing = best$var_smoothing,
                            Accuracy = m$accuracy, Macro_F1 = m$macro_f1,
                            Balanced_Accuracy = m$balanced_accuracy, ROC_AUC = auc$roc_auc,
                            PR_AUC = auc$pr_auc, Klaidos = m$klaidos,
                            Mokymo_s = t_mokymas, Prognozavimo_s = t_prognozavimas)
klasiu_lentele <- data.frame(klase = klases, objektai = as.integer(m$support),
                             Precision = as.numeric(m$precision), Recall = as.numeric(m$recall), F1 = as.numeric(m$f1))
prognozes <- data.frame(object_id = te$object_id, tikra_klase = as.character(te$class),
                        prognozuota_klase = as.character(pred$class), prob_Class_8 = as.numeric(pred$prob))
prognozes$klaida <- prognozes$tikra_klase != prognozes$prognozuota_klase
klaidos <- prognozes[prognozes$klaida, , drop = FALSE]
if (nrow(klaidos) > 0) klaidos <- cbind(klaidos, te[prognozes$klaida, pozymiai, drop = FALSE])

# Rezultatu lenteles
cat("\nPRADINIS IR PARINKTAS:\n"); print(pradinis_ir_parinktas, row.names = FALSE)
cat("\nVISAS CV TINKLELIS:\n"); print(cv_grid, row.names = FALSE)
cat("\n5 CV DALYS:\n"); print(cv_penkios_dalys, row.names = FALSE)
cat("\nTESTAVIMO REZULTATAI:\n"); print(testo_lentele, row.names = FALSE)
cat("\nKLAIDU MATRICA:\n"); print(m$confusion)
cat("\nKLASIU RODIKLIAI:\n"); print(klasiu_lentele, row.names = FALSE)
cat("\nPIRMOS KLAIDOS (JEI YRA):\n"); print(head(klaidos, 5), row.names = FALSE)
if (interactive()) {
  View(pradinis_ir_parinktas, "NB - pradinis ir parinktas")
  View(cv_grid, "NB - visi parametrai")
  View(cv_penkios_dalys, "NB - 5 CV dalys")
  View(testo_lentele, "NB - testavimas")
  View(klasiu_lentele, "NB - klasiu rodikliai")
  View(prognozes, "NB - testo prognozes")
}

saugoti <- function(x, name) write.csv(x, file.path(out_dir, name), row.names = FALSE)
saugoti(pradinis_ir_parinktas, "NB_pradinis_ir_parinktas.csv")
saugoti(cv_grid, "NB_cv_parametru_tinklelis.csv")
saugoti(cv_penkios_dalys, "NB_cv_dalys.csv")
saugoti(testo_lentele, "NB_testo_rezultatai.csv")
saugoti(klasiu_lentele, "NB_klasiu_rodikliai.csv")
saugoti(as.data.frame.matrix(m$confusion), "NB_klaidu_matrica.csv")
saugoti(prognozes, "NB_testo_prognozes.csv")
saugoti(klaidos, "NB_klaidingi_objektai.csv")
saugoti(auc$roc, "NB_roc_taskai.csv")
saugoti(auc$pr, "NB_pr_taskai.csv")
saveRDS(final, file.path(out_dir, "NB_galutinis_modelis.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "NB_sessionInfo.txt"))

# Grafikai
melyna <- "#1B4F72"; oranzine <- "#D35400"
cv_ylim <- c(max(0, min(cv_grid$train_macro_f1, cv_grid$cv_macro_f1) - 0.02), 1.005)
if (diff(cv_ylim) < 0.01) cv_ylim[1] <- cv_ylim[2] - 0.01
braizyti_cv <- function() {
  x <- log10(cv_grid$var_smoothing)
  par(mar = c(5, 5.5, 3.5, 2))
  plot(x, cv_grid$train_macro_f1, type = "b", pch = 16, cex = 1.1,
       col = melyna, lwd = 2.2, ylim = cv_ylim, bty = "l", yaxt = "n",
       xlab = "log10(var_smoothing)", ylab = "",
       main = "Naive Bayes mokymo ir validavimo Macro-F1")
  axis(2, las = 1); grid(nx = NA, ny = NULL, col = "gray88", lty = "dotted")
  lines(x, cv_grid$train_macro_f1, type = "b", pch = 16, col = melyna, lwd = 2.2)
  lines(x, cv_grid$cv_macro_f1, type = "b", pch = 15, col = oranzine, lwd = 2.2)
  abline(v = log10(best$var_smoothing), lty = 2, col = "#566573", lwd = 1.5)
  mtext("Macro-F1 vidurkis (5-fold CV)", side = 2, line = 4)
  legend("bottomleft", legend = c("Mokymo daliu vidurkis", "Validavimo daliu vidurkis"),
         col = c(melyna, oranzine), pch = c(16, 15), lwd = 2.2,
         bg = "white", box.col = "gray85")
}
braizyti_cv_dalys <- function() {
  yy <- c(prad_cv$valid_macro_f1, best_cv$valid_macro_f1)
  lim <- c(max(0, min(yy) - 0.02), 1.005)
  par(mar = c(5, 5.5, 3.5, 2))
  plot(1:5, prad_cv$valid_macro_f1, type = "b", col = melyna, pch = 16,
       lwd = 2.2, ylim = lim, xaxt = "n", bty = "l",
       xlab = "CV dalis", ylab = "Validavimo Macro-F1",
       main = "Pradinio ir parinkto modelio CV")
  axis(1, at = 1:5); grid(nx = NA, ny = NULL, col = "gray88", lty = "dotted")
  lines(1:5, prad_cv$valid_macro_f1, type = "b", col = melyna, pch = 16, lwd = 2.2)
  lines(1:5, best_cv$valid_macro_f1, type = "b", col = oranzine, pch = 15, lwd = 2.2)
  legend("bottomleft", c("Pradinis", "Parinktas"), col = c(melyna, oranzine),
         pch = c(16, 15), lwd = 2.2, bg = "white", box.col = "gray85")
}
braizyti_roc_pr <- function() {
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1.5))
  plot(auc$roc$FPR, auc$roc$TPR, type = "s", col = melyna, lwd = 2.5,
       xlim = c(0, 1), ylim = c(0, 1), bty = "l",
       main = "ROC kreive (testavimo imtis)",
       xlab = "FPR (1 - specifiskumas)", ylab = "TPR (jautrumas)")
  abline(0, 1, lty = 2, col = "gray55")
  legend("bottomright", sprintf("ROC-AUC = %.4f", auc$roc_auc),
         col = melyna, lwd = 2.5, bty = "n")
  plot(auc$pr$Recall, auc$pr$Precision, type = "s", col = oranzine, lwd = 2.5,
       xlim = c(0, 1), ylim = c(0, 1), bty = "l",
       main = "PR kreive (testavimo imtis)",
       xlab = "Jautrumas (Recall)", ylab = "Preciziskumas (Precision)")
  abline(h = mean(te$class == "Class_8"), lty = 2, col = "gray55")
  legend("bottomleft", sprintf("PR-AUC = %.4f", auc$pr_auc),
         col = oranzine, lwd = 2.5, bty = "n")
  par(mfrow = c(1, 1))
}
braizyti_matrica <- function() {
  cm <- m$confusion
  par(mar = c(5, 5, 3, 2))
  plot(NA, xlim = c(0.5, 2.5), ylim = c(0.5, 2.5), xaxt = "n", yaxt = "n",
       xlab = "Prognozuota klase", ylab = "Tikroji klase",
       main = "Naive Bayes klaidu matrica", asp = 1)
  axis(1, at = 1:2, labels = klases)
  axis(2, at = 2:1, labels = klases, las = 1)
  for (r in 1:2) for (c in 1:2) {
    y <- 3 - r
    rect(c - 0.47, y - 0.47, c + 0.47, y + 0.47,
         col = if (r == c) "#D5E8F3" else "#F8DFD5", border = "white")
    text(c, y, labels = cm[r, c], cex = 1.6)
  }
}
braizyti_tikimybes <- function() {
  par(mar = c(5, 5, 3, 2))
  boxplot(prob_Class_8 ~ tikra_klase, data = prognozes,
          col = c("#D5E8F3", "#F8DFD5"), ylim = c(0, 1),
          main = "P(Class_8) pagal tikraja klase",
          xlab = "Tikroji klase", ylab = "Prognozuota P(Class_8)")
}

grafikai <- list(
  "NB_1_CV_parametrai.png" = braizyti_cv,
  "NB_2_CV_dalys.png" = braizyti_cv_dalys,
  "NB_3_ROC_PR.png" = braizyti_roc_pr,
  "NB_4_klaidu_matrica.png" = braizyti_matrica,
  "NB_5_tikimybes.png" = braizyti_tikimybes
)
for (name in names(grafikai)) {
  fun <- grafikai[[name]]
  png(file.path(out_dir, name), width = 1450, height = 900, res = 140)
  fun(); dev.off()
  if (interactive()) fun()
}
pdf(file.path(out_dir, "NB_visi_grafikai.pdf"), width = 11, height = 7)
for (fun in grafikai) fun()
dev.off()

# 10 pakartojimu greicio matavimai
n_rep <- 10
t_prep_rep <- t_trn_rep <- t_pred_rep <- numeric(n_rep)

for (r_i in seq_len(n_rep)) {
  ts1 <- proc.time()[["elapsed"]]
  tr_b <- df[train_idx, , drop = FALSE]; te_b <- df[test_idx, , drop = FALSE]
  med_b <- medianos(tr_b)
  tr_b <- uzpildyti(tr_b, med_b); te_b <- uzpildyti(te_b, med_b)
  t_prep_rep[r_i] <- proc.time()[["elapsed"]] - ts1
  
  ts2 <- proc.time()[["elapsed"]]
  mod_b <- mokyti_nb(tr_b, best$var_smoothing)
  t_trn_rep[r_i] <- proc.time()[["elapsed"]] - ts2
  
  ts3 <- proc.time()[["elapsed"]]
  invisible(prognozuoti_nb(mod_b, te_b))
  t_pred_rep[r_i] <- proc.time()[["elapsed"]] - ts3
}

t_viso_rep <- t_prep_rep + t_trn_rep + t_pred_rep
t_visas <- proc.time()[["elapsed"]] - t_visas_start

# Greicio suvestine
greicio_suvestine <- data.frame(
  Etapas = c(
    "1. Bazinis 5-fold CV (var_smoothing=1e-9)",
    "2. Hiperparametru paieska 5-fold CV (12 reiksmiu)",
    "3. Galutinio modelio duomenu paruosimas (1 kartas)",
    "4. Galutinio modelio mokymas (1 kartas)",
    "5. Galutinio modelio prognozavimas n=792 (1 kartas)",
    "6. Galutinis vertinimas is viso (1 kartas)",
    "7. Galutinio modelio duomenu paruosimas (10 pakartojimu vidurkis)",
    "8. Galutinio modelio mokymas (10 pakartojimu vidurkis)",
    "9. Galutinio modelio prognozavimas n=792 (10 pakartojimu vidurkis)",
    "10. Galutinis vertinimas is viso (10 pakartojimu vidurkis)",
    "11. Papildomas eksperimentas be V11 ir V12 (nevykdytas)",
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
    NA_real_,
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

cat("\n================ NAIVE BAYES GREICIO SUVESTINE ================\n")
print(greicio_suvestine, row.names = FALSE, right = FALSE)
write.csv(greicio_suvestine, file.path(out_dir, "NB_greicio_suvestine.csv"), row.names = FALSE)

cat("\nTYRIMAS BAIGTAS\n")
cat("Parinktas var_smoothing:", best$var_smoothing,
    "\nCV Macro-F1:", best$cv_macro_f1,
    "\nTest Macro-F1:", m$macro_f1,
    "\nKlaidos:", m$klaidos,
    "\nRezultatai:", out_dir, "\n")
