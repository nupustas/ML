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


library(class)
set.seed(2026)
t_visas_start <- Sys.time()

df <- read.csv("duomenys_4darbas_3960.csv", stringsAsFactors = FALSE)
df$class <- factor(df$class, levels = c("Class_7", "Class_8"))
indeksai <- readRDS("train_test_indeksai.rds")
folds <- readRDS("cv_folds_5.rds")
pozymiai <- paste0("V", sprintf("%02d", 1:48))

# Klasifikavimo metrikos
skaiciuoti_metrikas <- function(y_true, y_pred, prob_c8) {
  y_true <- factor(y_true, levels = c("Class_7", "Class_8"))
  y_pred <- factor(y_pred, levels = c("Class_7", "Class_8"))
  cm <- table(Tikra = y_true, Prognozuota = y_pred)
  
  p7 <- cm[1, 1] / sum(cm[, 1]); r7 <- cm[1, 1] / sum(cm[1, ]); f1_7 <- 2 * p7 * r7 / (p7 + r7)
  p8 <- cm[2, 2] / sum(cm[, 2]); r8 <- cm[2, 2] / sum(cm[2, ]); f1_8 <- 2 * p8 * r8 / (p8 + r8)
  
  r <- rank(prob_c8)
  n1 <- as.numeric(sum(y_true == "Class_8"))
  n0 <- as.numeric(sum(y_true == "Class_7"))
  roc_auc <- (sum(r[y_true == "Class_8"]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  
  ord <- order(prob_c8, decreasing = TRUE)
  y_pos <- as.numeric(y_true[ord] == "Class_8")
  tp <- cumsum(y_pos); fp <- cumsum(1 - y_pos)
  rec <- c(0, tp / sum(y_pos)); prec <- c(1, tp / (tp + fp))
  pr_auc <- sum(diff(rec) * (head(prec, -1) + tail(prec, -1)) / 2)
  
  list(
    suvestine = data.frame(
      Accuracy = sum(diag(cm)) / sum(cm),
      Macro_F1 = (f1_7 + f1_8) / 2,
      Balanced_Accuracy = (r7 + r8) / 2,
      ROC_AUC = roc_auc, PR_AUC = pr_auc,
      Prec_C7 = p7, Rec_C7 = r7, F1_C7 = f1_7,
      Prec_C8 = p8, Rec_C8 = r8, F1_C8 = f1_8
    ),
    cm = cm
  )
}
dump("skaiciuoti_metrikas", file = "bendros_metrikos.R")

# 5-fold CV baziniam k-NN (k = 5) be normavimo ir su Robust Scaling
rez_raw <- list()
rez_sc  <- list()
t0 <- Sys.time()

for (k in 1:5) {
  val_idx <- folds[[k]]
  trn_idx <- setdiff(indeksai$train, val_idx)
  tr <- df[trn_idx, ]
  va <- df[val_idx, ]
  
  med <- sapply(tr[, pozymiai], median, na.rm = TRUE)
  for (col in pozymiai) {
    tr[[col]][is.na(tr[[col]])] <- med[col]
    va[[col]][is.na(va[[col]])] <- med[col]
  }
  
  # Be normavimo
  p_raw <- knn(tr[, pozymiai], va[, pozymiai], cl = tr$class, k = 5, prob = TRUE)
  prob_raw <- ifelse(p_raw == "Class_8", attr(p_raw, "prob"), 1 - attr(p_raw, "prob"))
  rez_raw[[k]] <- cbind(Fold = k, skaiciuoti_metrikas(va$class, p_raw, prob_raw)$suvestine)
  
  # Su Robust Scaling (pagal mokymo dali)
  med_s <- sapply(tr[, pozymiai], median)
  iqr_s <- sapply(tr[, pozymiai], IQR)
  tr_s <- scale(tr[, pozymiai], center = med_s, scale = iqr_s)
  va_s <- scale(va[, pozymiai], center = med_s, scale = iqr_s)
  
  p_sc <- knn(tr_s, va_s, cl = tr$class, k = 5, prob = TRUE)
  prob_sc <- ifelse(p_sc == "Class_8", attr(p_sc, "prob"), 1 - attr(p_sc, "prob"))
  rez_sc[[k]] <- cbind(Fold = k, skaiciuoti_metrikas(va$class, p_sc, prob_sc)$suvestine)
}
t_bazinis_cv <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

df_raw <- do.call(rbind, rez_raw)
df_sc  <- do.call(rbind, rez_sc)

suvestine <- data.frame(
  Variantas    = c("k=5 (be normavimo)", "k=5 (Robust Scaling)"),
  Macro_F1_Vid = c(mean(df_raw$Macro_F1), mean(df_sc$Macro_F1)),
  Macro_F1_SD  = c(sd(df_raw$Macro_F1),   sd(df_sc$Macro_F1)),
  Bal_Acc_Vid  = c(mean(df_raw$Balanced_Accuracy), mean(df_sc$Balanced_Accuracy)),
  ROC_AUC_Vid  = c(mean(df_raw$ROC_AUC), mean(df_sc$ROC_AUC)),
  PR_AUC_Vid   = c(mean(df_raw$PR_AUC),  mean(df_sc$PR_AUC))
)
suvestine[, -1] <- round(suvestine[, -1], 4)

print(round(df_sc[, c("Fold", "Macro_F1", "Balanced_Accuracy", "Accuracy", "ROC_AUC", "PR_AUC")], 4), row.names = FALSE)
print(suvestine, row.names = FALSE)
round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2)




k_grid <- c(1, 3, 5, 7, 9, 11, 15, 21, 31)
metrikos <- c("euclidean", "manhattan")
svoriai <- c("vienodi", "atstumo")
tinklelis <- expand.grid(k = k_grid, metrika = metrikos, svoriai = svoriai, stringsAsFactors = FALSE)

val_f1 <- matrix(0, nrow = nrow(tinklelis), ncol = 5)
trn_f1 <- matrix(0, nrow = nrow(tinklelis), ncol = 5)
val_ba <- matrix(0, nrow = nrow(tinklelis), ncol = 5)
val_roc <- matrix(0, nrow = nrow(tinklelis), ncol = 5)
val_pr <- matrix(0, nrow = nrow(tinklelis), ncol = 5)

t_cv_start <- Sys.time()
for (f in 1:5) {
  val_idx <- folds[[f]]
  trn_idx <- setdiff(indeksai$train, val_idx)
  tr <- df[trn_idx, ]
  va <- df[val_idx, ]
  
  med <- sapply(tr[, pozymiai], median, na.rm = TRUE)
  for (col in pozymiai) {
    tr[[col]][is.na(tr[[col]])] <- med[col]
    va[[col]][is.na(va[[col]])] <- med[col]
  }
  med_s <- sapply(tr[, pozymiai], median)
  iqr_s <- sapply(tr[, pozymiai], IQR)
  tr_s <- scale(tr[, pozymiai], center = med_s, scale = iqr_s)
  va_s <- scale(va[, pozymiai], center = med_s, scale = iqr_s)
  n_tr <- nrow(tr_s)
  
  for (m in metrikos) {
    d_all <- as.matrix(dist(rbind(tr_s, va_s), method = m))
    d_va <- d_all[(n_tr + 1):nrow(d_all), 1:n_tr, drop = FALSE]
    d_tr <- d_all[1:n_tr, 1:n_tr, drop = FALSE]
    
    ord_va <- t(apply(d_va, 1, order))
    ord_tr <- t(apply(d_tr, 1, order))
    
    for (k_val in k_grid) {
      for (sv in svoriai) {
        idx <- which(tinklelis$k == k_val & tinklelis$metrika == m & tinklelis$svoriai == sv)
        
        p_va <- numeric(nrow(va_s))
        for (i in seq_len(nrow(va_s))) {
          nn <- ord_va[i, 1:k_val]
          cl_nn <- tr$class[nn]
          if (sv == "vienodi") {
            p_va[i] <- mean(cl_nn == "Class_8")
          } else {
            w <- 1 / (d_va[i, nn] + 1e-12)
            p_va[i] <- sum(w[cl_nn == "Class_8"]) / sum(w)
          }
        }
        pred_va <- ifelse(p_va >= 0.5, "Class_8", "Class_7")
        res_va <- skaiciuoti_metrikas(va$class, pred_va, p_va)$suvestine
        val_f1[idx, f] <- res_va$Macro_F1
        val_ba[idx, f] <- res_va$Balanced_Accuracy
        val_roc[idx, f] <- res_va$ROC_AUC
        val_pr[idx, f] <- res_va$PR_AUC
        
        p_tr <- numeric(n_tr)
        for (i in seq_len(n_tr)) {
          nn <- ord_tr[i, 1:k_val]
          cl_nn <- tr$class[nn]
          if (sv == "vienodi") {
            p_tr[i] <- mean(cl_nn == "Class_8")
          } else {
            w <- 1 / (d_tr[i, nn] + 1e-12)
            p_tr[i] <- sum(w[cl_nn == "Class_8"]) / sum(w)
          }
        }
        pred_tr <- ifelse(p_tr >= 0.5, "Class_8", "Class_7")
        trn_f1[idx, f] <- skaiciuoti_metrikas(tr$class, pred_tr, p_tr)$suvestine$Macro_F1
      }
    }
  }
}
t_paieska_cv <- as.numeric(difftime(Sys.time(), t_cv_start, units = "secs"))

rez <- cbind(
  tinklelis,
  Train_F1 = round(rowMeans(trn_f1), 4),
  Val_F1_Vid = round(rowMeans(val_f1), 4),
  Val_F1_SD = round(apply(val_f1, 1, sd), 4),
  Bal_Acc = round(rowMeans(val_ba), 4),
  ROC_AUC = round(rowMeans(val_roc), 4),
  PR_AUC = round(rowMeans(val_pr), 4)
)

rez_rikiuota <- rez[order(-rez$Val_F1_Vid, rez$Val_F1_SD, rez$k), ]
geriausias <- rez_rikiuota[1, ]
saveRDS(geriausias, "knn_geriausi_parametrai.rds")

# Geriausias rezultatas kiekvienai metrikos ir svoriu kombinacijai
suvestine_grupiu <- do.call(rbind, lapply(split(rez_rikiuota, list(rez_rikiuota$metrika, rez_rikiuota$svoriai)), `[`, 1, ))
suvestine_grupiu <- suvestine_grupiu[order(-suvestine_grupiu$Val_F1_Vid, suvestine_grupiu$Val_F1_SD, suvestine_grupiu$k), ]
print(suvestine_grupiu, row.names = FALSE)

# Persimokymo analize
kreive <- rez[rez$metrika == geriausias$metrika & rez$svoriai == geriausias$svoriai, ]
kreive <- kreive[order(kreive$k), ]
print(kreive[, c("k", "Train_F1", "Val_F1_Vid", "Val_F1_SD")], row.names = FALSE)

par(mar = c(5, 5.5, 3.5, 2))
plot(kreive$k, kreive$Train_F1, type = "b", pch = 16, cex = 1.2, col = "#1B4F72", lwd = 2.2,
     ylim = c(0.994, 1.000), yaxt = "n", xaxt = "n", bty = "l",
     main = "k-NN mokymo ir validavimo Macro-F1 priklausomybe nuo k",
     xlab = "Kaimynu skaicius (k)", ylab = "")
axis(1, at = kreive$k, cex.axis = 0.95)
axis(2, at = seq(0.994, 1.000, by = 0.001), labels = sprintf("%.3f", seq(0.994, 1.000, by = 0.001)), las = 1, cex.axis = 0.9)
mtext("Macro-F1 vidurkis (5-fold CV)", side = 2, line = 4.2)
grid(nx = NA, ny = NULL, col = "gray88", lty = "dotted")
lines(kreive$k, kreive$Val_F1_Vid, type = "b", pch = 15, cex = 1.2, col = "#D35400", lwd = 2.2)
abline(v = geriausias$k, lty = 2, col = "#566573", lwd = 1.5)
text(x = geriausias$k + 0.6, y = 0.9952, labels = "Optimalus k = 9", adj = 0, col = "#2C3E50", cex = 0.9)
legend("bottomright", legend = c("Mokymo daliu vidurkis", "Validavimo daliu vidurkis"),
       col = c("#1B4F72", "#D35400"), pch = c(16, 15), lwd = 2.2, pt.cex = 1.2, bg = "white", box.col = "gray85")




# Galutinis k-NN vertinimas 20 proc. testavimo imtyje
tr_full <- df[indeksai$train, ]
te_full <- df[indeksai$test, ]

t_prep_start <- Sys.time()
med_full <- sapply(tr_full[, pozymiai], median, na.rm = TRUE)
for (col in pozymiai) {
  tr_full[[col]][is.na(tr_full[[col]])] <- med_full[col]
  te_full[[col]][is.na(te_full[[col]])] <- med_full[col]
}

med_s <- sapply(tr_full[, pozymiai], median)
iqr_s <- sapply(tr_full[, pozymiai], IQR)
tr_s <- scale(tr_full[, pozymiai], center = med_s, scale = iqr_s)
te_s <- scale(te_full[, pozymiai], center = med_s, scale = iqr_s)
t_paruosimas <- as.numeric(difftime(Sys.time(), t_prep_start, units = "secs"))

t_trn_start <- Sys.time()
knn_modelis_fit <- list(X = tr_s, y = tr_full$class)
t_mokymas <- as.numeric(difftime(Sys.time(), t_trn_start, units = "secs"))

t_pred_start <- Sys.time()
# Atstumai ir prognozes testavimo imtyje
d_all <- as.matrix(dist(rbind(tr_s, te_s), method = geriausias$metrika))
n_tr <- nrow(tr_s)
d_te <- d_all[(n_tr + 1):nrow(d_all), 1:n_tr, drop = FALSE]
ord_te <- t(apply(d_te, 1, order))

p_test <- numeric(nrow(te_s))
for (i in seq_len(nrow(te_s))) {
  nn <- ord_te[i, 1:geriausias$k]
  cl_nn <- tr_full$class[nn]
  if (geriausias$svoriai == "vienodi") {
    p_test[i] <- mean(cl_nn == "Class_8")
  } else {
    w <- 1 / (d_te[i, nn] + 1e-12)
    p_test[i] <- sum(w[cl_nn == "Class_8"]) / sum(w)
  }
}

pred_test <- factor(ifelse(p_test >= 0.5, "Class_8", "Class_7"), levels = c("Class_7", "Class_8"))
t_prognozavimas <- as.numeric(difftime(Sys.time(), t_pred_start, units = "secs"))
test_rez <- skaiciuoti_metrikas(te_full$class, pred_test, p_test)

print(round(test_rez$suvestine, 4), row.names = FALSE)
print(test_rez$cm)

# Rezultatu issaugojimas
prognozes_df <- data.frame(
  object_id = te_full$object_id,
  tikra_klase = te_full$class,
  prognozuota_klase = pred_test,
  prob_Class_8 = round(p_test, 6)
)
write.csv(prognozes_df, "knn_test_prognozes.csv", row.names = FALSE)
saveRDS(test_rez$suvestine, "knn_test_metrikos.rds")

# ROC ir PR kreives
y_pos <- as.numeric(te_full$class == "Class_8")
slenksciai <- c(Inf, sort(unique(p_test), decreasing = TRUE))
tpr <- fpr <- prec <- rec <- numeric(length(slenksciai))

for (j in seq_along(slenksciai)) {
  pos <- p_test >= slenksciai[j]
  tp <- sum(pos & y_pos == 1)
  fp <- sum(pos & y_pos == 0)
  tpr[j] <- tp / sum(y_pos == 1)
  fpr[j] <- fp / sum(y_pos == 0)
  rec[j] <- tpr[j]
  prec[j] <- ifelse((tp + fp) == 0, 1, tp / (tp + fp))
}

par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1.5))
plot(fpr, tpr, type = "s", lwd = 2.5, col = "#1B4F72", xlim = c(0, 1), ylim = c(0, 1),
     main = "ROC kreive (testavimo imtis)", xlab = "FPR (1 - specifiskumas)", ylab = "TPR (jautrumas)")
abline(0, 1, lty = 2, col = "gray55")
legend("bottomright", legend = sprintf("ROC-AUC = %.4f", test_rez$suvestine$ROC_AUC),
       col = "#1B4F72", lwd = 2.5, bty = "n")

plot(rec, prec, type = "s", lwd = 2.5, col = "#D35400", xlim = c(0, 1), ylim = c(0, 1),
     main = "PR kreive (testavimo imtis)", xlab = "Jautrumas (Recall)", ylab = "Preciziskumas (Precision)")
abline(h = mean(y_pos), lty = 2, col = "gray55")
legend("bottomleft", legend = sprintf("PR-AUC = %.4f", test_rez$suvestine$PR_AUC),
       col = "#D35400", lwd = 2.5, bty = "n")
par(mfrow = c(1, 1))







source("bendros_metrikos.R")
df <- read.csv("duomenys_4darbas_3960.csv", stringsAsFactors = FALSE)
df$class <- factor(df$class, levels = c("Class_7", "Class_8"))
indeksai <- readRDS("train_test_indeksai.rds")
folds <- readRDS("cv_folds_5.rds")

poz_46 <- setdiff(paste0("V", sprintf("%02d", 1:48)), c("V11", "V12"))

t_46_start <- Sys.time()
# 1. 5-fold CV be V11 ir V12
cv_f1 <- numeric(5)
for (f in 1:5) {
  va_idx <- folds[[f]]
  tr_idx <- setdiff(indeksai$train, va_idx)
  tr <- df[tr_idx, ]; va <- df[va_idx, ]
  
  med <- sapply(tr[, poz_46], median, na.rm = TRUE)
  for (col in poz_46) {
    tr[[col]][is.na(tr[[col]])] <- med[col]
    va[[col]][is.na(va[[col]])] <- med[col]
  }
  med_s <- sapply(tr[, poz_46], median)
  iqr_s <- sapply(tr[, poz_46], IQR)
  tr_s <- scale(tr[, poz_46], center = med_s, scale = iqr_s)
  va_s <- scale(va[, poz_46], center = med_s, scale = iqr_s)
  
  d_all <- as.matrix(dist(rbind(tr_s, va_s), method = "manhattan"))
  n_tr <- nrow(tr_s)
  d_va <- d_all[(n_tr + 1):nrow(d_all), 1:n_tr, drop = FALSE]
  ord_va <- t(apply(d_va, 1, order))
  
  p_va <- sapply(seq_len(nrow(va_s)), function(i) mean(tr$class[ord_va[i, 1:9]] == "Class_8"))
  pred_va <- ifelse(p_va >= 0.5, "Class_8", "Class_7")
  cv_f1[f] <- skaiciuoti_metrikas(va$class, pred_va, p_va)$suvestine$Macro_F1
}

cat(sprintf("5-fold CV Macro-F1 (be V11, V12): %.4f +- %.4f\n\n", mean(cv_f1), sd(cv_f1)))

# 2. Testavimo imtis (20 proc.) be V11 ir V12
tr_full <- df[indeksai$train, ]
te_full <- df[indeksai$test, ]

med_full <- sapply(tr_full[, poz_46], median, na.rm = TRUE)
for (col in poz_46) {
  tr_full[[col]][is.na(tr_full[[col]])] <- med_full[col]
  te_full[[col]][is.na(te_full[[col]])] <- med_full[col]
}
med_s <- sapply(tr_full[, poz_46], median)
iqr_s <- sapply(tr_full[, poz_46], IQR)
tr_s <- scale(tr_full[, poz_46], center = med_s, scale = iqr_s)
te_s <- scale(te_full[, poz_46], center = med_s, scale = iqr_s)

d_all <- as.matrix(dist(rbind(tr_s, te_s), method = "manhattan"))
n_tr <- nrow(tr_s)
d_te <- d_all[(n_tr + 1):nrow(d_all), 1:n_tr, drop = FALSE]
ord_te <- t(apply(d_te, 1, order))

p_test <- sapply(seq_len(nrow(te_s)), function(i) mean(tr_full$class[ord_te[i, 1:9]] == "Class_8"))
pred_test <- factor(ifelse(p_test >= 0.5, "Class_8", "Class_7"), levels = c("Class_7", "Class_8"))
rez_46 <- skaiciuoti_metrikas(te_full$class, pred_test, p_test)
t_be_v11_v12 <- as.numeric(difftime(Sys.time(), t_46_start, units = "secs"))

print(round(rez_46$suvestine, 4), row.names = FALSE)
print(rez_46$cm)

klaidos <- which(pred_test != te_full$class)
if (length(klaidos) > 0) {
  print(data.frame(
    object_id = te_full$object_id[klaidos],
    tikra = te_full$class[klaidos],
    prognozuota = pred_test[klaidos],
    prob_C8 = round(p_test[klaidos], 4)
  ), row.names = FALSE)
}

# Greicio suvestine
t_visas <- as.numeric(difftime(Sys.time(), t_visas_start, units = "secs"))

greicio_suvestine <- local({
  n_rep <- 10
  t_prep_rep <- numeric(n_rep)
  t_trn_rep  <- numeric(n_rep)
  t_pred_rep <- numeric(n_rep)
  
  for (r_i in seq_len(n_rep)) {
    ts1 <- Sys.time()
    tr_b <- df[indeksai$train, ]
    te_b <- df[indeksai$test, ]
    med_b <- sapply(tr_b[, pozymiai], median, na.rm = TRUE)
    for (col in pozymiai) {
      tr_b[[col]][is.na(tr_b[[col]])] <- med_b[col]
      te_b[[col]][is.na(te_b[[col]])] <- med_b[col]
    }
    med_sb <- sapply(tr_b[, pozymiai], median)
    iqr_sb <- sapply(tr_b[, pozymiai], IQR)
    tr_sb <- scale(tr_b[, pozymiai], center = med_sb, scale = iqr_sb)
    te_sb <- scale(te_b[, pozymiai], center = med_sb, scale = iqr_sb)
    t_prep_rep[r_i] <- as.numeric(difftime(Sys.time(), ts1, units = "secs"))
    
    ts2 <- Sys.time()
    mod_b <- list(X = tr_sb, y = tr_b$class)
    t_trn_rep[r_i] <- as.numeric(difftime(Sys.time(), ts2, units = "secs"))
    
    ts3 <- Sys.time()
    d_all_b <- as.matrix(dist(rbind(mod_b$X, te_sb), method = geriausias$metrika))
    n_tr_b <- nrow(mod_b$X)
    d_te_b <- d_all_b[(n_tr_b + 1):nrow(d_all_b), 1:n_tr_b, drop = FALSE]
    ord_te_b <- t(apply(d_te_b, 1, order))
    p_b <- numeric(nrow(te_sb))
    for (i in seq_len(nrow(te_sb))) {
      nn <- ord_te_b[i, 1:geriausias$k]
      cl_nn <- mod_b$y[nn]
      if (geriausias$svoriai == "vienodi") {
        p_b[i] <- mean(cl_nn == "Class_8")
      } else {
        w <- 1 / (d_te_b[i, nn] + 1e-12)
        p_b[i] <- sum(w[cl_nn == "Class_8"]) / sum(w)
      }
    }
    pred_b <- factor(ifelse(p_b >= 0.5, "Class_8", "Class_7"), levels = c("Class_7", "Class_8"))
    t_pred_rep[r_i] <- as.numeric(difftime(Sys.time(), ts3, units = "secs"))
  }
  
  data.frame(
    Etapas = c(
      "1. Bazinis 5-fold CV (k=5, su ir be normavimo)",
      "2. Hiperparametru paieska 5-fold CV (36 deriniai)",
      "3. Galutinio modelio duomenu paruosimas (1 kartas)",
      "4. Galutinio modelio mokymas (1 kartas)",
      "5. Galutinio modelio prognozavimas n=792 (1 kartas)",
      "6. Galutinis vertinimas is viso (paruosimas + mokymas + prognoze, 1 kartas)",
      "7. Galutinio modelio duomenu paruosimas (10 pakartojimu vidurkis)",
      "8. Galutinio modelio mokymas (10 pakartojimu vidurkis)",
      "9. Galutinio modelio prognozavimas n=792 (10 pakartojimu vidurkis)",
      "10. Galutinis vertinimas is viso (10 pakartojimu vidurkis)",
      "11. Papildomas eksperimentas be V11 ir V12 (CV + test)",
      "12. Visas skripto vykdymo laikas"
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
      mean(t_prep_rep + t_trn_rep + t_pred_rep),
      t_be_v11_v12,
      t_visas
    ), 4),
    SD_s = round(c(
      NA, NA, NA, NA, NA, NA,
      sd(t_prep_rep),
      sd(t_trn_rep),
      sd(t_pred_rep),
      sd(t_prep_rep + t_trn_rep + t_pred_rep),
      NA, NA
    ), 4)
  )
})

cat("\n================ k-NN GREICIO SUVESTINE ================\n")
print(greicio_suvestine, row.names = FALSE)
write.csv(greicio_suvestine, "knn_greicio_suvestine.csv", row.names = FALSE)

