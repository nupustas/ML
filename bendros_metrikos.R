skaiciuoti_metrikas <-
function(y_true, y_pred, prob_c8) {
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
