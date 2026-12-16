library(Rtsne)

duomenys <- read.csv("aibe_B_3.csv", stringsAsFactors = FALSE)
pozymiai <- grep("^V[0-9]{2}$", names(duomenys), value = TRUE)

stopifnot(
  nrow(duomenys) == 3960,
  length(pozymiai) == 28,
  !anyNA(duomenys[, pozymiai])
)

# Pašaliname 3 ekstremalius objektus
isskirciu_id <- c(516, 3084, 3197)

stopifnot(
  all(isskirciu_id %in% duomenys$object_id),
  !anyDuplicated(duomenys$object_id)
)

duomenys <- duomenys[!duomenys$object_id %in% isskirciu_id, , drop = FALSE]

# Patikriname galutinį objektų skaičių
stopifnot(nrow(duomenys) == 3957)

# Atskiriame identifikatorius/klases ir gryną skaitinę matricą
meta <- duomenys[, c("object_id", "class")]
X_orig <- as.matrix(duomenys[, pozymiai]) # Jau sunormuota RobustScaler

pca_modelis <- prcomp(X_orig, center = TRUE, scale. = FALSE)
X_pca_5d <- pca_modelis$x[, 1:5]
X_pca_2d <- pca_modelis$x[, 1:2]

# Sugeneruojame t-SNE 2D projekcija
set.seed(145042)
X_tsne_2d <- Rtsne(
  X_orig, dims = 2, perplexity = 30, max_iter = 1000,
  theta = 0.5, pca = FALSE, check_duplicates = FALSE, verbose = FALSE
)$Y
colnames(X_tsne_2d) <- c("tSNE1", "tSNE2")

write.csv(meta,      "bendras_meta_id_class.csv", row.names = FALSE)
write.csv(X_orig,    "erdve_originali.csv",       row.names = FALSE)
write.csv(X_pca_5d,  "erdve_pca_5d.csv",          row.names = FALSE)
write.csv(X_pca_2d,  "erdve_pca_2d.csv",          row.names = FALSE)
write.csv(X_tsne_2d, "erdve_tsne_2d.csv",         row.names = FALSE)

# Sugeneruojame 10 atkuriamų 80% imčių stabilumo tikrinimui
N_imciu <- 10
n_viso <- nrow(X_orig)
imties_dydis <- floor(0.8 * n_viso)

imciu_sarasas <- lapply(seq_len(N_imciu), function(i) {
  set.seed(i - 1) # Sėklos 0..9
  sort(sample.int(n_viso, imties_dydis))
})
saveRDS(imciu_sarasas, "stabilumo_imtys_80proc.rds")