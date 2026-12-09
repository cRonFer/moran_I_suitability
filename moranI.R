library(terra)
library(spdep)
library(Matrix)
library(dplyr)
library(tidyr)

# ============================================================
# CONFIG + SHP
# ============================================================
K       <- 8
N_MAX   <- 100000
shps    <- list(arid = arid_thr1, other = arid_thr2)
subsets <- 1:6
set.seed(42)

dir <- 'C:/Users/Joaquin Hortal/'
# Capa raster con cada SDM de cada especie en una banda
models <- terra::rast(paste0(dir,"Downloads/allmodels_crop_qgis.tif"))

# Capa vectorial de polígonos arriba y abajo de thresholds de aridez de 0.1
arid_thr1 <- st_read(paste0(dir,"Desktop/NICED_SCENIC/Alejandra/shp/arid_thr1.gpkg"))
# Capa vectorial de polígonos arriba y abajo de thresholds de aridez de 0.2
arid_thr2 <- st_read(paste0(dir,"Desktop/NICED_SCENIC/Alejandra/shp/arid_thr2.gpkg"))

# ============================================================
# FASE 1 — preparar celdas + lw por combo (12 veces)
# ============================================================
template <- models[[1]]

prep_combo <- function(polys_sf, template, k, n_max) {
  polys_v <- vect(polys_sf)
  masked  <- mask(template, polys_v)
  cells   <- which(!is.na(values(masked, mat = FALSE)))
  if (length(cells) <= k) return(NULL)
  if (length(cells) > n_max) cells <- sort(sample(cells, n_max))
  coords  <- xyFromCell(template, cells)
  nb      <- knn2nb(knearneigh(coords, k = k))
  lw      <- nb2listw(nb, style = "W", zero.policy = TRUE)
  list(cells = cells, lw = lw)
}

geoms <- list()
for (sn in names(shps)) for (s in subsets) {
  polys <- shps[[sn]][shps[[sn]]$Cat == s, ]
  if (nrow(polys) == 0) next
  key <- paste0(sn, "_cat", s)
  geoms[[key]] <- prep_combo(polys, template, K, N_MAX)
  message(sprintf("%-15s cells = %6d", key, length(geoms[[key]]$cells)))
}

# ============================================================
# FASE 2 — unión de celdas + índice celda → fila de z_all
# ============================================================
all_needed <- sort(unique(unlist(lapply(geoms, `[[`, "cells"))))
for (key in names(geoms)) geoms[[key]]$rows <- match(geoms[[key]]$cells, all_needed)
cat(sprintf("Union cells = %d | RAM z_all = %.2f GB\n",
            length(all_needed),
            length(all_needed) * nlyr(models) * 8 / 1e9))

# ============================================================
# FASE 3 — lectura ÚNICA del .tif
# ============================================================
xy_all <- xyFromCell(template, all_needed)
z_all <- as.matrix(terra::extract(models, xy_all))

# ============================================================
# FASE 4 — lw → sparse + constantes analíticas (12 veces)
# ============================================================
lw_to_sparse <- function(lw) {
  n     <- length(lw$neighbours)
  i     <- rep(seq_len(n), times = card(lw$neighbours))
  j     <- unlist(lw$neighbours)
  x     <- unlist(lw$weights)
  W     <- sparseMatrix(i = i, j = j, x = x, dims = c(n, n))
  Ws    <- W + t(W)
  list(
    W  = W, n = n, S0 = sum(x),
    S1 = sum(Ws@x^2) / 2,
    S2 = sum((Matrix::rowSums(W) + Matrix::colSums(W))^2)
  )
}

# ============================================================
# FASE 5 — Moran vectorizado (randomisation, two.sided)
# ============================================================
moran_vectorized <- function(z_mat, cn, model_ids = seq_len(ncol(z_mat)), chunk = 200) {
  n <- cn$n; S0 <- cn$S0; S1 <- cn$S1; S2 <- cn$S2; W <- cn$W
  EI <- -1 / (n - 1)
  out <- vector("list", ceiling(ncol(z_mat) / chunk))
  for (b in seq_along(out)) {
    cols <- ((b - 1L) * chunk + 1L):min(b * chunk, ncol(z_mat))
    Z    <- z_mat[, cols, drop = FALSE]
    Z    <- sweep(Z, 2, colMeans(Z), "-")            # centrar (obligatorio)
    WZ   <- as.matrix(W %*% Z)
    num  <- colSums(Z * WZ)
    den  <- colSums(Z^2)
    I    <- (n / S0) * num / den
    
    m2 <- den / n
    m4 <- colSums(Z^4) / n
    b2 <- m4 / m2^2
    A  <- n * ((n^2 - 3*n + 3) * S1 - n * S2 + 3 * S0^2)
    B  <- b2 * ((n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2)
    D  <- (n - 1) * (n - 2) * (n - 3) * S0^2
    VarI  <- (A - B) / D - EI^2
    Zstat <- (I - EI) / sqrt(VarI)
    pval  <- 2 * pnorm(-abs(Zstat))
    
    out[[b]] <- data.frame(
      model = model_ids[cols], moran_i = I, expectation = EI,
      variance = VarI, sd_dev = Zstat, p_value = pval
    )
  }
  do.call(rbind, out)
}

# ============================================================
# FASE 6 — cálculo por combo (0 lecturas de disco)
# ============================================================
consts  <- lapply(geoms, function(g) lw_to_sparse(g$lw))
results <- list()
for (key in names(geoms)) {
  message("Combo: ", key)
  z_c <- z_all[geoms[[key]]$rows, , drop = FALSE]
  res <- moran_vectorized(z_c, consts[[key]])
  res$combo <- key
  results[[key]] <- res
}

# ============================================================
# FASE 7 — resultado ancho (1288 × 61)
# ============================================================
result_long <- do.call(rbind, results)
result <- result_long %>%
  pivot_wider(id_cols = model, names_from = combo,
              values_from = c(moran_i, expectation, variance, sd_dev, p_value)) %>%
  arrange(model)

dim(result)          # 1288 × (1 + 12×5) = 1288 × 61
names(result)[1:7]
saveRDS(result, 'result')
