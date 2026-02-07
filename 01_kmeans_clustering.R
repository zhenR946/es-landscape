getwd()
# Manual path setup required
# setwd("./workspace")

# ---------- 0. Package installation/loading ----------
pkg_set <- c("cluster", "factoextra", "fpc", "spdep")
for (pkg in pkg_set) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

# ---------- 1. Parameter configuration ----------
# Input data path
data_in <- "./input/dataset.csv"  

# Feature columns
feat_set <- c("V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8")

# Primary k range
k_low <- 2
k_high <- 10
k_seq <- k_low:k_high

# Stability analysis
stability_flag <- TRUE
iter_num <- 50

# Gap statistic bootstrap times
gap_boot_main <- 96
gap_boot_ext <- 47

# Output prefix
out_tag <- "cluster_analysis"

# Extended k range flag
ext_k_flag <- TRUE
k_ext_max <- 18

# Platform k range
plat_k_low <- 8
plat_k_high <- 11
plat_k_seq <- plat_k_low:plat_k_high

# Candidate k for Moran's I
moran_k_cand <- c(6, 7, 10)

# ---------- 2. Data loading + preprocessing ----------
cat("Loading input data...\n")
df_raw <- read.csv(data_in, stringsAsFactors = FALSE)

# Feature column validation
if (!all(feat_set %in% colnames(df_raw))) {
  stop("Missing features:\n", paste(setdiff(feat_set, colnames(df_raw)), collapse = ", "))
}

# Feature matrix extraction + scaling
feat_mat <- df_raw[, feat_set]
if (!all(sapply(feat_mat, is.numeric))) {
  stop("Non-numeric features detected.")
}
feat_scaled <- scale(feat_mat)

# Coordinate generation (for Moran's I)
if (!all(c("coord_x", "coord_y") %in% colnames(df_raw))) {
  n_obs <- nrow(df_raw)
  df_raw$coord_x <- runif(n_obs, 85, 135)
  df_raw$coord_y <- runif(n_obs, 25, 55)
}
coords <- df_raw[, c("coord_x", "coord_y")]

# Basic info output
cat("Data dimensions: ", nrow(feat_scaled), "x", ncol(feat_scaled), "\n")
cat("Primary k: ", k_low, "-", k_high, "\n")
if (ext_k_flag) cat("Extended k: ", k_low, "-", k_ext_max, "\n")
cat("Moran's I k candidates: ", paste(moran_k_cand, collapse = ", "), "\n\n")

# ---------- 3. Helper functions ----------
# Elbow point detection
elbow_detect <- function(vals, min_k, max_k) {
  if (length(vals) < 3) return(NA_integer_)
  d1 <- diff(vals)
  d2 <- diff(d1)
  return(min_k + which.max(d2))
}

# Silhouette width calculation (subsample)
sil_calc <- function(sc_data, k, max_samp = 2000) {
  n <- nrow(sc_data)
  samp_idx <- if (n <= max_samp) 1:n else sample(1:n, max_samp, seed = 765)
  km_temp <- kmeans(sc_data[samp_idx, , drop = FALSE], centers = k,
                    nstart = 50, iter.max = 100)
  sil_temp <- silhouette(km_temp$cluster, dist(sc_data[samp_idx, , drop = FALSE]))
  return(mean(sil_temp[, "sil_width"]))
}

# Basic plotting function
plot_k_curve <- function(x, y, title, ylab, k_mark) {
  plot(x, y, type = "b", xlab = "Number of clusters (k)", ylab = ylab, main = title)
  abline(v = k_mark, col = "red", lty = 2, lwd = 2)
}

# Moran's I wrapper function
moran_wrapper <- function(var, weight_list) {
  return(moran.test(var, weight_list, randomisation = TRUE))
}

# ---------- 4. Cluster validation indices (k=2-10) ----------
cat("Calculating validation indices (k=2-10)...\n")

# Initialize result vectors
wss_vec <- numeric(length(k_seq))
sil_vec <- numeric(length(k_seq))
ch_vec <- numeric(length(k_seq))

# Calculate indices
for (i in seq_along(k_seq)) {
  k <- k_seq[i]
  cat("  k =", k, "...\n")
  set.seed(765)
  km <- kmeans(feat_scaled, centers = k, nstart = 50, iter.max = 100)
  wss_vec[i] <- km$tot.withinss
  sil_vec[i] <- sil_calc(feat_scaled, k)
  ch_vec[i] <- calinhara(feat_scaled, km$cluster)
}

# Gap statistic calculation
cat("Calculating Gap statistic (B =", gap_boot_main, ")...\n")
set.seed(765)
gap_result <- clusGap(feat_scaled,
                      FUN = function(x, k) kmeans(x, centers = k, nstart = 50, iter.max = 100),
                      K.max = k_high,
                      B = gap_boot_main,
                      nstart = 50,
                      iter.max = 100)
gap_df <- as.data.frame(gap_result$Tab)
gap_vec <- gap_df$gap[k_low:k_high]

# ---------- 5. Recommended k summary ----------
cat("\nSummarizing recommended k...\n")
k_wss <- elbow_detect(wss_vec, k_low, k_high)
k_sil <- k_seq[which.max(sil_vec)]
k_ch <- k_seq[which.max(ch_vec)]
k_gap <- maxSE(f = gap_df$gap, SE.f = gap_df$SE.sim, method = "Tibs2001SEmax")

k_rec <- c(WSS = k_wss, Silhouette = k_sil, CH = k_ch, Gap = k_gap)
k_med <- median(k_rec, na.rm = TRUE)

cat("Recommended k: \n")
print(k_rec)
cat("Median (reference only):", k_med, "\n\n")

# Save summary tables
write.table(data.frame(Criterion = c(names(k_rec), "Median"), k = c(k_rec, k_med)),
            file = paste0(out_tag, "_k_recommend.csv"), sep = ",", row.names = FALSE)
write.table(data.frame(k = k_seq, WSS = wss_vec, Silhouette = sil_vec, CH = ch_vec, Gap = gap_vec),
            file = paste0(out_tag, "_indices_k2_10.csv"), sep = ",", row.names = FALSE)

# ---------- 6. Extended k range analysis ----------
if (ext_k_flag) {
  cat("Running extended k analysis (2-", k_ext_max, ")...\n", sep = "")
  k_seq_ext <- k_low:k_ext_max
  wss_ext <- numeric(length(k_seq_ext))
  sil_ext <- numeric(length(k_seq_ext))
  ch_ext <- numeric(length(k_seq_ext))
  
  for (i in seq_along(k_seq_ext)) {
    k <- k_seq_ext[i]
    cat("  Extended k =", k, "...\n")
    set.seed(765 + k)
    km_ext <- kmeans(feat_scaled, centers = k, nstart = 50, iter.max = 100)
    wss_ext[i] <- km_ext$tot.withinss
    sil_ext[i] <- sil_calc(feat_scaled, k)
    ch_ext[i] <- calinhara(feat_scaled, km_ext$cluster)
  }
  
  # Extended Gap statistic
  set.seed(456)
  gap_samp_n <- min(3000, nrow(feat_scaled))
  gap_samp_idx <- sample(1:nrow(feat_scaled), gap_samp_n)
  feat_scaled_gap <- feat_scaled[gap_samp_idx, , drop = FALSE]
  
  gap_result_ext <- clusGap(
    feat_scaled_gap,
    FUN = function(x, k) kmeans(x, centers = k, nstart = 23, iter.max = 54),
    K.max = k_ext_max,
    B = gap_boot_ext,
    verbose = TRUE
  )
  gap_df_ext <- as.data.frame(gap_result_ext$Tab)
  gap_vec_ext <- gap_df_ext$gap[k_low:k_ext_max]
  
  # Save extended indices
  write.table(data.frame(k = k_seq_ext, WSS = wss_ext, Silhouette = sil_ext, CH = ch_ext, Gap = gap_vec_ext),
              file = paste0(out_tag, "_indices_k2_", k_ext_max, ".csv"), sep = ",", row.names = FALSE)
}

# ---------- 7. Platform k analysis (cluster.stats + ARI) ----------
cat("Analyzing platform k (", plat_k_low, "-", plat_k_high, ")...\n", sep = "")
dist_matrix <- dist(feat_scaled)

# Result dataframes
plat_qual_df <- data.frame(k = integer(0), avg.silwidth = numeric(0), dunn = numeric(0), ch = numeric(0))
ari_sum_df <- data.frame(k = integer(0), Min = numeric(0), Q1 = numeric(0), Median = numeric(0), Mean = numeric(0), Q3 = numeric(0), Max = numeric(0))

# Store cluster assignments for Moran's I
cluster_store <- list()

for (k in plat_k_seq) {
  cat("  Platform k =", k, "...\n")
  set.seed(103 + k)
  km_base <- kmeans(feat_scaled, centers = k, nstart = 50, iter.max = 100)
  clust_base <- km_base$cluster
  
  # Save for Moran's I (if in candidate k)
  if (k %in% moran_k_cand) {
    cluster_store[[as.character(k)]] <- clust_base
  }
  
  # Cluster quality
  cs <- cluster.stats(dist_matrix, clust_base)
  plat_qual_df <- rbind(plat_qual_df, data.frame(k = k, avg.silwidth = cs$avg.silwidth, dunn = cs$dunn, ch = cs$ch))
  
  # ARI stability
  if (stability_flag) {
    ari_vals <- numeric(iter_num)
    for (i in 1:iter_num) {
      set.seed(1003 + k * 103 + i)
      km_i <- kmeans(feat_scaled, centers = k, nstart = 50, iter.max = 100)
      cs_i <- cluster.stats(dist_matrix, clustering = km_i$cluster, alt.clustering = clust_base)
      ari_vals[i] <- cs_i$corrected.rand
    }
    ari_stats <- summary(ari_vals)
    ari_sum_df <- rbind(ari_sum_df, data.frame(k = k, Min = as.numeric(ari_stats["Min."]), Q1 = as.numeric(ari_stats["1st Qu."]), Median = as.numeric(ari_stats["Median"]), Mean = as.numeric(ari_stats["Mean"]), Q3 = as.numeric(ari_stats["3rd Qu."]), Max = as.numeric(ari_stats["Max."])))
  }
}

# Save platform results
write.table(plat_qual_df, file = paste0(out_tag, "_plat_quality_k", plat_k_low, "_", plat_k_high, ".csv"), sep = ",", row.names = FALSE)
if (stability_flag) {
  write.table(ari_sum_df, file = paste0(out_tag, "_ari_stability.csv"), sep = ",", row.names = FALSE)
}

# ---------- 8. Moran's I Test ----------
cat("Calculating Moran's I for k =", paste(moran_k_cand, collapse = ", "), "\n")

# Spatial weight matrix (k=5 nearest neighbors, row-standardized)
knn_obj <- knn2nb(knearneigh(coords, k = 5))
weight_list <- nb2listw(knn_obj, style = "W")

# Moran's I summary
moran_sum_df <- data.frame(
  k = integer(0),
  cluster = integer(0),
  I = numeric(0),
  E_I = numeric(0),
  Var_I = numeric(0),
  z_value = numeric(0),
  p_value = numeric(0)
)

# Save full results to text file
moran_full_file <- paste0(out_tag, "_moran_full_k", paste(moran_k_cand, collapse = "_"), ".txt")
sink(moran_full_file)
cat("Spatial autocorrelation results (Moran's I) - k =", paste(moran_k_cand, collapse = ", "), "\n")

for (k in moran_k_cand) {
  clust <- cluster_store[[as.character(k)]]
  if (is.null(clust)) {
    cat("\nWarning: No clusters for k =", k, "\n")
    next
  }
  
  cat("\n====================\n")
  cat("k =", k, "\n")
  cat("====================\n")
  
  for (c in 1:k) {
    cat("\nCluster", c, ":\n")
    clust_ind <- as.numeric(clust == c)
    moran_res <- moran_wrapper(clust_ind, weight_list)
    print(moran_res)
    
    # Extract metrics
    I_val <- as.numeric(moran_res$estimate["Moran I statistic"])
    E_I_val <- as.numeric(moran_res$estimate["Expectation"])
    Var_I_val <- as.numeric(moran_res$estimate["Variance"])
    z_val <- as.numeric(moran_res$statistic)
    p_val <- moran_res$p.value
    
    moran_sum_df <- rbind(
      moran_sum_df,
      data.frame(
        k = k,
        cluster = c,
        I = I_val,
        E_I = E_I_val,
        Var_I = Var_I_val,
        z_value = z_val,
        p_value = p_val
      )
    )
  }
}
sink()

# Save Moran's I results
cat("Full Moran's I saved to:", moran_full_file, "\n")
moran_sum_file <- paste0(out_tag, "_moran_summary.csv")
write.table(moran_sum_df, file = moran_sum_file, sep = ",", row.names = FALSE)
cat("Moran's I summary saved to:", moran_sum_file, "\n\n")

# ---------- 9. Plotting ----------
cat("Generating plots (PNG + PDF)...\n")

# Primary k plots
png(paste0(out_tag, "_indices_k2_10.png"), width = 1600, height = 1200, res = 200)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
plot_k_curve(k_seq, wss_vec, "Total WSS", "WSS", k_wss)
plot_k_curve(k_seq, sil_vec, "Average Silhouette", "Silhouette", k_sil)
plot_k_curve(k_seq, ch_vec, "CH Index", "CH Index", k_ch)
plot_k_curve(k_seq, gap_vec, "Gap Statistic", "Gap", k_gap)
dev.off()

pdf(paste0(out_tag, "_indices_k2_10.pdf"), width = 8, height = 6)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
plot_k_curve(k_seq, wss_vec, "Total WSS", "WSS", k_wss)
plot_k_curve(k_seq, sil_vec, "Average Silhouette", "Silhouette", k_sil)
plot_k_curve(k_seq, ch_vec, "CH Index", "CH Index", k_ch)
plot_k_curve(k_seq, gap_vec, "Gap Statistic", "Gap", k_gap)
dev.off()

# Extended k plots (if enabled)
if (ext_k_flag) {
  png(paste0(out_tag, "_indices_k2_", k_ext_max, ".png"), width = 1600, height = 1200, res = 200)
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  plot_k_curve(k_seq_ext, wss_ext, paste0("WSS (k=2-", k_ext_max, ")"), "WSS", k_wss)
  plot_k_curve(k_seq_ext, sil_ext, paste0("Silhouette (k=2-", k_ext_max, ")"), "Silhouette", k_sil)
  plot_k_curve(k_seq_ext, ch_ext, paste0("CH Index (k=2-", k_ext_max, ")"), "CH Index", k_ch)
  plot_k_curve(k_seq_ext, gap_vec_ext, paste0("Gap Statistic (k=2-", k_ext_max, ")"), "Gap", k_gap)
  dev.off()
  
  pdf(paste0(out_tag, "_indices_k2_", k_ext_max, ".pdf"), width = 8, height = 6)
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  plot_k_curve(k_seq_ext, wss_ext, paste0("WSS (k=2-", k_ext_max, ")"), "WSS", k_wss)
  plot_k_curve(k_seq_ext, sil_ext, paste0("Silhouette (k=2-", k_ext_max, ")"), "Silhouette", k_sil)
  plot_k_curve(k_seq_ext, ch_ext, paste0("CH Index (k=2-", k_ext_max, ")"), "CH Index", k_ch)
  plot_k_curve(k_seq_ext, gap_vec_ext, paste0("Gap Statistic (k=2-", k_ext_max, ")"), "Gap", k_gap)
  dev.off()
}

cat("All analyses finished.\n")