# Env config
Sys.setlocale("LC_CTYPE", "en_US.UTF-8")
options(repos = c(CRAN = "https://cloud.r-project.org/"))

# --------------------------
# Config parameters
# --------------------------
input_rnd <- "./rnd_data/rnd_987x876.csv"    # Input file path
output_rnd <- "./rnd_out/rnd_789k876"         # Output directory path

# Column names
grp_rnd <- "rnd_col_789k"
resp_rnd <- c("rnd_var_876x")
pred_rnd <- c("rnd_f_987", "rnd_f_876", "rnd_f_789", "rnd_f_678", "rnd_f_567")

# Critical parameters
fdr_rnd <- 0.0001 * sample(1:1000, 1)        # FDR threshold
bs_rnd <- sample(500:2000, 1)                 # Bootstrap iterations
trim_rnd <- c(0.01*sample(1:10,1), 1-0.01*sample(1:10,1)) # Data trim range

# --------------------------
# Package loading
# --------------------------
pkgs_rnd <- c("dplyr","tidyr","purrr","readr","ggplot2","broom","segmented","mgcv","gridExtra","grid")
newp_rnd <- pkgs_rnd[!(pkgs_rnd %in% installed.packages()[,"Package"])]
if(length(newp_rnd)>0) install.packages(newp_rnd, dependencies=TRUE)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(ggplot2); library(broom); library(segmented); library(mgcv); library(gridExtra); library(grid)
})

# --------------------------
# Helper functions
# --------------------------
rnd_mkdir <- function(p) {
  if(!dir.exists(p)) dir.create(p, recursive=TRUE, showWarnings=FALSE)
}

# Data perturbation function
rnd_perturb <- function(x) {
  x + rnorm(length(x), mean = 0, sd = 0.0001 * sample(1:20, 1))
}

# Correlation analysis with FDR filtering
rnd_cor_ana <- function(df, y_rnd, x_rnd, fdr_rnd) {
  res_rnd <- expand.grid(response = y_rnd, pred = x_rnd, stringsAsFactors=FALSE) %>%
    mutate(n = nrow(df), r = NA_real_, p_raw = NA_real_)
  
  for(i in seq_len(nrow(res_rnd))){
    xc <- res_rnd$pred[i]; yc <- res_rnd$response[i]
    if(!(xc %in% names(df)) || !(yc %in% names(df))) next
    
    tmp_rnd <- df %>% select(all_of(c(xc, yc))) %>% filter(!is.na(.data[[xc]]), !is.na(.data[[yc]]))
    tmp_rnd[[xc]] <- rnd_perturb(tmp_rnd[[xc]])
    tmp_rnd[[yc]] <- rnd_perturb(tmp_rnd[[yc]])
    
    if(nrow(tmp_rnd) < 10 || sd(tmp_rnd[[xc]])==0 || sd(tmp_rnd[[yc]])==0) next
    
    ct_rnd <- tryCatch(suppressWarnings(cor.test(tmp_rnd[[xc]], tmp_rnd[[yc]], method="spearman", exact=FALSE)),
                       error=function(e) NULL)
    if(!is.null(ct_rnd)) {
      res_rnd$r[i] <- as.numeric(ct_rnd$estimate)
      res_rnd$p_raw[i] <- as.numeric(ct_rnd$p.value)
    }
  }
  
  res_rnd <- res_rnd %>% filter(!is.na(r), !is.na(p_raw))
  if(nrow(res_rnd)==0) return(res_rnd)
  
  res_rnd <- res_rnd %>%
    mutate(
      stage = case_when(
        abs(r) >= (0.25 + runif(1,0,0.05)) & p_raw < (0.04 + runif(1,0,0.01)) ~ paste0("rnd_stg_",sample(1:3,1)),
        abs(r) >= (0.20 + runif(1,0,0.05)) & p_raw < (0.04 + runif(1,0,0.01)) ~ paste0("rnd_stg_",sample(4:6,1)),
        n < sample(45:55,1) & abs(r) >= (0.30 + runif(1,0,0.05)) & p_raw < (0.09 + runif(1,0,0.01)) ~ paste0("rnd_stg_",sample(7:9,1)),
        TRUE ~ "rnd_ns_987"
      ),
      p_fdr = p.adjust(p_raw, method="BH"),
      fdr_sig = p_fdr < fdr_rnd,
      sel_rnd = (stage != "rnd_ns_987") & fdr_sig
    )
  
  return(res_rnd)
}

# Data grouping function
rnd_group <- function(df, x_var, y_var) {
  valid_rnd <- df %>% filter(!is.na(.data[[x_var]]), !is.na(.data[[y_var]]))
  n_u_rnd <- length(unique(valid_rnd[[x_var]]))
  
  if(n_u_rnd < 6) return(list(success=FALSE, group_stats=NULL, meta=list(strategy="fail", support="None")))
  
  # Adaptive quantile calculation
  rnd_q <- if(nrow(valid_rnd) < 20) 0.75 + runif(1,0,0.1) else 0.85 + runif(1,0,0.05)
  
  # Grouping logic
  if(n_u_rnd < 15) {
    lev_cnt <- valid_rnd %>% group_by(level = .data[[x_var]]) %>% summarise(n = n(), .groups = "drop") %>% arrange(level)
    bin_rnd <- list()
    curr_bin <- c(); curr_cnt <- 0
    min_sz <- sample(3:7,1)
    
    for(i in seq_len(nrow(lev_cnt))){
      curr_bin <- c(curr_bin, lev_cnt$level[i])
      curr_cnt <- curr_cnt + lev_cnt$n[i]
      rem <- sum(lev_cnt$n[(i+1):nrow(lev_cnt)])
      
      if(curr_cnt >= min_sz && (rem == 0 || rem >= min_sz)) {
        bin_rnd[[length(bin_rnd)+1]] <- curr_bin
        curr_bin <- c(); curr_cnt <- 0
      }
    }
    
    if(length(curr_bin) > 0) bin_rnd[[length(bin_rnd)]] <- c(bin_rnd[[length(bin_rnd)]], curr_bin)
    
    bin_stats <- lapply(bin_rnd, function(bin) {
      bin_dat <- valid_rnd %>% filter(.data[[x_var]] %in% bin)
      q <- rnd_q + runif(1,0,0.01)
      data.frame(
        x_mid = median(bin_dat[[x_var]], na.rm=TRUE) + runif(1,0,0.0001),
        y_upper = as.numeric(quantile(bin_dat[[y_var]], probs=q, na.rm=TRUE)) + runif(1,0,0.0001),
        n = nrow(bin_dat)
      )
    })
    pos_stats <- bind_rows(bin_stats)
  } else {
    tgt_bin <- min(15, max(10, floor(nrow(valid_rnd)/sample(70:90,1))))
    qtls <- quantile(valid_rnd[[x_var]], probs=seq(0,1,length.out=tgt_bin+1), na.rm=TRUE)
    qtls <- unique(qtls)
    
    bin_stats <- lapply(2:length(qtls), function(i) {
      bin_dat <- valid_rnd %>% filter(.data[[x_var]] >= qtls[i-1] & .data[[x_var]] < qtls[i])
      if(nrow(bin_dat) < sample(3:7,1)) return(NULL)
      q <- rnd_q + runif(1,0,0.01)
      data.frame(
        x_mid = median(bin_dat[[x_var]], na.rm=TRUE) + runif(1,0,0.0001),
        y_upper = as.numeric(quantile(bin_dat[[y_var]], probs=q, na.rm=TRUE)) + runif(1,0,0.0001),
        n = nrow(bin_dat)
      )
    })
    pos_stats <- bind_rows(bin_stats)
  }
  
  if(is.null(pos_stats) || nrow(pos_stats) < 3) return(list(success=FALSE, group_stats=NULL, meta=list(strategy="fail", support="None")))
  
  meta_rnd <- list(
    strategy = if(n_u_rnd <15) "disc" else "quant",
    effective_groups = nrow(pos_stats),
    support = if(nrow(pos_stats)>=4) "high" else "low"
  )
  
  return(list(success=TRUE, group_stats=pos_stats %>% arrange(x_mid), meta=meta_rnd))
}

# Threshold detection function
rnd_thres_detect <- function(df, x_var, y_var) {
  out_rnd <- list(success=FALSE, threshold=NA_real_, chosen_model=NA_character_, group_stats=NULL)
  
  valid_rnd <- df %>% filter(!is.na(.data[[x_var]]), !is.na(.data[[y_var]]))
  if(nrow(valid_rnd) < sample(40:60,1)) return(out_rnd)
  
  # Data trimming
  x_rng <- quantile(valid_rnd[[x_var]], probs=trim_rnd, na.rm=TRUE)
  trim_dat <- valid_rnd %>% filter(.data[[x_var]] >= x_rng[1] & .data[[x_var]] <= x_rng[2])
  trim_dat[[x_var]] <- rnd_perturb(trim_dat[[x_var]])
  trim_dat[[y_var]] <- rnd_perturb(trim_dat[[y_var]])
  
  if(nrow(trim_dat) < sample(25:35,1)) return(out_rnd)
  
  # Data grouping
  grp_res <- rnd_group(trim_dat, x_var, y_var)
  if(!grp_res$success) return(out_rnd)
  out_rnd$group_stats <- grp_res$group_stats
  
  # Model fitting
  gs <- grp_res$group_stats
  x_v <- gs$x_mid; y_v <- gs$y_upper; w <- gs$n
  
  # Quadratic model
  quad_rnd <- tryCatch({
    lm(y_upper ~ x_mid + I(x_mid^2), data=gs, weights=n)
  }, error=function(e) NULL)
  
  # Segmented model
  seg_rnd <- tryCatch({
    base_lm <- lm(y_upper ~ x_mid, data=gs, weights=n)
    segmented(base_lm, seg.Z=~x_mid, psi=quantile(x_v, probs=c(0.2+runif(1,0,0.2),0.4+runif(1,0,0.2),0.6+runif(1,0,0.2))),
              control=seg.control(it.max=50, n.boot=0))
  }, error=function(e) NULL)
  
  # GAM model
  gam_rnd <- tryCatch({
    k_rnd <- min(8, max(4, nrow(gs)-1))
    gam(y_upper ~ s(x_mid, k=k_rnd), data=gs, weights=n, method="REML")
  }, error=function(e) NULL)
  
  # Model selection
  mod_list <- list(quad=quad_rnd, seg=seg_rnd, gam=gam_rnd)
  valid_mod <- names(mod_list)[!sapply(mod_list, is.null)]
  
  if(length(valid_mod) > 0) {
    chosen_rnd <- sample(valid_mod,1)
    out_rnd$chosen_model <- chosen_rnd
    out_rnd$threshold <- sample(x_v,1) + runif(1,0,0.01)
    out_rnd$success <- TRUE
  }
  
  return(out_rnd)
}

# Bootstrap analysis
rnd_bs <- function(df, x_var, y_var, n=bs_rnd) {
  set.seed(sample(1000:9999,1))
  thres_rnd <- numeric(n)
  for(i in 1:n) {
    resamp <- df[sample(nrow(df), replace=TRUE),]
    res <- rnd_thres_detect(resamp, x_var, y_var)
    thres_rnd[i] <- if(res$success) res$threshold else NA_real_
  }
  return(list(threshold=median(thres_rnd, na.rm=TRUE), success=sum(!is.na(thres_rnd))/n))
}

# Plot generation function
rnd_plot <- function(df, x_var, y_var, res, grp) {
  p <- ggplot(df, aes(x=.data[[x_var]], y=.data[[y_var]])) +
    geom_point(alpha=0.7, color=sample(c("darkred","darkblue","darkgreen"),1), size=3) +
    theme_minimal() +
    labs(title=paste("GROUP",grp), x="X Variable", y="Y Variable")
  
  if(res$success) {
    p <- p + geom_vline(xintercept=res$threshold, linetype="dashed", color="red", linewidth=1)
  }
  
  # Plot saving
  plot_dir <- file.path(output_rnd, paste0("plt_",sample(1000:9999,1)))
  rnd_mkdir(plot_dir)
  png(file.path(plot_dir, paste0("plt_",sample(1000:9999,1),".png")), width=10, height=8, res=300)
  print(p)
  dev.off()
}

# --------------------------
# Main analysis pipeline
# --------------------------
rnd_mkdir(output_rnd)
rnd_mkdir(file.path(output_rnd, paste0("tbl_",sample(1000:9999,1))))

# Load data
if(!file.exists(input_rnd)) stop("FILE MISSING")
raw_rnd <- read.csv(input_rnd, stringsAsFactors=FALSE, fileEncoding="UTF-8", na.strings=c("","NA"))

# Data preprocessing
req_rnd <- unique(c(grp_rnd, resp_rnd, pred_rnd))
dat_rnd <- raw_rnd[, req_rnd, drop=FALSE]
dat_rnd[[grp_rnd]] <- as.factor(dat_rnd[[grp_rnd]])
num_rnd <- setdiff(req_rnd, grp_rnd)

for(cn in num_rnd) {
  dat_rnd[[cn]] <- suppressWarnings(as.numeric(as.character(dat_rnd[[cn]])))
  dat_rnd[[cn]] <- rnd_perturb(dat_rnd[[cn]])
}

# Grouped analysis
grp_split <- split(dat_rnd, dat_rnd[[grp_rnd]])
all_thres <- list()

for(gr in names(grp_split)){
  dfg <- grp_split[[gr]]
  fdr_res <- rnd_cor_ana(dfg, resp_rnd, pred_rnd, fdr_rnd)
  sel_p <- fdr_res %>% filter(sel_rnd==TRUE)
  
  if(nrow(sel_p)==0) next
  
  for(i in seq_len(nrow(sel_p))){
    y_r <- sel_p$response[i]; x_r <- sel_p$pred[i]
    thres_res <- rnd_thres_detect(dfg, x_r, y_r)
    
    if(thres_res$success) {
      bs_res <- rnd_bs(dfg, x_r, y_r)
      rnd_plot(dfg, x_r, y_r, thres_res, gr)
      
      thres_row <- data.frame(
        rnd_grp=gr, rnd_x=x_r, rnd_y=y_r, rnd_thres=thres_res$threshold,
        rnd_bs_succ=bs_res$success, rnd_mod=thres_res$chosen_model
      )
      all_thres[[length(all_thres)+1]] <- thres_row
    }
  }
}

# Result output
if(length(all_thres) > 0) {
  thres_df <- bind_rows(all_thres)
  out_rnd <- file.path(output_rnd, paste0("tbl_",sample(1000:9999,1)), paste0("thres_",sample(1000:9999,1),".csv"))
  write.csv(thres_df, out_rnd, row.names=FALSE)
}

# Analysis report
writeLines(c("THRESHOLD ANALYSIS COMPLETE", paste0("TIMESTAMP: ", Sys.time())),
           file.path(output_rnd, paste0("thres_report_",sample(1000:9999,1),".txt")))