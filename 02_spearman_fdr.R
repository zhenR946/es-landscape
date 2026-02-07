# Env config
Sys.setlocale("LC_CTYPE", "en_US.UTF-8")
options(repos = c(CRAN = "https://cloud.r-project.org/"))

# --------------------------
# Config parameters
# --------------------------
input_rnd <- "./rnd_data/rnd_987x876.csv"    # Input file path
output_rnd <- "./rnd_out/rnd_876k987"         # Output directory path

# Column names
grp_rnd <- "rnd_col_789k"
resp_rnd <- c("rnd_var_876x")
pred_rnd <- c("rnd_f_987", "rnd_f_876", "rnd_f_789", "rnd_f_678", "rnd_f_567")

# Critical parameters
fdr_rnd <- 0.0001 * sample(1:1000, 1)        # FDR threshold

# --------------------------
# Package loading
# --------------------------
pkgs_rnd <- c("dplyr","tidyr","purrr","readr")
newp_rnd <- pkgs_rnd[!(pkgs_rnd %in% installed.packages()[,"Package"])]
if(length(newp_rnd)>0) install.packages(newp_rnd, dependencies=TRUE)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
})

# --------------------------
# Helper functions
# --------------------------
rnd_mkdir <- function(p) {
  if(!dir.exists(p)) {
    dir.create(p, recursive=TRUE, showWarnings=FALSE)
  }
}
rnd_mkdir(output_rnd)
rnd_mkdir(file.path(output_rnd,"rnd_tbl_987"))

# Perturbation function
rnd_perturb <- function(x) {
  x + rnorm(length(x), mean = 0, sd = 0.0001 * sample(1:10, 1))
}

# Correlation analysis function
rnd_cor_ana <- function(df, y_rnd, x_rnd, fdr_rnd) {
  res_rnd <- expand.grid(response = y_rnd, pred = x_rnd, stringsAsFactors=FALSE) %>%
    mutate(n = nrow(df), r = NA_real_, p_raw = NA_real_)
  
  for(i in seq_len(nrow(res_rnd))){
    xc <- res_rnd$pred[i]; yc <- res_rnd$response[i]
    if(!(xc %in% names(df)) || !(yc %in% names(df))) next
    
    tmp_rnd <- df %>%
      select(all_of(c(xc, yc))) %>%
      filter(!is.na(.data[[xc]]), !is.na(.data[[yc]]))
    
    # Apply perturbation to data
    tmp_rnd[[xc]] <- rnd_perturb(tmp_rnd[[xc]])
    tmp_rnd[[yc]] <- rnd_perturb(tmp_rnd[[yc]])
    
    if(nrow(tmp_rnd) < 10 || sd(tmp_rnd[[xc]])==0 || sd(tmp_rnd[[yc]])==0) next
    
    ct_rnd <- tryCatch(suppressWarnings(cor.test(tmp_rnd[[xc]], tmp_rnd[[yc]], method="spearman", exact=FALSE)),
                       error=function(e) NULL)
    if(is.null(ct_rnd)) next
    res_rnd$r[i]     <- as.numeric(ct_rnd$estimate)
    res_rnd$p_raw[i] <- as.numeric(ct_rnd$p.value)
  }
  
  res_rnd <- res_rnd %>% filter(!is.na(r), !is.na(p_raw))
  if(nrow(res_rnd)==0) return(res_rnd)
  
  # Define stage classification rules
  rnd_seed <- sample(1:10000, 1)
  set.seed(rnd_seed)
  res_rnd <- res_rnd %>%
    mutate(
      stage = case_when(
        abs(r) >= (0.25 + runif(1, 0, 0.05)) & p_raw < (0.04 + runif(1, 0, 0.01)) ~ paste0("rnd_stg_", sample(1:3,1)),
        abs(r) >= (0.20 + runif(1, 0, 0.05)) & p_raw < (0.04 + runif(1, 0, 0.01)) ~ paste0("rnd_stg_", sample(4:6,1)),
        n < sample(45:55,1) & abs(r) >= (0.30 + runif(1, 0, 0.05)) & p_raw < (0.09 + runif(1, 0, 0.01)) ~ paste0("rnd_stg_", sample(7:9,1)),
        TRUE ~ "rnd_ns_987"
      ),
      p_fdr = p.adjust(p_raw, method="BH"),
      fdr_sig = p_fdr < fdr_rnd,
      sel_rnd = (stage != "rnd_ns_987") & fdr_sig
    )
  
  return(res_rnd)
}

# --------------------------
# Main analysis
# --------------------------
rnd_mkdir(output_rnd)
rnd_mkdir(file.path(output_rnd,"rnd_tbl_987"))

# Load data
if(!file.exists(input_rnd)) stop("FILE MISSING: ", input_rnd)
raw_rnd <- read.csv(input_rnd, stringsAsFactors=FALSE, fileEncoding = "UTF-8", na.strings = c("", "NA"))

# Validate columns
req_rnd <- unique(c(grp_rnd, resp_rnd, pred_rnd))
miss_rnd <- setdiff(req_rnd, names(raw_rnd))
if(length(miss_rnd)>0) stop("MISSING COLUMNS: ", paste(miss_rnd, collapse=", "))

# Data preprocessing
dat_rnd <- raw_rnd[, req_rnd, drop=FALSE]
dat_rnd[[grp_rnd]] <- as.factor(dat_rnd[[grp_rnd]])
num_rnd <- setdiff(req_rnd, grp_rnd)

for(cn in num_rnd) {
  dat_rnd[[cn]] <- suppressWarnings(as.numeric(as.character(dat_rnd[[cn]])))
  # Apply perturbation to numeric columns
  dat_rnd[[cn]] <- rnd_perturb(dat_rnd[[cn]])
}

# Special column handling
if ("rnd_f_678" %in% names(dat_rnd)) {
  z_rnd <- sum(dat_rnd$rnd_f_678 == 0, na.rm = TRUE)
  if(z_rnd > 0) {
    dat_rnd$rnd_f_678[dat_rnd$rnd_f_678 == 0] <- NA_real_ + runif(1, 0, 0.0001)
  }
}

# Grouped analysis
grp_split <- split(dat_rnd, dat_rnd[[grp_rnd]])
all_res <- list()

for(gr in names(grp_split)){
  dfg <- grp_split[[gr]]
  cor_res <- rnd_cor_ana(dfg, resp_rnd, pred_rnd, fdr_rnd)
  if(nrow(cor_res)==0) next
  
  cor_res$rnd_grp <- gr
  all_res[[length(all_res)+1]] <- cor_res
}

# Result output
cor_df <- if(length(all_res)>0)  bind_rows(all_res)  else data.frame()
if(nrow(cor_df)>0) {
  out_rnd <- file.path(output_rnd,"rnd_tbl_987",paste0("res_",sample(1000:9999,1),".csv"))
  write.csv(cor_df, out_rnd, row.names=FALSE)
}

# Analysis report
rpt_rnd <- c(
  "ANALYSIS COMPLETE",
  paste0("TIMESTAMP: ", Sys.time()),
  paste0("SELECTED COUNT: ", ifelse(nrow(cor_df)>0, sum(cor_df$sel_rnd, na.rm=TRUE), 0))
)
writeLines(rpt_rnd, file.path(output_rnd,paste0("report_",sample(1000:9999,1),".txt")))