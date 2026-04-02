#!/usr/bin/env Rscript
rm(list=ls())
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject)
  library(geepack); library(lme4)
  library(data.table); library(optparse)
  library(parallel)
})

# working dir = out, output = out/Nov04, data = ../data/prepared/
# test data  0
# Rscript 2_HPC_run_chunk_1104_parallel.R --chunk_id 5 --ncores 8 --prepared_dir ../data/prepared/ --out_dir results/
setwd("/ocean/projects/med220007p/hcai5/out")
opt <- OptionParser() |>
  add_option("--prepared_dir", type="character", default="../data/prepared") |>
  add_option("--chunk_id", type="integer", help="1..24") |>
  add_option("--out_dir", type="character", default="./Dec04") |>
  add_option("--ncores", type="integer", default=8L) |>
  parse_args()
stopifnot(!is.null(opt$chunk_id))
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)


norm6 <- readRDS(file.path(opt$prepared_dir, "datasets_norm6.rds"))
genes <- readRDS(file.path(opt$prepared_dir, sprintf("genelist_%02d.rds", opt$chunk_id)))
if (length(genes) == 0) {
  message("Empty chunk: ", opt$chunk_id, " (no genes). Exiting.")
  quit(save="no", status=0)
}
rna <- lapply(norm6, function(obj) obj$RNA@data)  # list of dgCMatrix
HIV_list <- lapply(norm6, function(obj) {
  as.vector(obj[["HIV"]]$HIV > 0)
})

set_names <- c("dat1a","dat2a","dat3a","dat1b","dat2b","dat3b")
rna <- rna[set_names]
HIV_list <- HIV_list[set_names]
chunk_tag <- sprintf("chunk_%02d", opt$chunk_id)


make_dat_mod <- function(gene) {
  ys <- vector("list", length(rna))
  xs <- vector("list", length(rna))
  for (i in seq_along(rna)) {
    y0 <- rna[[i]][gene, ]
    keep <- (y0 > 0)
    ys[[i]] <- y0[keep]
    xs[[i]] <- HIV_list[[i]][keep]
  }
  yy <- unlist(ys, use.names = FALSE)
  HIV <- unlist(xs, use.names = FALSE)
  id  <- factor(rep(seq_along(ys), lengths(ys)))
  data.frame(yy=yy, HIV=factor(HIV), id=id, check.names = FALSE)
}

n_total <- sum(sapply(rna, ncol))

run_one_gene <- function(g) {
  st <- Sys.time()
  dat.mod <- make_dat_mod(g)
  n_nz    <- nrow(dat.mod)
  valid <- (n_nz > 0 && length(unique(dat.mod$HIV)) > 1 && nlevels(dat.mod$id) > 1)
  if (!valid) {
    return(data.table(gene=g, 
                      alpha_estimate=NA_real_, alpha_std_err=NA_real_, 
                      alpha_wald=NA_real_, alpha_p_value=NA_real_,
                      beta_estimate=NA_real_, beta_std_err=NA_real_, 
                      beta_wald=NA_real_, beta_p_value=NA_real_,
                      lme_pval=NA_real_,
                      n_total=n_total, n_nz=n_nz, secs=0))
  }
  
  # 初始化（避免if分支未赋值）
  alpha_estimate <- alpha_std_err <- alpha_wald <- alpha_p_value <- NA_real_
  beta_estimate <- beta_std_err <- beta_wald <- beta_p_value <- NA_real_
  
  # GEE
  fit_gee <- try(geeglm(yy ~ HIV, id=id, data=dat.mod,
                        family=gaussian(), corstr="exchangeable"), silent=TRUE)
  if (!inherits(fit_gee, "try-error")) {
    summ1 <- summary(fit_gee)$geese$correlation
    summ2 <- summary(fit_gee)$coefficients
    if (nrow(summ2) >= 2) {
      alpha_estimate <- as.numeric(summ1[1])
      alpha_std_err <- as.numeric(summ1[2])
      alpha_wald <- as.numeric(summ1[3])
      alpha_p_value <- as.numeric(summ1[4])
      beta_estimate <- as.numeric(summ2[2,1])
      beta_std_err <- as.numeric(summ2[2,2])
      beta_wald <- as.numeric(summ2[2,3])
      beta_p_value <- as.numeric(summ2[2,4])
    }
  }
  
  # LME（随机截距）
  fit_lme <- try(lmer(yy ~ HIV + (1|id), data=dat.mod, REML=TRUE), silent=TRUE)
  if (inherits(fit_lme, "try-error")) {
    lme_pval <- NA_real_
  } else {
    lme_pval <- 2 * (1 - pnorm(abs(summary(fit_lme)$coefficients[2,3])))
  }
  
  secs <- as.numeric(difftime(Sys.time(), st, units="secs"))
  
  data.table(gene=g,
             alpha_estimate=alpha_estimate, alpha_std_err=alpha_std_err, 
             alpha_wald=alpha_wald, alpha_p_value=alpha_p_value,
             beta_estimate=beta_estimate, beta_std_err=beta_std_err, 
             beta_wald=beta_wald, beta_p_value=beta_p_value,
             lme_pval=lme_pval,
             n_total=n_total, n_nz=n_nz, secs=secs)
}

res_list <- mclapply(genes, run_one_gene, mc.cores = opt$ncores)
res_dt <- rbindlist(res_list)

saveRDS(res_dt, file.path(opt$out_dir, sprintf("%s.rds", chunk_tag)))
data.table::fwrite(res_dt, file.path(opt$out_dir, sprintf("%s.csv", chunk_tag)))
message("Done: ", chunk_tag, "  rows=", nrow(res_dt))