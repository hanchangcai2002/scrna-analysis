rm(list=ls())
######
library(MAST)
library(Matrix)
library(Seurat)
library(dplyr)
library(ggplot2)
library(data.table)
setwd("/ocean/projects/med220007p/hcai5")
prefix.date=paste0(format(Sys.time(), "%b%d"),"/",format(Sys.time(), "%b%d"),"_")
dir.create(format(Sys.time(), "%b%d"))
obj=readRDS("./Jun05_Integrated_15clusters_w_scType_w_var3.RDS")
######
obj$comb_lab3=paste0('scT_',obj[["sctype_classification_3"]]$sctype_classification_3, " + Azi_", obj[["predicted.celltype.l2_3"]]$predicted.celltype.l2_3)
# comb_lab_vec=c("scT_B + Azi_B", "scT_CD4 T + Azi_CD4 T", "scT_CD8 T + Azi_CD8 T", "scT_DC + Azi_DC", "scT_Mono + Azi_Mono",  "scT_NK + Azi_NK")
# comb_lab_vec=c("scT_NK + Azi_NK")
obj$age_bin <- ifelse(obj$age == "old", 1, 0) #old=1
obj$disease_bin <- ifelse(obj$disease == "positive", 1, 0) #pos=1
######
analysis_list <- c("all")
for (jj in analysis_list){
  cat("\n=== Processing:", jj, "===\n")
  tryCatch({
    if (jj == "all") {
      obj_subset <- obj
      safe_celltype <- "all"
    } else {
      obj_subset <- subset(obj, comb_lab3 == jj)
      safe_celltype <- sub(".*Azi_", "", jj)
    }
    expr_mat <- GetAssayData(obj_subset, layer = "data")
    
    sca <- FromMatrix(
      exprsArray = as.matrix(expr_mat),
      cData = obj_subset@meta.data,
      fData = data.frame(primerid = rownames(expr_mat), 
                         symbolid = rownames(expr_mat),
                         row.names = rownames(expr_mat))
    )
    cdr <- colSums(assay(sca) > 0)
    colData(sca)$cngeneson <- scale(cdr)
    ###### UPDATE: filter
    counts_mat <- GetAssayData(obj_subset, slot = "counts")
    grp <- as.character(obj_subset$groups)
    stopifnot(!is.null(grp))
    # thresh
    min.cells.feature <- 10
    min.cells.group <- 10
    
    keep_total <- rowSums(counts_mat > 0) >= min.cells.feature
    grp_list <- split(seq_len(ncol(counts_mat)), grp)
    keep_groupwise <- sapply(grp_list, function(idx) rowSums(counts_mat[, idx, drop = FALSE] > 0) >= min.cells.group)
    keep_final <- keep_total & apply(keep_groupwise, 1, all)
    sca <- sca[rownames(sca) %in% rownames(counts_mat)[keep_final], ]
    ########
    fit <- zlm(~ age_bin + disease_bin + age_bin:disease_bin + cngeneson, sca)
    sum_int <- summary(fit, doLRT='age_bin:disease_bin')
    res_int <- sum_int$datatable
    p_C_DID <- res_int[contrast == 'age_bin:disease_bin' & component == 'C',
                       .(primerid, p_C_DID = `Pr(>Chisq)`)]
    p_D_DID <- res_int[contrast == 'age_bin:disease_bin' & component == 'D',
                       .(primerid, p_D_DID = `Pr(>Chisq)`)]
    p_H_DID <- res_int[contrast == 'age_bin:disease_bin' & component == 'H',
                       .(primerid, p_H_DID = `Pr(>Chisq)`)]
    
    
    logfc <- res_int[component=="logFC", .(primerid, contrast, coef)]
    age_coef   <- logfc[contrast=="age_bin",             .(primerid, age_coef = coef)]    # β1
    int_coef   <- logfc[contrast=="age_bin:disease_bin", .(primerid, DID_coef = coef)]    # β3
    
    
    sum_neg <- summary(fit, doLRT = 'age_bin')
    res_neg <- sum_neg$datatable
    p_C_neg <- res_neg[contrast == 'age_bin' & component == 'C', .(primerid, p_C_neg = `Pr(>Chisq)`)]
    p_D_neg <- res_neg[contrast == 'age_bin' & component == 'D', .(primerid, p_D_neg = `Pr(>Chisq)`)]
    p_H_neg <- res_neg[contrast == 'age_bin' & component == 'H', .(primerid, p_H_neg = `Pr(>Chisq)`)]
    
    custom_lrt <- lrTest(fit, Hypothesis('age_bin + age_bin:disease_bin'))
    p_C_pos <- custom_lrt[,,3][,"cont"]
    p_C_pos <- data.frame(
      primerid = names(p_C_pos),
      p_C_pos = p_C_pos,
      stringsAsFactors = FALSE
    )
    p_D_pos <- custom_lrt[,,3][,"disc"]
    p_D_pos <- data.frame(
      primerid = names(p_D_pos),
      p_D_pos = p_D_pos,
      stringsAsFactors = FALSE
    )
    p_H_pos <- custom_lrt[,,3][,"hurdle"]
    p_H_pos <- data.frame(
      primerid = names(p_H_pos),
      p_H_pos = p_H_pos,
      stringsAsFactors = FALSE
    )
    
    p_all <- Reduce(function(x, y) merge(x, y, by = "primerid"), 
                    list(p_C_DID, p_D_DID, p_H_DID, 
                         p_C_pos, p_D_pos, p_H_pos,
                         p_C_neg, p_D_neg, p_H_neg))
    p_all$fdr_C_DID <- p.adjust(p_all$p_C_DID, method = "fdr")
    p_all$fdr_D_DID <- p.adjust(p_all$p_D_DID, method = "fdr")
    p_all$fdr_H_DID <- p.adjust(p_all$p_H_DID, method = "fdr")
    p_all$fdr_C_pos <- p.adjust(p_all$p_C_pos, method = "fdr")
    p_all$fdr_D_pos <- p.adjust(p_all$p_D_pos, method = "fdr")
    p_all$fdr_H_pos <- p.adjust(p_all$p_H_pos, method = "fdr")
    p_all$fdr_C_neg <- p.adjust(p_all$p_C_neg, method = "fdr")
    p_all$fdr_D_neg <- p.adjust(p_all$p_D_neg, method = "fdr")
    p_all$fdr_H_neg <- p.adjust(p_all$p_H_neg, method = "fdr")
    
    
    coef_tab <- merge(age_coef, int_coef, by="primerid")
    coef_tab[, `:=`(
      neg_diff = age_coef,                # β1
      pos_diff = age_coef + DID_coef      # β1 + β3
    )][, age_coef := NULL]
    
    
    final <- merge(p_all, coef_tab, by="primerid")
    final$subtype <- safe_celltype
    setcolorder(final, c(
      "subtype",
      "primerid","DID_coef",
      "p_C_DID","p_D_DID","p_H_DID","fdr_C_DID","fdr_D_DID","fdr_H_DID",
      "pos_diff","p_C_pos","p_D_pos","p_H_pos",
      "fdr_C_pos","fdr_D_pos","fdr_H_pos",
      "neg_diff","p_C_neg","p_D_neg","p_H_neg",
      "fdr_C_neg","fdr_D_neg","fdr_H_neg"
    ))
    final[order(final$fdr_H_DID), ]
    filename <- paste0(prefix.date, safe_celltype, "_MAST_DID_summary.csv")
    fwrite(final, file = filename)
    
    cat("Successfully processed", safe_celltype, "\n")
    
  }, error = function(e) {
    cat("Error processing", safe_celltype, ":", e$message, "\n")
    cat("Skipping to next cell type...\n")
  })
}