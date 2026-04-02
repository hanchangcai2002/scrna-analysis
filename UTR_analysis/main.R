rm(list=ls())
library(biomaRt)
library(dplyr)
library(stringr)
library(purrr)
setwd("/ocean/projects/med220007p/hcai5/out")
prefix.date=paste0(format(Sys.time(), "%b%d"),"/",format(Sys.time(), "%b%d"),"_")
dir.create(format(Sys.time(), "%b%d"))


genes_all <- read.csv("/ocean/projects/med220007p/hcai5/data/Jul25_CD4T_deg.csv")$markers
ensembl <- useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl")

motif1 <- "GTAAA[TC]AA"
motif2 <- "[CA][AC]AAA[CT]AA"

fetch_utr_and_scan <- function(genes_batch, ensembl) {
  # 1) 基因 -> 转录本
  tx_info <- getBM(
    attributes = c("hgnc_symbol", "ensembl_gene_id", "ensembl_transcript_id"),
    filters    = "hgnc_symbol",
    values     = genes_batch,
    mart       = ensembl
  ) %>% distinct()
  
  if (nrow(tx_info) == 0) return(tibble())
  
  # 2) 拿 5'UTR 序列
  utr_raw <- getSequence(
    id      = tx_info$ensembl_transcript_id,
    type    = "ensembl_transcript_id",
    seqType = "5utr",
    mart    = ensembl
  )
  
  if (nrow(utr_raw) == 0) return(tibble())
  
  # 统一列名
  seq_col <- setdiff(colnames(utr_raw), "ensembl_transcript_id")[1]
  colnames(utr_raw)[colnames(utr_raw) == seq_col] <- "utr_seq"
  
  # 清洗无效序列
  utr_clean <- utr_raw %>%
    mutate(
      utr_seq = na_if(utr_seq, "Sequence unavailable"),
      utr_seq = if_else(utr_seq == "", NA_character_, utr_seq)
    )
  
  # 3) 每个基因选最长 5'UTR
  utr_longest <- tx_info %>%
    left_join(utr_clean, by = "ensembl_transcript_id") %>%
    filter(!is.na(utr_seq)) %>%
    mutate(
      utr_seq    = toupper(utr_seq),
      utr_length = nchar(utr_seq)
    ) %>%
    group_by(hgnc_symbol) %>%
    slice_max(order_by = utr_length, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  if (nrow(utr_longest) == 0) return(tibble())
  utr_longest %>%
    mutate(
      motif1_match    = str_detect(utr_seq, motif1),
      motif2_match    = str_detect(utr_seq, motif2),
      has_foxo1_motif = motif1_match | motif2_match
    ) %>%
    select(hgnc_symbol, ensembl_transcript_id, utr_length,
           motif1_match, motif2_match, has_foxo1_motif)
}

chunk_size <- 200
chunks <- split(genes_all, ceiling(seq_along(genes_all) / chunk_size))

res_all <- vector("list", length(chunks))
for (i in seq_along(chunks)) {
  message(sprintf("Processing chunk %d/%d (%d genes)...",
                  i, length(chunks), length(chunks[[i]])))
  res_all[[i]] <- tryCatch(
    fetch_utr_and_scan(chunks[[i]], ensembl),
    error = function(e) {
      warning(sprintf("Chunk %d failed: %s", i, e$message))
      tibble()
    }
  )
}

res_all <- bind_rows(res_all)
write.csv(res_all, paste0(prefix.date,"5UTR_motif_CD4T.csv"), row.names = FALSE)
