rm(list = ls())
packages <- c("Seurat", "ggplot2", "patchwork","clusterProfiler", "org.Hs.eg.db", "effectsize")
to_install <- setdiff(packages, rownames(installed.packages()))
print(paste0("Installing packages: ", paste(to_install, collapse = ", ")))
if (length(to_install)) BiocManager::install(to_install)
library(Seurat)
# library(SeuratWrappers)
# library(Azimuth)
library(ggplot2)
library(patchwork)
library(clusterProfiler)
library(org.Hs.eg.db)
library(effectsize)

# setwd("/Users/xinlianzhang/Dropbox/1-HIV-SingleCell/HWSPH_CFAR/out/Rout")
setwd("/jet/home/hcai5")
prefix.date=paste0(format(Sys.time(), "%b%d"),"/",format(Sys.time(), "%b%d"),"_")
dir.create(format(Sys.time(), "%b%d"))

sink(paste0(prefix.date,"scRNA_diff_expr_package_info.txt"))
sessionInfo()
sink()

###### skip begin ######
aa=gson_KEGG("hsa", KEGG_Type = "KEGG", keyType = "kegg")
bb=aa@gsid2name
cc=aa@gsid2gene
dd=bitr(cc$gene, fromType = "ENTREZID", toType = "SYMBOL", OrgDb = org.Hs.eg.db)
any(dd$ENTREZID!=cc$gene)
colnames(cc)[2]="ENTREZID"
setdiff(cc$gene,dd$ENTREZID)[1:5]
ee=merge(cc,dd,by="ENTREZID",all.x=TRUE)
head(ee[is.na(ee$SYMBOL),])
ee.sort=ee[order(ee$gsid),]
ff=merge(ee.sort,bb,by="gsid")
write.csv(ff,paste0(prefix.date,"kegg_all.csv"))
########################
# xx=kegg_age_all$geneID[1]
func1=function(xx){
  xx.1=unlist(strsplit(xx, "[/]"))
  xx.2=bitr(xx.1, fromType = "ENTREZID", toType = "SYMBOL", OrgDb = org.Hs.eg.db)$SYMBOL
  xx.3=paste0(xx.2,collapse="/")
  return(xx.3)
}
func2=function(yy){
  zz=vector(length=length(yy))
  for (jj in 1:length(yy)){
    zz[jj]=suppressMessages(func1(yy[jj]))
  }
  return(zz)
}
#(zz=func2(yy[1:5]))

func3=function(gg){
  return((sum(gg)+1)/(length(gg))) #/((sum(gdata2[cluster2==FALSE])+1)/(sum(cluster2==FALSE)))
}

obj=readRDS("/ocean/projects/med220007p/hcai5/Jun05_Integrated_15clusters_w_scType_w_var3.RDS")

DefaultAssay(obj)
obj$comb_lab2=paste0('scT_',obj[["sctype_classification_2"]]$sctype_classification_2, " + Azi_", obj[["predicted.celltype.l2_2"]]$predicted.celltype.l2_2)
tt2=table(obj$comb_lab2)
# tt2[order(tt2,decreasing=TRUE)[1:10]]

obj$comb_lab3=paste0('scT_',obj[["sctype_classification_3"]]$sctype_classification_3, " + Azi_", obj[["predicted.celltype.l2_3"]]$predicted.celltype.l2_3)


comb_lab_vec = c(
  "scT_B + Azi_B",
  "scT_CD4 T + Azi_CD4 T",
  "scT_CD8 T + Azi_CD8 T",
  "scT_DC + Azi_DC",
  "scT_Mono + Azi_Mono",
  "scT_NK + Azi_NK"
)

markers_age_cluster_all = kegg_age_all= data.frame()
for (jj in comb_lab_vec){
  print("++++++++++++++++++++++++++++++++++++++++++++++++   ")
  print("++++++++++++++++++++++++++++++++++++++++++++++++   ")
  print(paste0("++++++++++++++++ ", jj, " ++++++++++++++++"))
  obj.sub=subset(obj,comb_lab3==as.character(jj)); dim(obj.sub)
  pathw_pos <- NULL
  pathw_pos_down <- NULL
  pathw_neg <- NULL
  pathw_neg_down <- NULL
  
  # 内存优化：只计算需要的数据
  tmp=obj.sub@assays$RNA@layers$data    
  cts=obj.sub@assays$RNA$counts ## this is the raw counts data
  cts2=sweep(cts,2,colSums(cts),"/")*10000
  
  # 强制垃圾回收
  gc()
  
  set.seed(1234)
  markers_pos <- FindMarkers(obj.sub, ident.1 = "old_positive", ident.2 = "young_positive",group.by="groups", min.cells.feature = 10, min.cells.group=10)
  ident.1=colnames(obj.sub)[obj.sub$groups=="old_positive"]; ident.2=colnames(obj.sub)[obj.sub$groups=="young_positive"]; 
  markers_pos2 <- FindMarkers(obj.sub, ident.1 = ident.1, ident.2 = ident.2, min.cells.feature = 10, min.cells.group=10)
  # print(any(markers_pos!=markers_pos2)) ## FALSE
  
  
  markers_pos$markers=rownames(markers_pos)
  markers_pos$disease_group="positive"
  markers_pos$subset=jj
  markers_pos$num_old_cells=length(ident.1)
  markers_pos$num_young_cells=length(ident.2)
  #print(paste0("identified_markers: ",nrow(markers_pos)))
  #write.csv(markers_pos,paste0(prefix.date, "markers_pos_",as.character(jj),".csv" ))
  glist_pos=c(rownames(markers_pos))
  esize_pos=avg_cp10k_old_pos=avg_cp10k_old_neg=avg_cp10k_young_pos=avg_cp10k_young_neg=rep(999,length=length(glist_pos))

  markers_pos$esize=esize_pos
  markers_pos$avg_cp10k_old_pos=avg_cp10k_old_pos
  markers_pos$avg_cp10k_old_neg=avg_cp10k_old_neg
  markers_pos$avg_cp10k_young_pos=avg_cp10k_young_pos
  markers_pos$avg_cp10k_young_neg=avg_cp10k_young_neg
  
  markers_age_cluster_all=rbind(markers_age_cluster_all,markers_pos)
  
  interest_genes_pos_up=rownames(markers_pos)[markers_pos$p_val_adj<0.05 & markers_pos$avg_log2FC>0]; 
  interest_genes_pos_up_entrez <- bitr(unique(interest_genes_pos_up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  
  interest_genes_pos_down=rownames(markers_pos)[markers_pos$p_val_adj<0.05 & markers_pos$avg_log2FC<0]; 
  interest_genes_pos_down_entrez <- bitr(unique(interest_genes_pos_down), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  
  
  print(paste0("# of age related up sig genes in HIV+ and positive in older group: ", length(interest_genes_pos_up)))
  print(paste0("# of age related down sig genes in HIV+ and positive in older group: ", length(interest_genes_pos_down)))
  
  
  if (length(interest_genes_pos_up_entrez)>0){
    pathw_pos1=NULL
    pathw_pos1 = enrichKEGG(interest_genes_pos_up_entrez, organism = "hsa",pvalueCutoff = 0.05, pAdjustMethod = "BH")
    if (!is.null(pathw_pos1) && nrow(pathw_pos1) > 0) {
      pathw_pos <- as.data.frame(pathw_pos1)
      pathw_pos$disease_group="pos"
      pathw_pos$subset=jj
      pathw_pos$direction="up_in_old"
      pathw_pos$num_sig_genes=length(interest_genes_pos_up_entrez)
      pathw_pos$num_old_cells=length(ident.1)
      pathw_pos$num_young_cells=length(ident.2)
      pathw_pos$geneSYMBOL=func2(pathw_pos$geneID)
      kegg_age_all=rbind(kegg_age_all,pathw_pos)
    }
  }
  print(paste0("# of up-regulated age related sig pathways in HIV+: ",nrow(pathw_pos)))
  
  if (length(interest_genes_pos_down_entrez)>0){
    pathw_pos2=NULL
    pathw_pos2 = enrichKEGG(interest_genes_pos_down_entrez, organism = "hsa",pvalueCutoff = 0.05, pAdjustMethod = "BH")
    if (!is.null(pathw_pos2) && nrow(pathw_pos2) > 0) {
      pathw_pos_down <- as.data.frame(pathw_pos2)
      pathw_pos_down$disease_group="pos"
      pathw_pos_down$subset=jj
      pathw_pos_down$direction="down_in_old"
      pathw_pos_down$num_sig_genes=length(interest_genes_pos_down_entrez)
      pathw_pos_down$num_old_cells=length(ident.1)
      pathw_pos_down$num_young_cells=length(ident.2)
      pathw_pos_down$geneSYMBOL=func2(pathw_pos_down$geneID)
      kegg_age_all=rbind(kegg_age_all,pathw_pos_down)
    }
  }
  print(paste0("# of down-regulated age related sig pathways in HIV+: ",nrow(pathw_pos_down)))
  
  
  #############################################
  markers_neg <- FindMarkers(obj.sub, ident.1 = "old_negative", ident.2 = "young_negative",group.by="groups",  min.cells.feature = 10, min.cells.group=10)
  ident.3=colnames(obj.sub)[obj.sub$groups=="old_negative"]; ident.4=colnames(obj.sub)[obj.sub$groups=="young_negative"];   
  markers_neg2 <- FindMarkers(obj.sub, ident.1 = ident.3, ident.2 = ident.4, min.cells.feature = 10, min.cells.group=10)
  # print(any(markers_neg!=markers_neg2)) ## FALSE
  
  markers_neg$markers=rownames(markers_neg)
  markers_neg$disease_group="negative"
  markers_neg$subset=jj
  markers_neg$num_old_cells=length(ident.3)
  markers_neg$num_young_cells=length(ident.4)
  
  glist_neg=c(rownames(markers_neg))
  esize_neg=avg_cp10k_old_pos_2=avg_cp10k_old_neg_2=avg_cp10k_young_pos_2=avg_cp10k_young_neg_2=rep(999,length=length(glist_neg))
  
  for (ggi in 1:length(glist_neg)){
    gg=glist_neg[ggi]
    gene=tmp[which(rownames(obj.sub)==gg),]
    gene_old=gene[which(colnames(obj.sub)%in%ident.3)]; gene_young=gene[which(colnames(obj.sub)%in%ident.4)]
    if(abs(wilcox.test(gene_old,gene_young)$p.value-markers_neg[markers_neg$markers==gg, "p_val"])>1e-8 ){
      print("something wrong")
      print(ggi)
      break }
    
    esize_neg[ggi]=rank_biserial(gene_old,gene_young)$r_rank_biserial
    
    gdata2=cts2[gg,]
    out2=aggregate(gdata2, by=list(Category=obj.sub[["groups"]]$groups), FUN=func3)
    avg_cp10k_old_pos_2[ggi]=out2$x[out2$Category=="old_positive"]
    avg_cp10k_old_neg_2[ggi]=out2$x[out2$Category=="old_negative"]
    avg_cp10k_young_pos_2[ggi]=out2$x[out2$Category=="young_positive"]
    avg_cp10k_young_neg_2[ggi]=out2$x[out2$Category=="young_negative"]
  }
  markers_neg$esize=esize_neg
  markers_neg$avg_cp10k_old_pos=avg_cp10k_old_pos_2
  markers_neg$avg_cp10k_old_neg=avg_cp10k_old_neg_2
  markers_neg$avg_cp10k_young_pos=avg_cp10k_young_pos_2
  markers_neg$avg_cp10k_young_neg=avg_cp10k_young_neg_2
  
  markers_age_cluster_all=rbind(markers_age_cluster_all,markers_neg)
  
  interest_genes_neg_up=rownames(markers_neg)[markers_neg$p_val_adj<0.05 & markers_neg$avg_log2FC>0]; 
  interest_genes_neg_up_entrez <- bitr(unique(interest_genes_neg_up), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  
  interest_genes_neg_down=rownames(markers_neg)[markers_neg$p_val_adj<0.05 & markers_neg$avg_log2FC<0]; 
  interest_genes_neg_down_entrez <- bitr(unique(interest_genes_neg_down), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  
  print(paste0("# of age related up sig genes in HIV-: ", length(interest_genes_neg_up)))
  print(paste0("# of age related down sig genes in HIV-: ", length(interest_genes_neg_down)))
  
  if (length(interest_genes_neg_up_entrez)>0){
    set.seed(1234)
    pathw_neg1=NULL
    pathw_neg1 = enrichKEGG(interest_genes_neg_up_entrez, organism = "hsa",pvalueCutoff = 0.05, pAdjustMethod = "BH")
    if (!is.null(pathw_neg1) && nrow(pathw_neg1) > 0) {
      pathw_neg=as.data.frame(pathw_neg1)
      pathw_neg$disease_group="neg"
      pathw_neg$subset=jj
      pathw_neg$direction="up_in_old"            
      pathw_neg$num_sig_genes=length(interest_genes_neg_up_entrez)
      pathw_neg$num_old_cells=length(ident.3)
      pathw_neg$num_young_cells=length(ident.4)
      pathw_neg$geneSYMBOL=func2(pathw_neg$geneID)
      
      kegg_age_all=rbind(kegg_age_all,pathw_neg)
    }
  }
  print(paste0("# of up-regulated age related sig pathways in HIV-: ",nrow(pathw_neg)))
  #dotplot(pathw_neg1)
  
  if (length(interest_genes_neg_down_entrez)>0){
    set.seed(1234)
    pathw_neg2=NULL
    pathw_neg2 = enrichKEGG(interest_genes_neg_down_entrez, organism = "hsa",pvalueCutoff = 0.05, pAdjustMethod = "BH")
    if (!is.null(pathw_neg2) && nrow(pathw_neg2) > 0) {
      pathw_neg_down=as.data.frame(pathw_neg2)
      pathw_neg_down$disease_group="neg"
      pathw_neg_down$subset=jj
      pathw_neg_down$direction="down_in_old"            
      pathw_neg_down$num_sig_genes=length(interest_genes_neg_down_entrez)
      pathw_neg_down$num_old_cells=length(ident.3)
      pathw_neg_down$num_young_cells=length(ident.4)
      pathw_neg_down$geneSYMBOL=func2(pathw_neg_down$geneID)            
      kegg_age_all=rbind(kegg_age_all,pathw_neg_down)
    }
  }
  
  print(paste0("# of down-regulated age related sig pathways in HIV-: ",nrow(pathw_neg_down)))
  
  # 内存清理：删除大对象
  rm(obj.sub, tmp, cts, cts2)
  rm(markers_pos, markers_neg)
  if(exists("pathw_pos")) rm(pathw_pos)
  if(exists("pathw_pos_down")) rm(pathw_pos_down)
  if(exists("pathw_neg")) rm(pathw_neg)
  if(exists("pathw_neg_down")) rm(pathw_neg_down)
  
  gc()
}
write.csv(markers_age_cluster_all, paste0(prefix.date,"age_markers_by_hiv_celltype_level1.csv"))
write.csv(kegg_age_all, paste0(prefix.date,"age_kegg_by_hiv_celltype_level1.csv"))