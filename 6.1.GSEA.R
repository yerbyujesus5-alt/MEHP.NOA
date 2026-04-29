library(Seurat)
library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(tibble)

#===============================================================================
# 1. 路径设置与数据读取
#===============================================================================
input_path <- "E:/MEHP/new/new/BINGLI/手动单细胞/不放款"
output_path <- "E:/MEHP/new/new/GSEA"

dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
setwd(input_path)

all_toxico_deg <- read.csv("171毒理基因_分细胞类型_显著差异基因.csv")

cat("✅ 数据读取成功！\n")
cat("列名：", colnames(all_toxico_deg), "\n")
cat("细胞类型：", unique(all_toxico_deg$cell_type), "\n")
cat("总基因数：", nrow(all_toxico_deg), "\n\n")

#===============================================================================
# 2. 辅助函数：ID转换
#===============================================================================
symbol_to_entrez <- function(gene_list) {
  tryCatch({
    map_df <- bitr(gene_list, fromType = "SYMBOL", 
                   toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    return(map_df)
  }, error = function(e) {
    message("ID转换失败：", e$message)
    return(NULL)
  })
}

#===============================================================================
# 3. 循环分析
#===============================================================================
cell_types <- unique(all_toxico_deg$cell_type)

for (ct in cell_types) {
  cat("-------------------------------------------------------------------------\n")
  cat("正在处理细胞类型：", ct, "\n")
  
  cell_deg <- all_toxico_deg %>% filter(cell_type == ct)
  if(nrow(cell_deg) == 0) { cat(ct, "无差异基因，跳过。\n"); next }
  cat("找到", nrow(cell_deg), "个差异基因\n")
  
  gene_list <- cell_deg$avg_log2FC
  names(gene_list) <- cell_deg$gene
  gene_list <- gene_list[!duplicated(names(gene_list))]
  gene_list <- gene_list[!is.na(names(gene_list))]
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  if(length(gene_list) == 0) { cat("无有效基因，跳过\n"); next }
  
  # ID转换
  id_map <- symbol_to_entrez(names(gene_list))
  if(is.null(id_map) || nrow(id_map) == 0) { cat("ID转换失败\n"); next }
  
  gene_list_entrez <- gene_list[id_map$SYMBOL]
  names(gene_list_entrez) <- id_map$ENTREZID
  gene_list_entrez <- gene_list_entrez[!is.na(names(gene_list_entrez))]
  gene_list_entrez <- sort(gene_list_entrez, decreasing = TRUE)
  
  cat("成功转换", length(gene_list_entrez), "个基因ID\n")
  
  #===========================================================================
  # GSEA 分析
  #===========================================================================
  gsea_kegg <- NULL
  gsea_bp <- NULL
  
  tryCatch({
    gsea_kegg <- GSEA(
      geneList = gene_list_entrez,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      exponent = 1,
      minGSSize = 3,
      maxGSSize = 500,
      pvalueCutoff = 1,
      verbose = FALSE,
      seed = TRUE,
      by = "fgsea",
      pAdjustMethod = "BH"
    )
  }, error = function(e) { cat("KEGG GSEA 失败\n") })
  
  tryCatch({
    gsea_bp <- gseGO(
      geneList = gene_list_entrez,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      exponent = 1,
      minGSSize = 3,
      maxGSSize = 500,
      pvalueCutoff = 1,
      verbose = FALSE,
      seed = TRUE,
      pAdjustMethod = "BH"
    )
  }, error = function(e) { cat("GO GSEA 失败\n") })
  
  #===========================================================================
  # 保存结果
  #===========================================================================
  cell_out_dir <- file.path(output_path, ct)
  dir.create(cell_out_dir, recursive = TRUE, showWarnings = FALSE)
  
  if(!is.null(gsea_kegg) && nrow(gsea_kegg@result) > 0) {
    write.csv(gsea_kegg@result %>% arrange(p.adjust),
              file.path(cell_out_dir, paste0("GSEA_KEGG_", ct, ".csv")), row.names = F)
  }
  if(!is.null(gsea_bp) && nrow(gsea_bp@result) > 0) {
    write.csv(gsea_bp@result %>% arrange(p.adjust),
              file.path(cell_out_dir, paste0("GSEA_GO_BP_", ct, ".csv")), row.names = F)
  }
  
  #===========================================================================
  # 画图函数：只有显著才画（p.adjust < 0.05），并标注NES
  #===========================================================================
  plot_gsea_top_cp <- function(gsea_obj, title, filename) {
    if(is.null(gsea_obj)) return(NULL)
    res_df <- gsea_obj@result %>% filter(p.adjust < 0.05)
    if(nrow(res_df) == 0) {
      cat("📛 无显著富集通路，不画图：", filename, "\n")
      return(NULL)
    }
    res_df <- res_df %>% arrange(p.adjust) %>% head(10)
    res_df$Description <- factor(res_df$Description, levels = rev(res_df$Description))
    
    p <- ggplot(res_df, aes(Description, NES, fill = NES > 0)) +
      geom_col(color = "black", linewidth = 0.3) +
      geom_text(aes(label = round(NES, 2)), hjust = ifelse(res_df$NES > 0, 1.2, -0.2), size = 3.5) +
      coord_flip() +
      scale_fill_manual(values = c("TRUE" = "#E64B35", "FALSE" = "#3C5488"), guide = "none") +
      labs(x = NULL, y = "Normalized Enrichment Score (NES)", title = title) +
      theme_bw() +
      theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
            axis.text.y = element_text(size = 10))
    
    ggsave(filename, p, width = 10, height = 7, dpi = 300)
    return(p)
  }
  
  # 画图
  if(!is.null(gsea_kegg)) {
    plot_gsea_top_cp(gsea_kegg, paste0(ct, " - Top 10 KEGG Pathways"),
                     file.path(cell_out_dir, paste0("Plot_KEGG_Top10_", ct, ".pdf")))
  }
  if(!is.null(gsea_bp)) {
    plot_gsea_top_cp(gsea_bp, paste0(ct, " - Top 10 GO Biological Processes"),
                     file.path(cell_out_dir, paste0("Plot_GO_BP_Top10_", ct, ".pdf")))
  }
  
  cat("✅ 完成", ct, "\n")
}

cat("\n🎉 全部分析完成！\n")