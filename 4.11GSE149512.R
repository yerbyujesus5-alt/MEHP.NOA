
#===============================================================================
library(Seurat)
library(dplyr)
library(ggplot2)
library(readr)
gc(full=TRUE)

# ===================== 统一工作目录 =====================
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")

# ===================== 1. 读取数据 =====================
# 读取你的最终单细胞完整版数据
pbmc <- readRDS("GSE149512_11R.rds")
DefaultAssay(pbmc) <- "RNA"
Idents(pbmc) <- "cell_type"
pbmc <- JoinLayers(pbmc)

# 读取171个毒理基因（当前文件夹内）
toxico_genes <- read_lines("RENSHU171.txt")
cat("✅ 成功载入 171 个毒理基因\n")

# 确认分组
table(pbmc$FinalGroup)

# ===================== 2. 计算全局差异基因 =====================
deg_total <- FindMarkers(
  object = pbmc,
  ident.1 = "NOA",       
  ident.2 = "Normal",    
  group.by = "FinalGroup",
  min.pct = 0.1,
  logfc.threshold = 0.5,
  only.pos = FALSE      
)

# 整理表格
deg_total$gene <- rownames(deg_total)
deg_total$direction <- ifelse(deg_total$avg_log2FC > 0, "NOA上调", "NOA下调")

# ===================== 3. 核心筛选：仅保留171个毒理基因 + 显著差异 =====================
sig_deg <- deg_total %>% filter(p_val_adj < 0.05)
final_toxico_deg <- sig_deg %>% filter(gene %in% toxico_genes)

# ===================== 4. 保存核心结果 =====================
write.csv(final_toxico_deg, 
          "171毒理基因_正常vs不育_显著差异基因.csv", 
          row.names = FALSE)

# ===================== 5. 分细胞类型精准分析（文章专用） =====================
cell_types <- unique(pbmc$cell_type)
toxico_deg_by_cell <- list()

for(ct in cell_types){
  sub <- subset(pbmc, cell_type == ct)
  deg <- FindMarkers(sub, 
                     ident.1 = "NOA", ident.2 = "Normal", 
                     group.by = "FinalGroup",
                     p_val_adj = 0.05)
  deg$gene <- rownames(deg)
  deg$cell_type <- ct
  toxico_deg_by_cell[[ct]] <- deg %>% filter(gene %in% toxico_genes & p_val_adj < 0.05)
}

# 合并保存
all_toxico_deg <- do.call(rbind, toxico_deg_by_cell)
write.csv(all_toxico_deg,
          "171毒理基因_分细胞类型_显著差异基因.csv",
          row.names = FALSE)

# ===================== 6. 绘制热图 =====================
if(nrow(final_toxico_deg) > 0){
  pdf("171毒理基因_差异表达热图.pdf", width=12, height=8)
  DoHeatmap(pbmc, 
            features = final_toxico_deg$gene,
            group.by = "FinalGroup",
            label = FALSE) +
    theme_bw() +
    ggtitle("171毒理基因 | Normal vs NOA") +
    scale_fill_gradientn(colors = c("#3C5488", "white", "#E64B35"))
  dev.off()
}

#===============================================================================
# 结果输出
#===============================================================================
cat("\n🎉 分析全部完成！\n")
cat("📊 显著差异基因数量：", nrow(final_toxico_deg), "\n")
cat("📁 所有文件均保存在：E:\\MEHP\\new\\new\\BINGLI\\手动单细胞\n")
cat("  1. 总差异表：171毒理基因_正常vs不育_显著差异基因.csv\n") 
cat("  2. 分细胞表：171毒理基因_分细胞类型_显著差异基因.csv\n")
cat("  3. 可视化图：171毒理基因_差异表达热图.pdf\n")
 