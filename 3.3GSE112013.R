# ========== 修复版：核心毒理基因 5种细胞热图（Seurat5兼容） ==========
library(ggplot2)
library(dplyr)
library(pheatmap)
library(viridis)
library(Seurat)

# 1. 加载数据（完全沿用你的文件）
output_dir <- "E:\\MEHP\\new\\new\\3\\错误\\GSE112013_analysis"
seurat_obj <- readRDS(file.path(output_dir, "GSE112013_HumanTestis_SeuratObj.rds"))
core_genes <- readLines(file.path(output_dir, "Matched_Core_Toxic_Genes.txt"))

# 2. 修复：Seurat5 正确计算细胞平均表达量
exp_data <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")
meta <- seurat_obj@meta.data

cell_types <- unique(meta$cell_type)
avg_exp <- matrix(
  nrow = length(core_genes), 
  ncol = length(cell_types),
  dimnames = list(core_genes, cell_types)
)

for (ct in cell_types) {
  cells <- rownames(meta)[meta$cell_type == ct]
  avg_exp[, ct] <- rowMeans(exp_data[core_genes, cells, drop = FALSE])
}

# 3. 精简基因：只取 Top50（解决156个基因太拥挤）
top_genes <- rownames(avg_exp)[order(avg_exp[, "Peritubular"], decreasing = T)][1:50]
avg_exp <- avg_exp[top_genes, ]

# 4. Z-score标准化
avg_scaled <- t(scale(t(avg_exp)))

# 5. 绘制热图（高清、期刊标准）
cat("🔥 正在绘制热图...\n")
pheatmap(
  avg_scaled,
  scale = "none",
  border_color = "gray80",
  show_rownames = T,
  show_colnames = T,
  color = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
  cluster_rows = T,
  cluster_cols = F,
  fontsize_col = 12,
  fontsize_row = 8,
  fontface_row = "italic",
  treeheight_row = 15,
  main = "Top50 Core Toxic Genes in Human Testis Cells",
  filename = file.path(output_dir, "Heatmap_Top50_CoreGenes_FIXED.png"),
  width = 9, height = 10, dpi = 300
)

# 6. 保存表达数据
write.csv(avg_exp, file.path(output_dir, "Heatmap_Top50_Expression_FIXED.csv"), row.names = T)

cat("\n✅ 修复完成！热图已保存至：", output_dir, "\n")