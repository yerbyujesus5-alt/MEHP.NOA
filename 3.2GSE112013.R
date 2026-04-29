# ========== 补做：GSE112013 质控可视化 ==========
library(Seurat)
library(ggplot2)
library(patchwork)

# 1. 加载你已有的数据
output_dir <- "E:\\MEHP\\new\\new\\3\\错误\\GSE112013_analysis"
seurat_obj <- readRDS(file.path(output_dir, "GSE112013_HumanTestis_SeuratObj.rds"))

# 2. 统一配色（和你之前的细胞类型配色一致）
cell_colors <- c(
  "Endothelial" = "#F8766D",
  "Germ" = "#A3A500",
  "Leydig" = "#00BA38",
  "Peritubular" = "#00B0F6",
  "Sertoli" = "#C77CFF"
)

# ========== 图1：质控指标小提琴图（按细胞类型分组） ==========
cat("📊 绘制质控小提琴图...\n")
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt")

p_qc_vln <- VlnPlot(
  seurat_obj, 
  features = qc_features, 
  ncol = 3, 
  pt.size = 0, # 隐藏散点，更简洁
  group.by = "cell_type",
  cols = cell_colors
) & 
  theme_classic() & 
  NoLegend() &
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# ========== 图2：nFeature vs nCount 相关性散点图 ==========
p_cor <- FeatureScatter(
  seurat_obj, 
  feature1 = "nCount_RNA", 
  feature2 = "nFeature_RNA", 
  group.by = "cell_type",
  cols = cell_colors,
  pt.size = 0.3
) +
  theme_classic() +
  ggtitle("nCount vs nFeature Correlation") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# ========== 图3：线粒体占比 vs 基因数散点图 ==========
p_mt <- FeatureScatter(
  seurat_obj, 
  feature1 = "nFeature_RNA", 
  feature2 = "percent.mt", 
  group.by = "cell_type",
  cols = cell_colors,
  pt.size = 0.3
) +
  theme_classic() +
  ggtitle("Mitochondrial Ratio vs Gene Number") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# ========== 拼图并保存 ==========
# 单独保存小提琴图
ggsave(file.path(output_dir, "FigS1_QC_Violin.pdf"), p_qc_vln, width = 18, height = 6, dpi = 600, useDingbats = FALSE)

# 拼相关性图
p_cor_combined <- p_cor + p_mt + plot_layout(ncol = 2)
ggsave(file.path(output_dir, "FigS2_QC_Correlation.pdf"), p_cor_combined, width = 16, height = 7, dpi = 600, useDingbats = FALSE)

# ========== 输出统计 ==========
cat("\n✅ 质控图补做完成！\n")
cat("📂 保存路径：", output_dir, "\n")
cat("- FigS1_QC_Violin.pdf (质控小提琴图)\n")
cat("- FigS2_QC_Correlation.pdf (相关性散点图)\n")
cat("\n📊 质控指标中位数：\n")
print(apply(seurat_obj@meta.data[, c("nFeature_RNA", "nCount_RNA", "percent.mt")], 2, median))