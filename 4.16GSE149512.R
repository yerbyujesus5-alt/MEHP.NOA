
#===============================================================================
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

# ====================== 关键修复：重新读取你的数据 ======================
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞\\不放款")  # 你的工作路径
pbmc <- readRDS("GSE149512_12.rds") # 必须先运行这行！
# ======================================================================

# 设置你要画的 4 个基因
hub_genes <- c("THBS1", "DCN", "COL3A1", "FBN1")

#===============================================================================
# 1. 单个基因分别出图（高清 PDF）
#===============================================================================
for (gene in hub_genes) {
  
  p <- FeaturePlot(
    object = pbmc,
    features = gene,
    label = TRUE,           # 显示细胞类型标签
    repel = TRUE,           # 标签不重叠
    pt.size = 1,            # 点大小
    label.size = 4,         # 标签大小
    cols = c("lightgrey", "#DC143C")  # 灰→红配色
  ) +
    ggtitle(paste0("Spatial expression of ", gene, " across cell types")) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "right"
    )
  
  # 保存高清 PDF
  ggsave(
    filename = paste0("FeaturePlot_", gene, ".pdf"),
    plot = p,
    width = 10,
    height = 8,
    dpi = 300
  )
  
  cat("✅ 已保存：FeaturePlot_", gene, ".pdf\n")
}

#===============================================================================
# 2. 4 个基因合并成一张图（方便展示对比）
#===============================================================================
p_combined <- FeaturePlot(
  object = pbmc,
  features = hub_genes,
  label = TRUE,
  repel = TRUE,
  pt.size = 0.8,
  label.size = 3.5,
  cols = c("lightgrey", "#E63946")
) &
  theme_bw() &
  theme(plot.title = element_text(hjust = 0.5))

# 保存合并图
ggsave(
  "FeaturePlot_4个中心基因_合并图.pdf",
  p_combined,
  width = 20,
  height = 16,
  dpi = 300
)

cat("\n🎉 所有 FeaturePlot 生成完成！保存在当前文件夹\n")