#===============================================================================
# 🔥 细胞分群聚类图 + 细胞类型注释图（最终无错版）
#===============================================================================
library(Seurat)
library(ggplot2)
library(patchwork)
gc(full=TRUE)

# 1. 工作路径
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")

# 2. 读取数据
pbmc <- readRDS("GSE149512_12.rds")

#===============================================================================
# 3. 绘图
#===============================================================================
# 细胞聚类分群图
p1 <- DimPlot(pbmc, label = TRUE, repel = TRUE, group.by = "seurat_clusters") +
  theme_bw() + NoAxes() + ggtitle("Cell Clustering")

# 细胞类型注释图
p2 <- DimPlot(pbmc, label = TRUE, repel = TRUE, group.by = "cell_type") +
  theme_bw() + NoAxes() + ggtitle("Cell Type Annotation")

# 分组(Normal/NOA)分群图
p3 <- DimPlot(pbmc, group.by = "FinalGroup") +
  theme_bw() + NoAxes() + ggtitle("Cluster by Group")

#===============================================================================
# 4. 保存高清图
#===============================================================================
ggsave("Figure_细胞分群图.pdf", p1, width=10, height=8, dpi=600)
ggsave("Figure_细胞类型注释图.pdf", p2, width=12, height=8, dpi=600)
ggsave("Figure_分组分群图.pdf", p3, width=10, height=8, dpi=600)

cat("🎉 全部生成完成！")