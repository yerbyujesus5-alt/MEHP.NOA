
#===============================================================================
library(Seurat)
library(ggplot2)
library(patchwork)
gc(full=TRUE)

# 1. 工作路径 + 读取数据
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")
pbmc <- readRDS("GSE149512_12.rds")

# 2. 计算质控指标（线粒体比例）
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")

# 3. 细胞周期评分
s.genes <- cc.genes.updated.2019$s.genes
g2m.genes <- cc.genes.updated.2019$g2m.genes
pbmc <- CellCycleScoring(pbmc, s.features = s.genes, g2m.features = g2m.genes)

#===============================================================================
# 📊 绘制质控图
#===============================================================================
# 1. 基础质控小提琴图
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt")
p_qc <- VlnPlot(pbmc, features = qc_features, group.by = "FinalGroup", 
                pt.size = 0, ncol = 3, cols = c("#4575B4", "#D73027")) &
  theme_bw() & NoLegend() & theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 2. 细胞周期分群
p_cycle <- DimPlot(pbmc, group.by = "Phase", label = TRUE, repel = TRUE) +
  theme_bw() + NoAxes()

# 3. 分组细胞周期对比
p_cycle_split <- DimPlot(pbmc, group.by = "Phase", split.by = "FinalGroup") +
  theme_bw() + NoAxes()

# 4. 质控相关性散点图
p_cor <- FeatureScatter(pbmc, "nCount_RNA", "nFeature_RNA") + 
  FeatureScatter(pbmc, "nFeature_RNA", "percent.mt") + plot_layout(ncol=2)

#===============================================================================
# 💾 保存高清质控图
#===============================================================================
ggsave("QC_基础质控图.pdf", p_qc, width=18, height=6, dpi=600)
ggsave("QC_细胞周期分群.pdf", p_cycle, width=10, height=8, dpi=600)
ggsave("QC_分组细胞周期对比.pdf", p_cycle_split, width=20, height=8, dpi=600)
ggsave("QC_相关性质控图.pdf", p_cor, width=16, height=6, dpi=600)

cat("\n✅ 质控图全部生成完成！")