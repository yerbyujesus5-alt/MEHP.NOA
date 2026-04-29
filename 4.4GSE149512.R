#===============================================================================
library(Seurat)
library(ggplot2)
library(patchwork)
gc(full = TRUE)

# 1. 工作目录 + 读取【最终无双细胞RDS】
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")
pbmc <- readRDS("GSE149512_最终版_质控完成_无双细胞.rds")

#===============================================================================

#===============================================================================
# 加载人类细胞周期基因
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

# 细胞周期评分
pbmc <- CellCycleScoring(
  object = pbmc,
  s.features = s.genes,
  g2m.features = g2m.genes,
  set.ident = FALSE
)

#===============================================================================
# 3. 最终质控可视化（验证数据完美度）
#===============================================================================
# 质控指标
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt")

# 质控小提琴图（最终干净版）
p_qc <- VlnPlot(pbmc, features = qc_features, pt.size = 0, ncol = 3) & 
  theme_bw() & NoLegend() & ggtitle("Final QC (Clean Data)")

# 细胞周期UMAP图
p_cycle <- DimPlot(pbmc, group.by = "Phase", label = TRUE, repel = TRUE) +
  theme_bw() + NoAxes() + ggtitle("Cell Cycle Phases")

# 分组+细胞周期对比图
p_compare <- DimPlot(pbmc, group.by = "Phase", split.by = "FinalGroup") +
  theme_bw() + NoAxes() + ggtitle("Cell Cycle: Normal vs NOA")

#===============================================================================
# 4. 保存所有高清图片
#===============================================================================
ggsave("06_最终质控图.pdf", p_qc, width=15, height=5, dpi=300)
ggsave("07_细胞周期分群.pdf", p_cycle, width=10, height=8, dpi=300)
ggsave("08_正常vsNOA细胞周期.pdf", p_compare, width=18, height=8, dpi=300)

#===============================================================================
# 5. 保存【发文章专用·终极完整版RDS】
#===============================================================================
saveRDS(pbmc, "GSE149512_发文章终极版.rds")

#===============================================================================
# 6. 输出最终统计
#===============================================================================
cat("\n🎉 🎉 🎉 全流程质控彻底完成！\n")
cat("========================================\n")
cat("📊 最终细胞数量：", ncol(pbmc), "\n")
cat("📊 细胞周期分布：\n")
print(table(pbmc$Phase))
cat("📊 分组细胞数量：\n")
print(table(pbmc$FinalGroup))
cat("========================================\n")
cat("💾 终极文件：GSE149512_发文章终极版.rds\n")
cat("✅ 所有质控：样本筛选/基础质控/双细胞/细胞周期 ✔️\n")


# 1. 先检查你的meta.data列名，看看线粒体基因叫什么
colnames(pbmc@meta.data)

# 2. 如果没有线粒体基因列，重新计算（人类线粒体基因以MT-开头）
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")

# 3. 重新查看中位数
median(pbmc$percent.mt)
# 1. 加载人类细胞周期基因
s.genes <- cc.genes.updated.2019$s.genes
g2m.genes <- cc.genes.updated.2019$g2m.genes

# 2. 重新计算细胞周期评分
pbmc <- CellCycleScoring(
  object = pbmc,
  s.features = s.genes,
  g2m.features = g2m.genes,
  set.ident = FALSE
)

# 3. 验证Phase列已生成
head(pbmc$Phase)

# 4. 重新查看细胞周期分布
print(prop.table(table(pbmc$Phase))*100)

# 1. 重新生成质控图
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt")
p_qc <- VlnPlot(
  pbmc, 
  features = qc_features, 
  pt.size = 0, 
  ncol = 3, 
  group.by = "FinalGroup",
  cols = c("#4575B4", "#D73027")
) & 
  theme_bw() & 
  NoLegend() & 
  ggtitle("Final QC (Clean Data)") &
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 2. 重新生成细胞周期图
p_cycle <- DimPlot(
  pbmc, 
  group.by = "Phase", 
  label = TRUE, 
  repel = TRUE,
  cols = c("#1B9E77", "#D95F02", "#7570B3")
) +
  theme_bw() + NoAxes() + ggtitle("Cell Cycle Phases") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_compare <- DimPlot(
  pbmc, 
  group.by = "Phase", 
  split.by = "FinalGroup",
  cols = c("#1B9E77", "#D95F02", "#7570B3")
) +
  theme_bw() + NoAxes() + ggtitle("Cell Cycle: Normal vs NOA") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 3. 保存所有高清图片
ggsave("06_最终质控图.pdf", p_qc, width=18, height=6, dpi=600, useDingbats=FALSE)
ggsave("07_细胞周期分群.pdf", p_cycle, width=10, height=8, dpi=600, useDingbats=FALSE)
ggsave("08_正常vsNOA细胞周期.pdf", p_compare, width=20, height=8, dpi=600, useDingbats=FALSE)

# 4. 保存最终RDS
saveRDS(pbmc, "GSE149512_发文章终极版.rds")
