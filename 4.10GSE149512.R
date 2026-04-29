
library(Seurat)
library(ggplot2)
library(dplyr)
gc(full=TRUE)

# 读取你的最终数据
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")
pbmc <- readRDS("GSE149512_FIXED_FINAL.rds")
DefaultAssay(pbmc) <- "RNA"
Idents(pbmc) <- "cell_type"

# ===================== 【修复1】必须运行：合并数据层 =====================
pbmc <- JoinLayers(pbmc)  
# =========================================================================

# ===================== 【修复2】放宽参数，确保找到差异基因 =====================
cell_markers <- FindAllMarkers(
  pbmc,
  only.pos = TRUE,
  min.pct = 0.1,       # 放宽：从0.25→0.1（适配稀有内皮细胞）
  logfc.threshold = 0.2 # 放宽：从0.5→0.2
)
# ==============================================================================

# 【修复】提取每种细胞 TOP10 特征基因（删除冲突的 by 参数）
top10_markers <- cell_markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%  # 按差异倍数从高到低排序
  slice_head(n = 10)                               # 每组取前10个
# 绘制发表级热图（修复完成！）
pdf("6类细胞_特征基因热图_修复版.pdf", width = 14, height = 10)
DoHeatmap(
  pbmc,
  features = top10_markers$gene,
  group.by = "cell_type",
  label = FALSE,
  raster = FALSE
) +
  scale_fill_gradientn(colors = c("#3C5488", "white", "#E64B35")) +
  theme_bw() +
  ggtitle("Top10 Marker Genes | 6 Testis Cell Types") +
  NoLegend()
dev.off()

# 保存差异基因表格
write.csv(cell_markers, "睾丸6类细胞_差异基因表.csv", row.names = FALSE)

cat("\n✅ 修复完成！热图已生成！")
cat("\n✅ 差异基因表格已保存！")
# 保存【终极分析完成版】RDS文件
saveRDS(pbmc, "GSE149512_11R.rds")