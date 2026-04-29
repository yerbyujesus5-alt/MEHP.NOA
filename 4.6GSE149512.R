# ===================== 1. 加载包 =====================
library(Seurat)
library(ggplot2)
library(patchwork)
gc(full = TRUE)

# ---------- 路径配置 ----------
work_dir <- "E:\\MEHP\\new\\new\\BINGLI\\手动单细胞"
double_rds_path <- "GSE149512_最终版_无双细胞_正式版.rds"
output_rds <- "GSE149512_最终版_细胞周期完成.rds"
# -----------------------------

setwd(work_dir)
if (!dir.exists("plots")) dir.create("plots")

# 读取数据
pbmc <- readRDS(double_rds_path)
cat("✅ 细胞数：", ncol(pbmc), "\n")

# ===================== 细胞周期评分 =====================
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

# 运行评分（警告可忽略，不影响结果）
pbmc <- CellCycleScoring(
  object = pbmc, 
  s.features = s.genes,
  g2m.features = g2m.genes,
  set.ident = FALSE
)

# ===================== 仅绘制 UMAP（修复核心！） =====================
p2 <- DimPlot(pbmc, group.by = "Phase", reduction = "umap", label = TRUE, repel = TRUE) +
  ggtitle("Cell Cycle Phases") +
  theme_bw() + NoAxes()

print(p2)

# 保存图片+数据
ggsave("plots/细胞周期_UMAP.pdf", p2, width=10, height=8, dpi=300)
saveRDS(pbmc, output_rds)

cat("\n🎉 细胞周期分析完成！")