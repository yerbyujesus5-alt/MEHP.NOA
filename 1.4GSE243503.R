# ==============================================================================
# 1. 加载基础包（无需安装）
library(ggplot2)

# 2. 定义路径（完全匹配你的文件夹）
int_deg_path <- "E:\\MEHP\\new\\new\\1\\DEG\\DEG_INTERACTION_TMxMEHP.csv"
volcano_out_path <- "E:\\MEHP\\new\\new\\1\\Volcano_Interaction_TM4_vs_TM3.png"

# 3. 检查文件是否存在
if (!file.exists(int_deg_path)) {
  stop(paste("❌ 交互项DEG文件不存在：", int_deg_path, "\n请确认文件路径是否正确！"))
}

# 4. 读取交互项结果
cat("📖 读取交互项DEG数据...\n")
res_INT_df <- read.csv(int_deg_path, stringsAsFactors = FALSE)

# 5. 清理数据（基础包实现，替代%>%）
# 去除NA/Inf值
res_INT_df <- res_INT_df[!is.na(res_INT_df$padj) & !is.infinite(res_INT_df$padj) & !is.na(res_INT_df$log2FoldChange), ]

# 定义显著性分组（替代EnhancedVolcano）
res_INT_df$sig <- "Not significant"
# 上调显著：padj<0.05 & log2FC>1
res_INT_df$sig[res_INT_df$padj < 0.05 & res_INT_df$log2FoldChange > 1] <- "Up in TM4 vs TM3"
# 下调显著：padj<0.05 & log2FC<-1
res_INT_df$sig[res_INT_df$padj < 0.05 & res_INT_df$log2FoldChange < -1] <- "Down in TM4 vs TM3"

# 计算-log10(padj)（火山图Y轴）
res_INT_df$neg_log10_padj <- -log10(res_INT_df$padj)
# 处理padj=0的情况（避免-Inf）
res_INT_df$neg_log10_padj[res_INT_df$padj == 0] <- max(res_INT_df$neg_log10_padj[is.finite(res_INT_df$neg_log10_padj)]) + 1

# 6. 绘制基础版火山图（论文级样式）
cat("🎨 绘制交互项火山图...\n")
# 核心火山图
volcano_plot <- ggplot(res_INT_df, aes(x = log2FoldChange, y = neg_log10_padj, color = sig)) +
  # 散点
  geom_point(size = 1.8, alpha = 0.8) +
  # 参考线
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50", linewidth = 0.5) +
  # 颜色配置
  scale_color_manual(values = c(
    "Not significant" = "gray50",
    "Up in TM4 vs TM3" = "red2",
    "Down in TM4 vs TM3" = "royalblue"
  )) +
  # 标注核心基因
  geom_text(
    data = res_INT_df[res_INT_df$gene %in% c("Angptl4", "Thbs1", "Lrr48", "Dcn", "Hsph1"), ],
    aes(label = gene),
    size = 3,
    hjust = 0.5, vjust = -1, color = "black"
  ) +
  # 坐标轴与标题
  labs(
    x = expression(Log[2]~"(Fold Change)"),
    y = expression(-Log[10]~"(Adjusted P-value)"),
    title = "Interaction: TM4 vs TM3 MEHP Response",
    subtitle = "GSE243503 | 100 µM MEHP, 72h",
    color = "Significance"
  ) +
  # 主题优化
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

# 7. 保存图片
ggsave(
  filename = volcano_out_path,
  plot = volcano_plot,
  width = 8,
  height = 7,
  dpi = 300,
  bg = "white"
)

# 8. 统计交互项显著基因（基础包实现）
sig_int_genes <- res_INT_df[res_INT_df$padj < 0.05 & abs(res_INT_df$log2FoldChange) > 1, ]
sig_int_genes <- sig_int_genes[order(sig_int_genes$padj), ]  # 按padj排序

cat(paste("✅ 交互项显著差异基因数量：", nrow(sig_int_genes), "个\n"))
cat(paste("✅ 火山图已保存至：", volcano_out_path, "\n\n"))

# ==============================================================================
# 第二步：样本相关性热图（Spearman）（纯基础包版本）
# ==============================================================================
# 1. 加载基础包（无需安装）
library(DESeq2)
library(pheatmap)
library(RColorBrewer)

# 2. 定义路径（完全匹配你的文件夹）
counts_path <- "E:\\MEHP\\new\\new\\1\\counts\\GSE243503_counts.rds"
meta_path <- "E:\\MEHP\\new\\new\\1\\meta\\metadata_GSE243503.csv"
heatmap_out_path <- "E:\\MEHP\\new\\new\\1\\Sample_Correlation_Heatmap.png"

# 3. 检查文件是否存在
if (!file.exists(counts_path)) stop(paste("❌ counts文件不存在：", counts_path))
if (!file.exists(meta_path)) stop(paste("❌ metadata文件不存在：", meta_path))

# 4. 读取数据
cat("📖 读取counts矩阵和metadata...\n")
counts <- readRDS(counts_path)
meta <- read.csv(meta_path, stringsAsFactors = FALSE)
# 样本名作为行名（基础包实现）
rownames(meta) <- meta$sample
meta$sample <- NULL  # 删除sample列

# 5. 构建DESeq2对象
cat("🔧 构建DESeq2对象并做VST转换...\n")
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = meta,
  design = ~ celltype + treatment + celltype:treatment
)

# 过滤低表达基因（基础包实现）
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

# VST转换
vsd <- vst(dds, blind = FALSE)
expr_mat <- assay(vsd)

# 6. 计算样本间Spearman相关性（基础包实现）
cat("📊 计算样本Spearman相关性...\n")
cor_mat <- cor(expr_mat, method = "spearman")

# 7. 准备分组注释
annotation_col <- meta[, c("celltype", "treatment"), drop = FALSE]

# 定义注释颜色
annotation_colors <- list(
  celltype = c(TM3 = "#FF7F7F", TM4 = "#7F9FFF"),
  treatment = c(DMSO = "#F0F0F0", MEHP = "#A0D6B4")
)

# 8. 绘制相关性热图
cat("🎨 绘制样本相关性热图...\n")
# 先打开绘图设备
png(
  filename = heatmap_out_path,
  width = 9,
  height = 8,
  units = "in",
  res = 300,
  bg = "white"
)

# 绘制热图
pheatmap(
  cor_mat,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  color = colorRampPalette(brewer.pal(9, "YlGnBu"))(100),
  show_rownames = TRUE,
  show_colnames = TRUE,
  treeheight_row = 10,
  treeheight_col = 10,
  border_color = NA,
  fontsize = 8,
  main = "Sample Correlation (Spearman) - GSE243503",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  scale = "none"
)

dev.off()  # 关闭绘图设备

# 9. 输出统计信息（基础包实现）
# 计算上三角矩阵的平均相关性
upper_tri <- cor_mat[upper.tri(cor_mat)]
mean_cor <- mean(upper_tri)

cat(paste("✅ 样本平均Spearman相关性：", round(mean_cor, 3), "\n"))
cat(paste("✅ 相关性热图已保存至：", heatmap_out_path, "\n"))
cat("\n🎉 所有分析完成！\n")