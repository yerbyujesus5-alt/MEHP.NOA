# ========== 第一步：加载所有必需包（移除 EnhancedVolcano） ==========
required_pkgs <- c(
  "readxl", "dplyr", "tibble", "stringr", "data.table",
  "DESeq2", "ggplot2", "ggrepel"  # 仅保留核心包，移除 EnhancedVolcano
)
# 安装未安装的包
new_pkgs <- required_pkgs[!required_pkgs %in% rownames(installed.packages())]
if (length(new_pkgs) > 0) install.packages(new_pkgs)
# 加载包
invisible(lapply(required_pkgs, library, character.only = TRUE))

# ========== 第二步：定义路径（完全适配你的目录） ==========
# 原始xlsx文件路径
raw_xlsx_path <- "E:\\MEHP\\new\\new\\GEO\\GSE243503\\GSE243503_Processed_data_files.xlsx"
# 结果保存路径（E:\\MEHP\\new\\new\\1）
output_main_path <- "E:\\MEHP\\new\\new\\1"
# 创建结果子文件夹
output_paths <- list(
  counts = file.path(output_main_path, "counts"),
  meta = file.path(output_main_path, "meta"),
  deg = file.path(output_main_path, "DEG")
)
invisible(lapply(output_paths, dir.create, recursive = TRUE, showWarnings = FALSE))

# ========== 第三步：读取并整理counts矩阵 ==========
# 1. 定义实际样本列名（匹配你的文件）
sample_cols <- c(
  "TM3_DMSO_1","TM3_DMSO_2","TM3_DMSO_3",
  "TM3_MEHP_1","TM3_MEHP_2","TM3_MEHP_3",
  "TM4_DMSO_1","TM4_DMSO_2","TM4_DMSO_3",
  "TM4_MEHP_1","TM4_MEHP_2","TM4_MEHP_3"
)

# 2. 读取完整数据
raw_tbl <- read_excel(raw_xlsx_path, sheet = 1) |> as.data.frame()

# 3. 保留基因名+样本列（用gene_name作为基因符号，更易解读）
tbl <- raw_tbl |>
  dplyr::select(all_of(c("gene_name", sample_cols))) |>
  dplyr::rename(gene = gene_name)  # 重命名为gene，方便后续分析

# 4. 去重+转换为counts矩阵（DESeq2要求整数）
counts <- tbl |>
  mutate(gene = as.character(gene)) |>
  distinct(gene, .keep_all = TRUE) |>  # 去重基因
  filter(gene != "" & !is.na(gene)) |>  # 过滤空基因名
  column_to_rownames("gene") |>
  as.matrix()

# 确保counts是整数（DESeq2必需）
mode(counts) <- "numeric"
counts <- round(counts)

# 5. 保存counts矩阵
saveRDS(counts, file.path(output_paths$counts, "GSE243503_counts.rds"))
cat(paste("✅ counts矩阵已保存：", file.path(output_paths$counts, "GSE243503_counts.rds"), "\n"))

# ========== 第四步：创建metadata（匹配样本列名） ==========
meta <- data.frame(
  sample = sample_cols,  # 用实际样本列名
  celltype = rep(c("TM3","TM4"), each = 6),
  treatment = rep(rep(c("DMSO","MEHP"), each = 3), times = 2)
)
# 设置因子水平（参考组：TM3、DMSO）
meta$celltype  <- factor(meta$celltype, levels=c("TM3","TM4"))
meta$treatment <- factor(meta$treatment, levels=c("DMSO","MEHP"))

# 保存metadata
write.csv(meta, file.path(output_paths$meta, "metadata_GSE243503.csv"), row.names=FALSE)
cat(paste("✅ 样本分组信息已保存：", file.path(output_paths$meta, "metadata_GSE243503.csv"), "\n"))

# ========== 第五步：DESeq2交互项分析（核心） ==========
# 1. 读取counts和metadata
counts <- readRDS(file.path(output_paths$counts, "GSE243503_counts.rds"))
meta   <- read.csv(file.path(output_paths$meta, "metadata_GSE243503.csv")) |>
  column_to_rownames("sample")  # 样本名作为行名

# 2. 过滤低表达基因（至少3个样本count≥10）
keep <- rowSums(counts >= 10) >= 3
counts_f <- counts[keep, ]
cat(paste("✅ 过滤后保留基因数：", nrow(counts_f), "\n"))

# 3. 构建DESeq2对象（2×2交互项模型）
dds <- DESeqDataSetFromMatrix(
  countData = counts_f,
  colData = meta,
  design = ~ celltype + treatment + celltype:treatment  # 交互项核心
)

# 4. 运行DESeq2分析
dds <- DESeq(dds)
# 输出结果名（确认交互项名称）
res_names <- resultsNames(dds)
cat("\n=== DESeq2结果名 ===\n")
print(res_names)

# 5. 提取三张核心结果表
# (1) TM3内：MEHP vs DMSO
res_TM3 <- results(dds, name = "treatment_MEHP_vs_DMSO")
# (2) TM4内：MEHP vs DMSO（主效应+交互项）
res_TM4 <- results(dds, contrast = list(c("treatment_MEHP_vs_DMSO", "celltypeTM4.treatmentMEHP")))
# (3) 交互项：TM4的MEHP效应 vs TM3的MEHP效应
res_INT <- results(dds, name = "celltypeTM4.treatmentMEHP")

# 6. 结果转换为数据框并保存
to_df <- function(res){
  as.data.frame(res) |>
    rownames_to_column("gene") |>
    arrange(padj)
}
write.csv(to_df(res_TM3), file.path(output_paths$deg, "DEG_TM3_MEHP_vs_DMSO.csv"), row.names=FALSE)
write.csv(to_df(res_TM4), file.path(output_paths$deg, "DEG_TM4_MEHP_vs_DMSO.csv"), row.names=FALSE)
write.csv(to_df(res_INT), file.path(output_paths$deg, "DEG_INTERACTION_TMxMEHP.csv"), row.names=FALSE)
cat("\n✅ 三张差异分析结果表已保存到：", output_paths$deg, "\n")

# ========== 第六步：绘制核心可视化图（PCA+ggplot2火山图） ==========
# 1. PCA图（颜色=处理，形状=细胞类型）
vsd <- vst(dds, blind=FALSE)
pca <- prcomp(t(assay(vsd)))
pca_df <- data.frame(pca$x[,1:2], meta)

p_pca <- ggplot(pca_df, aes(PC1, PC2, color=treatment, shape=celltype)) +
  geom_point(size=4) + 
  theme_bw() +
  labs(title = "PCA of GSE243503 (MEHP vs DMSO)",
       x = paste0("PC1 (", round(summary(pca)$importance[2,1]*100, 1), "%)"),
       y = paste0("PC2 (", round(summary(pca)$importance[2,2]*100, 1), "%)"))
ggsave(file.path(output_main_path, "PCA.png"), p_pca, width=8, height=6, dpi=300)
cat("✅ PCA图已保存：", file.path(output_main_path, "PCA.png"), "\n")

# 2. 用ggplot2绘制TM4火山图（替代EnhancedVolcano）
# 整理火山图数据
volcano_data <- to_df(res_TM4) |>
  mutate(
    # 定义显著性分组
    sig = case_when(
      padj < 0.05 & log2FoldChange > 1 ~ "Up",
      padj < 0.05 & log2FoldChange < -1 ~ "Down",
      TRUE ~ "NS"
    ),
    # -log10(padj)，NA值替换为0
    neg_log_padj = -log10(padj),
    neg_log_padj = replace(neg_log_padj, is.na(neg_log_padj), 0)
  )

# 提取top10差异基因（用于标注）
top_up <- volcano_data |> filter(sig == "Up") |> arrange(desc(log2FoldChange)) |> slice_head(n=10)
top_down <- volcano_data |> filter(sig == "Down") |> arrange(log2FoldChange) |> slice_head(n=10)
top_genes <- rbind(top_up, top_down)

# 绘制火山图
p_volcano <- ggplot(volcano_data, aes(x = log2FoldChange, y = neg_log_padj, color = sig)) +
  geom_point(alpha = 0.6, size = 1) +
  # 显著性阈值线
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
  # 标注top基因
  geom_text_repel(data = top_genes, aes(label = gene), size = 3, max.overlaps = 20) +
  # 颜色设置
  scale_color_manual(values = c("Down" = "blue", "NS" = "gray", "Up" = "red")) +
  # 标题和标签
  labs(
    title = "TM4: MEHP vs DMSO (GSE243503)",
    subtitle = "padj < 0.05, |log2FC| > 1",
    x = "log2(Fold Change)",
    y = "-log10(Adjusted P-value)"
  ) +
  theme_bw() +
  theme(legend.position = "right")

# 保存火山图
ggsave(file.path(output_main_path, "Volcano_TM4.png"), p_volcano, width=10, height=8, dpi=300)
cat("✅ TM4火山图已保存：", file.path(output_main_path, "Volcano_TM4.png"), "\n")

