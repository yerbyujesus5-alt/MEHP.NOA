# ========== 加载必需包 ==========
required_pkgs <- c("ggplot2", "ggrepel", "dplyr", "tibble", "fgsea")
new_pkgs <- required_pkgs[!required_pkgs %in% rownames(installed.packages())]
if (length(new_pkgs) > 0) install.packages(new_pkgs)
invisible(lapply(required_pkgs, library, character.only = TRUE))

# ========== 定义路径 ==========
output_main_path <- "E:\\MEHP\\new\\new\\1"
output_paths <- list(
  deg = file.path(output_main_path, "DEG"),
  plots = output_main_path,
  gsea = file.path(output_main_path, "GSEA")
)
dir.create(output_paths$gsea, recursive = TRUE, showWarnings = FALSE)

# ========== 1. TM3/交互项火山图 ==========
plot_volcano <- function(res, title, save_name) {
  volcano_data <- as.data.frame(res) |>
    rownames_to_column("gene") |>
    mutate(
      sig = case_when(
        padj < 0.05 & log2FoldChange > 1 ~ "Up",
        padj < 0.05 & log2FoldChange < -1 ~ "Down",
        TRUE ~ "NS"
      ),
      neg_log_padj = -log10(padj),
      neg_log_padj = replace(neg_log_padj, is.na(neg_log_padj), 0)
    )
  
  top_up <- volcano_data |> filter(sig == "Up") |> arrange(desc(log2FoldChange)) |> slice_head(n=10)
  top_down <- volcano_data |> filter(sig == "Down") |> arrange(log2FoldChange) |> slice_head(n=10)
  top_genes <- rbind(top_up, top_down)
  
  p <- ggplot(volcano_data, aes(x = log2FoldChange, y = neg_log_padj, color = sig)) +
    geom_point(alpha = 0.6, size = 1) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
    geom_text_repel(data = top_genes, aes(label = gene), size = 3, max.overlaps = 20) +
    scale_color_manual(values = c("Down" = "blue", "NS" = "gray", "Up" = "red")) +
    labs(
      title = title,
      subtitle = "padj < 0.05, |log2FC| > 1",
      x = "log2(Fold Change)",
      y = "-log10(Adjusted P-value)"
    ) +
    theme_bw() +
    theme(legend.position = "right")
  
  ggsave(file.path(output_paths$plots, save_name), p, width=10, height=8, dpi=300)
  cat(paste("✅", save_name, "已保存\n"))
}

# 绘制TM3火山图
plot_volcano(res_TM3, 
             title = "TM3: MEHP vs DMSO (GSE243503)", 
             save_name = "Volcano_TM3.png")

# 绘制交互项火山图
plot_volcano(res_INT, 
             title = "Interaction: TM4 MEHP Effect vs TM3 MEHP Effect", 
             save_name = "Volcano_Interaction.png")

# ========== 2. TM3/TM4 logFC散点图 ==========
scatter_data <- data.frame(
  gene = rownames(res_TM3),
  lfc_TM3 = res_TM3$log2FoldChange,
  lfc_TM4 = res_TM4[rownames(res_TM3), "log2FoldChange"],
  padj_TM3 = res_TM3$padj,
  padj_TM4 = res_TM4[rownames(res_TM3), "padj"]
) |>
  filter(!is.na(lfc_TM3) & !is.na(lfc_TM4)) |>
  mutate(
    sig = case_when(
      padj_TM3 < 0.05 & padj_TM4 < 0.05 ~ "Shared (TM3+TM4)",
      padj_TM3 < 0.05 & padj_TM4 >= 0.05 ~ "TM3 only",
      padj_TM3 >= 0.05 & padj_TM4 < 0.05 ~ "TM4 only",
      TRUE ~ "Not significant"
    )
  )

top_shared <- scatter_data |>
  filter(sig == "Shared (TM3+TM4)") |>
  mutate(abs_lfc = abs(lfc_TM3) + abs(lfc_TM4)) |>
  arrange(desc(abs_lfc)) |>
  slice_head(n=15)

p_scatter <- ggplot(scatter_data, aes(x = lfc_TM3, y = lfc_TM4, color = sig)) +
  geom_point(alpha = 0.7, size = 1.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_text_repel(data = top_shared, aes(label = gene), size = 3, max.overlaps = 20) +
  scale_color_manual(values = c(
    "Shared (TM3+TM4)" = "red",
    "TM3 only" = "orange",
    "TM4 only" = "blue",
    "Not significant" = "gray"
  )) +
  labs(
    title = "log2FC Comparison: TM3 vs TM4 (MEHP vs DMSO)",
    x = "log2FC (TM3: MEHP vs DMSO)",
    y = "log2FC (TM4: MEHP vs DMSO)",
    color = "Significance"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

ggsave(file.path(output_paths$plots, "TM3_TM4_logFC_Scatter.png"), 
       p_scatter, width=9, height=8, dpi=300)
cat("✅ TM3/TM4 logFC散点图已保存：TM3_TM4_logFC_Scatter.png\n")

# ========== 3. GSEA富集分析（本地GMT文件） ==========
# 3.1 准备排序基因列表
rk_TM4 <- res_TM4$stat
names(rk_TM4) <- rownames(res_TM4)
rk_TM4 <- sort(stats::na.omit(rk_TM4), decreasing = TRUE)

# 3.2 读取本地GMT文件（需先下载h.all.v2023.1.Mm.symbols.gmt到该路径）
gmt_path <- "E:/MEHP/1/GSEA/mh.all.v2026.1.Mm.symbols.gmt"
# 检查文件是否存在
if (!file.exists(gmt_path)) {
  stop(paste("GMT文件不存在！请下载后放到该路径：", gmt_path))
}

# 读取GMT文件函数
read_gmt <- function(gmt_file) {
  lines <- readLines(gmt_file)
  pathways <- list()
  for (line in lines) {
    parts <- strsplit(line, "\t")[[1]]
    pathway_name <- parts[1]
    genes <- parts[3:length(parts)]
    pathways[[pathway_name]] <- genes[genes != ""]
  }
  return(pathways)
}

pathways <- read_gmt(gmt_path)
cat(paste("✅ 成功读取", length(pathways), "个Hallmark通路\n"))

# 3.3 运行GSEA
set.seed(123)
fgsea_res <- fgsea(
  pathways = pathways,
  stats = rk_TM4,
  nperm = 5000,
  minSize = 15,
  maxSize = 500
)

# 3.4 保存GSEA结果
gsea_df <- fgsea_res |>
  as.data.frame() |>
  arrange(padj) |>
  select(pathway, NES, pval, padj, size)

write.csv(gsea_df, file.path(output_paths$gsea, "GSEA_TM4_Hallmark.csv"), row.names=FALSE)
cat("✅ GSEA结果已保存：GSEA_TM4_Hallmark.csv\n")

# 3.5 绘制GSEA图
sig_gsea <- gsea_df |>
  filter(padj < 0.05) |>
  slice_head(n=10) |>
  arrange(NES)

p_gsea <- ggplot(sig_gsea, aes(x = reorder(pathway, NES), y = NES, fill = padj)) +
  geom_col(width = 0.8) +
  coord_flip() +
  scale_fill_gradient(low = "red", high = "blue") +
  labs(
    title = "Top 10 Significant Hallmark Pathways (TM4 MEHP vs DMSO)",
    x = "Hallmark Pathway",
    y = "Normalized Enrichment Score (NES)",
    fill = "Adjusted P-value"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.y = element_text(size = 8)
  )

ggsave(file.path(output_paths$plots, "GSEA_TM4_Hallmark.png"), 
       p_gsea, width=10, height=7, dpi=300)
cat("✅ GSEA富集图已保存：GSEA_TM4_Hallmark.png\n")

# ========== 统计信息输出 ==========
cat("\n=== 差异基因数量统计（padj<0.05, |log2FC|>1）===\n")
stat_deg <- data.frame(
  Group = c("TM3 (MEHP vs DMSO)", "TM4 (MEHP vs DMSO)", "Interaction"),
  Up = c(
    sum(res_TM3$padj < 0.05 & res_TM3$log2FoldChange > 1, na.rm=TRUE),
    sum(res_TM4$padj < 0.05 & res_TM4$log2FoldChange > 1, na.rm=TRUE),
    sum(res_INT$padj < 0.05 & res_INT$log2FoldChange > 1, na.rm=TRUE)
  ),
  Down = c(
    sum(res_TM3$padj < 0.05 & res_TM3$log2FoldChange < -1, na.rm=TRUE),
    sum(res_TM4$padj < 0.05 & res_TM4$log2FoldChange < -1, na.rm=TRUE),
    sum(res_INT$padj < 0.05 & res_INT$log2FoldChange < -1, na.rm=TRUE)
  )
)
print(stat_deg)
write.csv(stat_deg, file.path(output_main_path, "DEG_Statistics.csv"), row.names=FALSE)

sig_pathway_num <- nrow(gsea_df[gsea_df$padj < 0.05, ])
cat(paste("\n✅ TM4组显著富集的Hallmark通路数（padj<0.05）：", sig_pathway_num, "\n"))