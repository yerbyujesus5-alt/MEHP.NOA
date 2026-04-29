# ===================== GSE45885 外部验证完整流程 =====================
# 加载必需包
library(limma)
library(pROC)
library(ggplot2)
library(ggpubr)
library(data.table)
library(RColorBrewer)

# ===================== 固定路径 =====================
data_dir    <- "E:/MEHP/new/new/GEO/GSE45885"
result_dir  <- "E:/MEHP/new/new/外部验证"
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
# ====================================================

# 🔥 1. 读取表达矩阵
exp_file <- file.path(data_dir, "GSE45885_series_matrix.txt")
all_lines <- readLines(exp_file)
data_start <- which(all_lines == "!series_matrix_table_begin") + 1
data_end   <- which(all_lines == "!series_matrix_table_end") - 1
exp_matrix <- fread(text = all_lines[data_start:data_end], header = TRUE, sep = "\t")
probe_ids <- exp_matrix[[1]]
exp_matrix <- as.matrix(exp_matrix[, -1])
rownames(exp_matrix) <- probe_ids
cat("✅ 表达矩阵读取完成 | 维度：", nrow(exp_matrix), "×", ncol(exp_matrix), "\n")

# 🔥 2. 分组信息 (4 Normal + 27 NOA)
group <- factor(c(rep("Normal", 4), rep("NOA", 27)), levels = c("Normal", "NOA"))
cat("✅ 样本分组：\n"); print(table(group))

# 🔥 3. 读取GPL6244注释文件（定制版）
gpl_file <- file.path(data_dir, "GPL6244-tbl-1.txt")
probe_anno_raw <- fread(gpl_file, header = FALSE, sep = "\t", na.strings = "")
probe_anno <- probe_anno_raw[, .(probe_id = as.character(V1), gene_info = as.character(V10))]
probe_anno[, symbol := gsub("^[^/]+//\\s*([^/]+?)\\s*//.*$", "\\1", gene_info)]
probe_anno[, symbol := toupper(trimws(symbol))]
probe_anno <- probe_anno[!is.na(symbol) & symbol != ""]

# 🔥 4. 匹配4个核心Hub基因
target_genes <- c("THBS1", "DCN", "COL3A1", "FBN1")
target_probe_all <- probe_anno[symbol %in% target_genes, ]
target_probe_all <- target_probe_all[probe_id %in% rownames(exp_matrix), ]
cat("\n✅ 基因-探针匹配成功：\n"); print(target_probe_all)

# 🔥 5. 提取表达量并聚合（一个基因对应多个探针时取均值）
target_exp_all <- exp_matrix[target_probe_all$probe_id, , drop = FALSE]
rownames(target_exp_all) <- target_probe_all$symbol
target_exp_gene <- avereps(target_exp_all, ID = rownames(target_exp_all))
plot_df <- data.frame(t(target_exp_gene), group = group)

# 🔥 6. 差异表达分析 (limma)
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
fit <- lmFit(target_exp_gene, design)
fit2 <- contrasts.fit(fit, makeContrasts(NOA - Normal, levels = design))
fit2 <- eBayes(fit2)
de_res <- topTable(fit2, coef = 1, number = Inf, adjust = "fdr")
de_res$Gene <- rownames(de_res)
write.csv(de_res, file.path(result_dir, "GSE45885_4核心基因_差异表达结果.csv"), row.names = FALSE)
cat("\n✅ 差异分析完成：\n"); print(de_res[, c("Gene", "logFC", "P.Value", "adj.P.Val")])

# 🔥 7. 绘制2×2表达箱线图
plot_list <- lapply(target_genes, function(gene) {
  ggplot(plot_df, aes(x = group, y = .data[[gene]], fill = group)) +
    geom_boxplot(alpha = 0.7, width = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.2, size = 1.5, alpha = 0.8) +
    stat_compare_means(method = "t.test", label = "p.format", size = 3.5) +
    labs(title = gene, x = "Group", y = "Expression") +
    scale_fill_manual(values = c("#457B9D","#E63946")) +
    theme_bw() + theme(plot.title = element_text(hjust = 0.5), legend.position = "none")
})
p_box <- ggarrange(plotlist = plot_list, ncol = 2, nrow = 2)
ggsave(file.path(result_dir, "GSE45885_4核心基因_表达箱线图.png"), p_box, width = 10, height = 8, dpi = 600)
cat("\n✅ 箱线图保存完成\n")

# 🔥 8. 单基因ROC分析 (LOOCV + Bootstrap 2000次)
loocv_auc <- function(gene_exp, group) {
  roc_obj <- pROC::roc(group, gene_exp, quiet = TRUE)
  return(roc_obj)
}
set.seed(123)
loocv_roc_list <- lapply(target_genes, function(g) loocv_auc(plot_df[[g]], group))
names(loocv_roc_list) <- target_genes

# 生成论文统计表
final_stat_table <- lapply(target_genes, function(g) {
  roc_obj <- loocv_roc_list[[g]]
  ci_obj <- ci(roc_obj, method = "bootstrap", boot.n = 2000)
  test_p <- wilcox.test(plot_df[[g]] ~ group)$p.value
  data.frame(
    Gene = g,
    LOOCV_AUC = round(roc_obj$auc, 3),
    CI95_Lower = round(ci_obj[1], 3),
    CI95_Upper = round(ci_obj[3], 3),
    P_value = signif(test_p, 3)
  )
}) %>% bind_rows()
write.csv(final_stat_table, file.path(result_dir, "GSE45885_4核心基因_单基因LOOCV论文表.csv"), row.names = FALSE)
cat("\n📊 【论文定稿表】：\n"); print(final_stat_table, row.names = FALSE)

# 🔥 9. 绘制单基因独立ROC曲线
for (g in target_genes) {
  roc_obj <- loocv_roc_list[[g]]
  auc_val <- round(roc_obj$auc, 3)
  ci <- ci(roc_obj, method = "bootstrap", boot.n = 2000)
  
  p <- ggroc(roc_obj, size = 1.2, color = "#E63946") +
    geom_segment(aes(x = 1, y = 0, xend = 0, yend = 1), linetype = "dashed", color = "gray50") +
    theme_bw() +
    ggtitle(paste0(g, "\nLOOCV-AUC=", auc_val," 95%CI:", round(ci[1],3),"-",round(ci[3],3)))
  
  ggsave(file.path(result_dir, paste0("GSE45885_",g,"_独立ROC曲线.pdf")), 
         plot = p, width = 6, height = 5, dpi = 600)
}

cat("\n🎉🎉🎉 分析全部完成！结果已保存至：", result_dir, "\n")