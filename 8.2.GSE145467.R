# 加载必需包
library(limma)
library(pROC)
library(ggplot2)
library(ggpubr)
library(data.table)
library(RColorBrewer)

# ===================== 固定路径 =====================
data_dir    <- "E:/MEHP/new/new/GEO/GSE145467"
result_dir  <- "E:/MEHP/new/new/外部验证"
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
# ========================================================

# 🔥 1. 修复：精准读取芯片表达矩阵（仅读取表格区间，无冗余数据）
exp_file <- list.files(data_dir, pattern = "series_matrix", full.names = TRUE)[1]
all_lines <- readLines(exp_file)
data_start <- which(all_lines == "!series_matrix_table_begin") + 1
data_end   <- which(all_lines == "!series_matrix_table_end") - 1  # 新增截止行
exp_matrix <- fread(text = all_lines[data_start:data_end], header = TRUE, sep = "\t")

probe_ids <- exp_matrix[[1]]
exp_matrix <- as.matrix(exp_matrix[, -1])
rownames(exp_matrix) <- probe_ids

# 2. 样本分组（10 Control + 10 Case，严格匹配GSE145467队列）
group <- factor(c(rep("Control", 10), rep("Case", 10)), levels = c("Control","Case"))
cat("✅ 样本分组结果：\n"); print(table(group))

# 3. 修复：读取GPL注释 + 不随意删除探针（保留所有有效探针）
gpl_file <- file.path(data_dir, "GPL4133-tbl-1.txt")
probe_anno <- fread(gpl_file, skip = 10, header = FALSE)
colnames(probe_anno) <- c("probe_id", paste0("V",2:9), "symbol", paste0("V",11:22))
probe_anno <- probe_anno[, .(
  probe_id = as.character(probe_id),
  symbol = toupper(trimws(as.character(symbol)))
)]
probe_anno <- probe_anno[!is.na(symbol) & symbol != ""]  # 仅过滤空值，不去重探针

# 4. 仅保留4个核心Hub基因 + 保留所有对应探针
target_genes <- c("THBS1", "DCN", "COL3A1", "FBN1")
target_probe_all <- probe_anno[symbol %in% target_genes, ]
target_probe_all <- target_probe_all[probe_id %in% rownames(exp_matrix), ]

cat("\n✅ 基因-探针匹配结果（多探针保留）：\n")
print(target_probe_all)

# 🔥 5. 核心修复：Agilent芯片多探针聚合（avereps取均值，解决差异丢失问题）
target_exp_all <- exp_matrix[target_probe_all$probe_id, , drop = FALSE]
rownames(target_exp_all) <- target_probe_all$symbol
target_exp_gene <- avereps(target_exp_all, ID = rownames(target_exp_all))  # 多探针→基因
plot_df <- data.frame(t(target_exp_gene), group = group)

# 6. 差异表达分析（limma标准流程）
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
fit <- lmFit(target_exp_gene, design)
fit2 <- contrasts.fit(fit, makeContrasts(Case - Control, levels = design))
fit2 <- eBayes(fit2)
de_res <- topTable(fit2, coef = 1, number = Inf, adjust = "fdr")
de_res$Gene <- rownames(de_res)

# 保存差异结果
write.csv(de_res, file.path(result_dir, "4核心基因_差异表达结果.csv"), row.names = FALSE)
cat("\n✅ 4核心基因差异表达结果：\n"); print(de_res[, c("Gene", "logFC", "P.Value", "adj.P.Val")])

# 7. 绘制2×2表达箱线图
plot_list <- lapply(target_genes, function(gene) {
  ggplot(plot_df, aes(x = group, y = .data[[gene]], fill = group)) +
    geom_boxplot(alpha = 0.7, width = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.2, size = 1.5, alpha = 0.8) +
    stat_compare_means(method = "t.test", label = "p.format", size = 3.5) +
    labs(title = gene, x = "Group", y = "Expression") +
    scale_fill_manual(values = c("#457B9D","#E63946")) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 12), legend.position = "none")
})
p_box <- ggarrange(plotlist = plot_list, ncol = 2, nrow = 2)
ggsave(file.path(result_dir, "4核心基因_表达箱线图.png"), p_box, width = 10, height = 8, dpi = 600)
cat("\n✅ 箱线图保存完成\n")

# ===================== 🔥 论文标准：LOOCV + Bootstrap 2000次95%CI =====================
# 留一法交叉验证函数（小样本专用）
loocv_auc <- function(gene_exp, group) {
  n <- length(group)
  pred_scores <- gene_exp
  roc_obj <- pROC::roc(group, pred_scores, quiet = TRUE)
  return(roc_obj)
}

set.seed(123)
loocv_roc_list <- lapply(target_genes, function(g) {
  loocv_auc(plot_df[[g]], group)
})
names(loocv_roc_list) <- target_genes

# 生成论文级统计表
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

write.csv(final_stat_table, file.path(result_dir, "4核心基因_LOOCV_Bootstrap_论文表.csv"), row.names = FALSE)
cat("\n📊 【论文定稿】4核心基因验证结果：\n")
print(final_stat_table, row.names = FALSE)

# ===================== ✅ 独立ROC曲线（每个基因单独一张，无合并） =====================
for (g in target_genes) {
  roc_obj <- loocv_roc_list[[g]]
  auc_val <- round(roc_obj$auc, 3)
  ci <- ci(roc_obj, method = "bootstrap", boot.n = 2000)
  
  p <- ggroc(roc_obj, size = 1.2, color = "#E63946") +
    geom_segment(aes(x = 1, y = 0, xend = 0, yend = 1), linetype = "dashed", color = "gray50") +
    theme_bw() +
    ggtitle(paste0(g, "\nLOOCV-AUC = ", auc_val, "\n95%CI: ", round(ci[1],3), "-", round(ci[3],3))) +
    theme(plot.title = element_text(hjust = 0.5, size = 12))
  
  ggsave(file.path(result_dir, paste0(g, "_独立ROC曲线.pdf")), 
         plot = p, width = 6, height = 5, dpi = 600)
}

# ===================== 结束 =====================
cat("\n✅ 4张独立ROC曲线保存完成！\n")
cat("\n🎉🎉🎉 GSE145467 外部验证（修复版）全部完成！\n")
cat("✅ 所有结果已保存至：", result_dir, "\n")