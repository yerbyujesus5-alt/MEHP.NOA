#===============================================================================
library(Seurat)
library(ggplot2)
library(dplyr)
library(pROC)
library(ggpubr)
library(data.table)

# ===================== 1. 环境初始化 =====================
gc(full = TRUE, reset = TRUE)
options(future.globals.maxSize = Inf)
options(warn = -1)
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")

# 🔥 结果输出目录（你指定的路径）
result_dir <- "E:\\MEHP\\new\\new\\外部验证"
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

# 读取毛坯RDS
pbmc <- readRDS("GSE149512_基础毛坯版.rds")
cat("✅ 毛坯数据读取完成 | 总细胞数：", ncol(pbmc), "\n")

# ===================== 2. 样本分组 =====================
pbmc$FinalGroup <- case_when(
  pbmc$orig.ident %in% c("LZ007", "LZ013", "LZ014", "LZ015") ~ "Normal",
  pbmc$orig.ident %in% c("LZ004", "LZ010", "LZ012", "LZ017", "LZ018", "LZ019") ~ "NOA",
  TRUE ~ "Excluded"
)

# 过滤不需要的样本
pbmc <- subset(pbmc, FinalGroup %in% c("Normal", "NOA"))
pbmc$FinalGroup <- factor(pbmc$FinalGroup, levels = c("Normal", "NOA"))
cat("✅ 分组完成 | Normal:", sum(pbmc$FinalGroup=="Normal"), " | NOA:", sum(pbmc$FinalGroup=="NOA"), "\n")

# ===================== 3. 4个目标基因 =====================
target_genes <- c("FBN1", "COL3A1","DCN", 
                   "THBS1")

# 检查基因是否存在
exist_genes <- intersect(target_genes, rownames(pbmc))
missing_genes <- setdiff(target_genes, exist_genes)
if(length(missing_genes)>0) warning("⚠️ 以下基因不存在：", paste(missing_genes, collapse=","))
cat("✅ 有效基因数：", length(exist_genes), "\n")

# ===================== 4. 提取表达量 + 样本水平汇总 =====================
exp_data <- FetchData(pbmc, vars = c(exist_genes, "orig.ident", "FinalGroup"))

# 按样本聚合（单细胞 → 样本水平）
sample_exp <- exp_data %>%
  group_by(orig.ident, FinalGroup) %>%
  summarise(across(all_of(exist_genes), mean), .groups="drop")

group <- sample_exp$FinalGroup
exp_matrix <- sample_exp %>% select(-orig.ident, -FinalGroup) %>% t()
colnames(exp_matrix) <- sample_exp$orig.ident
cat("✅ 样本水平表达矩阵构建完成：", nrow(exp_matrix), "个基因，", ncol(exp_matrix), "个样本\n")

# ===================== 5. 差异表达分析 =====================
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
fit <- limma::lmFit(exp_matrix, design)
fit2 <- limma::contrasts.fit(fit, limma::makeContrasts(NOA - Normal, levels=design))
fit2 <- limma::eBayes(fit2)
de_result <- limma::topTable(fit2, coef=1, number=Inf, adjust="fdr")
de_result$Gene <- rownames(de_result)

# 🔥 保存到你指定的文件夹
fwrite(de_result, file.path(result_dir, "GSE149512_16基因差异表达结果.csv"))
cat("\n📊 差异表达结果（前10）：\n")
print(head(de_result[,c("Gene","logFC","P.Value","adj.P.Val")],10))

# ===================== 6. 绘制箱线图（4×4） =====================
plot_df <- sample_exp
plot_list <- lapply(exist_genes, function(g){
  ggplot(plot_df, aes(FinalGroup, .data[[g]], fill=FinalGroup)) +
    geom_boxplot(width=0.6, alpha=0.7) +
    geom_jitter(size=2, width=0.2) +
    stat_compare_means(method="t.test", label="p.format") +
    labs(title=g, x="Group", y="Expression") +
    scale_fill_manual(values=c("#457B9D","#E63946")) +
    theme_bw() + theme(legend.position="none", plot.title=element_text(hjust=0.5))
})

p_all <- ggarrange(plotlist=plot_list, ncol=4, nrow=4)
ggsave(file.path(result_dir, "GSE149512_16基因表达箱线图.png"), p_all, width=16, height=14, dpi=600)
cat("✅ 箱线图保存完成\n")

# ===================== 7. ROC 诊断分析 =====================
roc_list <- lapply(exist_genes, function(g){
  pROC::roc(group, plot_df[[g]], quiet=T)
})
names(roc_list) <- exist_genes

auc_table <- data.frame(
  Gene = exist_genes,
  AUC = round(sapply(roc_list, function(x) x$auc),3),
  Pval = round(sapply(exist_genes, function(g){
    wilcox.test(plot_df[[g]] ~ group)$p.value
  }),4)
)
fwrite(auc_table, file.path(result_dir, "GSE149512_ROC结果.csv"))
cat("\n📊 ROC结果：\n"); print(auc_table)

# 保存合并ROC
pdf(file.path(result_dir, "GSE149512_合并ROC曲线.pdf"), width=10, height=8)
ggroc(roc_list, size=1.2) + theme_bw() + ggtitle("GSE149512 4-gene ROC")
dev.off()

# ===================== 结束 =====================
cat("\n🎉🎉🎉 GSE149512 外部验证全部完成！\n")
cat("✅ 所有结果已保存至：", result_dir, "\n")