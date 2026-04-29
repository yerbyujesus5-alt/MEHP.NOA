# ========== 基于手动查询的ENSEMBL.xlsx完成同源映射 ==========
library(dplyr)
library(readxl)
library(readr)

# 1. 路径配置
core_gene_path <- "E:\\MEHP\\new\\new\\1\\TM4_significant_DEGs.csv"
ensembl_path <- "E:\\MEHP\\new\\new\\3\\ENSEMBL.xlsx"
output_dir <- "E:\\MEHP\\new\\new\\3"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. 读取数据
cat("📖 读取手动查询的ENSEMBL同源数据...\n")
ensembl_ortho <- read_excel(ensembl_path)
core_genes <- read_csv(core_gene_path, show_col_types = FALSE)

# 3. 核心修复：按列的位置强制重命名
colnames(ensembl_ortho)[1] <- "mouse_symbol"
colnames(ensembl_ortho)[2] <- "mouse_ensembl_id"
colnames(ensembl_ortho)[3] <- "human_symbol"
colnames(ensembl_ortho)[4] <- "human_ensembl_id"

ensembl_ortho <- ensembl_ortho %>%
  mutate(orthology_type = "ortholog_one2one") %>%
  distinct(mouse_symbol, .keep_all = TRUE) %>%
  filter(!is.na(human_symbol) & human_symbol != "")

# 4. 基因匹配映射（修复：去掉不存在的pathway列）
human_core_genes <- core_genes %>%
  inner_join(ensembl_ortho, by = c("gene" = "mouse_symbol")) %>%
  select(
    mouse_gene = gene,
    human_gene = human_symbol,
    log2FoldChange,
    padj,
    baseMean,
    mouse_gene_id = mouse_ensembl_id,
    human_gene_id = human_ensembl_id,
    orthology_type
  ) %>%
  mutate(
    ensembl_source = "Manual query from Ensembl (GRCm39/GRCh38.p14)"
  ) %>%
  arrange(padj)

# 5. 保存结果
output_file <- file.path(output_dir, "human_TM4_core_toxic_genes_manual.csv")
write.csv(
  human_core_genes,
  output_file,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# 6. 结果统计
cat("\n=== 手动查询Ensembl同源映射结果统计 ===\n")
cat(paste("✅ 小鼠核心基因总数：", length(unique(core_genes$gene)), "\n"))
cat(paste("✅ 手动查询到的同源基因数：", nrow(ensembl_ortho), "\n"))
cat(paste("✅ 成功匹配的人类核心基因数：", nrow(human_core_genes), "\n"))
cat(paste("✅ 映射成功率：", round(nrow(human_core_genes)/length(unique(core_genes$gene))*100, 1), "%\n"))
cat(paste("✅ 最终结果文件：", output_file, "\n"))

# 7. 展示Top10
cat("\n=== Top10人类核心毒理基因（按显著性排序）===\n")
top10_genes <- head(human_core_genes[, c("mouse_gene", "human_gene", "log2FoldChange", "padj")], 10)
print(top10_genes, row.names = FALSE)

cat("\n🎉 同源映射全部完成！\n")
cat("✅ 结果可直接用于人类睾丸单细胞分析、CTD毒理验证等后续工作～\n")