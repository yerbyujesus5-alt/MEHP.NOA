# ========== 1. 加载必需包（仅保留基础包，避免依赖报错） ==========
required_pkgs <- c("dplyr", "readr")
new_pkgs <- required_pkgs[!required_pkgs %in% rownames(installed.packages())]
if (length(new_pkgs) > 0) install.packages(new_pkgs)
invisible(lapply(required_pkgs, library, character.only = TRUE))

# ========== 2. 定义路径（新增TM3路径，双细胞系输出） ==========
# TM3 差异基因文件 + 输出路径
deg_path_tm3 <- "E:\\MEHP\\new\\new\\1\\DEG\\DEG_TM3_MEHP_vs_DMSO.csv"  
output_path_deg_tm3 <- "E:\\MEHP\\new\\new\\1\\TM3_significant_DEGs.csv" 

# TM4 原有路径（不变）
deg_path_tm4 <- "E:\\MEHP\\new\\new\\1\\DEG\\DEG_TM4_MEHP_vs_DMSO.csv"
gmt_path <- "E:\\MEHP\\new\\new\\1\\GSEA\\mh.all.v2026.1.Mm.symbols.gmt"
output_path_deg_tm4 <- "E:\\MEHP\\new\\new\\1\\TM4_significant_DEGs.csv"
output_path_core <- "E:\\MEHP\\new\\new\\1\\TM4_core_toxic_genes.csv"

# 检查所有文件是否存在
if (!file.exists(deg_path_tm3)) stop(paste("TM3 DEG 文件不存在：", deg_path_tm3))
if (!file.exists(deg_path_tm4)) stop(paste("TM4 DEG 文件不存在：", deg_path_tm4))
if (!file.exists(gmt_path)) stop(paste("GMT 文件不存在：", gmt_path))
cat("✅ 所有输入文件已找到，开始筛选核心基因...\n")

# ========== 3. 步骤1：筛选 TM3 显著差异基因（新增） ==========
deg_tm3 <- read_csv(deg_path_tm3, show_col_types = FALSE) |>
  filter(padj < 0.05 & abs(log2FoldChange) > 1) |>  # 显著差异标准
  filter(baseMean > 10) |>  # 过滤低表达
  arrange(padj)  # 按显著性排序

cat(paste("✅ 共筛选出 TM3 显著差异基因：", nrow(deg_tm3), "个\n"))

# ========== 4. 步骤2：筛选 TM4 显著差异基因（原有） ==========
deg_tm4 <- read_csv(deg_path_tm4, show_col_types = FALSE) |>
  filter(padj < 0.05 & abs(log2FoldChange) > 1) |>
  filter(baseMean > 10) |>
  arrange(padj)

cat(paste("✅ 共筛选出 TM4 显著差异基因：", nrow(deg_tm4), "个\n"))

# ========== 5. 步骤3：读取GMT文件（基础R实现，无purrr依赖） ==========
read_gmt_basic <- function(gmt_file) {
  lines <- readLines(gmt_file, encoding = "UTF-8")
  pathway_list <- list()
  
  for (line in lines) {
    parts <- strsplit(line, "\t")[[1]]
    pathway_name <- parts[1]
    genes <- parts[3:length(parts)]
    genes <- genes[genes != "" & !is.na(genes)]
    
    if (length(genes) > 0) {
      pathway_df <- data.frame(
        pathway = rep(pathway_name, length(genes)),
        gene = genes,
        stringsAsFactors = FALSE
      )
      pathway_list[[pathway_name]] <- pathway_df
    }
  }
  
  final_df <- do.call(rbind, pathway_list)
  return(final_df)
}

# 读取Hallmark通路基因
gsea_pathways <- read_gmt_basic(gmt_path)
cat(paste("✅ 成功读取", length(unique(gsea_pathways$pathway)), "个Hallmark通路\n"))

# ========== 6. 步骤4：筛选TM4核心毒理基因（原有逻辑不变） ==========
core_genes <- deg_tm4 |>
  inner_join(gsea_pathways, by = "gene") |>
  select(gene, log2FoldChange, padj, baseMean, pathway) |>
  arrange(padj) |>
  distinct(gene, .keep_all = TRUE)

cat(paste("✅ 最终筛选出 TM4 核心毒理基因：", nrow(core_genes), "个\n"))

# ========== 7. 保存所有结果文件 ==========
# 保存TM3显著差异基因（新增）
write.csv(deg_tm3, output_path_deg_tm3, row.names = FALSE, fileEncoding = "UTF-8")
cat(paste("✅ TM3显著差异基因已保存到：", output_path_deg_tm3, "\n"))

# 保存TM4显著差异基因（原有）
write.csv(deg_tm4, output_path_deg_tm4, row.names = FALSE, fileEncoding = "UTF-8")
cat(paste("✅ TM4显著差异基因已保存到：", output_path_deg_tm4, "\n"))

# 保存TM4核心毒理基因（原有）
write.csv(core_genes, output_path_core, row.names = FALSE, fileEncoding = "UTF-8")
cat(paste("✅ TM4核心毒理基因文件已保存到：", output_path_core, "\n"))

# ========== 8. 输出Top5基因预览 ==========
cat("\n=== TM3 核心显著基因 Top5 ===")
print(head(deg_tm3[, c("gene", "log2FoldChange", "padj")], 5))

cat("\n=== TM4 核心毒理基因 Top5 ===")
print(head(core_genes[, c("gene", "log2FoldChange", "padj", "pathway")], 5))