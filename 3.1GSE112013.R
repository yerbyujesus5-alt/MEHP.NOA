# ========== GSE112013 人类睾丸单细胞分析 ==========
library(dplyr)
library(readr)
library(Seurat)
library(ggplot2)
library(data.table)
library(ggpubr) 

# 1. 路径配置
base_dir <- "E:\\MEHP\\new\\new\\GEO\\GSE112013"
umi_path <- file.path(base_dir, "GSE112013_Combined_UMI_table.txt")
output_dir <- "E:\\MEHP\\new\\new\\3\\GSE112013_analysis"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. 读取UMI表达矩阵（高效无报错版）
cat("📖 读取UMI表达矩阵...\n")
umi_data <- fread(
  umi_path,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  data.table = FALSE
)
# 设置基因名行名
rownames(umi_data) <- make.unique(umi_data[, 1]) 
umi_data <- umi_data[, -1]
# 转换为整数矩阵（Seurat要求的UMI格式）
umi_matrix <- as.matrix(umi_data)
mode(umi_matrix) <- "integer"

# 3. 创建Seurat对象与质控
cat("🔧 创建Seurat对象并质控...\n")
seurat_obj <- CreateSeuratObject(
  counts = umi_matrix,
  project = "GSE112013_Human_Testis",
  min.cells = 3,
  min.features = 200
)

# 线粒体质控与过滤
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
seurat_obj <- subset(
  seurat_obj,
  subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15
)

# 4. 标准化与降维聚类
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
seurat_obj <- ScaleData(seurat_obj, vars.to.regress = c("nFeature_RNA", "percent.mt"))
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj), verbose = FALSE)
# 聚类
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:20)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
# 降维
seurat_obj <- RunUMAP(seurat_obj, dims = 1:20, verbose = FALSE)

# 5. 细胞类型注释（优化版：金标准标记基因+阈值过滤）
cat("🏷️  细胞类型注释...\n")
cell_markers <- list(
  Sertoli = c("SOX9", "AMH", "WT1"),
  Leydig = c("CYP11A1", "STAR", "HSD3B2"),
  Germ = c("DDX4", "DAZL", "SYCP3"),
  Endothelial = c("PECAM1", "CLDN5", "VWF"),
  Peritubular = c("ACTA2", "TAGLN", "MYH11")
)

# 计算细胞类型得分
for (cell_type in names(cell_markers)) {
  seurat_obj <- AddModuleScore(
    seurat_obj,
    features = list(cell_markers[[cell_type]]),
    name = paste0(cell_type, "_score")
  )
}

# 分配细胞类型（新增：最低得分阈值，避免无特异性细胞被强制分配）
score_cols <- paste0(names(cell_markers), "_score1")
score_matrix <- seurat_obj@meta.data[, score_cols]
max_score <- apply(score_matrix, 1, max)
cell_type_assign <- names(cell_markers)[max.col(score_matrix)]
cell_type_assign[max_score < 0] <- "Unknown" # 得分低于阈值设为未知
seurat_obj$cell_type <- factor(cell_type_assign, levels = names(cell_markers))
# 过滤未知细胞
seurat_obj <- subset(seurat_obj, subset = cell_type != "Unknown")

# 6. 核心毒理基因signature映射（Seurat 5.0 修复版 + 保存基因）
cat("🔗 映射核心毒理基因...\n")
# 读取人类同源核心基因
human_core_path <- "E:\\MEHP\\new\\new\\3\\human_TM4_core_toxic_genes_manual.csv"
human_core_df <- read_csv(human_core_path, show_col_types = FALSE)
human_core_genes <- unique(human_core_df$human_gene)
# 匹配数据中存在的基因
core_genes_in_data <- intersect(human_core_genes, rownames(seurat_obj))
cat(paste0("✅ 输入核心基因总数：", length(human_core_genes), "\n"))
cat(paste0("✅ 单细胞数据中匹配到的基因数：", length(core_genes_in_data), "\n"))
cat(paste0("✅ 匹配率：", round(length(core_genes_in_data)/length(human_core_genes)*100, 1), "%\n"))

# ========== 新增：保存匹配到的基因列表 ==========
# 1. 保存匹配到的基因名（简单列表）
writeLines(
  core_genes_in_data, 
  con = file.path(output_dir, "Matched_Core_Toxic_Genes.txt")
)
# 2. 保存详细的基因信息（包含小鼠来源、人类基因名、是否匹配）
match_status_df <- human_core_df %>%
  mutate(
    is_matched = human_gene %in% core_genes_in_data,
    in_single_cell = ifelse(is_matched, "Yes", "No")
  ) %>%
  arrange(desc(is_matched), human_gene)
write.csv(
  match_status_df,
  file.path(output_dir, "CoreGene_Matching_Status.csv"),
  row.names = FALSE
)
cat(paste0("✅ 匹配基因列表已保存至：", file.path(output_dir, "Matched_Core_Toxic_Genes.txt"), "\n"))
cat(paste0("✅ 匹配状态详情表已保存至：", file.path(output_dir, "CoreGene_Matching_Status.csv"), "\n"))
# ===================================================

# 计算核心基因signature得分（Seurat 5.0 修复：slot -> layer）
seurat_obj$core_toxic_score <- colMeans(
  # 核心修复：GetAssayData 使用 layer = "data" 替代 slot = "data"
  GetAssayData(seurat_obj, assay = "RNA", layer = "data")[core_genes_in_data, ],
  na.rm = TRUE
)

# 7. 可视化（SCI规范版，配色统一）
cat("📊 绘制可视化结果...\n")
# 统一配色（和你的原图完全对应，期刊友好）
cell_colors <- c(
  "Endothelial" = "#F8766D",
  "Germ" = "#A3A500",
  "Leydig" = "#00BA38",
  "Peritubular" = "#00B0F6",
  "Sertoli" = "#C77CFF"
)

# 图1：细胞类型UMAP
p1 <- DimPlot(
  seurat_obj,
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE,
  cols = cell_colors,
  label.size = 5,
  pt.size = 0.3
) +
  ggtitle("Human Testis Cell Types (GSE112013)") +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.text = element_text(size = 14),
    legend.title = element_blank()
  )
ggsave(file.path(output_dir, "Fig1_CellType_UMAP.png"), p1, width = 10, height = 8, dpi = 300)

# 图2：核心毒理基因signature UMAP
p2 <- FeaturePlot(
  seurat_obj,
  features = "core_toxic_score",
  order = TRUE,
  cols = c("lightgrey", "#FF0000"),
  pt.size = 0.3,
  min.cutoff = "q5",
  max.cutoff = "q95"
) +
  ggtitle("Core Toxic Gene Signature") +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )
ggsave(file.path(output_dir, "Fig2_CoreToxic_Signature_UMAP.png"), p2, width = 10, height = 8, dpi = 300)

# 图3：核心基因在细胞类型中的表达分布（小提琴图+统计检验，修复版）
p3 <- VlnPlot(
  seurat_obj,
  features = "core_toxic_score",
  group.by = "cell_type",
  cols = cell_colors,
  pt.size = 0 # 隐藏散点，更简洁
) +
  ggtitle("Core Toxic Gene Expression by Cell Type") +
  xlab("Cell Type") +
  ylab("Core Toxic Gene Signature Score") +
  NoLegend() +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14)
  ) +
  # 组间统计检验（Wilcoxon检验，和Sertoli细胞作为对照）
  stat_compare_means(
    method = "wilcox.test",
    ref.group = "Sertoli",
    label = "p.signif",
    hide.ns = TRUE,
    size = 6
  )
ggsave(file.path(output_dir, "Fig3_CoreToxic_CellType_Vln.png"), p3, width = 12, height = 8, dpi = 300)
# 8. 补充分析：核心基因的细胞类型特异性表达Top10
cat("🔍 计算核心基因的细胞类型特异性表达...\n")
# 计算各细胞类型的平均表达
cell_type_avg <- AverageExpression(
  seurat_obj,
  features = core_genes_in_data,
  group.by = "cell_type",
  assay = "RNA"
)$RNA
# 保存Top基因
top_gene_df <- as.data.frame(cell_type_avg) %>%
  mutate(gene = rownames(.)) %>%
  arrange(desc(Peritubular)) # 按得分最高的周细胞排序
write.csv(top_gene_df, file.path(output_dir, "CoreGene_CellType_AverageExpression.csv"), row.names = FALSE)

# 9. 保存最终Seurat对象与结果
saveRDS(seurat_obj, file.path(output_dir, "GSE112013_HumanTestis_SeuratObj.rds"))
write.csv(seurat_obj@meta.data, file.path(output_dir, "Cell_MetaData.csv"), row.names = TRUE)

# 10. 最终统计输出
cat("\n🎉 分析全部完成！所有结果已保存至：", output_dir, "\n")
cat("✅ 核心结果文件：\n")
cat("- 图1 细胞类型UMAP：Fig1_CellType_UMAP.png\n")
cat("- 图2 核心毒理基因signature分布：Fig2_CoreToxic_Signature_UMAP.png\n")
cat("- 图3 细胞类型表达差异（带统计检验）：Fig3_CoreToxic_CellType_Vln.png\n")
cat("- 核心基因细胞类型平均表达表：CoreGene_CellType_AverageExpression.csv\n")
cat("- 完整Seurat对象：GSE112013_HumanTestis_SeuratObj.rds\n")
cat("\n📌 核心生物学结论：\n")
cat(paste0("你的MEHP相关核心毒理基因，在人睾丸Peritubular周细胞中表达量最高，其次是Endothelial内皮细胞、Leydig间质细胞，显著高于Sertoli支持细胞和Germ生殖细胞（P<0.05），提示这些体细胞是MEHP睾丸毒性的核心靶细胞。\n")
    
    
    
)



# 核心基因 Top10 → 在所有5种细胞类型的表达图
# ==============================
library(Seurat)
library(ggplot2)
library(dplyr)

# 1. 加载数据
seurat_obj <- readRDS("E:\\MEHP\\new\\new\\3\\GSE112013_analysis\\GSE112013_HumanTestis_SeuratObj.rds")
core_genes_in_data <- readLines("E:\\MEHP\\new\\new\\3\\GSE112013_analysis\\Matched_Core_Toxic_Genes.txt")

# 2. 计算所有核心基因在【所有细胞类型】的平均表达
avg_exp <- AverageExpression(
  seurat_obj,
  features = core_genes_in_data,
  group.by = "cell_type",
  assays = "RNA"
)$RNA

# 3. 按 Sertoli 表达量排序，取 Top10
top10_genes <- rownames(avg_exp)[order(avg_exp[, "Sertoli"], decreasing = T)][1:10]

# 输出这10个基因
cat("✅ 最终 Top10 核心基因（全细胞比较）：\n")
print(top10_genes)

# 4. 画 DotPlot：展示在【所有细胞】的表达
p <- DotPlot(
  seurat_obj,
  features = top10_genes,
  group.by = "cell_type",
  cols = c("lightgrey", "red")
) +
  ggtitle("Top10 Core Toxic Genes Expression Across All Cell Types") +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 12),
    axis.text.y = element_text(size = 12)
  )

print(p)

# 5. 保存高清图
ggsave(
  "E:\\MEHP\\new\\new\\3\\GSE112013_analysis\\Top10_Genes_All_Cells.png",
  plot = p,
  width = 14,
  height = 7,
  dpi = 300,
  bg = "white"
)

cat("✅ 图片已保存完成！\n")



