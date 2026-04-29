# 1. 安装必需包（第一次运行安装，以后不用装）
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("scDblFinder", update = FALSE)


#===============================================================================
library(Seurat)
library(scDblFinder)
library(SingleCellExperiment)
gc(full = TRUE)

setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")
pbmc_final <- readRDS("GSE149512_GPL27644_成人正常vsNOA_最终版.rds")

# ===================== 【核心修复】手动提取counts，避开V5层报错 =====================
# 强制使用原始RNA counts（无双细胞检测必须用原始counts）
counts <- LayerData(pbmc_final, assay = "RNA", layer = "counts")
sce <- SingleCellExperiment(assays = list(counts = counts))

# ===================== 自动检测双细胞 =====================
sce <- scDblFinder(sce)

# ===================== 把结果放回Seurat对象 =====================
pbmc_final$Doublet <- sce$scDblFinder.class
cat("✅ 双细胞检测结果：\n")
print(table(pbmc_final$Doublet))

# ===================== 过滤双细胞（保留单细胞） =====================
pbmc_clean_final <- subset(pbmc_final, Doublet == "singlet")

# ===================== 最终结果展示 =====================
cat("\n==========================\n")
cat("✅ 质控全部完成！\n")
cat("过滤前细胞：", ncol(pbmc_final), "\n")
cat("过滤后细胞：", ncol(pbmc_clean_final), "\n")
cat("移除双细胞：", ncol(pbmc_final) - ncol(pbmc_clean_final), "\n")
cat("==========================\n")

# ===================== 保存【发文章专用最终RDS】 =====================
saveRDS(pbmc_clean_final, "GSE149512_最终版_质控完成_无双细胞.rds")

cat("\n🎉 全部完成！这是你最干净的数据！\n")