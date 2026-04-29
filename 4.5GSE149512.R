#===============================================================================
library(Seurat)
library(ggplot2)
library(scDblFinder)
library(SingleCellExperiment)
gc(full = TRUE)

# 目录 + 读取你最终的文件
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")
pbmc <- readRDS("GSE149512_发文章终极版.rds")

#=====================================
counts <- LayerData(pbmc, assay = "RNA", layer = "counts")
sce <- SingleCellExperiment(assays = list(counts = counts))

#=====================================
# 双细胞检测
#=====================================
sce <- scDblFinder(sce)

# 把结果放回 Seurat 对象
pbmc$Is_Double <- sce$scDblFinder.class
pbmc$Double_score <- sce$scDblFinder.score

# 查看结果
cat("✅ 双细胞检测结果：\n")
print(table(pbmc$Is_Double))

#=====================================
# 绘图查看
#=====================================
p1 <- DimPlot(pbmc, group.by = "Is_Double", label = TRUE) + ggtitle("Doublet Detection")
p2 <- VlnPlot(pbmc, features = c("nCount_RNA","nFeature_RNA"), group.by = "Is_Double", pt.size = 0)
print(p1)
print(p2)

#=====================================
# 过滤双细胞，得到最终干净数据
#=====================================
pbmc_final_clean <- subset(pbmc, Is_Double == "singlet")

cat("\n🎉 双细胞过滤完成！\n")
cat("过滤前细胞：", ncol(pbmc), "\n")
cat("过滤后细胞：", ncol(pbmc_final_clean), "\n")

#=====================================
# 保存最终极干净版（发文章专用）
#=====================================
saveRDS(pbmc_final_clean, "GSE149512_最终版_无双细胞_正式版.rds")