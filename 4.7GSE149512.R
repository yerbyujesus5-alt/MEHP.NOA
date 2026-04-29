
#===============================================================================
library(Seurat)
library(ggplot2)
library(harmony)
gc(full=TRUE)

# 1. 读取干净数据
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")
pbmc <- readRDS("GSE149512_最终版_无双细胞_正式版.rds")
DefaultAssay(pbmc) <- "RNA"

# 2. 标准流程（无任何跳步）
pbmc <- NormalizeData(pbmc)
pbmc <- FindVariableFeatures(pbmc)
pbmc <- ScaleData(pbmc)

# 3. 手动运行PCA（必须！）
pbmc <- RunPCA(pbmc, verbose = FALSE)

# 4. 选择维度
pcs <- 1:30

# ===================== =====================
pbmc <- RunHarmony(
  object = pbmc,
  group.by.vars = "orig.ident"  
)
# ==================================================================================

# 5. 降维聚类（基于Harmony）
pbmc <- FindNeighbors(pbmc, reduction = "harmony", dims = pcs)
pbmc <- FindClusters(pbmc, resolution = 0.6)
pbmc <- RunUMAP(pbmc, reduction = "harmony", dims = pcs)


p1 <- DimPlot(pbmc, label=TRUE) + ggtitle("Clusters")
p2 <- DimPlot(pbmc, group.by="orig.ident") + ggtitle("Sample Mixing")

print(p1 + p2)

# 7. 保存
saveRDS(pbmc, "Final_Cluster_BatchCorrected.rds")