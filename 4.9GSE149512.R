
library(Seurat)
library(ggplot2)
gc(full=TRUE)

# 读取数据
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")
pbmc <- readRDS("GSE149512_最终注释版.rds")
DefaultAssay(pbmc) <- "RNA"


Idents(pbmc) <- "seurat_clusters"

# 手动注释
new_cluster_ids <- c(
  "Leydig",     # 0
  "Myoid Cells",# 1
  "Germ Cells", # 2
  "Germ Cells", # 3
  "Immune Cells",#4
  "Sertoli",    #5
  "Sertoli",    #6
  "Germ Cells", #7
  "Germ Cells", #8
  "Myoid Cells",#9
  "Myoid Cells",#10
  "Endothelial",#11  ✅
  "Germ Cells", #12
  "Germ Cells", #13
  "Germ Cells", #14
  "Germ Cells", #15
  "Immune Cells",#16
  "Germ Cells", #17
  "Immune Cells",#18
  "Myoid Cells",#19
  "Leydig",     #20
  "Myoid Cells",#21
  "Sertoli"     #22
)

# 应用注释
names(new_cluster_ids) <- levels(pbmc)
pbmc <- RenameIdents(pbmc, new_cluster_ids)
pbmc$cell_type <- Idents(pbmc)


#===============================================================================
pdf("最终_6类细胞_无报错版.pdf", width=14, height=10)
DimPlot(
  object = pbmc,
  reduction = "umap",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.2
) +
  NoAxes() +
  theme_bw() +
  ggtitle("Human Testis 6 Core Cell Types") +
  # ✅ 正确位置：强制显示所有细胞类型（包含Endothelial）
  scale_color_brewer(palette = "Set3", drop = FALSE) 
dev.off()

# 查看结果（一定会显示6种细胞！）
table(pbmc$cell_type)

# 保存最终正确文件
saveRDS(pbmc, "GSE149512_FIXED_FINAL.rds")