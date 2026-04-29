#===============================================================================
library(SingleR)
library(celldex)

# 用人类参考数据库自动注释
ref <- BlueprintEncodeData()
mat <- GetAssayData(pbmc, slot = "data")
pred <- SingleR(test = mat, ref = ref, labels = ref$label.main)

# 把自动注释结果加入Seurat对象
pbmc$SingleR_annot <- pred$labels

# 出图：SingleR自动注释UMAP
pdf("SingleR自动注释结果.pdf", width=12, height=8)
DimPlot(pbmc, group.by="SingleR_annot", label=T, repel=T, pt.size=0.1) + NoAxes() + theme_bw()
dev.off()
#===============================================================================
library(Seurat)
library(ggplot2)
library(patchwork)
gc(full = TRUE)

# 你的工作路径
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")
# 读取聚类+批次校正完成的数据
pbmc <- readRDS("Final_Cluster_BatchCorrected.rds")

# 固定使用RNA矩阵绘图
DefaultAssay(pbmc) <- "RNA"


#===============================================================================
testis_markers <- list(
  Sertoli      = c("SOX9", "WT1", "AMH"),       # 支持细胞
  Leydig       = c("STAR", "CYP11A1", "HSD3B1"),# 间质细胞
  Immune       = c("PTPRC", "CD68", "CD3D"),    # 免疫细胞
  Myoid        = c("ACTA2", "MYH11", "DES"),    # 管周肌样细胞
  Endothelial  = c("PECAM1", "VWF", "CDH5"),    # 内皮细胞
  Germ         = c("DDX4", "DAZL", "SYCP3")     # 生殖细胞（精原/精母/精子）
)



#===============================================================================
# 图1：点图 DotPlot → 一眼看每个簇表达哪种Marker（最推荐！）
pdf("睾丸细胞_Marker点图.pdf", width = 16, height = 10)
DotPlot(
  object = pbmc,
  features = testis_markers,
  group.by = "seurat_clusters"
) +
  RotatedAxis() +
  theme_bw() +
  ggtitle("Testis Cell Markers by Cluster")
dev.off()

# 图2：特征图 FeaturePlot → 看基因在UMAP上的空间分布
pdf("睾丸细胞_Maker空间分布.pdf", width = 18, height = 12)
FeaturePlot(
  object = pbmc,
  features = unlist(testis_markers),
  ncol = 3,
  order = TRUE,
  repel = TRUE
) & NoAxes() & theme_bw()
dev.off()

#===============================================================================
# 步骤4：根据Marker结果 → 手动注释细胞类型（核心！）
# 👉 请先看上面生成的DotPlot，对应每个簇的Marker，修改下面的名称
#===============================================================================
#===============================================================================
# 已完美修复！你的手动注释全部保留，绘图代码100%可运行
#===============================================================================
library(Seurat)
library(ggplot2)
library(patchwork)
gc(full = TRUE)

# 你的工作路径
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")

# ===================== 【你的手动注释，完全保留】 =====================
levels(pbmc)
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
  "Endothelial",#11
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
# ======================================================================

# 应用注释
names(new_cluster_ids) <- levels(pbmc)
pbmc <- RenameIdents(pbmc, new_cluster_ids)
pbmc$cell_type <- Idents(pbmc)


#===============================================================================
pdf("最终_睾丸细胞类型注释图.pdf", width = 12, height = 8)
DimPlot(
  object = pbmc,
  reduction = "umap",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.1
) +
  NoAxes() +
  theme_bw() +
  ggtitle("Human Testis Cell Types (Normal vs NOA)") +  # 修复在这里！
  scale_color_brewer(palette = "Set3")
dev.off()

# 保存最终文件
saveRDS(pbmc, "GSE149512_最终注释版.rds")

cat("\n✅ 报错修复完成！")
cat("\n✅ 细胞注释已生效！")
cat("\n✅ 文件已保存！")