#===============================================================================
library(Seurat)
library(ggplot2)
library(dplyr)

# ===================== 1. 环境初始化 =====================
gc(full = TRUE, reset = TRUE)
options(future.globals.maxSize = Inf)
options(warn = -1)
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")

# 读取毛坯RDS
pbmc <- readRDS("GSE149512_基础毛坯版.rds")
cat("✅ 毛坯数据读取完成 | 总细胞数：", ncol(pbmc), "\n")

# ===================== 2. 【核心修复】用 LZ 样本名匹配 =====================
# 官方文档对应关系：
# GPL27644 成人正常：LZ007 (Adult_2), LZ013 (Adult_3), LZ014 (Adult_4), LZ015 (Adult_5)
# GPL27644 成人NOA：LZ004 (KS_1), LZ010 (KS_2), LZ012 (KS_3), LZ017 (iNOA_1), LZ018 (iNOA_2), LZ019 (iNOA_3)

pbmc$FinalGroup <- case_when(
  pbmc$orig.ident %in% c("LZ007", "LZ013", "LZ014", "LZ015") ~ "Normal",
  pbmc$orig.ident %in% c("LZ004", "LZ010", "LZ012", "LZ017", "LZ018", "LZ019") ~ "NOA",
  TRUE ~ "Excluded"
)

# 筛选：仅保留 Normal 和 NOA
pbmc_filtered <- subset(pbmc, FinalGroup %in% c("Normal", "NOA"))

# 验证筛选结果
cat("\n✅ 筛选完成！\n")
cat("保留的样本：\n")
print(unique(pbmc_filtered$orig.ident))
cat("\n分组统计：\n")
print(table(pbmc_filtered$FinalGroup))
cat("总保留细胞数：", ncol(pbmc_filtered), "\n")

# ===================== 3. 质控过滤 =====================
pbmc_clean <- subset(
  pbmc_filtered,
  subset = nFeature_RNA > 200 & nFeature_RNA < 6000 &
    nCount_RNA < 30000 & percent.mt < 20
)
cat("\n✅ 质控完成 | 最终有效细胞数：", ncol(pbmc_clean), "\n")

# ===================== 4. 标准化+降维+轻量批次校正 =====================
pbmc_final <- SCTransform(
  pbmc_clean,
  vars.to.regress = c("percent.mt"),
  vst.flavor = "v2",
  verbose = FALSE
) %>%
  RunPCA(npcs = 50, verbose = FALSE) %>%
  RunHarmony(
    group.by.vars = "orig.ident",
    assay = "SCT",
    reduction.use = "pca",
    dims.use = 1:30,
    max.iter.harmony = 50,
    verbose = FALSE
  ) %>%
  FindNeighbors(reduction = "harmony", dims = 1:30, verbose = FALSE) %>%
  FindClusters(resolution = 0.8, verbose = FALSE) %>%
  RunUMAP(reduction = "harmony", dims = 1:30, n.neighbors = 30, min.dist = 0.1, verbose = FALSE)

# ===================== 5. 可视化 =====================
p1 <- DimPlot(pbmc_final, group.by = "orig.ident") + ggtitle("Sample Mixing")
p2 <- DimPlot(pbmc_final, group.by = "FinalGroup", cols = c("Normal"="#2196F3","NOA"="#F44336")) + ggtitle("Normal vs NOA")
p3 <- DimPlot(pbmc_final, label=T, repel=T, label.box=T) + ggtitle("Cell Clusters")

ggsave("01_样本混合.pdf", p1, width=10, height=8)
ggsave("02_正常vsNOA.pdf", p2, width=10, height=8)
ggsave("03_细胞分群.pdf", p3, width=10, height=8)

# ===================== 6. 保存 =====================
saveRDS(pbmc_final, "GSE149512_GPL27644_成人正常vsNOA_最终版.rds")
cat("\n🎉 全部完成！\n")