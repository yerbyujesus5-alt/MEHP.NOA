
#===============================================================================
library(Seurat)
library(dplyr)
library(ggplot2)

# 1. 固定路径 + 读取你已有的数据
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞")
pbmc <- readRDS("GSE149512_12.rds") # 读取你刚才保存的RDS
final_toxico_deg <- read.csv("171毒理基因_正常vs不育_显著差异基因.csv") # 全局差异
all_toxico_deg <- read.csv("171毒理基因_分细胞类型_显著差异基因.csv") # 分细胞差异

# 2. 定义专业配色（蓝-白-红，期刊友好）
heat_colors <- c("#3C5488", "white", "#E64B35")

#===============================================================================
# 🎨 图1：全局差异基因 正常/不育热图
#===============================================================================
if(nrow(final_toxico_deg) > 0){
  p_global <- DoHeatmap(
    pbmc,
    features = final_toxico_deg$gene,
    group.by = "FinalGroup", # 按正常/不育分组
    label = FALSE,
    size = 3
  ) +
    scale_fill_gradientn(colors = heat_colors) +
    ggtitle("全局 | 171毒理基因差异表达热图 (Normal vs NOA)") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
  
  ggsave("热图_全局_正常vs不育.pdf", p_global, width = 12, height = 8, dpi = 300)
  cat("✅ 已保存：热图_全局_正常vs不育.pdf\n")
}

#===============================================================================
# 🎨 图2：6种细胞 各自单独的 正常/不育热图（循环生成）
#===============================================================================
cell_types <- unique(all_toxico_deg$cell_type) # 获取你数据中的所有细胞类型

for (ct in cell_types) {
  # 提取当前细胞的差异基因
  cell_deg <- all_toxico_deg %>% filter(cell_type == ct)
  if(nrow(cell_deg) == 0) {
    cat(ct, "无差异基因，跳过绘图\n")
    next
  }
  
  # 提取当前细胞的Seurat对象
  sub_obj <- subset(pbmc, cell_type == ct)
  
  # 绘图
  p_cell <- DoHeatmap(
    sub_obj,
    features = cell_deg$gene,
    group.by = "FinalGroup", # 按正常/不育分组
    label = FALSE,
    size = 3
  ) +
    scale_fill_gradientn(colors = heat_colors) +
    ggtitle(paste0(ct, " | 171毒理基因差异表达热图 (Normal vs NOA)")) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"))
  
  # 保存
  file_name <- paste0("热图_", ct, "_正常vs不育.pdf")
  ggsave(file_name, p_cell, width = 10, height = 7, dpi = 300)
  cat("✅ 已保存：", file_name, "\n")
}

#===============================================================================
# 完成
#===============================================================================
cat("\n🎉 所有热图生成完成！保存在当前文件夹\n")