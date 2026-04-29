
#===============================================================================
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork) # 拼图专用包

# 1. 固定路径 + 读取数据
setwd("E:\\MEHP\\new\\new\\BINGLI\\手动单细胞\\不放款")
pbmc <- readRDS("GSE149512_12.rds") 
final_toxico_deg <- read.csv("171毒理基因_正常vs不育_显著差异基因.csv") 
all_toxico_deg <- read.csv("171毒理基因_分细胞类型_显著差异基因.csv") 

# 2. 期刊配色
heat_colors <- c("#3C5488", "white", "#E64B35")

#===============================================================================
# 🎨 图1：全局差异基因热图（不变）
#===============================================================================
if(nrow(final_toxico_deg) > 0){
  p_global <- DoHeatmap(
    pbmc,
    features = final_toxico_deg$gene,
    group.by = "FinalGroup",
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
# 🎨 图2：6种细胞热图 + 自动拼接组合大图
#===============================================================================
cell_types <- unique(all_toxico_deg$cell_type)
plot_list <- list() # 建立空列表，存储所有细胞热图

for (i in seq_along(cell_types)) {
  ct <- cell_types[i]
  cell_deg <- all_toxico_deg %>% filter(cell_type == ct)
  
  if(nrow(cell_deg) == 0) {
    cat(ct, "无差异基因，跳过\n")
    next
  }
  
  # 绘图
  sub_obj <- subset(pbmc, cell_type == ct)
  p_cell <- DoHeatmap(
    sub_obj,
    features = cell_deg$gene,
    group.by = "FinalGroup",
    label = FALSE,
    size = 2.5
  ) +
    scale_fill_gradientn(colors = heat_colors) +
    ggtitle(ct) + # 简化标题，组合图更美观
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
      legend.position = "none" # 组合图隐藏重复图例
    )
  
  # 保存单独图
  file_name <- paste0("热图_", ct, "_正常vs不育.pdf")
  ggsave(file_name, p_cell, width = 10, height = 7, dpi = 300)
  cat("✅ 已保存：", file_name, "\n")
  
  # 把图片存入列表
  plot_list[[i]] <- p_cell
}

#===============================================================================
# 🎁 核心新增：6种细胞热图 → 拼接成1张组合大图
#===============================================================================
if(length(plot_list) > 0){
  # 拼图：2列布局，自动排版
  combined_plot <- wrap_plots(plot_list, ncol = 2) +
    plot_annotation(
      title = "171毒理基因差异表达热图 (Normal vs NOA)",
      theme = theme(
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
      )
    )
  
  # 保存组合大图
  ggsave("热图_6种细胞组合大图.pdf", combined_plot, 
         width = 18, height = 24, # 适配6张图尺寸
         dpi = 300)
  
  cat("\n✅ 已保存：热图_6种细胞组合大图.pdf\n")
}

#===============================================================================
# 完成
#===============================================================================
cat("\n🎉 全部完成！\n")
cat("1. 全局热图 ✅\n")
cat("2. 细胞单独热图 ✅\n")
cat("3. 6种细胞组合大图 ✅\n")