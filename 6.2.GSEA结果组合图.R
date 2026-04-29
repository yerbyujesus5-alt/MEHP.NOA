library(dplyr)
library(ggplot2)

#===============================================================================
# 1. 路径设置
#===============================================================================
output_path <- "E:/MEHP/new/new/GSEA"  # 你的GSEA结果根目录
cell_types_needed <- c("Leydig", "Myoid Cells")  # 指定要组合的细胞类型

#===============================================================================
# 2. 自动读取并合并这两个细胞类型的 GSEA 结果
#===============================================================================
combined_res <- data.frame()

for (ct in cell_types_needed) {
  cell_dir <- file.path(output_path, ct)
  
  # 优先找 KEGG，若没有则找 GO BP
  kegg_file <- list.files(cell_dir, pattern = "^GSEA_KEGG_.*\\.csv$", full.names = TRUE)
  go_file <- list.files(cell_dir, pattern = "^GSEA_GO_BP_.*\\.csv$", full.names = TRUE)
  
  if (length(kegg_file) > 0) {
    df <- read.csv(kegg_file[1]) %>% mutate(Type = "KEGG", CellType = ct)
  } else if (length(go_file) > 0) {
    df <- read.csv(go_file[1]) %>% mutate(Type = "GO-BP", CellType = ct)
  } else {
    next
  }
  combined_res <- rbind(combined_res, df)
}

# 筛选显著 (p.adjust < 0.05)
combined_res_sig <- combined_res %>% filter(p.adjust < 0.05)

if (nrow(combined_res_sig) == 0) {
  stop("❌ 未找到显著富集结果 (p.adjust < 0.05)")
}

# 为了绘图美观，重新调整因子水平
combined_res_sig <- combined_res_sig %>% 
  arrange(CellType, NES) %>%
  mutate(Description = factor(Description, levels = unique(Description)))

#===============================================================================
# 3. 绘制组合图
#===============================================================================
p <- ggplot(combined_res_sig, aes(Description, NES, fill = NES > 0)) +
  geom_col(color = "black", linewidth = 0.3) +
  geom_text(aes(label = round(NES, 2)), hjust = ifelse(combined_res_sig$NES > 0, 1.2, -0.2), size = 3.5) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "#E64B35", "FALSE" = "#3C5488"), guide = "none") +
  facet_wrap(~CellType, scales = "free_y", ncol = 1) + # 按细胞类型分面
  labs(x = NULL, y = "Normalized Enrichment Score (NES)", 
       title = "GSEA Enrichment Results (Leydig & Myoid Cells)") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.y = element_text(size = 10),
    strip.text = element_text(size = 12, face = "bold") # 分面标题加粗
  )

# 保存图片
output_plot <- file.path(output_path, "Combined_GSEA_Leydig_Myoid.pdf")
ggsave(output_plot, p, width = 10, height = 6, dpi = 300)

cat("✅ 组合图已保存至：", output_plot, "\n")
print(p)