#===============================================================================
#  4组GO富集分析（Leydig/Sertoli/Myoid/小鼠）
#  ✅ 路径：E:\MEHP\new\new\GO.KEGG\0.5新\合并
#  ✅ 核心逻辑：人3种病理细胞合并 → 与小鼠取交集（共有通路）
#===============================================================================
# 加载包
library(tidyverse)
library(ggplot2)
library(patchwork)
library(VennDiagram)
library(gridExtra)

#==================== 1. 固定路径 ====================
setwd("E:/MEHP/new/new/GO.KEGG/0.5新/合并")

#==================== 2. 批量读取4个GO文件 ====================
go_files <- list(
  Leydig       = "Leydig.GO.txt",
  Sertoli      = "Sertoli.GO.txt",
  Myoid        = "Myoid.Cells.GO.txt",
  MUS_mouse    = "MUS.GO.txt"
)

# 批量读取 + 筛选显著富集(p.adjust<0.05) + 添加分组
go_list <- map(names(go_files), function(group){
  file <- go_files[[group]]
  df <- read.delim(file, sep = "\t", header = T, check.names = F)
  if(nrow(df) == 0) return(NULL)
  df <- df %>% filter(p.adjust < 0.05) %>% mutate(Group = group)
  return(df)
})
names(go_list) <- names(go_files)
go_list <- purrr::discard(go_list, is.null) # 移除空列表

# 合并所有GO结果
go_all <- bind_rows(go_list)
if(nrow(go_all) == 0) stop("❌ 没有找到显著富集结果 (p.adjust < 0.05)")

#==================== 3. 保存合并总表 ====================
write.csv(go_all, "4组GO富集_合并显著结果.csv", row.names = F)
cat("✅ 合并完成：4组GO富集_合并显著结果.csv\n")

#===============================================================================
# 4. 核心绘图1：4组 全通路(BP/CC/MF) 分组气泡图
#===============================================================================
go_plot1 <- go_all %>%
  group_by(Group, ONTOLOGY) %>%
  arrange(p.adjust) %>%
  slice_head(n=10) %>% ungroup()

n_pathways1 <- n_distinct(go_plot1$Description)
height1 <- max(8, n_pathways1 * 0.15 + 3) 
width1 <- 14

pdf("4组GO_全通路分组气泡图.pdf", width=width1, height=height1)
ggplot(go_plot1, aes(x=Group, y=Description)) +
  geom_point(aes(size=Count, color=-log10(p.adjust))) +
  scale_color_gradient(low="#377EB8", high="#E41A1C") +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  theme_bw(base_size=11) +
  theme(axis.text.y = element_text(size=9),
        axis.text.x = element_text(angle=45, hjust=1, size=10),
        strip.text.y = element_text(angle = 0, hjust = 0, face = "bold", size=12)) +
  labs(x="分组", y="GO Term", color="-log10(P.adjust)", size="基因数") +
  ggtitle("睾丸细胞GO富集（Leydig/Sertoli/Myoid/小鼠）")
dev.off()
cat("✅ 绘图完成：4组GO_全通路分组气泡图.pdf\n")

#===============================================================================
# 5. 核心绘图2：人3种睾丸细胞 全通路热图
#===============================================================================
go_cell3 <- go_all %>%
  filter(Group %in% c("Leydig","Sertoli","Myoid")) %>%
  group_by(Group, ONTOLOGY) %>%
  arrange(p.adjust) %>%
  slice_head(n=8) %>% ungroup()

n_pathways2 <- n_distinct(go_cell3$Description)
height2 <- max(7, n_pathways2 * 0.18 + 2)

pdf("人3种睾丸细胞_GO全通路富集热图.pdf", width=10, height=height2)
ggplot(go_cell3, aes(x=Group, y=Description)) +
  geom_tile(aes(fill=-log10(p.adjust)), color="white", linewidth=0.2) +
  scale_fill_gradient(low="white", high="#E41A1C") +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  theme_minimal(base_size=11) +
  theme(axis.text.y = element_text(size=10),
        strip.text.y = element_text(angle = 0, hjust = 0, face = "bold")) +
  labs(fill="-log10(P.adjust)", title="人睾丸3种细胞 特异GO通路 (BP/CC/MF)")
dev.off()
cat("✅ 绘图完成：人3种睾丸细胞_GO全通路富集热图.pdf\n")

#===============================================================================
# 6. 批量输出单组GO气泡图
#===============================================================================
walk(names(go_list), function(g){
  go_tmp <- go_list[[g]] %>%
    group_by(ONTOLOGY) %>%
    arrange(p.adjust) %>% 
    slice_head(n=10) %>% ungroup()
  
  if(nrow(go_tmp) == 0) return(NULL)
  n_p <- n_distinct(go_tmp$Description)
  h <- max(6, n_p * 0.2 + 2)
  
  p <- ggplot(go_tmp, aes(x=GeneRatio, y=Description)) +
    geom_point(aes(size=Count, color=-log10(p.adjust))) +
    scale_color_gradient(low="#66C2A5", high="#FC8D59") +
    facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
    theme_bw() + 
    theme(strip.text.y = element_text(angle = 0, hjust = 0, face = "bold")) +
    ggtitle(paste0(g,"_GO全通路富集 (BP/CC/MF)"))
  
  ggsave(paste0("GO_",g,"_单组全通路气泡图.pdf"), p, width=10, height=h)
})
cat("✅ 批量单组图完成\n")

#===============================================================================
# 🎯 【你要的核心】人病理(3细胞合并) ↔ 小鼠 共有通路分析
#===============================================================================
cat("\n📊 开始分析：人病理3细胞合并 × 小鼠 共有通路...\n")

# 1. 提取人3种细胞的所有GO通路（合并去重）
human_terms <- go_all %>% 
  filter(Group %in% c("Leydig","Sertoli","Myoid")) %>% 
  pull(Description) %>% unique()

# 2. 提取小鼠的GO通路
mouse_terms <- go_all %>% 
  filter(Group == "MUS_mouse") %>% 
  pull(Description) %>% unique()

# 3. 构建2组列表（人 vs 小鼠）
human_mouse_list <- list(
  Human_Pathology = human_terms,
  Mouse = mouse_terms
)

# 4. 绘制【人-小鼠】交集维恩图
venn.diagram(
  x = human_mouse_list,
  filename = "GO_人病理_vs_小鼠_交集维恩图.png",
  fill = c("#E64B35", "#3C5488"),
  alpha = 0.6,
  cat.cex = 1.2,
  main = "GO通路交集：人病理(3细胞) vs 小鼠",
  main.cex = 1.3
)

# 5. 提取【人 ↔ 小鼠 共有通路】
common_human_mouse <- intersect(human_terms, mouse_terms)

if(length(common_human_mouse) > 0){
  # 提取共有通路的完整富集信息
  common_go <- go_all %>% 
    filter(Description %in% common_human_mouse) %>% 
    arrange(ONTOLOGY, p.adjust)
  
  # 保存共有通路表格
  write.csv(common_go, "GO_人病理_vs_小鼠_共有通路.csv", row.names = F)
  cat("✅ 已保存：GO_人病理_vs_小鼠_共有通路.csv\n")
  
  # 6. 绘制【共有通路富集热图】（文章核心图）
  pdf("GO_人病理_vs_小鼠_共有通路热图.pdf", 
      width=11, height=length(common_human_mouse)*0.3+3)
  ggplot(common_go, aes(x=Group, y=Description)) +
    geom_tile(aes(fill=-log10(p.adjust)), color="white", linewidth=0.3) +
    scale_fill_gradient(low="white", high="#E41A1C") +
    facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
    theme_bw(base_size=11) +
    theme(axis.text.y = element_text(size=10, face="bold"),
          strip.text.y = element_text(angle=0, face="bold", size=12)) +
    labs(fill="-log10(P.adjust)",
         title="GO富集：人病理(3细胞)与小鼠共有通路",
         x="分组", y="共有GO Term")
  dev.off()
  cat("✅ 绘图完成：GO_人病理_vs_小鼠_共有通路热图.pdf\n")
  
} else {
  cat("ℹ️ 未找到人病理与小鼠的共有GO通路\n")
}

#===============================================================================
# 完成
#===============================================================================
cat("\n🎉 全部分析完成！")
cat("\n📁 路径：E:/MEHP/new/new/GO.KEGG/0.5新/合并")
cat("\n🎯 新增：人-小鼠交集维恩图 + 共有通路热图 + 表格\n")



#===============================================================================
# 🎯 【修复版】人病理(3细胞合并) ↔ 小鼠 共有通路分析
#===============================================================================
cat("\n📊 开始分析：人病理3细胞合并 × 小鼠 共有通路...\n")

# 1. 提取人3种细胞的所有GO通路（合并去重）
human_terms <- go_all %>% 
  filter(Group %in% c("Leydig","Sertoli","Myoid")) %>% 
  pull(Description) %>% unique()

# 2. 提取小鼠的GO通路
mouse_terms <- go_all %>% 
  filter(Group == "MUS_mouse") %>% 
  pull(Description) %>% unique()

# 3. 构建2组列表（人 vs 小鼠）
human_mouse_list <- list(
  Human_Pathology = human_terms,
  Mouse = mouse_terms
)

# 4. 绘制【人-小鼠】交集维恩图
venn.diagram(
  x = human_mouse_list,
  filename = "GO_人病理_vs_小鼠_交集维恩图.png",
  fill = c("#E64B35", "#3C5488"),
  alpha = 0.6,
  cat.cex = 1.2,
  main = "GO通路交集：人病理(3细胞) vs 小鼠",
  main.cex = 1.3
)

# 5. 提取【人 ↔ 小鼠 共有通路】
common_human_mouse <- intersect(human_terms, mouse_terms)

if(length(common_human_mouse) > 0){
  # 提取共有通路的完整富集信息
  common_go <- go_all %>% 
    filter(Description %in% common_human_mouse) %>% 
    arrange(ONTOLOGY, p.adjust)
  
  # 保存共有通路表格
  write.csv(common_go, "GO_人病理_vs_小鼠_共有通路.csv", row.names = F)
  cat("✅ 已保存：GO_人病理_vs_小鼠_共有通路.csv\n")
  
  # ====================== 修复：固定尺寸热图（零报错） ======================
  pdf("GO_人病理_vs_小鼠_共有通路热图.pdf", width=12, height=10)
  p <- ggplot(common_go, aes(x=Group, y=Description)) +
    geom_tile(aes(fill=-log10(p.adjust)), color="white", linewidth=0.5) +
    scale_fill_gradient(low="white", high="#E41A1C") +
    facet_grid(ONTOLOGY ~ ., scales="free", space="free") +
    theme_bw() +
    theme(axis.text.y = element_text(size=9, face="bold"),
          axis.text.x = element_text(angle=45, hjust=1),
          strip.text = element_text(face="bold", size=10)) +
    labs(fill="-log10(P.adjust)",
         title="Human Pathology vs Mouse - Shared GO Terms",
         x="Group", y="GO Term")
  print(p)
  dev.off()
  cat("✅ 绘图完成：GO_人病理_vs_小鼠_共有通路热图.pdf\n")
  
} else {
  cat("ℹ️ 未找到人病理与小鼠的共有GO通路\n")
}