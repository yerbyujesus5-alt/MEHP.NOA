# ===================== 1. 安装&加载包（自动修复旧包报错） =====================
if (!requireNamespace("BiocManager", quietly =TRUE)) install.packages("BiocManager")

# 卸载旧包 + 安装最新版
if ("org.Mm.eg.db" %in% installed.packages()) remove.packages("org.Mm.eg.db")
BiocManager::install(c("clusterProfiler","org.Mm.eg.db","pathview","ggplot2"), update = TRUE, ask = FALSE)

# 加载
library(clusterProfiler)
library(org.Mm.eg.db)
library(pathview)
library(ggplot2)

# ===================== 2. 读取你的基因文件（已填好你的路径！） =====================
# 你的文件：E:\\MEHP\\new\\new\\GG\\mus.274.txt
gene_list <- read.table("E:/MEHP/new/new/GG/mus.274.txt", header = F, stringsAsFactors = F)
mouse_genes <- as.vector(gene_list$V1)

cat("读取基因数：", length(mouse_genes), "\n")

# ===================== 3. ID转换 =====================
gene_id <- bitr(geneID = mouse_genes,
                fromType = "SYMBOL",
                toType = "ENTREZID",
                OrgDb = org.Mm.eg.db)
gene_id <- na.omit(gene_id)
cat("成功注释基因数：", nrow(gene_id), "\n")

# ===================== 4. GO富集分析 =====================
go <- enrichGO(gene = gene_id$ENTREZID,
               OrgDb = org.Mm.eg.db,
               keyType = "ENTREZID",
               ont = "ALL",
               pAdjustMethod = "BH",
               qvalueCutoff = 0.05)

# ===================== 5. KEGG通路分析（小鼠：mmu） =====================
kegg <- enrichKEGG(gene = gene_id$ENTREZID,
                   organism = "mmu",
                   pvalueCutoff = 0.05)

# ===================== 6. 绘图（已修复！） =====================
# GO气泡图
if(nrow(go@result) > 0){
  p1 <- dotplot(go, showCategory = 15, title = "小鼠GO富集分析")
  print(p1)
}

# KEGG气泡图
if(nrow(kegg@result) > 0){
  p2 <- dotplot(kegg, showCategory = 15, title = "小鼠KEGG通路分析")
  print(p2)
}

# ===================== 7. 保存结果到你的文件夹 =====================
write.csv(as.data.frame(go), "E:/MEHP/new/new/小鼠GO富集结果.csv", row.names = FALSE)
write.csv(as.data.frame(kegg), "E:/MEHP/new/new/小鼠KEGG结果.csv", row.names = FALSE)

cat("✅ 分析全部完成！结果保存在：E:\\MEHP\\new\\new\\")



# ===================== 基于CSV绘图：人类GO + KEGG =====================
library(ggplot2)
library(dplyr)

# 1. 读取你生成的CSV文件（路径完全匹配你的文件夹）
go_csv <- read.csv("E:/MEHP/new/new/GG/小鼠GO富集结果.csv", stringsAsFactors = F)
kegg_csv <- read.csv("E:/MEHP/new/new/GG/小鼠KEGG结果.csv", stringsAsFactors = F)

# ===================== 图1：GO富集气泡图（论文版） =====================
if(nrow(go_csv) > 0){
  go_plot <- go_csv %>%
    filter(p.adjust < 0.05) %>%
    group_by(ONTOLOGY) %>%
    slice_head(n=8) %>%
    ggplot(aes(x=-log10(p.adjust), y=reorder(Description, -log10(p.adjust)))) +
    geom_point(aes(size=Count, color=ONTOLOGY), alpha=0.8) +
    labs(title="MUS.GO", x="-log10(校正P值)", y="GO功能") +
    theme_bw() + theme(plot.title=element_text(hjust=0.5))
  print(go_plot)
  ggsave("E:/MEHP/new/new/GG/MUS.GO气泡图.png", go_plot, width=10, height=8, dpi=300)
}

# ===================== 图2：KEGG通路条形图（论文版） =====================
if(nrow(kegg_csv) > 0){
  kegg_plot <- kegg_csv %>%
    filter(p.adjust < 0.05) %>%
    slice_head(n=10) %>%
    ggplot(aes(x=reorder(Description, -log10(p.adjust)), y=-log10(p.adjust), fill=Count)) +
    geom_col(alpha=0.7) +
    coord_flip() +
    labs(title="MUS.KEGG", x="通路名称", y="-log10(校正P值)") +
    theme_bw() + theme(plot.title=element_text(hjust=0.5))
  print(kegg_plot)
  ggsave("E:/MEHP/new/new/GG/MUS.KEGG条形图.png", kegg_plot, width=10, height=6, dpi=300)
}

cat("✅ 绘图完成！图片保存在：E:/MEHP/new/new/GG/")