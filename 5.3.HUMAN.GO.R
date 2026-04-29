#引用包
library("clusterProfiler")
library("org.Hs.eg.db")
library("enrichplot")
library("ggplot2")
library(dplyr)

pvalueFilter=0.05         #p值过滤条件
qvalueFilter=0.05         #矫正后的p值过滤条件

#===============================================================================
# 路径设置：Myoid Cells
#===============================================================================
setwd("E:\\MEHP\\new\\new\\GO.KEGG\\0.5新\\Leydig")             
rt=read.table("id.txt",sep="\t",header=T,check.names=F)     
rt=rt[is.na(rt[,"entrezID"])==F,]                           
gene=rt$entrezID

colorSel="qvalue"
if(qvalueFilter>0.05){
  colorSel="pvalue"
}

#GO富集分析
kk=enrichGO(gene = gene,OrgDb = org.Hs.eg.db, pvalueCutoff =1, qvalueCutoff = 1, ont="all", readable =T)

#===============================================================================
# 1. 筛选所有显著条目并保存
#===============================================================================
# 提取完整结果
full_res <- as.data.frame(kk)

# 按显著条件过滤 (p < 0.05 & q < 0.05)
full_res_sig <- full_res[(full_res$pvalue < pvalueFilter & full_res$qvalue < qvalueFilter), ]

# 如果没有显著结果，停止
if(nrow(full_res_sig) == 0) stop("❌ 没有显著富集的通路 (p.adjust < 0.05)")

# 保存所有显著结果
write.table(full_res_sig, file="GO.txt", sep="\t", quote=F, row.names = F) 
cat("✅ 已保存所有显著结果至：GO.txt (共", nrow(full_res_sig), "条)\n")

# 将所有显著结果回传给 kk 对象用于绘图 (不再筛选 Top10)
kk@result <- full_res_sig

# 定义显示数目为所有显著条目
showNum = nrow(full_res_sig)

#===============================================================================
# 2. 动态计算图片尺寸
#===============================================================================
# 计算每个 Ontology 的条目数，用于估算高度
n_bp <- sum(full_res_sig$ONTOLOGY == "BP")
n_cc <- sum(full_res_sig$ONTOLOGY == "CC")
n_mf <- sum(full_res_sig$ONTOLOGY == "MF")
total_pathways <- nrow(full_res_sig)

# 动态高度公式：基础高度 + (总条目数 * 每一条目占用高度)
# 每一条目约占 0.12 ~ 0.15 inches 比较美观
height_calc <- 6 + total_pathways * 0.15 
width_calc <- 10 # 宽度通常固定或微调

cat("📊 显著通路统计：BP(", n_bp, ") / CC(", n_cc, ") / MF(", n_mf, ")\n")
cat("🖼️  图片尺寸设置：Width =", width_calc, "in / Height =", round(height_calc, 1), "in\n")

#===============================================================================
# 3. 绘图 (绘制所有显著条目 + 自动尺寸)
#===============================================================================
#柱状图
pdf(file="GO.barplot.pdf", width = width_calc, height = height_calc)
bar=barplot(kk, drop = TRUE, showCategory = showNum, split="ONTOLOGY", color = colorSel) + 
  facet_grid(ONTOLOGY~., scale='free') +
  ggtitle("GO Enrichment (All Significant Terms)")
print(bar)
dev.off()
cat("✅ 柱状图完成：GO.barplot.pdf\n")

#气泡图
pdf(file="GO.bubble.pdf", width = width_calc, height = height_calc)
bub=dotplot(kk, showCategory = showNum, orderBy = "GeneRatio", split="ONTOLOGY", color = colorSel) + 
  facet_grid(ONTOLOGY~., scale='free') +
  ggtitle("GO Enrichment (All Significant Terms)")
print(bub)
dev.off()
cat("✅ 气泡图完成：GO.bubble.pdf\n")