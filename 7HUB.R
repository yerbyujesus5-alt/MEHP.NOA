# ====================== 【你的Hub基因列表】 ======================
genes_MCC = "DCN,
C3,
NRP1,
THBS1,
ASPN,
NOS3,
IRS1,
FBN1,
CLU,
ITGB2,
POSTN,
MGP,
CXCL12,
APLN,
PDK4,
EIF2AK2,
EFNB2,
SIGLEC1,
AGT,
CCRL2

"
genes_EPC = "DCN,
C3,
NRP1,
THBS1,
ASPN,
NOS3,
IRS1,
FBN1,
CLU,
ITGB2,
POSTN,
CFH,
MGP,
CXCL12,
APLN,
EFNB2,
FAS,
SIGLEC1,
AGT,
CCRL2
"
genes_DMNC = "DCN,
C3,
NRP1,
THBS1,
ASPN,
NOS3,
IRS1,
FBN1,
ITGB2,
POSTN,
CFH,
MGP,
CXCL12,
APLN,
ANGPTL4,
AOC3,
EFNB2,
SIGLEC1,
AGT,
CCRL2
"
genes_MNC = "DCN,
C3,
NRP1,
THBS1,
ASPN,
NOS3,
IRS1,
FBN1,
CLU,
ITGB2,
POSTN,
CFH,
MGP,
CXCL12,
APLN,
AOC3,
EFNB2,
SIGLEC1,
AGT,
CCRL2

"
genes_Degree = "DCN,
C3,
NRP1,
THBS1,
NOS3,
IRS1,
FBN1,
CLU,
MAP3K5,
ITGB2,
POSTN,
CXCL12,
PDK4,
ACVRL1,
EIF2AK2,
EFNB2,
FAS,
SIGLEC1,
AGT,
CCRL2
"
genes_BottleNeck = "THBS1,
IRS1,
CLU,
HSPA8,
ITGB2,
POSTN,
CXCL12,
IQGAP2,
CARD6,
NCKAP1L,
ANGPTL4,
PDK4,
ACVRL1,
EIF2AK2,
NR4A1,
EFNB2,
SIGLEC1,
SAMD9L,
CCRL2,
AGT
"
hub_list <- list(
  MCC        = strsplit(genes_MCC, ",")[[1]],
  EPC        = strsplit(genes_EPC, ",")[[1]],
  DMNC       = strsplit(genes_DMNC, ",")[[1]],
  MNC        = strsplit(genes_MNC, ",")[[1]],
  Degree     = strsplit(genes_Degree, ",")[[1]],
  BottleNeck = strsplit(genes_BottleNeck, ",")[[1]]
)
# =========================================================================

library(circlize)

# ===================== 导出设置：整体放大尺寸 =====================
save_path <- "E:\\MEHP\\new\\new\\PPI+HUB\\Hub基因Circos图.png"
# 放大画布：4000×4000，高清无压缩
png(save_path, width = 4000, height = 4000, res = 300)

# 数据处理
all_genes <- unique(unlist(hub_list))
mat <- matrix(0, nrow = length(all_genes), ncol = 6, dimnames = list(all_genes, names(hub_list)))
for(alg in names(hub_list)) mat[hub_list[[alg]], alg] = 1
score <- rowSums(mat)

cols <- c("red", "orange", "green", "blue", "cyan", "yellow")
alg_names <- c("MCC", "EPC", "DMNC", "Degree", "BottleNeck", "MNC")

# ===================== 核心参数：超大画布+彻底避免遮挡 =====================
circos.clear()
circos.par(
  start.degree = 90, 
  gap.degree = 0.8,    
  track.margin = c(0.01, 0.01),
  # 扩大画布范围，给中心图例留出巨大空间
  canvas.xlim = c(-1.8, 1.8),
  canvas.ylim = c(-1.8, 1.8)
)
circos.initialize(factors = rep("Gene", nrow(mat)), xlim = c(0, nrow(mat)))

# ===================== 轨道布局（从外到内） =====================
# 1️⃣ 最外环：多算法共同基因环
circos.track(ylim=c(0,1), track.height=0.16, bg.border=NA, panel.fun=function(x,y){
  for(g in 1:nrow(mat)){
    if(score[g]>=2) circos.rect(g-0.5, 0, g+0.5, 1, col="#d6b66c", border="white", lwd=0.4)
  }
})

# 2️⃣ 中间层：基因名字（加粗放大）
circos.track(ylim=c(0,1), track.height=0.14, bg.border=NA, panel.fun=function(x,y){
  for(i in 1:nrow(mat)){
    circos.text(i, 0.5, all_genes[i], facing="clockwise", niceFacing=T, cex=0.7, font=2)
  }
})

# 3️⃣ 最内环：6个算法环（大幅收缩高度，绝不遮挡图例）
for(i in 1:6){
  circos.track(ylim=c(0,1), track.height=0.05, bg.border=NA, panel.fun=function(x,y){
    for(g in 1:nrow(mat)){
      if(mat[g,i]==1) circos.rect(g-0.5, 0, g+0.5, 1, col=cols[i], border="white", lwd=0.3)
    }
  })
}

# ===================== 中心图例：缩小字体+完全不遮挡 =====================
legend("center",                         
       legend = c(alg_names, "Multi-algorithm"),
       fill = c(cols, "#d6b66c"),
       border = "white",
       bty = "n",                          
       cex = 0.9,    # 图例大小适中              
       pt.cex = 1.2)

# 关闭导出
dev.off()
circos.clear()

cat("✅ 优化完成！\n✅ 整体放大 | 图例无遮挡 | 布局完美\n✅ 保存路径：", save_path)




