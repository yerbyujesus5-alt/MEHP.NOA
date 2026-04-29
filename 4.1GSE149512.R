#===============================================================================
library(Seurat)
library(tidyverse)
library(data.table)

# ====================== 1. 基础设置 ======================
gc(full = TRUE)
options(future.globals.maxSize = Inf)
options(warn = -1)

data_dir   <- "E:\\MEHP\\new\\new\\GEO\\GSE149512"
output_dir <- "E:/MEHP/new/new/BINGLI"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 样本分组信息（对应GSE149512的17个样本）
sample_metadata <- data.frame(
  SampleID = c("GSM4504181","GSM4504182","GSM4504183","GSM4504184","GSM4504185",
               "GSM4504186","GSM4504187","GSM4504188","GSM4504189","GSM4504190",
               "GSM4504191","GSM4504192","GSM4504193","GSM4504194","GSM4504195",
               "GSM4504196","GSM4504197"),
  Group = c("NOA","Normal","NOA","Normal","NOA","Normal","Normal","NOA","Normal",
            "NOA","Normal","Normal","Normal","Normal","NOA","NOA","NOA"),
  Platform = c("GPL27644","GPL24676","GPL27644","GPL24676","GPL27644","GPL24676",
               "GPL24676","GPL27644","GPL24676","GPL27644","GPL24676","GPL24676",
               "GPL24676","GPL24676","GPL27644","GPL27644","GPL27644"),
  stringsAsFactors = FALSE
)

# ====================== 2. 读取原始数据 + 合并 ======================
matrix_files <- list.files(path = data_dir, pattern = "matrix.csv.gz$", full.names = TRUE)
seurat_list <- list()

for (file in matrix_files) {
  sample_id <- str_extract(basename(file), "GSM[0-9]+")
  cat("正在读取：", sample_id, "\n")
  
  # 读取原始表达矩阵
  expr_mat <- fread(file, sep = ",", header = TRUE, data.table = FALSE)
  rownames(expr_mat) <- expr_mat[,1]
  expr_mat <- expr_mat[,-1]
  
  # 创建Seurat对象
  obj <- CreateSeuratObject(counts = expr_mat, project = sample_id, min.cells = 3, min.features = 200)
  obj$SampleID <- sample_id
  obj$Group <- sample_metadata$Group[match(sample_id, sample_metadata$SampleID)]
  obj$Platform <- sample_metadata$Platform[match(sample_id, sample_metadata$SampleID)]
  
  # 计算线粒体占比
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  
  seurat_list[[sample_id]] <- obj
  gc(full = TRUE)
}

# 合并所有样本
seurat_merged <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = names(seurat_list))

# ====================== 3. 保存基础毛坯版 ======================
saveRDS(seurat_merged, paste0(output_dir, "/GSE149512_基础毛坯版.rds"))
cat("\n✅ 基础毛坯版保存完成！\n")
cat("📁 路径：", paste0(output_dir, "/GSE149512_基础毛坯版.rds"), "\n")