#### 21  核对历史 scFEA 输入与 Seurat 标准化 RNA 表达矩阵 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/Flux", recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(readr)
library(Matrix)
library(data.table)
root <- "D:/conda/envs/scFEA/scFEA"

### 1. 检查每种细胞的数量 ----
scRNA <- readRDS(file.path(root, "user_data/scRNA_mye.rds"))
meta <- attr(scRNA, "meta.data")
cells <- data.frame(cell = rownames(meta), group = as.character(meta$celltype3))
table(cells$group)
ref <- read_csv("results/DE/01_cellInfo.csv", show_col_types = FALSE)
dc <- cells %>% filter(group %in% c("UBXN2B+cDC1", "UBXN2B-cDC1"))
stopifnot(!anyDuplicated(cells$cell), !anyDuplicated(ref$cell), !anyNA(cells$group),
          setequal(dc$cell, ref$cell), nrow(dc) == 947, n_distinct(cells$group) == 8)
ref <- ref[match(dc$cell, ref$cell), ]
table(dc$group, ref$UBXN2B1 > 0)
stopifnot(all(dc$group == ref$celltype3), all((ref$UBXN2B1 > 0) == (dc$group == "UBXN2B+cDC1")),
          sum(dc$group == "UBXN2B+cDC1") == 253)
# 直接保留 celltype3，不按单基因检出重分组。

### 2. 还原原对象中 RNA 的标准化 data 层 ----
# 原始对象为 Seurat v5，当前本机安装的 Seurat 为 v4。按保存的映射表恢复维度名称。
RNA <- attr(scRNA, "assays")[["RNA"]]
x <- attr(RNA, "layers")[["data"]]
gmap <- as.matrix(attr(RNA, "features"))
cmap <- as.matrix(attr(RNA, "cells"))
rownames(x) <- rownames(gmap)[gmap[, "data"]]
colnames(x) <- rownames(cmap)[cmap[, "data"]]
dim(x)
print(attr(scRNA, "active.assay"))
print(names(attr(scRNA, "commands")))
stopifnot(setequal(colnames(x), cells$cell), !anyDuplicated(rownames(x)))
print(range(x@x))

### 3. 逐块核对约 1.36 GB 的历史输入文件 ----
# 这节只需核对一次。每轮读取 200 个基因，避免一次性生成完整稠密矩阵。
con <- file(file.path(root, "input/count_matrix.csv"), open = "rt")
barcodes <- strsplit(readLines(con, n = 1), ",", fixed = TRUE)[[1]][-1]
stopifnot(identical(barcodes, colnames(x)))
check <- data.frame()
for (start in seq(1, nrow(x), by = 200)) {
  lines <- readLines(con, n = 200)
  idx <- start:min(start + 199, nrow(x))
  genes <- sub(",.*$", "", lines, perl = TRUE)
  stopifnot(identical(genes, rownames(x)[idx]))
  values <- scan(text = sub("^[^,]*,", "", lines), what = double(), sep = ",", quiet = TRUE)
  stopifnot(length(values) == length(idx) * ncol(x))
  block <- matrix(values, nrow = length(idx), byrow = TRUE)
  difference <- max(abs(block - as.matrix(x[idx, , drop = FALSE])))
  check <- rbind(check, data.frame(first = start, last = max(idx), max_error = difference))
}
stopifnot(length(readLines(con, n = 1)) == 0)
close(con)
print(max(check$max_error))
write_csv(check, "results/Flux/01_input_blocks.csv")
stopifnot(max(check$max_error) < 1e-10)
# 输入文件内容可直接核实。历史命令行的其他参数仍以原运行记录为准。
