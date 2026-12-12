#### 03  CRC 髓系细胞和原来的 UBXN2B 分组 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/DE", recursive = TRUE, showWarnings = FALSE)

library(Seurat)
library(tidyverse)
library(Matrix)

### 1. 查看原来的细胞注释 ----
scRNA_mye <- read_rds("E:/UPU/Sc/scRNA_mye.rds")
meta <- attr(scRNA_mye, "meta.data")
table(meta$celltype3)

### 2. 提取两组 cDC1 ----
# 直接使用作者保存的 celltype3，核对分组时再查看 AddModuleScore 得分。
cellInfo <- meta %>%
  rownames_to_column("cell") %>%
  filter(celltype3 %in% c("UBXN2B+cDC1", "UBXN2B-cDC1")) %>%
  select(cell, celltype3, UBXN2B1, nCount_RNA)

table(cellInfo$celltype3, cellInfo$UBXN2B1 > 0)
# 预期阳性组 253 个，阴性组 694 个。得分恰好为 0 的细胞归阴性组。
stopifnot(sum(cellInfo$celltype3 == "UBXN2B+cDC1") == 253,
          sum(cellInfo$celltype3 == "UBXN2B-cDC1") == 694,
          all((cellInfo$UBXN2B1 > 0) == (cellInfo$celltype3 == "UBXN2B+cDC1")))

### 3. 还原已保存的标准化 RNA 表达矩阵 ----
# 原对象采用 Seurat v5 分层存储，本机为 v4。按 data 层的索引补回基因名和细胞名。
# 这里只读取已经标准化的 data 层。
RNA <- attr(scRNA_mye, "assays")[["RNA"]]
data_input <- attr(RNA, "layers")[["data"]]
gene_map <- as.matrix(attr(RNA, "features"))
cell_map <- as.matrix(attr(RNA, "cells"))
rownames(data_input) <- rownames(gene_map)[gene_map[, "data"]]
colnames(data_input) <- rownames(cell_map)[cell_map[, "data"]]

data_input <- data_input[, cellInfo$cell]
dim(data_input)
data_input[1:5, 1:4]
stopifnot(identical(colnames(data_input), cellInfo$cell),
          !anyDuplicated(rownames(data_input)), !anyDuplicated(cellInfo$cell))

### 4. 保存细胞分组和表达矩阵，供后续各步读取 ----
write_rds(data_input, "results/DE/01_RNA_data.rds")
write_csv(cellInfo, "results/DE/01_cellInfo.csv")
