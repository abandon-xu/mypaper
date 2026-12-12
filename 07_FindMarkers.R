#### 07  比较 UBXN2B 阳性与阴性 cDC1 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/DE", recursive = TRUE, showWarnings = FALSE)

library(Seurat)
library(Matrix)
library(tidyverse)

### 1. 读取第 03 步的结果，指定比较方向 ----
data_input <- read_rds("results/DE/01_RNA_data.rds")
cellInfo <- read_csv("results/DE/01_cellInfo.csv", show_col_types = FALSE)
stopifnot(identical(colnames(data_input), cellInfo$cell))

cells.1 <- cellInfo$cell[cellInfo$celltype3 == "UBXN2B+cDC1"]
cells.2 <- cellInfo$cell[cellInfo$celltype3 == "UBXN2B-cDC1"]
length(cells.1)
length(cells.2)

### 2. 设定检验范围 ----
# pct.1、pct.2 分别是两组中该基因有表达的细胞比例，保留未四舍五入的数值。
pct.1 <- Matrix::rowMeans(data_input[, cells.1] > 0)
pct.2 <- Matrix::rowMeans(data_input[, cells.2] > 0)
gene <- rownames(data_input)[pct.1 >= 0.01 | pct.2 >= 0.01]
gene <- setdiff(gene, "UBXN2B")
length(gene)
# 至少有一组的检出率达到 1%。排除定义分组的 UBXN2B，预期 12,625 个基因。

### 3. 计算两组的平均表达量和 log2FC ----
# 本机 Seurat 4.3.0 与原稿 5.0.3 的计算细节不同，显式使用原分析的均值口径。
# expm1 还原 log1p 之前的标准化表达。每组先求和，加 1 后除以该组细胞数。
mean.1 <- (Matrix::rowSums(expm1(data_input[gene, cells.1])) + 1) / length(cells.1)
mean.2 <- (Matrix::rowSums(expm1(data_input[gene, cells.2])) + 1) / length(cells.2)
fc <- data.frame(avg_log2FC = log2(mean.1) - log2(mean.2),
                 pct.1 = pct.1[gene],
                 pct.2 = pct.2[gene],
                 row.names = gene)
head(fc)

### 4. Wilcoxon 秩和检验 ----
# 先对全部合格基因检验。此处不按 0.25 预筛，保留完整的 GSEA 输入。
degs <- FindMarkers(object = data_input,
                    cells.1 = cells.1,
                    cells.2 = cells.2,
                    features = gene,
                    test.use = "wilcox",
                    min.pct = 0.01,
                    logfc.threshold = 0,
                    fc.results = fc,
                    densify = TRUE,
                    verbose = FALSE)
head(degs)
stopifnot(setequal(rownames(degs), gene), all(is.finite(degs$p_val)))

### 5. 多重检验校正，再筛选差异基因 ----
# 保留 Seurat 自带的 p_val_adj 列。下文按另算的 BH 校正值 FDR 筛选。
degs$FDR <- p.adjust(degs$p_val, method = "BH")
degs <- degs %>% rownames_to_column("gene") %>% arrange(FDR, p_val, gene)

degs1 <- degs %>%
  filter(FDR < 0.05, abs(avg_log2FC) > 0.25) %>%
  mutate(direction = if_else(avg_log2FC > 0, "up", "down"))

degs_up <- degs1 %>% filter(direction == "up")
degs_down <- degs1 %>% filter(direction == "down")
nrow(degs)
nrow(degs1)
table(degs1$direction)
# 预期 476 个差异基因。相对阴性组，阳性组 452 个上调、24 个下调。

# 观察这两个基因。两者的 FDR 都小于 0.05，比较两个基因的倍数变化。
degs %>% filter(gene %in% c("HLA-C", "CTSS")) %>%
  select(gene, avg_log2FC, FDR) %>%
  mutate(selected = gene %in% degs1$gene)

### 6. 分开保存完整检验表和筛选后的名单 ----
write_csv(degs, "results/DE/02_DE_all.csv")
write_csv(degs1, "results/DE/02_DE_FDR005_FC025.csv")
write_csv(degs_up, "results/DE/02_DE_up.csv")
write_csv(degs_down, "results/DE/02_DE_down.csv")
# 08 使用上下调名单及完整背景。09 使用完整检验表和表达矩阵。
