#### 26  汇总两组 cDC1 的 CytoTRACE 评分 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/CRC", recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(readr)

### 1. 读取原 CytoTRACE 结果，核对每个细胞的标签 ----
cy <- read.delim("E:/UPU/CytoTRACE_plot_table.txt", row.names = 1)
meta <- read_csv("results/DE/01_cellInfo.csv", show_col_types = FALSE)
print(table(cy$Phenotype))
stopifnot(!anyDuplicated(rownames(cy)), all(meta$cell %in% rownames(cy)))
dc <- cy[meta$cell, ]
print(table(dc$Phenotype, meta$celltype3))
stopifnot(identical(rownames(dc), meta$cell), all(is.finite(dc$CytoTRACE)))
stopifnot(all(dc$Phenotype == meta$celltype3))

### 2. 按原有 AddModuleScore 分组汇总中位数和四分位数 ----
meta$CytoTRACE <- dc$CytoTRACE
out <- meta %>% group_by(celltype3) %>%
  summarise(cells = n(), median = median(CytoTRACE),
            Q1 = quantile(CytoTRACE, 0.25), Q3 = quantile(CytoTRACE, 0.75))
print(out)
write_csv(out, "results/CRC/CytoTRACE_summary.csv")
