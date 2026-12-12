#### 12  读取 12 个调控子的活性，比较两组 cDC1 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/SCENIC", recursive = TRUE, showWarnings = FALSE)

library(tidyverse)

### 1. 读取完整的原 AUC 和细胞注释 ----
# 仅把对象读到独立环境中。读取已保存的 AUCell 数值。
original <- new.env()
load("E:/UPU/for_rss_and_visual.Rdata", envir = original)
sub_regulonAUC <- original$sub_regulonAUC
assays <- attr(sub_regulonAUC, "assays")
auc <- attr(attr(assays, "data"), "listData")[["AUC"]]
dim(auc)
rownames(auc)
cellTypes <- original$cellTypes %>% rownames_to_column("cell")
table(cellTypes$celltype)
stopifnot(!anyDuplicated(colnames(auc)), !anyDuplicated(rownames(auc)),
          !anyDuplicated(cellTypes$cell), setequal(colnames(auc), cellTypes$cell),
          all(is.finite(auc)))

### 2. 按细胞条码检查 AddModuleScore 原分组 ----
cellInfo <- read_csv("results/DE/01_cellInfo.csv", show_col_types = FALSE)
check <- cellInfo %>% left_join(cellTypes, by = "cell")
table(check$celltype3, check$celltype)
table(check$celltype3, check$UBXN2B1 > 0)
stopifnot(!anyDuplicated(check$cell), all(check$celltype == check$celltype3),
          all((check$UBXN2B1 > 0) == (check$celltype3 == "UBXN2B+cDC1")),
          sum(check$celltype3 == "UBXN2B+cDC1") == 253,
          sum(check$celltype3 == "UBXN2B-cDC1") == 694)

### 3. 转为长表，每行对应一个细胞的一个调控子 ----
auc_cDC1 <- t(auc[, cellInfo$cell]) %>% as.data.frame() %>%
  rownames_to_column("cell")
stopifnot(identical(auc_cDC1$cell, cellInfo$cell))
AUC_long <- auc_cDC1 %>%
  pivot_longer(-cell, names_to = "regulon", values_to = "AUC") %>%
  left_join(select(cellInfo, cell, celltype3), by = "cell") %>%
  mutate(positive = celltype3 == "UBXN2B+cDC1")
head(AUC_long)
table(AUC_long$regulon, AUC_long$positive)
write_csv(auc_cDC1, "results/SCENIC/P1_cell_AUC.csv")

### 4. 描述两组原始 AUCell 评分，供文字核对 ----
desc <- AUC_long %>% group_by(regulon) %>%
  summarise(n_pos = sum(positive), n_neg = sum(!positive),
            mean_pos = mean(AUC[positive]), mean_neg = mean(AUC[!positive]),
            delta_AUC = mean_pos - mean_neg,
            median_pos = median(AUC[positive]), median_neg = median(AUC[!positive]),
            .groups = "drop") %>% arrange(desc(delta_AUC))
desc %>% filter(regulon %in% c("FLI1(+)", "TFE3(+)"))
write_csv(desc, "results/SCENIC/P1_activity_summary.csv")
