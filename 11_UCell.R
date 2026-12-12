#### 11  五项免疫功能评分和组间比较 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/Immune", recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(readr)
library(Matrix)

library(UCell)

### 1. 读取与差异表达、scFEA 一致的 RNA data 层 ----
rna <- readRDS("results/DE/01_RNA_data.rds")
meta <- read_csv("results/DE/01_cellInfo.csv", show_col_types = FALSE)
stopifnot(!anyDuplicated(meta$cell), !anyDuplicated(colnames(rna)), !anyDuplicated(rownames(rna)),
          setequal(colnames(rna), meta$cell))
rna <- rna[, meta$cell]
table(meta$celltype3, meta$UBXN2B1 > 0)
stopifnot(nrow(meta) == 947, sum(meta$celltype3 == "UBXN2B+cDC1") == 253,
          sum(meta$celltype3 == "UBXN2B-cDC1") == 694,
          all((meta$celltype3 == "UBXN2B+cDC1") == (meta$UBXN2B1 > 0)))

sets <- read_csv("results/Immune/01_genes.csv", show_col_types = FALSE) %>% filter(used)

### 2. 查看五个基因集的大小和重叠 ----
signatures <- split(sets$gene, sets$panel)
print(lengths(signatures))
stopifnot(identical(names(signatures), paste0("P", 1:5)), all(sets$gene %in% rownames(rna)))
membership <- table(sets$gene, sets$panel)
overlap <- crossprod(unclass(membership))
print(overlap)
write.csv(overlap, "results/Immune/02_gene_overlap.csv")

### 3. 每个细胞在完整 RNA data 层中进行基因排序 ----
# UCell 只用来评分。原有 AddModuleScore 分组不变。
scores <- ScoreSignatures_UCell(rna, features = signatures, maxRank = 1500,
                                chunk.size = 100, name = "_UCell",
                                BPPARAM = BiocParallel::SerialParam())
stopifnot(identical(rownames(scores), meta$cell), all(is.finite(as.matrix(scores))),
          identical(colnames(scores), paste0("P", 1:5, "_UCell")))
colnames(scores) <- names(signatures)
dat <- bind_cols(select(meta, cell, celltype3), as.data.frame(scores))
summary(dat[, names(signatures)])
table(dat$celltype3)

write_csv(dat, "results/Immune/02_cell_scores.csv")

dat <- read_csv("results/Immune/02_cell_scores.csv", show_col_types = FALSE)
info <- read_csv("results/Immune/01_coverage.csv", show_col_types = FALSE)
pos <- filter(dat, celltype3 == "UBXN2B+cDC1")
neg <- filter(dat, celltype3 == "UBXN2B-cDC1")
stopifnot(nrow(pos) == 253, nrow(neg) == 694, !anyDuplicated(dat$cell))

### 4. 先看交叉呈递的双侧 Wilcoxon 秩和检验 ----
print(summary(pos$P1))
print(summary(neg$P1))
w1 <- wilcox.test(pos$P1, neg$P1, alternative = "two.sided", exact = FALSE, correct = TRUE)
print(w1)
# 秩二列相关系数大于零表示阳性组倾向于具有较高的分数。
r1 <- 2 * unname(w1$statistic) / (nrow(pos) * nrow(neg)) - 1
print(r1)

### 5. 在同一数据上依次计算五个转录特征 ----
out <- tibble()
for (id in info$panel) {
  a <- pos[[id]]
  b <- neg[[id]]
  w <- wilcox.test(a, b, alternative = "two.sided", exact = FALSE, correct = TRUE)
  row <- tibble(panel = id, n_plus = length(a), n_minus = length(b),
                mean_plus = mean(a), mean_minus = mean(b), delta = mean(a) - mean(b),
                median_plus = median(a), Q1_plus = unname(quantile(a, 0.25)), Q3_plus = unname(quantile(a, 0.75)),
                median_minus = median(b), Q1_minus = unname(quantile(b, 0.25)), Q3_minus = unname(quantile(b, 0.75)),
                rank_biserial = 2 * unname(w$statistic) / (length(a) * length(b)) - 1, P = w$p.value)
  out <- bind_rows(out, row)
}

### 6. 统一 BH 校正，保留原始 P 和全部效应量 ----
res <- info %>% select(panel, label, n_score) %>% left_join(out, by = "panel") %>%
  mutate(FDR = p.adjust(P, method = "BH"))
stopifnot(nrow(res) == 5, all(is.finite(res$P)), abs(res$rank_biserial[1] - r1) < 1e-12)
print(select(res, panel, mean_plus, mean_minus, delta, rank_biserial, P, FDR), width = Inf)
write_csv(res, "results/Immune/03_UCell_results.csv")
# 这些是细胞层面的探索性比较，不能当作 947 位独立受试者的估计。

### 7. 将五项免疫评分与第 10 步校正后的 GSEA 结果进行对照 ----
compare <- read_csv("results/Immune/04_GSEA_five.csv", show_col_types = FALSE)
ucell <- read_csv("results/Immune/03_UCell_results.csv", show_col_types = FALSE)
both <- select(ucell, panel, label, delta, UCell_FDR = FDR) %>%
  left_join(select(compare, panel, NES, GSEA_FDR = FDR_58), by = "panel") %>%
  mutate(same_direction = sign(delta) == sign(NES))
print(both)
write_csv(both, "results/Immune/UCell_GSEA.csv")
