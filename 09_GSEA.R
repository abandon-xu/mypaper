#### 09  按全部合格基因的 Wilcoxon Z 值排序并做 GSEA ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/DE", recursive = TRUE, showWarnings = FALSE)

library(Matrix)
library(tidyverse)
library(fgsea)

### 1. 准备完整列表，不读取筛选后的 476 个基因 ----
degs <- read_csv("results/DE/02_DE_all.csv", show_col_types = FALSE)
cellInfo <- read_csv("results/DE/01_cellInfo.csv", show_col_types = FALSE)
data_input <- read_rds("results/DE/01_RNA_data.rds")
data_input <- data_input[degs$gene, cellInfo$cell]
dim(data_input)
stopifnot(!anyDuplicated(degs$gene), !"UBXN2B" %in% degs$gene)

### 2. 对每个基因，在 947 个细胞内计算表达秩 ----
# 并列值使用平均秩。转置后每一列为一个基因，每一行为一个细胞。
ranks <- matrixStats::rowRanks(as.matrix(data_input),
                               ties.method = "average", useNames = FALSE)
ranks <- t(ranks)
n <- nrow(ranks)
ranks <- ranks - (n + 1) / 2
group <- as.numeric(cellInfo$celltype3 == "UBXN2B+cDC1")
group <- group - mean(group)

### 3. 构建有方向的 Wilcoxon 标准化秩统计量 ----
# 中心化的组别与表达秩之相关系数乘 sqrt(n - 1)，等价于校正并列秩、
# 不做连续性校正的秩和检验 Z 值。正值表示阳性组的表达秩较高。
group <- group / sqrt(sum(group^2))
rank_z <- as.numeric(crossprod(group, ranks)) / sqrt(colSums(ranks^2)) * sqrt(n - 1)
geneList <- rank_z
names(geneList) <- degs$gene
stopifnot(all(is.finite(geneList)))

# 固定随机种子打散并列基因的先后次序，避免按字母顺序排列同分基因。
set.seed(61206)
geneList <- geneList[sample(seq_along(geneList))]
geneList <- sort(geneList, decreasing = TRUE)
head(geneList)
tail(geneList)
write_csv(tibble(gene = names(geneList), rank_z = as.numeric(geneList)),
          "results/DE/04_ranked_genes.csv")

### 4. 查看初始基因集，CD28 通路在 10 中补算 ----
# 本地文件仅含 MSigDB 2026.1.Hs 的基因集名称、基因和类别，不含检验结果。
# 50 项 Hallmark 和 8 项 GO / Reactome。再次按本次实际基因列表计算重叠。
gmt <- read_csv("reference/MSigDB_2026.1_Hs_58sets.csv", show_col_types = FALSE)
gmt %>% distinct(category, pathway) %>% count(category)
gmt <- gmt %>% filter(gene %in% names(geneList)) %>% distinct(pathway, gene)
gmt %>% count(pathway) %>% filter(n < 10 | n > 500)
pathways <- split(gmt$gene, gmt$pathway)

### 5. 计算富集分数 ----
# 这里的 10 和 500 限定基因集与排序列表的重叠大小，与差异倍数门槛无关。
set.seed(12206)
y <- fgseaMultilevel(pathways = pathways,
                     stats = geneList,
                     minSize = 10, maxSize = 500,
                     nPermSimple = 5000, eps = 0,
                     BPPARAM = BiocParallel::SerialParam())
y <- as_tibble(y)
bad <- y$pathway[!is.finite(y$pval)]
bad

### 6. 仅补算没有得到有效 P 值的条目 ----
# 排名中正负值不均衡时，个别条目的初始置换可能不足。只补齐缺失值。
if (length(bad) > 0) {
  set.seed(12062)
  y2 <- fgseaMultilevel(pathways = pathways[bad],
                        stats = geneList,
                        minSize = 10, maxSize = 500,
                        nPermSimple = 250000, eps = 0,
                        BPPARAM = BiocParallel::SerialParam())
  y <- bind_rows(filter(y, !pathway %in% bad), as_tibble(y2))
}

### 7. 先核对第一批 57 项，最终 FDR 见 10 ----
stopifnot(all(is.finite(y$pval)), !anyDuplicated(y$pathway))
rt <- y %>%
  mutate(FDR = p.adjust(pval, method = "BH")) %>%
  select(pathway, size, ES, NES, pval, FDR, log2err, leadingEdge) %>%
  arrange(FDR, pval)
nrow(rt)
rt %>% filter(FDR < 0.05) %>% select(pathway, NES, FDR)

### 8. 展开 leading-edge 基因，回查每个基因的效应量 ----
# 只在富集计算结束后关联单基因结果。单基因 FDR 与通路 FDR 分列。
leading <- rt %>%
  select(pathway, NES, pathway_FDR = FDR, leadingEdge) %>%
  unnest_longer(leadingEdge, values_to = "gene") %>%
  left_join(select(degs, gene, avg_log2FC, gene_FDR = FDR), by = "gene")
leading %>% filter(pathway == "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION") %>%
  head(10)

write_csv(select(rt, -leadingEdge), "results/DE/04_GSEA_all.csv")
write_csv(leading, "results/DE/04_leading_edge.csv")
