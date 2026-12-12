#### 10  补入 CD28 共刺激，统一校正 58 项并提取核心基因 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/Immune", recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(readr)
library(fgsea)
library(tidyr)
library(Matrix)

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

### 2. 提取本机 MSigDB 2026.1.Hs，指定 5 个通路 ----
cache <- file.path(Sys.getenv("USERPROFILE"), "AppData/Local/R/cache/R/msigdbr")
c2 <- readRDS(file.path(cache, "msigdb.2026.1.Hs.C2.rds"))
c5 <- readRDS(file.path(cache, "msigdb.2026.1.Hs.C5.rds"))
path <- c("REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION",
          "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PEPTIDE_ANTIGEN_VIA_MHC_CLASS_I",
          "GOBP_MYELOID_DENDRITIC_CELL_ACTIVATION",
          "REACTOME_CO_STIMULATION_BY_CD28",
          "GOBP_T_CELL_CHEMOTAXIS")
terms <- tibble(panel = paste0("P", 1:5), pathway = path,
                label = c("Cross-presentation", "MHC-I presentation", "Myeloid DC activation",
                          "CD28 costimulation", "T-cell chemotaxis"))
print(terms, width = Inf)
# 本版 C5 将 GO:0031295 按相似性合并。P4 用 R-HSA-389356，包含 T 细胞端信号。
sets <- bind_rows(filter(c2, gs_name %in% path), filter(c5, gs_name %in% path)) %>%
  transmute(pathway = gs_name, source = gs_exact_source, version = db_version, gene = db_gene_symbol) %>%
  distinct(pathway, gene, .keep_all = TRUE) %>% left_join(terms, by = "pathway") %>%
  arrange(panel, gene)
stopifnot(setequal(sets$pathway, path), !anyNA(sets$gene))
print(filter(sets, panel == "P4")$gene)

### 3. 为 GSEA 和下一步免疫评分分别核对基因覆盖范围 ----
ranked <- read_csv("results/DE/04_ranked_genes.csv", show_col_types = FALSE)
sets <- sets %>% mutate(in_RNA = gene %in% rownames(rna), used = in_RNA & gene != "UBXN2B",
                        ranked = gene %in% ranked$gene)
coverage <- sets %>% group_by(panel, label, pathway, source, version) %>%
  summarise(n_set = n(), n_score = sum(used), n_ranked = sum(ranked), .groups = "drop")
print(coverage %>% select(panel, label, source, n_set, n_score, n_ranked))
stopifnot(nrow(coverage) == 5, all(coverage$n_score > 0))
old <- read_csv("reference/MSigDB_2026.1_Hs_58sets.csv", show_col_types = FALSE) %>%
  filter(pathway %in% path) %>% distinct(pathway, gene)
shared <- sets %>% filter(panel != "P4") %>% select(pathway, gene)
stopifnot(nrow(anti_join(old, shared, by = c("pathway","gene"))) == 0,
          nrow(anti_join(shared, old, by = c("pathway","gene"))) == 0)
write_csv(coverage, "results/Immune/01_coverage.csv")
write_csv(sets, "results/Immune/01_genes.csv")

sets <- read_csv("results/Immune/01_genes.csv", show_col_types = FALSE)
info <- read_csv("results/Immune/01_coverage.csv", show_col_types = FALSE)
de <- read_csv("results/DE/02_DE_all.csv", show_col_types = FALSE)
ranked <- read_csv("results/DE/04_ranked_genes.csv", show_col_types = FALSE)
old <- read_csv("results/DE/04_GSEA_all.csv", show_col_types = FALSE)
edges <- read_csv("results/DE/04_leading_edge.csv", show_col_types = FALSE)
stopifnot(nrow(old) == 57, !anyDuplicated(old$pathway), !anyDuplicated(de$gene),
          !anyDuplicated(ranked$gene), all(diff(ranked$rank_z) <= 0))

### 4. 用原来的基因排序，仅新增 P4，不覆盖旧版 GSEA ----
ranking <- setNames(ranked$rank_z, ranked$gene)
p4 <- filter(sets, panel == "P4", ranked == TRUE)
stopifnot(!any(p4$pathway %in% old$pathway), nrow(p4) == 43)
gs <- split(p4$gene, p4$pathway)
set.seed(12206)
z <- fgseaMultilevel(pathways = gs, stats = ranking, minSize = 10, maxSize = 500,
                     nPermSimple = 5000, eps = 0, BPPARAM = BiocParallel::SerialParam())
print(z)
stopifnot(nrow(z) == 1, is.finite(z$pval))

### 5. 原 57 项保留原始 P 和旧 FDR，新增一项后在 58 项内统一校正 ----
g4 <- as_tibble(z) %>% select(pathway, size, ES, NES, pval, log2err)
all_gsea <- bind_rows(rename(old, FDR_old57 = FDR), g4) %>%
  mutate(FDR_58 = p.adjust(pval, method = "BH")) %>% arrange(pval)
stopifnot(nrow(all_gsea) == 58, !anyDuplicated(all_gsea$pathway))
write_csv(all_gsea, "results/Immune/04_GSEA_58.csv")
compare <- info %>% select(panel, pathway) %>% left_join(all_gsea, by = "pathway")
stopifnot(!anyNA(compare$NES))
print(select(compare, panel, size, NES, pval, FDR_old57, FDR_58))
write_csv(compare, "results/Immune/04_GSEA_five.csv")

### 6. 保留完整 leading edge，再按原差异标准区分展示基因 ----
add <- tibble(pathway = z$pathway[1], gene = z$leadingEdge[[1]])
core <- bind_rows(select(edges, pathway, gene), add) %>%
  inner_join(select(compare, panel, pathway, NES, FDR_58), by = "pathway") %>%
  left_join(select(de, gene, avg_log2FC, gene_FDR = FDR, pct.1, pct.2), by = "gene") %>%
  mutate(show = gene_FDR < 0.05 & abs(avg_log2FC) > 0.25) %>% arrange(panel, gene_FDR)
stopifnot(!anyNA(core$gene_FDR), !anyDuplicated(core[, c("panel","gene")]))
print(count(core, panel, show))
print(select(filter(core, show), panel, gene, avg_log2FC, gene_FDR))
write_csv(core, "results/Immune/04_leading_all.csv")
write_csv(filter(core, show), "results/Immune/04_leading_DE.csv")

### 7. 另列 cDC1 端 CD80、CD86，避免仅用 CD28 通路推断配体表达 ----
rna <- readRDS("results/DE/01_RNA_data.rds")
meta <- read_csv("results/DE/01_cellInfo.csv", show_col_types = FALSE)
genes <- unique(c(core$gene[core$show], "CD80", "CD86"))
stopifnot(all(genes %in% rownames(rna)))
x <- as.matrix(rna[genes, meta$cell])
on <- meta$celltype3 == "UBXN2B+cDC1"
expr <- tibble(gene = genes, plus_n = rowSums(x[, on] > 0), minus_n = rowSums(x[, !on] > 0),
               plus_pct = 100 * plus_n / sum(on), minus_pct = 100 * minus_n / sum(!on),
               plus_mean = rowMeans(x[, on]), minus_mean = rowMeans(x[, !on])) %>%
  left_join(select(de, gene, avg_log2FC, gene_FDR = FDR), by = "gene")
print(filter(expr, gene %in% c("CD80","CD86")), width = Inf)
write_csv(expr, "results/Immune/04_expression.csv")
# P4 的 CD80、CD86 属于独立说明列，不强行归入满足差异阈值的核心基因。

### 8. 保存按 58 项统一校正的结果和核心基因 ----
final <- all_gsea %>% select(pathway, size, ES, NES, pval, FDR = FDR_58, log2err)
leading <- bind_rows(select(edges, pathway, gene), add) %>%
  left_join(select(final, pathway, NES, pathway_FDR = FDR), by = "pathway") %>%
  left_join(select(de, gene, avg_log2FC, gene_FDR = FDR), by = "gene")
print(filter(final, FDR < 0.05))
write_csv(final, "results/Immune/GSEA_final.csv")
write_csv(leading, "results/Immune/leading_final.csv")
