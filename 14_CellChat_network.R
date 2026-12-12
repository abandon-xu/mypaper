#### 17  比较两组 cDC1 的流入和流出通讯评分 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/CellChat", recursive = TRUE, showWarnings = FALSE)

library(tidyverse)
library(Matrix)

### 1. 从第 02 步读取已保存的 CellChat 网络 ----
chat <- readRDS("results/CRC/chat.rds")
prob <- chat$net$prob
pval <- chat$net$pval
dim(prob)
chat$options$parameter
table(chat$db$interaction$annotation)
stopifnot(identical(dimnames(prob), dimnames(pval)), all(is.finite(prob)),
          all(is.finite(pval)), identical(colnames(chat$sig), rownames(chat$meta)))
parameter <- chat$options$parameter
write_csv(tibble(cells = nrow(chat$meta), groups = dim(prob)[1], tested_pairs = dim(prob)[3],
                 type = parameter$type.mean, raw_use = parameter$raw.use,
                 population_size = parameter$population.size, permutations = parameter$nboot,
                 seed = parameter$seed.use, Kh = parameter$Kh, hill_n = parameter$n),
          "results/CellChat/P2_parameters.csv")

### 2. 核对原来的 AddModuleScore 分组及条码 ----
pos <- "UBXN2B+cDC1"
neg <- "UBXN2B-cDC1"
partners <- c("Endothelial", "Fibroblasts")
info <- read_csv("results/DE/01_cellInfo.csv", show_col_types = FALSE)
meta <- chat$meta %>% rownames_to_column("cell") %>%
  transmute(cell, celltype3 = as.character(celltype3), UBXN2B1)
cdc <- meta %>% filter(celltype3 %in% c(pos, neg))
table(cdc$celltype3, cdc$UBXN2B1 > 0)
stopifnot(!anyDuplicated(cdc$cell), !anyDuplicated(info$cell),
          setequal(cdc$cell, info$cell), nrow(cdc) == 947,
          all(cdc$celltype3 == info$celltype3[match(cdc$cell, info$cell)]),
          all((cdc$UBXN2B1 > 0) == (cdc$celltype3 == pos)), sum(cdc$celltype3 == pos) == 253)
count(meta, celltype3) %>% write_csv("results/CellChat/P2_cell_numbers.csv")

### 3. 原始三维数组按发送细胞、接收细胞和配受体展开 ----
# 用未按 P 值筛选的原始结果。不能将未过阈值的概率改成 0。
net <- as.data.frame.table(prob, responseName = "prob", stringsAsFactors = FALSE)
names(net) <- c("source", "target", "lr", "prob")
net$edge_p <- as.vector(pval)
db <- chat$db$interaction %>% as_tibble() %>%
  select(lr = interaction_name, ligand, receptor, pathway = pathway_name, annotation)
stopifnot(!anyDuplicated(db$lr), all(net$lr %in% db$lr))
net2 <- net %>%
  filter((source %in% partners & target %in% c(pos, neg)) |
           (source %in% c(pos, neg) & target %in% partners)) %>%
  mutate(direction = if_else(target %in% partners, "Outgoing", "Incoming"),
         partner = if_else(direction == "Outgoing", target, source),
         state = if_else(source == pos | target == pos, "plus", "minus")) %>%
  select(direction, partner, lr, state, prob, edge_p)
count(net2, direction, partner, state)

### 4. 同一对照下并列两组的值，计算绝对差和相对变化 ----
# 以阴性组为参照。分母为 0 时相对变化留空。edge_p 是单条通讯的置换结果。
compare <- net2 %>% pivot_wider(names_from = state, values_from = c(prob, edge_p)) %>%
  left_join(db, by = "lr") %>%
  mutate(delta = prob_plus - prob_minus,
         change_pct = if_else(prob_minus > 0, 100 * delta / prob_minus, NA_real_),
         pass_plus = edge_p_plus < 0.05 & prob_plus > 0,
         pass_minus = edge_p_minus < 0.05 & prob_minus > 0,
         status = case_when(pass_plus & pass_minus ~ "Both",
                            pass_plus ~ "Plus only", pass_minus ~ "Minus only",
                            TRUE ~ "Neither")) %>% arrange(direction, partner, lr)
stopifnot(nrow(compare) == 4 * dim(prob)[3], !anyNA(compare$status))
write_csv(compare, "results/CellChat/P2_all_tested.csv")
retained <- compare %>% filter(status != "Neither")
write_csv(retained, "results/CellChat/P2_retained.csv")
overview <- compare %>% group_by(direction, partner) %>%
  summarise(tested = n(), both = sum(status == "Both"), plus_only = sum(status == "Plus only"),
            minus_only = sum(status == "Minus only"), neither = sum(status == "Neither"),
            higher_among_both = sum(status == "Both" & delta > 0),
            lower_among_both = sum(status == "Both" & delta < 0),
            tied_among_both = sum(status == "Both" & delta == 0), .groups = "drop")
print(overview, width = Inf)
write_csv(overview, "results/CellChat/P2_overlap.csv")

### 5. 保留原来关注的 5 对配体和受体及其方向 ----
incoming <- c("APP_CD74", "MIF_CD74_CD44")
outgoing <- c("CD99_CD99", "NAMPT_ITGA5_ITGB1", "NAMPT_INSR")
focus <- compare %>%
  filter((direction == "Incoming" & lr %in% incoming) |
         (direction == "Outgoing" & lr %in% outgoing)) %>%
  arrange(match(lr, c(incoming, outgoing)), partner)
stopifnot(nrow(focus) == 10)
focus %>% select(direction, partner, lr, prob_plus, prob_minus, delta, change_pct, status) %>% print(width = Inf)
write_csv(focus, "results/CellChat/P2_original_pairs.csv")

### 6. 展开每个受体或配体复合物，供第 19 步匹配实际基因名 ----
complex <- chat$db$complex %>% rownames_to_column("molecule") %>%
  pivot_longer(-molecule, names_to = "subunit", values_to = "gene") %>%
  filter(!is.na(gene), gene != "") %>% distinct(molecule, gene)
write_csv(complex, "results/CellChat/P2_complex.csv")
# 两组间的强度差仅作描述。单组过阈值不能用于宣称组间存在显著差异。
