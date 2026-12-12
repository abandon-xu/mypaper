#### 08  上调和下调基因分开做 GO 和 KEGG 富集分析 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/DE", recursive = TRUE, showWarnings = FALSE)

library(tidyverse)

### 1. 读取三份名单 ----
degs <- read_csv("results/DE/02_DE_all.csv", show_col_types = FALSE)
degs_up <- read_csv("results/DE/02_DE_up.csv", show_col_types = FALSE)
degs_down <- read_csv("results/DE/02_DE_down.csv", show_col_types = FALSE)
N <- nrow(degs)
n.up <- nrow(degs_up)
n.down <- nrow(degs_down)
c(N, n.up, n.down)
# 背景是全部 12,625 个实际检验过的基因。每次只拿一个方向的名单和背景比较。

### 2. 从本机读取 MSigDB 人类基因集 ----
# GO 取 C5。KEGG 取 C2 的两个子库，分别展示，不直接访问在线 KEGG。
db.path <- file.path(Sys.getenv("USERPROFILE"), "AppData/Local/R/cache/R/msigdbr")
C5 <- read_rds(file.path(db.path, "msigdb.2026.1.Hs.C5.rds"))
C2 <- read_rds(file.path(db.path, "msigdb.2026.1.Hs.C2.rds"))
table(C5$gs_subcollection)
table(C2$gs_subcollection)

GO <- C5 %>%
  filter(gs_subcollection %in% c("GO:BP", "GO:CC", "GO:MF")) %>%
  select(database = gs_subcollection, pathway = gs_name, gene = db_gene_symbol)
KEGG <- C2 %>%
  filter(gs_subcollection %in% c("CP:KEGG_LEGACY", "CP:KEGG_MEDICUS")) %>%
  select(database = gs_subcollection, pathway = gs_name, gene = db_gene_symbol)

### 3. 统一基因名称，统计每个条目的大小和命中数 ----
# 仅保留在检验背景中的基因，每个基因在同一个条目中只计一次。
term2gene <- bind_rows(GO, KEGG) %>%
  filter(gene %in% degs$gene) %>%
  distinct(database, pathway, gene)
head(term2gene)

term <- term2gene %>%
  group_by(database, pathway) %>%
  summarise(size = n(),
            hit.up = sum(gene %in% degs_up$gene),
            hit.down = sum(gene %in% degs_down$gene),
            .groups = "drop") %>%
  filter(size >= 10, size <= 500)
count(term, database)
head(term)

### 4. 上调基因富集 ----
# 单侧超几何检验。给定条目大小 size，从 N 个基因抽取 n.up 个，
# 随机命中至少 hit.up 个的概率为 P(X > hit.up - 1)。
# 即使一个条目命中数为 0，也保留在相应数据库的 BH 校正中。
ora_up <- term %>%
  transmute(database, pathway, size, direction = "up",
            n_list = n.up, hits = hit.up,
            P = phyper(hit.up - 1, size, N - size, n.up, lower.tail = FALSE)) %>%
  group_by(database) %>%
  mutate(FDR = p.adjust(P, method = "BH")) %>%
  ungroup() %>%
  arrange(FDR, P)
head(ora_up)

### 5. 下调基因富集 ----
ora_down <- term %>%
  transmute(database, pathway, size, direction = "down",
            n_list = n.down, hits = hit.down,
            P = phyper(hit.down - 1, size, N - size, n.down, lower.tail = FALSE)) %>%
  group_by(database) %>%
  mutate(FDR = p.adjust(P, method = "BH")) %>%
  ungroup() %>%
  arrange(FDR, P)
head(ora_down)

### 6. 哪些基因贡献了富集结果？ ----
hit.genes <- term2gene %>%
  filter(gene %in% c(degs_up$gene, degs_down$gene)) %>%
  mutate(direction = if_else(gene %in% degs_up$gene, "up", "down")) %>%
  group_by(database, pathway, direction) %>%
  summarise(genes = paste(sort(gene), collapse = ";"), .groups = "drop")

ora <- bind_rows(ora_up, ora_down) %>%
  left_join(hit.genes, by = c("database", "pathway", "direction")) %>%
  mutate(background = N, genes = replace_na(genes, "")) %>%
  arrange(database, direction, FDR, P)
ora %>% group_by(database, direction) %>%
  summarise(tested = n(), significant = sum(FDR < 0.05), .groups = "drop")
# 每个数据库、每个方向各自校正。下调名单仅 24 个基因，需同时查看命中基因数。

### 7. 保存全部条目和校正后达标的条目 ----
ego <- ora %>% filter(str_starts(database, "GO:"))
ekegg <- ora %>% filter(str_starts(database, "CP:"))
write_csv(ego, "results/DE/03_GO_all.csv")
write_csv(ekegg, "results/DE/03_KEGG_all.csv")
write_csv(filter(ora, FDR < 0.05), "results/DE/03_ORA_FDR005.csv")
