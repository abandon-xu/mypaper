#### 06  分别计算 SCP259 和 TAURUS 的 UBXN2B 模块评分 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/UC", recursive = TRUE, showWarnings = FALSE)

# 第一次先运行 05，确认 results/UC 下已经生成两份 mtx 文件。
library(Seurat)
library(Matrix)
library(readr)
library(dplyr)

### 1. 读取 SCP259 的髓系细胞和原注释 ----
meta <- read_csv("results/UC/SCP259_meta.csv", show_col_types = FALSE)
genes <- readLines("results/UC/SCP259_genes.txt", encoding = "UTF-8")
x <- readMM("results/UC/SCP259.mtx")
rownames(x) <- make.unique(gsub("[_|]", "-", genes))
colnames(x) <- paste0("cell", seq_len(ncol(x)))
x <- as(x, "CsparseMatrix")
dim(x)
table(meta$author, meta$condition)
stopifnot(nrow(meta) == ncol(x), !anyDuplicated(meta$cell), "UBXN2B" %in% rownames(x))

### 2. 先在 SCP259 髓系细胞中评分，再提取作者标注的 DC1 ----
obj <- CreateSeuratObject(counts = x, min.cells = 0, min.features = 0)
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
obj <- AddModuleScore(obj, features = "UBXN2B", name = "UBXN2B",
                      seed = 1, nbin = 24, ctrl = 100, search = FALSE)
stopifnot(identical(colnames(obj), colnames(x)))
meta$UBXN2B1 <- as.numeric(obj$UBXN2B1)
meta$positive <- meta$UBXN2B1 > 0
scp259 <- meta %>% filter(author == "DC1") %>%
  mutate(cohort = "SCP259", site = if_else(condition == "Non_Inflamed", "Non-inflamed", condition))
table(scp259$site, scp259$positive)
rm(obj, x)
gc()

### 3. 读取 TAURUS 的髓系细胞和原注释 ----
meta <- read_csv("results/UC/TAURUS_meta.csv", show_col_types = FALSE)
genes <- readLines("results/UC/TAURUS_genes.txt", encoding = "UTF-8")
x <- readMM("results/UC/TAURUS.mtx")
rownames(x) <- make.unique(gsub("[_|]", "-", genes))
colnames(x) <- paste0("cell", seq_len(ncol(x)))
x <- as(x, "CsparseMatrix")
dim(x)
table(meta$author, meta$condition)
stopifnot(nrow(meta) == ncol(x), !anyDuplicated(meta$cell), "UBXN2B" %in% rownames(x))

### 4. 先在 TAURUS 髓系细胞中评分，再提取作者标注的 XCR1pos DC ----
obj <- CreateSeuratObject(counts = x, min.cells = 0, min.features = 0)
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
obj <- AddModuleScore(obj, features = "UBXN2B", name = "UBXN2B",
                      seed = 1, nbin = 24, ctrl = 100, search = FALSE)
stopifnot(identical(colnames(obj), colnames(x)))
meta$UBXN2B1 <- as.numeric(obj$UBXN2B1)
meta$positive <- meta$UBXN2B1 > 0
taurus <- meta %>% filter(author == "XCR1pos DC") %>%
  mutate(cohort = "TAURUS", site = if_else(condition == "Non_Inflamed", "Non-inflamed", condition))
table(taurus$site, taurus$positive)
rm(obj, x)
gc()

### 5. 按队列和炎症部位统计比例，分母是该部位的全部 cDC1 ----
x <- bind_rows(scp259, taurus)
stopifnot(setequal(unique(x$site), c("Inflamed", "Non-inflamed")), !anyNA(x$positive))
write_csv(x, "results/UC/cDC1_scores.csv")
overall <- x %>% group_by(cohort) %>%
  summarise(n = n(), n_positive = sum(positive), pct = 100 * mean(positive), .groups = "drop")
print(overall)
stopifnot(all(overall$n == c(294,254)), all(overall$n_positive == c(12,9)))
by_site <- x %>% group_by(cohort, site) %>%
  summarise(n = n(), n_positive = sum(positive), n_nonpositive = sum(!positive),
            pct = 100 * mean(positive), .groups = "drop")
print(by_site)
write_csv(overall, "results/UC/P2_cohorts.csv")
write_csv(by_site, "results/UC/P2_sites.csv")

### 6. SCP259 双侧 Fisher 精确检验，行顺序为炎症、非炎症 ----
a <- filter(by_site, cohort == "SCP259") %>% arrange(desc(site == "Inflamed"))
m1 <- as.matrix(select(a, n_positive, n_nonpositive))
rownames(m1) <- a$site
print(m1)
s <- fisher.test(m1, alternative = "two.sided")
print(s)

### 7. TAURUS 独立计算，不合并两队列 ----
b <- filter(by_site, cohort == "TAURUS") %>% arrange(desc(site == "Inflamed"))
m2 <- as.matrix(select(b, n_positive, n_nonpositive))
rownames(m2) <- b$site
print(m2)
t2 <- fisher.test(m2, alternative = "two.sided")
print(t2)

### 8. 两个队列分别报告，主看比例与百分点差 ----
out <- tibble(cohort = c("SCP259","TAURUS"),
              difference_pp = c(a$pct[1]-a$pct[2], b$pct[1]-b$pct[2]),
              OR = c(unname(s$estimate), unname(t2$estimate)),
              lower = c(s$conf.int[1], t2$conf.int[1]), upper = c(s$conf.int[2], t2$conf.int[2]),
              P = c(s$p.value,t2$p.value))
print(out)
write_csv(out, "results/UC/P2_Fisher.csv")
# 同源细胞不独立。Fisher 的区间与原始 P 仅作细胞层面参考，不能推断患者效应。
