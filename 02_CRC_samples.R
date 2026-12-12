#### 02  核对 CRC 样本、细胞总数和 cDC1 来源 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/CRC", recursive = TRUE, showWarnings = FALSE)

library(Matrix)
library(dplyr)
library(readr)

### 1. 从原 CellChat 对象提取后面要用的矩阵 ----
# 原文件较大，首次读取请留出足够内存。后续步骤使用这里保存的精简对象。
obj <- readRDS("E:/UPU/cellchat_results.rds")
chat <- list(net = attr(obj, "net"), db = attr(obj, "DB"), meta = attr(obj, "meta"),
             options = attr(obj, "options"), sig = attr(obj, "data.signaling"))
rm(obj)
gc()
meta <- chat$meta
table(meta$orig.ident)
table(meta$celltype3)
saveRDS(chat, "results/CRC/chat.rds")

### 2. 前四个数据集按当时合并的顺序还原原始目录 ----
sc <- "E:/UPU/Sc"
d1 <- list.dirs(file.path(sc, "GSE225857_RAW"), recursive = FALSE)
d2 <- list.dirs(file.path(sc, "GSE231559_RAW"), recursive = FALSE)
d3 <- list.dirs(file.path(sc, "GSE161277_RAW"), recursive = FALSE)
d4 <- list.dirs(file.path(sc, "GSE221575_RAW"), recursive = FALSE)
dirs <- c(sort(d1), sort(d2), sort(d3), sort(d4))
print(basename(dirs))

ids <- rownames(meta)
cohort <- as.character(meta$orig.ident)
raw <- cohort %in% c("GSE225857","GSE231559","GSE161277","GSE221575")
sample_id <- rep(NA_character_, length(ids))
rx <- "^([ACGTN-]+[0-9]*)_([0-9]+)(_[0-9]+)?$"
stopifnot(all(grepl(rx, ids[raw])))
ix <- which(raw)
folder <- dirs[as.integer(sub(rx, "\\2", ids[ix]))]
stopifnot(!anyNA(folder))
sample_id[ix] <- basename(folder)

### 3. 按每个样本的条码文件复核归属 ----
for (path in unique(folder)) {
  sel <- ix[folder == path]
  f <- list.files(path, "barcode", full.names = TRUE, ignore.case = TRUE)
  stopifnot(length(f) == 1, all(paste0(cohort[sel], "_RAW") == basename(dirname(path))))
  barcodes <- readLines(f)
  stopifnot(all(sub(rx, "\\1", ids[sel]) %in% barcodes))
}

### 4. 其余三个数据集直接匹配作者提供的注释表 ----
for (g in c("GSE132465", "GSE144735", "GSE200997")) {
  f <- list.files(sc, paste0("^", g, ".*annotation.*gz$"), full.names = TRUE)
  stopifnot(length(f) == 1)
  if (g == "GSE200997") {
    ann <- read.csv(gzfile(f), check.names = FALSE)
    label <- ann$samples
  } else {
    ann <- read.delim(gzfile(f), check.names = FALSE)
    label <- ann$Sample
  }
  i <- which(cohort == g)
  j <- match(ids[i], ann[[1]])
  missing_id <- is.na(j)
  j[missing_id] <- match(sub("_[0-9]+$", "", ids[i][missing_id]), ann[[1]])
  stopifnot(!anyNA(j))
  sample_id[i] <- as.character(label[j])
}

### 5. 分开统计全部 CRC 细胞和其中的 cDC1 ----
d <- data.frame(cohort, sample_id, group = as.character(meta$celltype3))
stopifnot(!anyNA(d$sample_id), !anyDuplicated(ids))
all_crc <- d %>% group_by(cohort) %>% summarise(samples = n_distinct(sample_id), cells = n())
print(all_crc)
print(colSums(all_crc[, c("samples","cells")]))
dc <- d %>% filter(group %in% c("UBXN2B+cDC1","UBXN2B-cDC1"))
print(table(dc$cohort, dc$group))
stopifnot(sum(all_crc$samples) == 61, nrow(d) == 91938, nrow(dc) == 947)
write_csv(all_crc, "results/CRC/CRC_cohorts.csv")
write_csv(count(d, cohort, sample_id, group), "results/CRC/CRC_samples.csv")
write_csv(count(dc, cohort, group), "results/CRC/cDC1_cohorts.csv")
