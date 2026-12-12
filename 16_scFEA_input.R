#### 22  读取 scFEA 通量矩阵，按模块 ID 匹配代谢反应 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/Flux", recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(readr)
library(Matrix)
library(data.table)
root <- "D:/conda/envs/scFEA/scFEA"

### 1. 检查每种细胞的数量 ----
scRNA <- readRDS(file.path(root, "user_data/scRNA_mye.rds"))
meta <- attr(scRNA, "meta.data")
cells <- data.frame(cell = rownames(meta), group = as.character(meta$celltype3))
table(cells$group)
ref <- read_csv("results/DE/01_cellInfo.csv", show_col_types = FALSE)
dc <- cells %>% filter(group %in% c("UBXN2B+cDC1", "UBXN2B-cDC1"))
stopifnot(!anyDuplicated(cells$cell), !anyDuplicated(ref$cell), !anyNA(cells$group),
          setequal(dc$cell, ref$cell), nrow(dc) == 947, n_distinct(cells$group) == 8)
ref <- ref[match(dc$cell, ref$cell), ]
table(dc$group, ref$UBXN2B1 > 0)
stopifnot(all(dc$group == ref$celltype3), all((ref$UBXN2B1 > 0) == (dc$group == "UBXN2B+cDC1")),
          sum(dc$group == "UBXN2B+cDC1") == 253)
# 直接保留 celltype3，不按单基因检出重分组。

### 2. 使用条形码对齐通量矩阵，保留原始数值 ----
flux <- fread(file.path(root, "output-my/flux.csv"), data.table = FALSE)
names(flux)[1] <- "cell"
stopifnot(nrow(flux) == 9933, ncol(flux) == 169, !anyDuplicated(flux$cell),
          setequal(flux$cell, cells$cell), !anyDuplicated(names(flux)))
flux <- flux[match(cells$cell, flux$cell), ]
stopifnot(identical(cells$cell, flux$cell), all(is.finite(as.matrix(flux[, -1]))))
flux$group <- cells$group
dim(flux)
head(flux[, c("cell", "group", "M_1", "M_35")])

### 3. 核对模块名称，不能按排序后的数字行号赋值 ----
info <- read.csv(file.path(root, "data/Human_M168_information.symbols.csv"), row.names = 1)
modules <- data.frame(id = rownames(info), number = info$Module_id,
                      reaction = paste(trimws(info$Compound_IN_name), "->", trimws(info$Compound_OUT_name)),
                      supermodule = info$Supermodule_id)
stopifnot(!anyDuplicated(modules$id), nrow(modules) == 168,
          all(modules$id == paste0("M_", modules$number)),
          setequal(modules$id, setdiff(names(flux), c("cell", "group"))))
modules %>% filter(id %in% c("M_1", "M_35", "M_169", "M_170", "M_171"))
write_csv(modules, "results/Flux/01_modules.csv")
write_csv(count(cells, group), "results/Flux/01_counts.csv")
saveRDS(flux, "results/Flux/01_flux.rds", compress = FALSE)
