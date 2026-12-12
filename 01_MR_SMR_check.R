#### 01  按 R1 原表核对遗传结果及置信区间 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/Genetics", recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(readr)

### 1. 读取 R1 保存的 MR 结果，选出 UC 与 FinnGen R10 的比较 ----
root <- "E:/UPU/results"
f1 <- file.path(root, "1..5e-8_gen_UC_2_gen_CA")
f2 <- file.path(root, "2..5e-8_IIPQTL_2_gen_CA_R10")
f3 <- file.path(root, "3..5e-8_gen_UC_2_IIPQTL")
f1r <- paste0(f1, "_rev")
# 同一个目录下有不同版本的表，这里只取原 MR 文件夹中以 06 开头的第 2 张表。
p1 <- list.files(f1, pattern = "^06[.].*_2.*[.]csv$", full.names = TRUE)
p1r <- list.files(f1r, pattern = "^06[.].*_2.*[.]csv$", full.names = TRUE)
p3 <- list.files(f3, pattern = "^06[.].*_2.*[.]csv$", full.names = TRUE)
stopifnot(length(p1) == 1, length(p1r) == 1, length(p3) == 1)
forward <- read.csv(p1)
reverse <- read.csv(p1r)
uc_crc <- forward %>% filter(id.exposure == "gen_UKB_UC", id.outcome == "CA_R10")
crc_uc <- reverse %>% filter(id.exposure == "CA_R10", id.outcome == "gen_UKB_UC")
both <- bind_rows(uc_crc, crc_uc) %>%
  select(id.exposure, id.outcome, method, nsnp, b, se, or, or_lci95, or_uci95, pval)
print(filter(both, startsWith(method, "Inverse variance weighted (")))
write_csv(both, "results/Genetics/UC_CRC.csv")

### 2. 核对 MR 筛出的蛋白及效应方向 ----
mr <- read.csv(file.path(f2, "sign0.csv"))
table(mr$b > 0)
stopifnot(nrow(mr) == 130, !anyDuplicated(mr$id.exposure), all(mr$FDR < 0.05))
mr <- mr %>% select(Gene = id.exposure, nsnp, b, se, pval, FDR, or, or_lci95, or_uci95)

### 3. 按蛋白名称匹配 SMR 和 HEIDI 结果 ----
smr <- read.csv("E:/UPU/smr_sig.csv")
smr <- smr %>% filter(fdr < 0.05, p_HEIDI > 0.05) %>%
  select(Gene, topSNP, b_SMR, se_SMR, p_SMR, fdr, p_HEIDI) %>%
  mutate(SMR_OR = exp(b_SMR), SMR_low = exp(b_SMR - 1.96 * se_SMR),
         SMR_high = exp(b_SMR + 1.96 * se_SMR))
proteins <- inner_join(mr, smr, by = "Gene")
print(proteins$Gene)
print(filter(proteins, Gene == "UBXN2B"))
stopifnot(nrow(proteins) == 12, !anyDuplicated(proteins$Gene))
write_csv(proteins, "results/Genetics/MR_SMR_HEIDI.csv")

### 4. UC 与蛋白水平的关联用 beta 表示，保留原始 P 和原表的校正值 ----
uc_protein <- read.csv(p3)
uc_protein <- uc_protein %>%
  filter(id.exposure == "gen_UKB_UC", id.outcome %in% c("LCT","UBXN2B")) %>%
  select(id.outcome, method, nsnp, b, se, lo_ci, up_ci, pval, p_fdr)
print(filter(uc_protein, startsWith(method, "Inverse variance weighted (")))
write_csv(uc_protein, "results/Genetics/UC_proteins.csv")
