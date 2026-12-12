#### 04  UC 结肠黏膜中的 UBXN2B 表达 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/Mucosa", recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(readr)
library(nlme)

### 1. 打开 GSE236055，先查看患者和活检信息 ----
f <- "D:/codex_lc/UPU_revision_20261205/data_external/GSE236055_series_matrix.txt.gz"
con <- gzfile(f, "rt")
lines <- readLines(con)
close(con)
lines <- gsub('"', "", lines, fixed = TRUE)
header <- lines[grepl("^!Sample_characteristics_ch1", lines)]
print(substr(header, 1, 85))

### 2. 每列是一份活检，按原来的顺序提取患者编号和分组 ----
gsm <- strsplit(lines[startsWith(lines, "!Sample_geo_accession")], "\t")[[1]][-1]
patient <- strsplit(header[grepl("\tpatient_id: ", header)], "\t")[[1]][-1]
disease <- strsplit(header[grepl("\tprogressor_status: ", header)], "\t")[[1]][-1]
histology <- strsplit(header[grepl("\tinflammation_status: ", header)], "\t")[[1]][-1]
site <- strsplit(header[grepl("\ttissue: ", header)], "\t")[[1]][-1]

d <- data.frame(gsm, patient = sub("^patient_id: ", "", patient),
                progressor = sub("^progressor_status: ", "", disease),
                inflammation = sub("^inflammation_status: ", "", histology),
                segment = sub("^tissue: ", "", site))
head(d)
table(d$progressor, d$inflammation)

### 3. 取 UBXN2B 对应的探针，使用矩阵中已标准化的表达值 ----
start <- which(lines == "!series_matrix_table_begin")
ids <- strsplit(lines[start + 1], "\t")[[1]][-1]
probe <- lines[startsWith(lines, "A_32_P148796\t")]
stopifnot(length(probe) == 1, identical(ids, gsm), length(gsm) == 143)
d$UBXN2B <- as.numeric(strsplit(probe, "\t")[[1]][-1])
summary(d$UBXN2B)
write_csv(d, "results/Mucosa/biopsies.csv")
rm(lines)

### 4. NP 为不伴肿瘤性病变组，P 为伴肿瘤性病变组 ----
d$patient <- factor(d$patient)
d$progressor <- factor(d$progressor, levels = c("NP", "P"))
d$inflammation <- factor(d$inflammation, levels = c("None","Chronic","Chronic_active"))
d$segment <- factor(d$segment)
counts <- d %>% group_by(progressor) %>% summarise(patients = n_distinct(patient), biopsies = n())
print(counts)
stopifnot(!anyNA(d), n_distinct(d$patient) == 43, sum(counts$patients) == 43)
write_csv(counts, "results/Mucosa/counts.csv")

### 5. 混合效应模型。固定效应为病变状态、组织学炎症、取样部位 ----
fit <- lme(UBXN2B ~ progressor + inflammation + segment, random = ~1 | patient,
           data = d, method = "REML", na.action = na.fail)
print(summary(fit)$tTable)
a <- summary(fit)$tTable["progressorP", ]
h <- qt(0.975, a["DF"]) * a["Std.Error"]
res <- tibble(model = "histology_site", beta = unname(a["Value"]),
              low = unname(a["Value"] - h), high = unname(a["Value"] + h), P = unname(a["p-value"]))
print(res)

write_csv(res, "results/Mucosa/P1_mucosa.csv")
