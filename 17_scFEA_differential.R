#### 23  比较 168 个代谢模块的预测通量 ----
# 在 R2_Analysis.Rproj 中打开脚本，按小节依次运行。
dir.create("results/Flux", recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(readr)
flux <- readRDS("results/Flux/01_flux.rds")
modules <- read_csv("results/Flux/01_modules.csv", show_col_types = FALSE)

### 1. 先检查比较方向 ----
dc <- flux %>% filter(group %in% c("UBXN2B+cDC1", "UBXN2B-cDC1"))
positive <- dc$group == "UBXN2B+cDC1"
n1 <- sum(positive)
n0 <- sum(!positive)
table(dc$group, positive)
stopifnot(n1 == 253, n0 == 694, !anyDuplicated(dc$cell))
X <- as.matrix(dc[, modules$id])
stopifnot(identical(colnames(X), modules$id), all(is.finite(X)))

### 2. 使用原始相对通量计算两组的均值和合并标准差 ----
# 以阳性组减阴性组。保留模型输出的微小负数，不做对数转换。
plus <- X[positive, , drop = FALSE]
minus <- X[!positive, , drop = FALSE]
sd1 <- apply(plus, 2, sd)
sd0 <- apply(minus, 2, sd)
pooled <- sqrt(((n1 - 1) * sd1^2 + (n0 - 1) * sd0^2) / (n1 + n0 - 2))
delta <- colMeans(plus) - colMeans(minus)
result <- data.frame(id = colnames(X), n_plus = n1, n_minus = n0,
                     mean_plus = colMeans(plus), mean_minus = colMeans(minus),
                     sd_plus = sd1, sd_minus = sd0, difference = delta,
                     d = ifelse(pooled > 0, delta / pooled, NA_real_),
                     unique_values = apply(X, 2, dplyr::n_distinct),
                     negative_values = colSums(X < 0), row.names = NULL)
result %>% filter(id %in% c("M_1", "M_35"))
table(result$unique_values < 2)

### 3. 用 M_35 示范一次 Logistic 回归和似然比检验 ----
# 因变量是原二分组，自变量是一个模块的预测通量。标准化仅用于回归的数值稳定性。
y <- as.integer(positive)
z <- as.numeric(scale(X[, "M_35"]))
null <- glm(y ~ 1, family = binomial())
fit <- glm(y ~ z, family = binomial())
anova(null, fit, test = "LRT")
summary(fit)

### 4. 对各模块重复同一个检验 ----
result$beta_per_SD <- NA_real_
result$LR <- NA_real_
result$P <- NA_real_
result$status <- "constant"
result$extreme_fit <- NA
result$range_overlap <- NA
for (i in seq_len(nrow(result))) {
  id <- result$id[i]
  if (result$unique_values[i] < 2) next
  z <- as.numeric(scale(X[, id]))
  fit <- glm(y ~ z, family = binomial())
  # 个别模块会出现拟合概率接近 0 或 1 的警告。记录警告并核对两组取值范围。
  tol <- 10 * .Machine$double.eps
  result$extreme_fit[i] <- any(fitted(fit) < tol | fitted(fit) > 1 - tol)
  result$range_overlap[i] <- min(max(z[positive]), max(z[!positive])) >
                             max(min(z[positive]), min(z[!positive]))
  if (!fit$converged || fit$rank != 2 || fit$boundary) {
    result$status[i] <- "check_fit"
    next
  }
  result$beta_per_SD[i] <- unname(coef(fit)[2])
  result$LR[i] <- max(0, deviance(null) - deviance(fit))
  result$P[i] <- pchisq(result$LR[i], df = 1, lower.tail = FALSE)
  result$status[i] <- "tested"
}
table(result$status)
result %>% filter(extreme_fit | !range_overlap) %>% select(id, unique_values, extreme_fit, range_overlap, P)
stopifnot(!any(result$status == "check_fit"))

### 5. 在完整的 168 个模块范围内校正，按模块名一一匹配 ----
stopifnot(nrow(result) == 168, !anyDuplicated(result$id), setequal(result$id, modules$id))
result$P_adj <- p.adjust(result$P, method = "bonferroni", n = 168)
res <- left_join(modules, result, by = "id", relationship = "one-to-one") %>%
  mutate(hit = !is.na(P_adj) & !is.na(d) & P_adj < 0.05 & abs(d) > 0.2,
         direction = case_when(hit & d > 0 ~ "Higher in positive",
                               hit & d < 0 ~ "Higher in negative",
                               status != "tested" ~ "Not tested",
                               TRUE ~ "Below threshold")) %>%
  arrange(P, number)
stopifnot(nrow(res) == 168, !anyNA(res$reaction), !anyNA(res$status))
res %>% select(id, reaction, d, P, P_adj, hit) %>% head(12) %>% print(width = Inf)
table(res$direction)

### 6. 导出全部结果与通过双重阈值的模块 ----
write_csv(res, "results/Flux/02_all_modules.csv")
write_csv(filter(res, hit), "results/Flux/02_selected.csv")

### 7. 查看八类髓系细胞的平均预测通量 ----
means <- flux %>% group_by(group) %>% summarise(across(all_of(modules$id), mean))
print(select(means, group, M_35))
write_csv(means, "results/Flux/group_means.csv")
