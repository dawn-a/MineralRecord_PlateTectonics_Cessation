library(openxlsx)
library(dplyr)
library(data.table)
library(ggplot2)

# ============================================================
# 1. 数据读取与预处理
# ============================================================
df  <- read.xlsx("./Genesis_result.xlsx")
MED <- read.xlsx("./tbl_locality_age_cache_alt.xlsx")

MED_at_locality <- subset(MED, MED$at_locality == 1)
MED_is_legit    <- subset(MED, MED$is_legit_age == 1)

MED_50_clean <- MED_at_locality %>%
  mutate(
    max_age_new = if_else(max_age >= min_age, max_age, min_age),
    min_age_new = if_else(max_age >= min_age, min_age, max_age)
  ) %>%
  mutate(
    max_age = max_age_new,
    min_age = min_age_new
  ) %>%
  select(-max_age_new, -min_age_new) %>%
  filter(max_age - min_age <= 50)

MED_50_clean <- MED_50_clean[c(1, 3, 5, 10, 13)]

# 目标编号集（强相关于板块构造 / 超大陆聚合）
target_set <- c(38, 39, 40, 41, 43, 33, 32)

# 将 Paragenetic_Modes 字符串拆分为整数型向量列表
split_modes <- strsplit(df$Paragenetic_Modes, ",")
split_modes <- lapply(split_modes, function(x) {
  x <- trimws(x)
  as.integer(x)
})

# 筛选 1：至少包含一个目标编号
df_any <- df[sapply(split_modes, function(v) any(v %in% target_set)), ]
# 筛选 2：所有编号都在目标编号集内
df_all <- df[sapply(split_modes, function(v) all(v %in% target_set)), ]

# 筛选 MED 中属于 df_any / df_all 的矿物记录
MED_any <- MED_50_clean[MED_50_clean$mineral_display_name %in% df_any$Mineral, ]
MED_all <- MED_50_clean[MED_50_clean$mineral_display_name %in% df_all$Mineral, ]


# ============================================================
# 2. 简化蒙特卡洛模拟函数（保留原逻辑，用于丰度/丰富度/新物种曲线）
# ============================================================
run_simple_mc <- function(data, res = 10, N_sim = 500) {
  proc <- copy(data)
  proc <- proc[!(is.na(min_age) & is.na(max_age))]
  proc[, c("min_age", "max_age") := .(
    pmin(min_age, max_age, na.rm = TRUE),
    pmax(min_age, max_age, na.rm = TRUE)
  )]
  
  max_time <- ceiling(max(proc$max_age, na.rm = TRUE) / res) * res
  time_points <- seq(0, max_time, by = res)
  n_times <- length(time_points)
  
  richness_mat    <- matrix(0, nrow = n_times, ncol = N_sim)
  abundance_mat   <- matrix(0, nrow = n_times, ncol = N_sim)
  new_species_mat <- matrix(0, nrow = n_times, ncol = N_sim)
  
  cat("开始", N_sim, "次蒙特卡洛模拟 (分辨率 =", res, "Ma)...\n")
  
  for (k in 1:N_sim) {
    ages <- runif(nrow(proc), min = proc$min_age, max = proc$max_age)
    ages_rounded <- round(ages / res) * res
    valid_idx    <- ages_rounded >= 0 & ages_rounded <= max_time
    ages_valid   <- ages_rounded[valid_idx]
    minerals_valid <- proc$mineral_display_name[valid_idx]
    
    if (length(ages_valid) == 0) next
    
    sim_dt <- data.table(time = ages_valid, mineral = minerals_valid)
    
    stats <- sim_dt[, .(
      abundance = .N,
      richness  = uniqueN(mineral)
    ), by = time]
    
    first_appear <- sim_dt[, .(first_time = min(time)), by = mineral]
    new_counts   <- first_appear[, .(new_species = .N), by = first_time]
    setnames(new_counts, "first_time", "time")
    
    idx_time <- stats$time / res + 1
    abundance_mat[idx_time, k] <- stats$abundance
    richness_mat[idx_time, k]  <- stats$richness
    
    if (nrow(new_counts) > 0) {
      idx_new <- new_counts$time / res + 1
      new_species_mat[idx_new, k] <- new_counts$new_species
    }
    
    if (k %% 10 == 0) cat("  已完成", k, "次模拟\n")
  }
  
  calc_stats <- function(mat) {
    expected <- rowMeans(mat, na.rm = TRUE)
    se       <- apply(mat, 1, sd, na.rm = TRUE) / sqrt(N_sim)
    list(expected = expected, se = se,
         lower_ci = expected - 1.96 * se,
         upper_ci = expected + 1.96 * se)
  }
  
  res_dt <- data.table(time = time_points)
  
  for (metric in c("richness", "abundance", "new_species")) {
    mat   <- get(paste0(metric, "_mat"))
    stats <- calc_stats(mat)
    set(res_dt, j = paste0("expected_", metric), value = stats$expected)
    set(res_dt, j = paste0("se_",       metric), value = stats$se)
    set(res_dt, j = paste0("lower_ci_", metric), value = stats$lower_ci)
    set(res_dt, j = paste0("upper_ci_", metric), value = stats$upper_ci)
  }
  
  return(res_dt)
}

setDT(MED_any); setDT(MED_all); setDT(MED_50_clean)

Mc_MED_any      <- run_simple_mc(MED_any,      res = 10, N_sim = 500)
Mc_MED_all      <- run_simple_mc(MED_all,      res = 10, N_sim = 500)
Mc_MED_50_clean <- run_simple_mc(MED_50_clean, res = 10, N_sim = 500)


# ============================================================
# 3. 通用绘图函数（丰度/丰富度/新物种曲线）
# ============================================================
plot_metric1 <- function(res_dt, metric_name, y_label, color = "#1f77b4") {
  expected_col <- paste0("expected_", metric_name)
  lower_col    <- paste0("lower_ci_", metric_name)
  upper_col    <- paste0("upper_ci_", metric_name)
  
  ggplot(res_dt, aes(x = time, y = .data[[expected_col]])) +
    geom_ribbon(aes(ymin = .data[[lower_col]], ymax = .data[[upper_col]]),
                fill = color, alpha = 0.3) +
    geom_line(color = color, linewidth = 0.8) +
    scale_x_reverse() +
    labs(title = paste(y_label, "演化"), y = y_label, x = "年龄 (Ma)") +
    theme_minimal()
}

plot_metric1(Mc_MED_any, "richness", "期望物种数")
plot_metric1(Mc_MED_any, "abundance", "期望样品数")
plot_metric1(Mc_MED_any, "new_species", "期望新物种数")

plot_metric1(Mc_MED_50_clean, "richness", "期望物种数")
plot_metric1(Mc_MED_50_clean, "abundance", "期望样品数")
plot_metric1(Mc_MED_50_clean, "new_species", "期望新物种数")

plot_metric1(Mc_MED_all, "richness", "期望物种数")
plot_metric1(Mc_MED_all, "abundance", "期望样品数")
plot_metric1(Mc_MED_all, "new_species", "期望新物种数")

write.xlsx(Mc_MED_50_clean, file = 'Mc_MED_50_clean_10Ma.xlsx')
write.xlsx(Mc_MED_all,      file = 'Mc_MED_all_10Ma.xlsx')
write.xlsx(Mc_MED_any,      file = 'Mc_MED_any_10Ma.xlsx')


# ============================================================
# 4. 单次模拟的局部奇异性计算（基于原始点数据）
#    metric = "abundance"  → N(w) = 窗口内记录条数
#    metric = "richness"   → N(w) = 窗口内唯一矿物数
# ============================================================
compute_lsa_one_sim <- function(ages, minerals = NULL,
                                metric = c("abundance", "richness"),
                                centers, w_min, w_max, w_step, min_windows,
                                global_min, global_max) {
  metric <- match.arg(metric)
  widths <- seq(w_min, w_max, by = w_step)
  
  # 窗口累积值 N(w)
  if (metric == "abundance") {
    ages <- sort(ages)
    count_in <- function(L, R) {
      # [L, R] 闭区间，含边界；eps 用于排除浮点边界带来的偏差
      upper <- findInterval(R,       ages)
      lower <- findInterval(L - 1e-9, ages)
      upper - lower
    }
  } else {
    count_in <- function(L, R) {
      in_win <- ages >= L & ages <= R
      if (!any(in_win)) 0L else uniqueN(minerals[in_win])
    }
  }
  
  fit_k <- function(logw, logN) {
    if (length(logw) < min_windows) return(NA_real_)
    slope <- coef(lm(logN ~ logw))[2]
    1 - slope   # N ∝ w^k，故 k = 1 - slope
  }
  
  k_out <- rep(NA_real_, length(centers))
  
  for (i in seq_along(centers)) {
    t_center <- centers[i]
    
    # ---- 4.1 优先对称窗口 ----
    logw_sym <- numeric(0); logN_sym <- numeric(0)
    for (w in widths) {
      L <- t_center - w / 2
      R <- t_center + w / 2
      if (L < global_min || R > global_max) next
      s <- count_in(L, R)
      if (s == 0) next
      logw_sym <- c(logw_sym, log10(w))
      logN_sym <- c(logN_sym, log10(s))
    }
    k_val <- fit_k(logw_sym, logN_sym)
    if (!is.na(k_val)) { k_out[i] <- k_val; next }
    
    # ---- 4.2 边界单侧回退 ----
    left_span  <- t_center - global_min
    right_span <- global_max - t_center
    left_ok    <- left_span  >= (w_min / 2)
    right_ok   <- right_span >= (w_min / 2)
    if (!left_ok && !right_ok) next
    direction <- if (left_ok && !right_ok) "left" else "right"
    
    logw_one <- numeric(0); logN_one <- numeric(0)
    for (w in widths) {
      actual_w <- w / 2
      if (direction == "right") {
        L <- t_center;            R <- t_center + actual_w
        if (R > global_max || actual_w > right_span) next
      } else {
        L <- t_center - actual_w; R <- t_center
        if (L < global_min || actual_w > left_span)  next
      }
      s <- count_in(L, R)
      if (s == 0) next
      logw_one <- c(logw_one, log10(actual_w))
      logN_one <- c(logN_one, log10(s))
    }
    k_val <- fit_k(logw_one, logN_one)
    if (!is.na(k_val)) k_out[i] <- k_val
  }
  k_out
}


# ============================================================
# 5. 蒙特卡洛 + 局部奇异性分析（每次模拟独立求 k，最后取平均）
# ============================================================
run_mc_lsa <- function(data,
                       metric = c("abundance", "richness", "new_species"),
                       res = 10, N_sim = 500,
                       step = 10, w_min = 10, w_max = 750,
                       w_step = 20, min_windows = 4,
                       verbose = TRUE) {
  metric <- match.arg(metric)
  
  proc <- copy(data)
  proc <- proc[!(is.na(min_age) & is.na(max_age))]
  proc[, c("min_age", "max_age") := .(
    pmin(min_age, max_age, na.rm = TRUE),
    pmax(min_age, max_age, na.rm = TRUE)
  )]
  
  max_time   <- ceiling(max(proc$max_age, na.rm = TRUE) / res) * res
  global_min <- 0
  global_max <- max_time
  centers    <- seq(global_min, global_max, by = step)
  
  minerals <- proc$mineral_display_name
  n_rec    <- nrow(proc)
  
  k_mat <- matrix(NA_real_, nrow = length(centers), ncol = N_sim)
  
  if (verbose) cat("开始", N_sim, "次蒙特卡洛奇异性分析 (metric =", metric, ")...\n")
  
  for (s in 1:N_sim) {
    # 每条记录在其年龄区间内随机抽一个年龄
    ages <- runif(n_rec, min = proc$min_age, max = proc$max_age)
    ok   <- !is.na(ages) & ages >= global_min & ages <= global_max
    if (!any(ok)) next
    
    if (metric == "new_species") {
      # 转为"首次出现点"：每种矿物取其最小抽样年龄
      dt     <- data.table(age = ages[ok], mineral = minerals[ok])
      firsts <- dt[, .(first_age = min(age)), by = mineral]
      ages_sim     <- firsts$first_age
      minerals_sim <- NULL
      lsa_metric   <- "abundance"
    } else {
      ages_sim     <- ages[ok]
      minerals_sim <- minerals[ok]
      lsa_metric   <- metric
    }
    
    # 本次模拟独立求整条 k 曲线
    k_mat[, s] <- compute_lsa_one_sim(
      ages = ages_sim, minerals = minerals_sim, metric = lsa_metric,
      centers = centers,
      w_min = w_min, w_max = w_max, w_step = w_step,
      min_windows = min_windows,
      global_min = global_min, global_max = global_max
    )
    
    if (verbose && s %% 10 == 0) cat("  已完成", s, "次模拟\n")
  }
  
  # 逐中心点对 N_sim 次模拟的 k 值求平均
  n_valid    <- rowSums(!is.na(k_mat))
  expected_k <- rowMeans(k_mat, na.rm = TRUE)
  se_k       <- apply(k_mat, 1, sd, na.rm = TRUE) / sqrt(pmax(n_valid, 1))
  expected_k[is.nan(expected_k)] <- NA
  se_k[is.nan(se_k)]             <- NA
  
  data.table(
    age_center = centers,
    expected_k = expected_k,
    se_k       = se_k,
    lower_ci_k = expected_k - 1.96 * se_k,
    upper_ci_k = expected_k + 1.96 * se_k,
    n_valid    = n_valid
  )
}


# ============================================================
# 6. 运行 LSA（对三种子集 / 三种指标）
# ============================================================
step        <- 10
w_min       <- 10
w_max       <- 750
w_step      <- 20
min_windows <- 4


# 丰度
lsa_abundance     <- run_mc_lsa(MED_50_clean, metric = "abundance", res = 10, N_sim = 500,
                                step = step, w_min = w_min, w_max = w_max,
                                w_step = w_step, min_windows = min_windows)
lsa_all_abundance <- run_mc_lsa(MED_all,      metric = "abundance", res = 10, N_sim = 500,
                                step = step, w_min = w_min, w_max = w_max,
                                w_step = w_step, min_windows = min_windows)
lsa_any_abundance <- run_mc_lsa(MED_any,      metric = "abundance", res = 10, N_sim = 500,
                                step = step, w_min = w_min, w_max = w_max,
                                w_step = w_step, min_windows = min_windows)

# 丰富度
lsa_richness      <- run_mc_lsa(MED_50_clean, metric = "richness", res = 10, N_sim = N_sim_lsa,
                                step = step, w_min = w_min, w_max = w_max,
                                w_step = w_step, min_windows = min_windows)
lsa_all_richness  <- run_mc_lsa(MED_all,      metric = "richness", res = 10, N_sim = N_sim_lsa,
                                step = step, w_min = w_min, w_max = w_max,
                                w_step = w_step, min_windows = min_windows)
lsa_any_richness  <- run_mc_lsa(MED_any,      metric = "richness", res = 10, N_sim = N_sim_lsa,
                                step = step, w_min = w_min, w_max = w_max,
                                w_step = w_step, min_windows = min_windows)

# 新物种（首次出现）
lsa_new_species     <- run_mc_lsa(MED_50_clean, metric = "new_species", res = 10, N_sim = N_sim_lsa,
                                  step = step, w_min = w_min, w_max = w_max,
                                  w_step = w_step, min_windows = min_windows)
lsa_any_new_species <- run_mc_lsa(MED_any,      metric = "new_species", res = 10, N_sim = N_sim_lsa,
                                  step = step, w_min = w_min, w_max = w_max,
                                  w_step = w_step, min_windows = min_windows)

# 导出
write.xlsx(lsa_abundance,       "lsa_abundance_10Ma.xlsx")
write.xlsx(lsa_all_abundance,   "lsa_all_abundance_10Ma.xlsx")
write.xlsx(lsa_any_abundance,   "lsa_any_abundance_10Ma.xlsx")
write.xlsx(lsa_richness,        "lsa_richness_10Ma.xlsx")
write.xlsx(lsa_all_richness,    "lsa_all_richness_10Ma.xlsx")
write.xlsx(lsa_any_richness,    "lsa_any_richness_10Ma.xlsx")
write.xlsx(lsa_new_species,     "lsa_new_species_10Ma.xlsx")
write.xlsx(lsa_any_new_species, "lsa_any_new_species_10Ma.xlsx")


# ============================================================
# 7. LSA 绘图
# ============================================================
plot_lsa <- function(df, title = "局部奇异性", color = "#d62728") {
  ggplot(df, aes(x = age_center, y = expected_k)) +
    geom_ribbon(aes(ymin = lower_ci_k, ymax = upper_ci_k),
                fill = color, alpha = 0.25) +
    geom_line(color = color, linewidth = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    scale_x_reverse() +
    labs(title = title, x = "年龄 (Ma)", y = "奇异性指数 k") +
    theme_minimal()
}

plot_lsa(lsa_abundance,     "奇异性 - 全部矿物（丰度）")
plot_lsa(lsa_all_abundance, "奇异性 - 全匹配矿物（丰度）")
plot_lsa(lsa_any_abundance, "奇异性 - 任一匹配矿物（丰度）")
plot_lsa(lsa_richness,      "奇异性 - 全部矿物（丰富度）")
plot_lsa(lsa_new_species,   "奇异性 - 首次出现矿物")