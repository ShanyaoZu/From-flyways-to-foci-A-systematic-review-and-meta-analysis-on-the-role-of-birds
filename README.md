# From-flyways-to-foci-A-systematic-review-and-meta-analysis-on-the-role-of-birds

library(readxl)
library(meta)
library(writexl)
library(dplyr)
library(grid)

# =========================
# 路径
# =========================
input_dir  <- "C:/Users/Administrator/Desktop/拆分后"
output_dir <- "C:/Users/Administrator/Desktop/森林图输出_新"
if (!dir.exists(output_dir)) dir.create(output_dir)

files <- list.files(path = input_dir, pattern = "\\.xlsx$", full.names = TRUE)

# 日志与结果
log_result <- data.frame(File = character(), Status = character(), stringsAsFactors = FALSE)
meta_result_table <- data.frame()


# =========================
SM_TRANSFORM     <- "PLOGIT"  # prevalence transformation
TAU_ESTIMATOR    <- "DL"      # tau^2 estimator
METHOD_RANDOM_CI <- "HK"      # Hartung–Knapp
PI_LEVEL         <- 0.95      # 95% prediction interval

# logit 反变换函数
ilogit <- function(x) exp(x) / (1 + exp(x))

for (file in files) {
  
  data <- read_excel(file)
  filename <- tools::file_path_sans_ext(basename(file))
  
  # 与 Methods 一致：排除样本量 < 10
  if ("Number" %in% names(data)) {
    data <- data %>% filter(Number >= 10)
  }
  
  # 规则：仅 1 条研究不合并
  if (nrow(data) <= 1) {
    log_result <- rbind(log_result, data.frame(File = filename, Status = "≤1条记录（或过滤后≤1条），不合并"))
    next
  }
  
  # =========================
  # 主分析：随机效应模型（全程 random-effects）
  # 同时保留 common-effect 结果用于敏感性参考（但不作为主结果）
  # =========================
  meta_p <- metaprop(
    event  = Case,
    n      = Number,
    data   = data,
    studlab = paste0(Author, " (", Year, ")"),
    
    sm = SM_TRANSFORM,
    method = "Inverse",
    
    method.tau = TAU_ESTIMATOR,
    method.random.ci = METHOD_RANDOM_CI,
    
    incr = 0.5,
    method.incr = "if0all",
    method.ci = "CP",
    
    common = TRUE,     # 保留 common-effect 供敏感性对照
    random = TRUE,     # 主分析 random-effects
    
    prediction = TRUE,         # 计算 PI（随机效应下）
    level.predict = PI_LEVEL
  )
  
  # =========================
  # 主结果：随机效应（random）
  # =========================
  te_r    <- meta_p$TE.random
  low_r   <- meta_p$lower.random
  up_r    <- meta_p$upper.random
  
  pooled_r <- ilogit(te_r)
  ciL_r    <- ilogit(low_r)
  ciU_r    <- ilogit(up_r)
  
  # PI：直接从对象字段取（避免 predict() 报错）
  # 这里在 logit 尺度上给出 lower.predict/upper.predict，再反变换
  piL_r <- ilogit(meta_p$lower.predict)
  piU_r <- ilogit(meta_p$upper.predict)
  
  # =========================
  # 敏感性参考：common-effect（不作为主结果）
  # =========================
  te_c   <- meta_p$TE.common
  low_c  <- meta_p$lower.common
  up_c   <- meta_p$upper.common
  
  pooled_c <- ilogit(te_c)
  ciL_c    <- ilogit(low_c)
  ciU_c    <- ilogit(up_c)
  
  # 异质性信息（I² 可能是 0–1 或 0–100，这里统一成百分数输出）
  I2_raw <- meta_p$I2
  I2_pct <- if (is.na(I2_raw)) NA else if (I2_raw <= 1) I2_raw * 100 else I2_raw
  
  tau2_val <- (meta_p$tau)^2
  
  # =========================
  # 森林图：只画 random-effects（主分析）+ 显示 PI
  # =========================
  pdf(file.path(output_dir, paste0(filename, "_forest.pdf")), width = 12.5, height = 14.85)
  
  forest(
    meta_p,
    digits = 4,
    common = FALSE,
    random = TRUE,
    backtransf = TRUE,
    prediction = TRUE,
    print.tau2 = TRUE,
    print.I2   = TRUE
  )
  
  grid.text(
    paste0("Forest plot for ", sub("_(.*)", "", filename),
           " with ", sub(".*?_", "", filename), " ticks"),
    x = unit(0.12, "npc"), y = unit(0.98, "npc"),
    just = "left", gp = gpar(fontsize = 18, fontface = "bold")
  )
  dev.off()
  
  # 漏斗图（保留）
  pdf(file.path(output_dir, paste0(filename, "_funnel.pdf")), width = 6, height = 6)
  funnel(meta_p)
  dev.off()
  
  # =========================
  # 写入汇总表（主分析 random + PI；另附 common 敏感性列）
  # =========================
  result_row <- data.frame(
    Group = filename,
    

    sm = SM_TRANSFORM,
    method.tau = TAU_ESTIMATOR,
    method.random.ci = METHOD_RANDOM_CI,
    PI_level = PI_LEVEL,
    
    N_studies = meta_p$k,
    I2 = I2_pct,
    tau2 = tau2_val,
    Q = meta_p$Q,
    pval_Q = meta_p$pval.Q,
    
    # 主分析：random-effects（比例尺度）
    Pooled_Prop_RE = pooled_r,
    CI_lower_RE = ciL_r,
    CI_upper_RE = ciU_r,
    PI_lower_RE = piL_r,
    PI_upper_RE = piU_r,
    
    # 敏感性参考：common-effect（比例尺度）
    Pooled_Prop_Common = pooled_c,
    CI_lower_Common = ciL_c,
    CI_upper_Common = ciU_c,
    
    stringsAsFactors = FALSE
  )
  
  meta_result_table <- rbind(meta_result_table, result_row)
  log_result <- rbind(log_result, data.frame(File = filename, Status = "完成（RE为主结果，含PI；Common作敏感性）"))
  message(paste("完成：", filename))
}

# 导出日志与汇总表
write.csv(log_result, file = file.path(output_dir, "绘图处理日志.csv"), row.names = FALSE)
write_xlsx(meta_result_table, file.path(output_dir, "meta合并阳性率结果.xlsx"))
cat("✅ 定稿版代码1：RE主分析（含PI）已完成，结果已导出。\n")

# 合并所有森林图
if (!require("pdftools")) install.packages("pdftools")
library(pdftools)

forest_files <- list.files(output_dir, pattern = "_forest\\.pdf$", full.names = TRUE)
pdf_combine(forest_files, output = file.path(output_dir, "Appendix_A_Forest_Plots.pdf"))
cat("✅ 所有森林图已合并为 Appendix_A_Forest_Plots.pdf。\n")

# 生成附录B表（默认展示 RE 主结果；Common 作为附加参考列）
library(readxl)
library(writexl)
library(dplyr)

meta_data <- read_excel(file.path(output_dir, "meta合并阳性率结果.xlsx"))

meta_data <- meta_data %>%
  mutate(
    `Bird Order` = sub("_(.*)", "", Group),
    `Tick Genus` = sub(".*?_", "", Group),
    `Studies (n)` = N_studies,
    
    `Pooled Rate (RE, %)` = round(Pooled_Prop_RE * 100, 1),
    `95% CI (RE, %)` = paste0(round(CI_lower_RE * 100, 1), "% – ", round(CI_upper_RE * 100, 1), "%"),
    `95% PI (RE, %)` = paste0(round(PI_lower_RE * 100, 1), "% – ", round(PI_upper_RE * 100, 1), "%"),
    
    `Pooled Rate (Common, %)` = round(Pooled_Prop_Common * 100, 1),
    `95% CI (Common, %)` = paste0(round(CI_lower_Common * 100, 1), "% – ", round(CI_upper_Common * 100, 1), "%")
  ) %>%
  select(`Bird Order`, `Tick Genus`, `Studies (n)`,
         `Pooled Rate (RE, %)`, `95% CI (RE, %)`, `95% PI (RE, %)`,
         `Pooled Rate (Common, %)`, `95% CI (Common, %)`) %>%
  arrange(`Bird Order`, `Tick Genus`) %>%
  mutate(No. = row_number()) %>%
  select(No., everything())

write_xlsx(meta_data, path = file.path(output_dir, "Appendix_B_Pooled_Positive_Rates.xlsx"))
cat("✅ 附录B表格 Appendix_B_Pooled_Positive_Rates.xlsx 已导出。\n")

