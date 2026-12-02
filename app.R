# ============================================================
# NeuroLLPSAI V4.6.1 多模态AI竞赛原型
# 场景：临床科研 / 转化研究 / 分子检测结果辅助解释
# 工作流：多模态输入 -> 数据质控 -> Fusion RSF -> 患者级XAI -> 可靠性 -> 报告
# 仅用于科研与竞赛展示，不用于临床诊疗决策
# ============================================================

library(shiny)
library(randomForestSRC)
library(survival)

# ------------------------------------------------------------
# 1. 锁定模型与解释资产
# ------------------------------------------------------------
asset_files <- c(
  fusion_model = "fusion_rsf_model.rds",
  xai_reference = "fusion_rsf_XAI_reliability_reference.rds",
  final_cox = "final_multivariable_cox_model.rds",
  reliability_rules = "AI_reliability_rules_locked.rds",
  model_registry = "NeuroLLPSAI_model_registry_locked_20260819.rds"
)

missing_assets <- asset_files[!file.exists(asset_files)]
if (length(missing_assets) > 0) {
  stop(
    "缺少锁定AI资产：\n",
    paste(missing_assets, collapse = "\n")
  )
}

fusion_saved <- readRDS(asset_files[["fusion_model"]])
fusion_model <- if (is.list(fusion_saved) && "model" %in% names(fusion_saved)) {
  fusion_saved$model
} else {
  fusion_saved
}

xai_ref <- readRDS(asset_files[["xai_reference"]])
final_cox_asset <- readRDS(asset_files[["final_cox"]])
reliability_rules <- readRDS(asset_files[["reliability_rules"]])
model_registry <- readRDS(asset_files[["model_registry"]])
app_version <- "V4.6.1"
model_version <- paste("Fusion RSF", model_registry$version_date)

genes <- as.character(xai_ref$genes)
feature_names <- as.character(xai_ref$features)
inss_levels <- as.character(xai_ref$inss_levels)

train_x <- as.data.frame(xai_ref$training_feature_data, check.names = FALSE)
train_x <- train_x[, feature_names, drop = FALSE]
train_x$age_18m <- as.integer(train_x$age_18m)
train_x$mycn_status <- as.integer(train_x$mycn_status)
train_x$inss_stage <- factor(train_x$inss_stage, levels = inss_levels)

fusion_train_score <- as.numeric(xai_ref$fusion_training_scores)
fusion_cutoff <- as.numeric(xai_ref$fusion_training_cutoff_median)
clinical_model <- xai_ref$clinical_model
clinical_train_score <- as.numeric(xai_ref$clinical_training_scores)
clinical_cutoff <- median(clinical_train_score, na.rm = TRUE)

coef_final <- final_cox_asset$coefficients[genes]
finalcox_train_score <- as.numeric(xai_ref$finalcox_training_scores)
finalcox_cutoff <- median(finalcox_train_score, na.rm = TRUE)

gene_min <- vapply(genes, function(g) min(train_x[[g]], na.rm = TRUE), numeric(1))
gene_max <- vapply(genes, function(g) max(train_x[[g]], na.rm = TRUE), numeric(1))
gene_iqr <- vapply(genes, function(g) IQR(train_x[[g]], na.rm = TRUE), numeric(1))
gene_q01 <- vapply(
  genes,
  function(g) as.numeric(quantile(train_x[[g]], 0.01, names = FALSE, na.rm = TRUE)),
  numeric(1)
)
gene_q99 <- vapply(
  genes,
  function(g) as.numeric(quantile(train_x[[g]], 0.99, names = FALSE, na.rm = TRUE)),
  numeric(1)
)

# 固定80例训练参考，用于网页患者级局部扰动解释；保证每次结果可复现
set.seed(20260819)
xai_reference_idx <- if (nrow(train_x) <= 80) {
  seq_len(nrow(train_x))
} else {
  sample(seq_len(nrow(train_x)), 80)
}

# 训练参考示例：直接从锁定Fusion RSF训练输入中选取风险最低/最高模式
train_demo_pred <- as.numeric(predict(fusion_model, newdata = train_x)$predicted)
demo_low_row <- train_x[which.min(train_demo_pred), , drop = FALSE]
demo_high_row <- train_x[which.max(train_demo_pred), , drop = FALSE]
demo_boundary_row <- data.frame(
  age_18m = 0L, mycn_status = 0L, inss_stage = "4S",
  ABLIM3 = 10.2525, NRCAM = 10.354374999999999, MAP1LC3A = 10.1540625,
  NTRK1 = 11.9921875, CHD5 = 8.4506250000000005, ALDOC = 10.03875,
  CHEK1 = 10.206250000000001
)

# ------------------------------------------------------------
# 2. 已锁定验证证据（比赛展示用，不用于在线重新拟合）
# ------------------------------------------------------------
internal_perf <- data.frame(
  Model = c("Final multivariable Cox", "Clinical Cox", "Fusion RSF"),
  C_index = c(0.829, 0.868, 0.860),
  AUC_1y = c(0.811, 0.817, 0.821),
  AUC_3y = c(0.865, 0.903, 0.892),
  AUC_5y = c(0.874, 0.909, 0.906),
  stringsAsFactors = FALSE
)

external_perf <- data.frame(
  Model = c("Final multivariable Cox", "Clinical Cox", "Fusion RSF"),
  C_index = c(0.767, 0.798, 0.819),
  AUC_1y = c(0.844, 0.716, 0.789),
  AUC_3y = c(0.773, 0.818, 0.843),
  AUC_5y = c(0.787, 0.830, 0.847),
  stringsAsFactors = FALSE
)

internal_reliability <- reliability_rules$validation_summary

# 外部评估证据仅用于展示。配对区间和一年事件数来自复赛审计复算。
external_fusion <- external_perf[external_perf$Model == "Fusion RSF", ]
external_clinical <- external_perf[external_perf$Model == "Clinical Cox", ]
external_uncertainty <- list(
  cindex_low = 0.766,
  cindex_high = 0.869,
  paired_low = -0.0236664075776606,
  paired_high = 0.0701690245322448,
  n = 222L,
  events = 42L,
  events_1y = 3L
)

external_reliability_summary <- list(
  agreement_3of3 = 155L,
  agreement_2of3 = 67L,
  coverage_good = 196L,
  coverage_edge = 22L,
  coverage_outside = 4L,
  stable = 211L,
  flip = 11L,
  validation_n = external_uncertainty$n
)

external_prediction_error <- list(
  brier_1y = 0.0226,
  brier_3y = 0.1027,
  brier_5y = 0.1236,
  ibs_1to5y = 0.0929,
  clinical_ibs = 0.1022,
  finalcox_ibs = 0.0962
)

crossplatform_evidence <- list(
  paired_bridge_n = 364L,
  median_spearman = 0.914,
  nonoverlap_n = 417L,
  agilent_n = 286L,
  affy_n = 131L,
  rank_rsf_cindex_all = 0.766,
  rank_rsf_cindex_agilent = 0.808,
  rank_rsf_cindex_affy = 0.738,
  clinical_cindex_all = 0.810
)

external_cindex_ci <- sprintf("%.3f–%.3f", external_uncertainty$cindex_low, external_uncertainty$cindex_high)
external_calibration_note <- sprintf(
  "外部队列 1 年内记录 %d 个死亡事件。模型对绝对风险有高估倾向，尤其是 1 年时点。请结合分位和可靠性提示解读。",
  external_uncertainty$events_1y
)

reliability_percent <- function(n, total) sprintf("%.2f%%", 100 * n / total)

reliability_comparison <- function(label, description, internal, external) {
  i <- internal_reliability$internal_validation_n
  e <- external_reliability_summary$validation_n
  reliability_card(
    label, "green",
    paste(reliability_percent(internal, i), "→", reliability_percent(external, e)),
    sprintf("%s：内部%d/%d，外部%d/%d。", description, internal, i, external, e)
  )
}

if (!is.null(fusion_model$importance)) {
  vimp <- data.frame(
    Feature = names(fusion_model$importance),
    Importance = as.numeric(fusion_model$importance),
    stringsAsFactors = FALSE
  )
  vimp <- vimp[order(vimp$Importance, decreasing = TRUE), , drop = FALSE]
} else {
  vimp <- data.frame(
    Feature = c(
      "mycn_status", "NRCAM", "ABLIM3", "CHD5", "NTRK1",
      "ALDOC", "age_18m", "CHEK1", "inss_stage", "MAP1LC3A"
    ),
    Importance = c(
      0.15622, 0.08699, 0.08347, 0.08315, 0.06214,
      0.05969, 0.05370, 0.04862, 0.04796, 0.03487
    ),
    stringsAsFactors = FALSE
  )
}

feature_display <- c(
  age_18m = "诊断年龄≥18月",
  mycn_status = "MYCN扩增",
  inss_stage = "INSS分期",
  ABLIM3 = "ABLIM3",
  NRCAM = "NRCAM",
  MAP1LC3A = "MAP1LC3A",
  NTRK1 = "NTRK1",
  CHD5 = "CHD5",
  ALDOC = "ALDOC",
  CHEK1 = "CHEK1"
)

qpcr_result <- c(
  "NRCAM" = "下降",
  "MAP1LC3A" = "下降",
  "NTRK1" = "下降",
  "ALDOC" = "下降",
  "CHEK1" = "升高",
  "ABLIM3" = "下降趋势",
  "CHD5" = "未可靠定量"
)

# ------------------------------------------------------------
# 3. 工具函数
# ------------------------------------------------------------
clamp <- function(x, lo = 0, hi = 100) {
  pmax(lo, pmin(hi, x))
}

percentile_of <- function(x, reference) {
  100 * mean(reference <= x, na.rm = TRUE)
}

human_feature_value <- function(feature, value) {
  if (feature == "age_18m") {
    return(ifelse(as.integer(value) == 1, "≥18月", "<18月"))
  }
  if (feature == "mycn_status") {
    return(ifelse(as.integer(value) == 1, "扩增", "未扩增"))
  }
  as.character(value)
}

make_patient_row <- function(values, clinical) {
  values <- as.numeric(values)
  names(values) <- genes

  out <- data.frame(
    age_18m = as.integer(clinical$age_18m),
    mycn_status = as.integer(clinical$mycn_status),
    inss_stage = factor(as.character(clinical$inss_stage), levels = inss_levels),
    t(as.matrix(values[genes])),
    check.names = FALSE
  )
  out <- out[, feature_names, drop = FALSE]
  out$inss_stage <- factor(out$inss_stage, levels = inss_levels)
  out
}

extract_survival <- function(pred_obj, target_days) {
  surv_mat <- pred_obj$survival
  times <- as.numeric(pred_obj$time.interest)

  if (is.null(surv_mat) || is.null(times)) {
    return(rep(NA_real_, length(target_days)))
  }

  if (is.null(dim(surv_mat))) {
    surv_mat <- matrix(as.numeric(surv_mat), nrow = 1)
  }

  vapply(
    target_days,
    function(tt) {
      idx <- findInterval(tt, times)
      if (idx < 1) return(1)
      idx <- min(idx, length(times))
      clamp(as.numeric(surv_mat[1, idx]), 0, 1)
    },
    numeric(1)
  )
}

build_qc <- function(values, clinical) {
  gene_complete <- !is.null(values) && all(genes %in% names(values))
  clinical_ok <- isTRUE(clinical$age_18m %in% c(0L, 1L)) &&
    isTRUE(clinical$mycn_status %in% c(0L, 1L)) &&
    isTRUE(clinical$inss_stage %in% inss_levels)
  invalid_genes <- if (gene_complete) genes[!is.finite(values[genes])] else genes
  finite_ok <- gene_complete && length(invalid_genes) == 0L

  outside_minmax <- if (finite_ok) {
    genes[values < gene_min[genes] | values > gene_max[genes]]
  } else {
    character(0)
  }

  outside_1_99 <- if (finite_ok) {
    genes[values < gene_q01[genes] | values > gene_q99[genes]]
  } else {
    character(0)
  }

  coverage_status <- if (!finite_ok) {
    "invalid"
  } else if (length(outside_minmax) > 0) {
    "red"
  } else if (length(outside_1_99) > 0) {
    "yellow"
  } else {
    "green"
  }

  list(
    gene_complete = gene_complete,
    clinical_ok = clinical_ok,
    complete_ok = gene_complete && clinical_ok,
    finite_ok = finite_ok,
    invalid_genes = invalid_genes,
    outside_minmax = outside_minmax,
    outside_1_99 = outside_1_99,
    coverage_status = coverage_status
  )
}

local_marginal_xai <- function(patient_row, original_pct) {
  result <- vector("list", length(feature_names))

  for (j in seq_along(feature_names)) {
    feat <- feature_names[j]

    cf <- patient_row[rep(1, length(xai_reference_idx)), , drop = FALSE]
    cf[[feat]] <- train_x[xai_reference_idx, feat]

    if (feat == "inss_stage") {
      cf[[feat]] <- factor(cf[[feat]], levels = inss_levels)
    }

    cf_score <- as.numeric(predict(fusion_model, newdata = cf)$predicted)
    cf_mean_score <- mean(cf_score, na.rm = TRUE)
    cf_mean_pct <- percentile_of(cf_mean_score, fusion_train_score)
    delta <- original_pct - cf_mean_pct

    result[[j]] <- data.frame(
      Feature = feat,
      Display = unname(feature_display[feat]),
      Patient_value = human_feature_value(feat, patient_row[[feat]][1]),
      Delta_percentile_points = delta,
      Abs_delta = abs(delta),
      Direction = ifelse(
        delta > 0,
        "推动风险升高",
        ifelse(delta < 0, "推动风险降低", "影响接近中性")
      ),
      stringsAsFactors = FALSE
    )
  }

  out <- do.call(rbind, result)
  out <- out[order(out$Abs_delta, decreasing = TRUE), , drop = FALSE]
  row.names(out) <- NULL
  out
}

local_sensitivity <- function(patient_row, original_score, original_pct) {
  original_label <- original_score > fusion_cutoff
  pct_values <- numeric(0)
  label_values <- logical(0)

  for (g in genes) {
    step <- 0.05 * gene_iqr[g]

    for (sgn in c(-1, 1)) {
      tmp <- patient_row
      tmp[[g]] <- as.numeric(tmp[[g]][1]) + sgn * step
      score_now <- as.numeric(predict(fusion_model, newdata = tmp)$predicted)[1]
      pct_now <- percentile_of(score_now, fusion_train_score)

      pct_values <- c(pct_values, pct_now)
      label_values <- c(label_values, score_now > fusion_cutoff)
    }
  }

  list(
    max_change = max(abs(pct_values - original_pct), na.rm = TRUE),
    min_pct = min(pct_values, na.rm = TRUE),
    max_pct = max(pct_values, na.rm = TRUE),
    flip_count = sum(label_values != original_label),
    perturbation_count = length(label_values)
  )
}

calc_prediction <- function(values, clinical) {
  patient <- make_patient_row(values, clinical)

  fusion_pred <- predict(fusion_model, newdata = patient)
  fusion_score <- as.numeric(fusion_pred$predicted)[1]
  fusion_pct <- percentile_of(fusion_score, fusion_train_score)
  fusion_high <- fusion_score > fusion_cutoff
  surv <- extract_survival(fusion_pred, c(365, 1095, 1825))

  clinical_score <- as.numeric(predict(clinical_model, newdata = patient, type = "lp"))[1]
  clinical_pct <- percentile_of(clinical_score, clinical_train_score)
  clinical_high <- clinical_score > clinical_cutoff

  finalcox_score <- sum(as.numeric(unlist(patient[1, genes, drop = FALSE], use.names = FALSE)) * coef_final[genes])
  finalcox_pct <- percentile_of(finalcox_score, finalcox_train_score)
  finalcox_high <- finalcox_score > finalcox_cutoff

  directions <- c(
    Fusion_RSF = fusion_high,
    Clinical_Cox = clinical_high,
    Final_Cox = finalcox_high
  )
  agreement_n <- max(table(directions))

  values_vec <- setNames(as.numeric(unlist(patient[1, genes, drop = FALSE], use.names = FALSE)), genes)
  outside_minmax <- genes[
    values_vec < gene_min[genes] |
      values_vec > gene_max[genes]
  ]
  outside_1_99 <- genes[
    values_vec < gene_q01[genes] |
      values_vec > gene_q99[genes]
  ]

  coverage_status <- if (length(outside_minmax) > 0) {
    "red"
  } else if (length(outside_1_99) > 0) {
    "yellow"
  } else {
    "green"
  }

  xai <- local_marginal_xai(patient, fusion_pct)
  sensitivity <- local_sensitivity(patient, fusion_score, fusion_pct)

  list(
    patient = patient,
    values = values_vec,
    clinical = clinical,
    fusion_pred = fusion_pred,
    fusion_score = fusion_score,
    fusion_pct = fusion_pct,
    fusion_high = fusion_high,
    surv_1y = surv[1],
    surv_3y = surv[2],
    surv_5y = surv[3],
    clinical_score = clinical_score,
    clinical_pct = clinical_pct,
    clinical_high = clinical_high,
    finalcox_score = finalcox_score,
    finalcox_pct = finalcox_pct,
    finalcox_high = finalcox_high,
    agreement_n = as.integer(agreement_n),
    coverage_status = coverage_status,
    outside_minmax = outside_minmax,
    outside_1_99 = outside_1_99,
    xai = xai,
    sensitivity = sensitivity
  )
}

overall_text <- function(x) {
  agreement_note <- if (x$agreement_n == 3) {
    "Fusion RSF、Clinical Cox与Final multivariable Cox三者风险方向一致。"
  } else {
    "三个模型中有2/3风险方向一致，提示需要结合可靠性信息谨慎解释。"
  }

  if (isTRUE(x$fusion_high)) {
    list(
      level = "较高风险方向",
      brief = paste0("核心Fusion RSF提示较高风险方向。", agreement_note),
      class = "high"
    )
  } else {
    list(
      level = "较低风险方向",
      brief = paste0("核心Fusion RSF提示较低风险方向。", agreement_note),
      class = "low"
    )
  }
}

status_badge <- function(ok, good, bad, warn = FALSE) {
  if (warn) {
    div(class = "qc-badge qc-warn", "!", div(class = "qc-text", bad))
  } else if (ok) {
    div(class = "qc-badge qc-ok", "✓", div(class = "qc-text", good))
  } else {
    div(class = "qc-badge qc-bad", "×", div(class = "qc-text", bad))
  }
}

metric_card <- function(number, label, note = NULL) {
  div(
    class = "metric-card",
    div(class = "metric-number", number),
    div(class = "metric-label", label),
    if (!is.null(note)) div(class = "metric-note", note)
  )
}

risk_gauge <- function(percentile) {
  p <- clamp(percentile)
  div(
    class = "risk-gauge-wrap",
    div(
      class = "risk-gauge",
      div(class = "risk-marker", style = paste0("left:calc(", p, "% - 7px);"))
    ),
    div(
      class = "risk-label-row",
      span("较低风险位置"),
      strong(paste0("训练集第 ", round(p), " 百分位")),
      span("较高风险位置")
    )
  )
}

score_bar <- function(label, value, max_value = 1) {
  pct <- clamp(100 * value / max_value)
  div(
    class = "score-block",
    div(
      class = "score-head",
      span(label),
      strong(sprintf("%.3f", value))
    ),
    div(
      class = "bar-track",
      div(class = "bar-fill", style = paste0("width:", pct, "%;"))
    )
  )
}

reliability_card <- function(title, status, text, detail = NULL) {
  cls <- switch(
    status,
    green = "reliability-card reliability-green",
    yellow = "reliability-card reliability-yellow",
    red = "reliability-card reliability-red",
    "reliability-card"
  )

  div(
    class = cls,
    div(class = "reliability-title", title),
    div(class = "reliability-text", text),
    if (!is.null(detail)) div(class = "reliability-detail", detail)
  )
}

xai_table_ui <- function(xai_df, n = 10) {
  if (is.null(xai_df) || nrow(xai_df) == 0) return(NULL)
  show <- head(xai_df, n)

  rows <- lapply(
    seq_len(nrow(show)),
    function(i) {
      tags$tr(
        tags$td(show$Display[i]),
        tags$td(show$Patient_value[i]),
        tags$td(sprintf("%+.2f", show$Delta_percentile_points[i])),
        tags$td(show$Direction[i])
      )
    }
  )

  tags$table(
    class = "data-table xai-table",
    tags$thead(
      tags$tr(
        tags$th("特征"),
        tags$th("当前值"),
        tags$th("风险百分位变化"),
        tags$th("模型局部方向")
      )
    ),
    tags$tbody(rows)
  )
}

model_performance_ui <- function(df) {
  tagList(
    lapply(
      seq_len(nrow(df)),
      function(i) {
        m <- df[i, ]
        div(
          class = "perf-block",
          div(class = "perf-title", m$Model),
          div(
            class = "perf-grid",
            div(class = "perf-cell", span("C-index"), strong(sprintf("%.3f", m$C_index))),
            div(class = "perf-cell", span("1年AUC"), strong(sprintf("%.3f", m$AUC_1y))),
            div(class = "perf-cell", span("3年AUC"), strong(sprintf("%.3f", m$AUC_3y))),
            div(class = "perf-cell", span("5年AUC"), strong(sprintf("%.3f", m$AUC_5y)))
          )
        )
      }
    )
  )
}

css_text <- "
*,
*::before,
*::after{
  box-sizing:border-box;
}
html,
body{
  width:100%;
  max-width:100%;
  overflow-x:hidden;
}
body{
  background:#f4f7fb;
  color:#172033;
  font-family:'Microsoft YaHei','PingFang SC','Noto Sans CJK SC',Arial,sans-serif;
}
.row,
[class*='col-'],
.card,
.metric-card,
.flow-card,
.upload-zone,
.report-shell{
  min-width:0;
  max-width:100%;
}
.card,
.metric-card,
.flow-card,
.upload-zone,
.report-shell{
  overflow-wrap:anywhere;
}
.navbar{
  background:#102f4f !important;
  border:none !important;
  box-shadow:0 2px 14px rgba(16,47,79,.14);
}
.navbar-default .navbar-brand,
.navbar-default .navbar-nav>li>a{
  color:#fff !important;
  font-weight:650;
}
.navbar-default .navbar-brand{
  cursor:pointer;
  transition:background .15s ease,color .15s ease;
}
.navbar-default .navbar-brand:hover,
.navbar-default .navbar-brand:focus{
  background:#0c2742 !important;
  color:#fff !important;
}
.navbar-default .navbar-nav>.active>a,
.navbar-default .navbar-nav>.active>a:hover{
  background:#1d5f8d !important;
  color:#fff !important;
}
.container-fluid{
  width:100%;
  max-width:1340px;
  padding-left:20px;
  padding-right:20px;
}
.form-control,
.progress,
.shiny-input-container,
.shiny-file-input-progress{
  max-width:100%;
}
.hero{
  margin:20px 0 18px 0;
  padding:42px 40px;
  border-radius:22px;
  color:white;
  background:linear-gradient(135deg,#102f4f 0%,#1f6b98 100%);
  box-shadow:0 12px 30px rgba(16,47,79,.18);
}
.hero-kicker{
  font-size:13px;
  letter-spacing:1.6px;
  opacity:.80;
  margin-bottom:9px;
}
.hero h1{
  margin:0 0 12px 0;
  font-size:40px;
  font-weight:850;
}
.hero-sub{
  font-size:19px;
  line-height:1.65;
  margin-bottom:10px;
  max-width:900px;
}
.hero-mission{
  margin-top:4px;
  font-size:16px;
  line-height:1.7;
  font-weight:700;
  opacity:.96;
}
.hero-note{
  margin-top:5px;
  font-size:13px;
  opacity:.82;
}
.hero-actions{
  margin-top:22px;
  display:flex;
  gap:10px;
  flex-wrap:wrap;
}
.hero-btn{
  display:inline-block;
  padding:11px 18px;
  border-radius:10px;
  background:white;
  color:#174d70 !important;
  font-weight:800;
  text-decoration:none !important;
  cursor:pointer;
}
.hero-btn-secondary{
  display:inline-block;
  padding:11px 18px;
  border-radius:10px;
  border:1px solid rgba(255,255,255,.55);
  color:white !important;
  font-weight:750;
  text-decoration:none !important;
  cursor:pointer;
}
.card{
  background:#fff;
  border:1px solid #e7edf3;
  border-radius:18px;
  padding:22px;
  margin-bottom:18px;
  box-shadow:0 5px 18px rgba(28,61,91,.07);
}
.section-title{
  font-size:22px;
  font-weight:820;
  margin:0 0 14px 0;
}
.section-sub{
  color:#667585;
  line-height:1.7;
  margin-bottom:15px;
}
.metric-row{
  display:grid;
  grid-template-columns:repeat(4,1fr);
  gap:16px;
  margin-bottom:18px;
}
.metric-card{
  background:white;
  border:1px solid #e7edf3;
  border-radius:18px;
  padding:22px 16px;
  text-align:center;
  box-shadow:0 5px 18px rgba(28,61,91,.07);
}
.metric-number{
  color:#1e638f;
  font-size:34px;
  line-height:1.1;
  font-weight:850;
}
.metric-label{
  margin-top:8px;
  font-size:14px;
  color:#4f5f6f;
}
.metric-note{
  margin-top:5px;
  font-size:11px;
  color:#8a96a3;
}
.workflow{
  display:flex;
  flex-wrap:wrap;
  gap:12px;
  width:100%;
}
.flow-card{
  position:relative;
  flex:1 1 205px;
  min-width:0;
  padding:18px 14px;
  background:#f7fbfe;
  border:1px solid #dfeaf2;
  border-radius:15px;
  min-height:125px;
}
.flow-num{
  color:#1e638f;
  font-size:12px;
  font-weight:850;
  letter-spacing:1px;
}
.flow-title{
  margin:8px 0 5px 0;
  font-size:17px;
  font-weight:820;
}
.flow-text{
  font-size:12px;
  color:#667585;
  line-height:1.6;
}
.three-grid{
  display:grid;
  grid-template-columns:repeat(3,minmax(0,1fr));
  gap:16px;
}
.feature-card{
  border-radius:15px;
  padding:18px;
  background:#f8fbfd;
  border:1px solid #e1ebf2;
}
.feature-title{
  margin:4px 0 7px 0;
  font-size:18px;
  font-weight:820;
}
.feature-text{
  color:#5e6d7c;
  line-height:1.65;
  font-size:14px;
}
.audience-tag{
  display:inline-flex;
  padding:7px 11px;
  background:#edf5fb;
  border-radius:999px;
  color:#315e7e;
  font-size:13px;
  font-weight:750;
  margin:4px 5px 4px 0;
}
.mode-tabs{
  display:grid;
  grid-template-columns:repeat(3,minmax(0,1fr));
  gap:8px;
  margin:8px 0 10px;
}
.mode-tabs .btn{
  width:100%;
  min-width:0;
  min-height:40px;
  white-space:normal;
  line-height:1.25;
}
.csv-downloads{
  display:flex;
  align-items:center;
  flex-wrap:wrap;
  gap:8px;
  margin-bottom:10px;
}
.csv-downloads .btn{
  white-space:normal;
  min-height:36px;
  text-align:left;
}
.csv-help{
  margin-top:10px;
}
.assessment-result{
  scroll-margin-top:16px;
}
.assessment-result:focus-visible{
  outline:2px solid #1e638f;
  outline-offset:2px;
}
#mobile_result_jump:not(:empty){
  margin-bottom:12px;
}
@media(max-width:767px){
  #mobile_result_jump:not(:empty){
    position:fixed;
    right:max(14px,env(safe-area-inset-right));
    bottom:max(14px,env(safe-area-inset-bottom));
    z-index:10;
    margin:0;
    box-shadow:0 3px 15px rgba(16,47,79,.24);
    border-radius:6px;
  }
  #mobile_result_jump .btn{
    min-height:44px;
    padding:11px 14px;
  }
}
.mode-btn{
  padding:13px 12px;
  border:1px solid #d8e3eb;
  background:#f9fbfd;
  border-radius:12px;
  text-align:center;
  font-weight:750;
  cursor:pointer;
}
.advanced-panel{
  margin-top:14px;
  border-top:1px solid #edf1f4;
  padding-top:10px;
}
.advanced-summary{
  cursor:pointer;
  user-select:none;
  -webkit-user-select:none;
  display:flex;
  align-items:center;
  justify-content:space-between;
  padding:11px 12px;
  border-radius:10px;
  color:#27485f;
  background:#f7fafc;
  border:1px solid #e3ebf1;
  font-weight:750;
  list-style:none;
  transition:background .15s ease,border-color .15s ease;
}
.advanced-summary:hover{
  background:#eef6fc;
  border-color:#c7ddea;
}
.advanced-summary::-webkit-details-marker{
  display:none;
}
.advanced-summary::after{
  content:'▾';
  color:#1e638f;
  font-size:15px;
  margin-left:10px;
}
details[open] > .advanced-summary::after{
  content:'▴';
}
.advanced-panel[open] > .advanced-summary{
  margin-bottom:10px;
}
.upload-zone{
  padding:16px;
  background:#f7fbfe;
  border:1px dashed #aac7da;
  border-radius:14px;
}
.info-strip{
  padding:13px 15px;
  border-radius:12px;
  background:#eef6fc;
  border:1px solid #d7e8f4;
  line-height:1.65;
}
.warn-strip{
  padding:13px 15px;
  border-radius:12px;
  background:#fff7e8;
  border:1px solid #efdcae;
  line-height:1.65;
  margin-bottom:13px;
}
.good-strip{
  padding:13px 15px;
  border-radius:12px;
  background:#edf8f2;
  border:1px solid #cce7d7;
  line-height:1.65;
}
.qc-grid{
  display:grid;
  grid-template-columns:repeat(4,1fr);
  gap:10px;
  margin:13px 0 4px 0;
}
.qc-badge{
  padding:13px;
  border-radius:13px;
  font-size:22px;
  font-weight:850;
  text-align:center;
}
.qc-text{
  margin-top:5px;
  font-size:11px;
  font-weight:650;
}
.qc-ok{background:#edf8f2;color:#27734c;border:1px solid #cce7d7;}
.qc-warn{background:#fff7e8;color:#9a6b1d;border:1px solid #efdcae;}
.qc-bad{background:#fdeeee;color:#a34b4b;border:1px solid #efcccc;}
.qc-pending{
  background:#f4f6f8;
  color:#85919d;
  border:1px solid #dfe5ea;
}
.qc-pending .qc-symbol{
  display:inline-block;
  animation:qcPulse 1s ease-in-out infinite;
}
@keyframes qcPulse{
  0%,100%{opacity:.35;}
  50%{opacity:1;}
}
.data-table{
  width:100%;
  border-collapse:collapse;
  margin-top:10px;
}
.data-table th,.data-table td{
  padding:8px 10px;
  border-bottom:1px solid #edf1f4;
  text-align:left;
}
.data-table th{
  background:#f6f9fb;
  font-size:12px;
}
.result-hero{
  padding:24px;
  border-radius:17px;
  background:#f7fafc;
  border:1px solid #e1e9ef;
  margin-bottom:14px;
}
.result-eyebrow{
  font-size:13px;
  color:#637383;
  margin-bottom:4px;
}
.result-main{
  font-size:32px;
  font-weight:850;
  margin-bottom:5px;
}
.result-sub{
  color:#5d6b79;
  line-height:1.65;
}
.model-grid{
  display:grid;
  grid-template-columns:1fr 1fr;
  gap:14px;
  margin-bottom:14px;
}
.model-card{
  padding:18px;
  border-radius:15px;
  background:#fff;
  border:1px solid #e0e8ef;
}
.model-name{
  font-size:15px;
  color:#617080;
}
.model-judgement{
  font-size:25px;
  font-weight:820;
  margin:4px 0;
}
.risk-gauge-wrap{
  margin-top:11px;
}
.risk-gauge{
  position:relative;
  height:10px;
  border-radius:999px;
  background:linear-gradient(90deg,#d8edf8 0%,#eef2f5 50%,#f2d7d4 100%);
}
.risk-marker{
  position:absolute;
  top:-4px;
  width:14px;
  height:18px;
  border-radius:5px;
  background:#163f62;
  box-shadow:0 1px 5px rgba(0,0,0,.2);
}
.risk-label-row{
  display:flex;
  justify-content:space-between;
  gap:8px;
  font-size:11px;
  color:#7b8793;
  margin-top:6px;
}
.risk-label-row strong{
  color:#384757;
}
.survival-summary{
  display:grid;
  grid-template-columns:repeat(3,minmax(0,1fr));
  gap:12px;
  margin:14px 0 6px 0;
}
.surv-mini{
  padding:14px 10px;
  background:#f6f9fb;
  border-radius:13px;
  text-align:center;
}
.surv-year{
  font-size:12px;
  color:#687786;
}
.surv-value{
  font-size:24px;
  font-weight:820;
  margin-top:4px;
}
.report-shell{
  background:#fff;
  border:1px solid #dfe7ee;
  border-radius:18px;
  padding:28px;
  box-shadow:0 6px 18px rgba(28,61,91,.08);
  margin-bottom:18px;
}
.report-header{
  display:flex;
  justify-content:space-between;
  gap:20px;
  align-items:flex-start;
  border-bottom:2px solid #e7edf3;
  padding-bottom:17px;
  margin-bottom:18px;
}
.report-title{
  font-size:27px;
  font-weight:850;
}
.report-meta{
  text-align:right;
  color:#6a7886;
  font-size:12px;
  line-height:1.65;
}
.report-section{
  padding:15px 0;
  border-bottom:1px solid #edf1f4;
}
.report-section:last-child{
  border-bottom:none;
}
.report-section-title{
  font-size:17px;
  font-weight:820;
  margin-bottom:10px;
}
.report-actions{
  display:flex;
  gap:10px;
  flex-wrap:wrap;
  margin-bottom:18px;
}
.score-block{
  margin-bottom:16px;
}
.score-head{
  display:flex;
  justify-content:space-between;
  align-items:center;
  margin-bottom:6px;
}
.bar-track{
  width:100%;
  height:12px;
  background:#edf1f4;
  border-radius:999px;
  overflow:hidden;
}
.bar-fill{
  height:100%;
  border-radius:999px;
  background:linear-gradient(90deg,#7bb3d5,#1e638f);
}
.pair-row{
  display:grid;
  grid-template-columns:90px 1fr;
  gap:12px;
  align-items:start;
  padding:11px 0;
  border-bottom:1px solid #edf1f4;
}
.pair-time{
  font-weight:820;
}
.pair-values{
  display:grid;
  grid-template-columns:1fr 1fr;
  gap:10px;
}
.pair-chip{
  background:#f6f9fb;
  border-radius:11px;
  padding:10px 12px;
}
.pair-chip strong{
  float:right;
}
.vimp-row{
  margin-bottom:11px;
}
.vimp-head{
  display:flex;
  justify-content:space-between;
  margin-bottom:5px;
  font-size:13px;
}
.vimp-track{
  height:10px;
  background:#edf1f4;
  border-radius:999px;
  overflow:hidden;
}
.vimp-fill{
  height:100%;
  border-radius:999px;
  background:#1e638f;
}
.evidence-grid{
  display:grid;
  grid-template-columns:repeat(4,1fr);
  gap:14px;
}
.evidence-card{
  padding:16px;
  border-radius:14px;
  background:#f8fbfd;
  border:1px solid #e1eaf1;
}
.evidence-number{
  font-size:27px;
  font-weight:820;
  color:#1e638f;
}
.evidence-label{
  margin-top:5px;
  font-size:13px;
  color:#536372;
}
.roadmap{
  display:flex;
  flex-wrap:wrap;
  align-items:center;
  gap:9px;
}
.road-step{
  padding:12px 14px;
  border-radius:12px;
  background:#f6f9fb;
  border:1px solid #dfe7ee;
  font-weight:750;
}
.road-step-current{
  background:#e9f4fb;
  border-color:#bcd9ea;
  color:#1e638f;
}
.road-arrow{
  color:#8796a4;
}
.small-note{
  color:#74818e;
  font-size:12px;
  line-height:1.65;
}
.footer-box{
  color:#687786;
  font-size:12px;
  line-height:1.7;
}
.btn-primary{
  background:#1e638f;
  border-color:#1e638f;
}
.btn-primary:hover{
  background:#164e72;
  border-color:#164e72;
}
.form-control{
  border-radius:10px;
}


.maturity-strip{
  display:flex;
  align-items:flex-start;
  gap:14px;
  padding:16px 18px;
  margin-bottom:18px;
  border-radius:15px;
  background:linear-gradient(90deg,#edf6fb,#f8fbfd);
  border:1px solid #d4e6f1;
}
.maturity-label{
  flex:0 0 auto;
  padding:6px 10px;
  border-radius:999px;
  background:#1e638f;
  color:white;
  font-size:12px;
  font-weight:800;
}
.maturity-text{
  color:#435566;
  line-height:1.7;
  font-size:14px;
}
.tech-principle{
  display:grid;
  grid-template-columns:1fr 44px 1fr;
  gap:14px;
  align-items:stretch;
}
.tech-stage{
  background:#f8fbfd;
  border:1px solid #dfeaf2;
  border-radius:16px;
  padding:20px;
}
.tech-stage-title{
  font-size:18px;
  font-weight:820;
  margin-bottom:5px;
}
.tech-stage-sub{
  font-size:12px;
  color:#71808e;
  margin-bottom:15px;
  line-height:1.6;
}
.tech-step{
  display:grid;
  grid-template-columns:34px 1fr;
  gap:10px;
  align-items:start;
  padding:10px 0;
  border-bottom:1px solid #edf1f4;
}
.tech-step:last-child{
  border-bottom:none;
}
.tech-num{
  width:30px;
  height:30px;
  display:flex;
  align-items:center;
  justify-content:center;
  border-radius:9px;
  background:#e8f3fa;
  color:#1e638f;
  font-weight:850;
  font-size:12px;
}
.tech-step-title{
  font-weight:800;
  margin-bottom:3px;
}
.tech-step-text{
  color:#657482;
  font-size:12px;
  line-height:1.55;
}
.tech-arrow-column{
  display:flex;
  align-items:center;
  justify-content:center;
  color:#7b91a5;
  font-size:30px;
  font-weight:300;
}
.tech-output-grid{
  display:grid;
  grid-template-columns:repeat(2,minmax(0,1fr));
  gap:9px;
  margin-top:12px;
}
.tech-output{
  padding:10px 11px;
  border-radius:11px;
  background:white;
  border:1px solid #e1e9ef;
  font-size:12px;
  font-weight:750;
  color:#405363;
}
.transparency-note{
  margin-top:15px;
  padding:13px 15px;
  border-left:4px solid #1e638f;
  background:#f5f9fc;
  color:#536473;
  line-height:1.7;
  font-size:12px;
}
@media(max-width:900px){
  .tech-principle{
    grid-template-columns:1fr;
  }
  .tech-arrow-column{
    transform:rotate(90deg);
    min-height:25px;
  }
}

.site-footer{
  max-width:1340px;
  margin:8px auto 24px auto;
  padding:13px 20px;
  color:#74818e;
  font-size:12px;
  line-height:1.7;
  text-align:center;
}

@media(max-width:950px){
  .metric-row,.evidence-grid{grid-template-columns:repeat(2,1fr);}
  .three-grid,.model-grid{grid-template-columns:1fr;}
  .qc-grid{grid-template-columns:1fr 1fr;}
}
@media(max-width:600px){
  .metric-row,.evidence-grid,.survival-summary,.qc-grid{grid-template-columns:1fr;}
  .flow-card{flex-basis:100%;}
  .hero{padding:28px 24px;}
  .hero h1{font-size:30px;}
  .report-header{display:block;}
  .report-meta{text-align:left;margin-top:9px;}
}
@media print{
  .navbar,.report-actions,.shiny-notification,.no-print,.site-footer{display:none !important;}
  body{background:white;}
  .container-fluid{max-width:none;}
  .report-shell{box-shadow:none;border:none;}
  .report-section-title{break-after:avoid-page;page-break-after:avoid;}
  .report-header,.report-section:last-child,.model-card,.surv-mini,.data-table tr{
    break-inside:avoid-page;
    page-break-inside:avoid;
  }
}
"




css_text <- paste0(css_text, "
.input-group-title{font-size:14px;font-weight:800;color:#27485f;margin:13px 0 8px 0;}
.clinical-input-grid{display:grid;grid-template-columns:1fr;gap:4px;}
.model-grid.three{grid-template-columns:repeat(3,minmax(0,1fr));}
.reliability-grid{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:12px;margin:14px 0;}
.reliability-card{padding:16px;border-radius:14px;border:1px solid #dfe7ee;background:#f7fafc;min-height:132px;}
.reliability-green{background:#edf8f2;border-color:#cce7d7;}
.reliability-yellow{background:#fff7e8;border-color:#efdcae;}
.reliability-red{background:#fdeeee;border-color:#efcccc;}
.reliability-title{font-size:14px;font-weight:850;margin-bottom:7px;}
.reliability-text{font-size:17px;font-weight:820;margin-bottom:5px;}
.reliability-detail{font-size:11px;line-height:1.55;color:#677583;}
.xai-table td:nth-child(3){font-weight:800;}
.perf-block{padding:14px 0;border-bottom:1px solid #edf1f4;}
.perf-block:last-child{border-bottom:none;}
.perf-title{font-size:14px;font-weight:820;margin-bottom:9px;color:#344b5e;}
.perf-grid{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:8px;}
.perf-cell{padding:9px;border-radius:10px;background:#f6f9fb;text-align:center;}
.perf-cell span{display:block;font-size:10px;color:#71808e;}
.perf-cell strong{display:block;margin-top:3px;font-size:15px;}
.xai-note{font-size:11px;color:#71808e;line-height:1.6;margin-top:8px;}
.multimodal-chip-row{display:flex;gap:7px;flex-wrap:wrap;margin:8px 0 3px 0;}
.multimodal-chip{padding:6px 9px;border-radius:999px;background:#edf5fb;color:#315e7e;font-size:11px;font-weight:750;}
@media(max-width:950px){.model-grid.three,.reliability-grid{grid-template-columns:1fr;}.perf-grid{grid-template-columns:repeat(2,minmax(0,1fr));}}
@media(max-width:600px){.perf-grid{grid-template-columns:1fr 1fr;}}
.validation-hero{padding:22px;border-radius:17px;background:linear-gradient(135deg,#eef7fc 0%,#f8fbfd 100%);border:1px solid #d4e6f1;margin-bottom:18px;}
.validation-hero-title{font-size:22px;font-weight:850;color:#173f5f;margin-bottom:7px;}
.validation-hero-text{font-size:13px;line-height:1.7;color:#526676;}
.validation-chain{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:10px;margin:14px 0 6px 0;}
.validation-step{padding:13px 12px;border-radius:12px;background:#fff;border:1px solid #dfe8ef;text-align:center;}
.validation-step strong{display:block;color:#1e638f;font-size:18px;margin-bottom:3px;}
.validation-step span{font-size:11px;color:#697989;line-height:1.45;white-space:pre-line;}
.validation-step-core{background:#f2f8fc;border:2px solid #8fc0dd;box-shadow:0 3px 10px rgba(30,99,143,.08);}
.validation-step-core strong{color:#155b86;}
.validation-step-extension{background:#fbfcfd;border:1px dashed #9aaab7;}
.validation-step-extension strong{color:#556979;}
.validation-comparison{
  display:grid;
  grid-template-columns:repeat(2,minmax(0,1fr));
  gap:8px;
  margin:12px 0;
}
.validation-comparison > div{
  padding:10px 12px;
  border:1px solid #dfe8ef;
  border-radius:10px;
  background:#fff;
  font-size:12px;
}
.validation-comparison strong{
  display:block;
  font-size:20px;
  color:#1e638f;
}
.validation-details{
  margin-top:16px;
}
.validation-details-body{
  margin-top:14px;
}
.evidence-note{margin-top:10px;padding:12px 14px;border-radius:11px;background:#f7fafc;border:1px solid #e4ebf1;font-size:12px;line-height:1.65;color:#5b6e7e;}
.evidence-line + .evidence-line{margin-top:4px;}
.evidence-line strong{color:#274f6c;}
.calibration-note{margin-top:10px;padding:12px 14px;border-radius:11px;background:#fff7e8;border:1px solid #efdcae;font-size:12px;line-height:1.65;color:#725820;}
/* V4.6：03区域重新计算时保持旧画面可见，避免Shiny默认opacity变化造成闪烁 */
#prediction_area.recalculating,
#no_prediction_hint.recalculating,
#assessment_survival_plot.recalculating{
  opacity:1 !important;
  transition:none !important;
}

.crossplatform-focus{margin:0 0 12px 0;padding:13px 15px;border-radius:12px;background:#eef7fc;border:1px solid #c7e1f0;color:#274f69;font-size:12px;line-height:1.7;}
.crossplatform-focus strong{color:#155e8a;font-size:13px;}
.crossplatform-focus .focus-number{font-size:22px;font-weight:850;color:#1e638f;margin:0 4px;}

@media(max-width:950px){.validation-chain{grid-template-columns:repeat(2,minmax(0,1fr));}}
@media(max-width:600px){.validation-chain{grid-template-columns:1fr;}}
")


# ------------------------------------------------------------
# V43_COMPETITION_POLISH: evidence hierarchy + calibration wording + cross-platform labeling
# 5. UI
# ------------------------------------------------------------
ui <- navbarPage(
  title = "NeuroLLPSAI",
  id = "tabs",
  header = tags$head(
    tags$style(HTML(css_text)),
    tags$script(src = "case-controls.js"),
    tags$script(HTML("
      $(document).on('click', '.navbar-brand', function(e){
        e.preventDefault();
        Shiny.setInputValue('brand_home', Date.now(), {priority:'event'});
      });
    "))
  ),
  footer = div(
    class = "site-footer",
    "NeuroLLPSAI · 多模态云端科研应用原型 · 当前阶段不用于临床诊疗决策"
  ),

  # ====================== 首页 ==============================
  tabPanel(
    "首页",
    fluidPage(
      div(
        class = "hero",
        div(class = "hero-kicker", "AI+X · MULTIMODAL NEUROBLASTOMA PROGNOSIS"),
        h1("NeuroLLPSAI"),
        div(
          class = "hero-sub",
          "融合MYCN、临床分层与LLPS相关分子特征的可解释多模态生存人工智能原型"
        ),
        div(
          class = "hero-mission",
          "将标准化临床—分子输入转化为可解释、可追溯、带可靠性提示的预后研究信息"
        ),
        div(
          class = "hero-note",
          "10项多模态输入（年龄 / MYCN / INSS + 7基因） → 自动质控 → Fusion RSF → 患者级XAI → AI可靠性 → 报告输出"
        ),
        div(
          class = "hero-actions",
          actionLink("go_assess", "开始智能评估", class = "hero-btn"),
          actionLink("go_report_demo", "查看报告结构", class = "hero-btn-secondary")
        )
      ),

      div(
        class = "metric-row",
        metric_card(sprintf("%.3f", external_fusion$C_index), "独立外部 C-index",
                    sprintf("E-MTAB-8248 n=%d · Bootstrap 95%% CI %s", external_uncertainty$n, external_cindex_ci)),
        metric_card(sprintf("%.3f / %.3f", external_fusion$AUC_3y, external_fusion$AUC_5y), "外部 3年 / 5年 AUC",
                    sprintf("1年 AUC %.3f", external_fusion$AUC_1y)),
        metric_card(sprintf("%.4f", external_prediction_error$ibs_1to5y), "外部预测误差", "1–5年 IBS · 越低越好"),
        metric_card(reliability_percent(external_reliability_summary$stable, external_uncertainty$n), "外部局部稳定",
                    sprintf("%d/%d 例在14次轻微扰动下无标签翻转", external_reliability_summary$stable, external_uncertainty$n))
      ),
      div(
        class = "evidence-note",
        div(
          class = "evidence-line",
          strong("独立外部验证："),
          sprintf("E-MTAB-8248 完整病例 %d 例，Fusion RSF C-index %.3f（Bootstrap 95%% CI %s）。",
                  external_uncertainty$n, external_fusion$C_index, external_cindex_ci)
        ),
        div(
          class = "evidence-line",
          strong("解释边界："),
          "外部校准提示一定风险高估倾向，1/3/5年生存概率应结合风险百分位与AI可靠性信息解释。"
        )
      ),


      div(
        class = "card",
        div(class = "section-title", "一个完整的多模态AI科研闭环"),
        div(
          class = "section-sub",
          "NeuroLLPSAI不是单纯展示风险分数，而是把生物学特征发现、临床—分子AI推理、局部解释与可靠性检查组织为同一工作流。"
        ),
        div(
          class = "workflow",
          div(class = "flow-card",
              div(class = "flow-num", "STEP 01"),
              div(class = "flow-title", "多模态输入"),
              div(class = "flow-text", "输入年龄分层、MYCN、INSS及7基因标准化表达。")),
          div(class = "flow-card",
              div(class = "flow-num", "STEP 02"),
              div(class = "flow-title", "自动质控"),
              div(class = "flow-text", "检查输入完整性、数值格式及训练分布覆盖。")),
          div(class = "flow-card",
              div(class = "flow-num", "STEP 03"),
              div(class = "flow-title", "Fusion RSF"),
              div(class = "flow-text", "核心AI联合学习临床、MYCN与分子特征的非线性生存关系。")),
          div(class = "flow-card",
              div(class = "flow-num", "STEP 04"),
              div(class = "flow-title", "XAI + 可靠性"),
              div(class = "flow-text", "解释患者级风险驱动因素，并报告数据覆盖、模型一致性和局部稳定性。")),
          div(class = "flow-card",
              div(class = "flow-num", "STEP 05"),
              div(class = "flow-title", "结构化报告"),
              div(class = "flow-text", "形成可保存、可追溯的科研评估报告。"))
        )
      ),

      fluidRow(
        column(
          7,
          div(
            class = "card",
            div(class = "section-title", "面向谁使用？"),
            span(class = "audience-tag", "儿童肿瘤临床科研人员"),
            span(class = "audience-tag", "转化医学研究人员"),
            span(class = "audience-tag", "分子检测/生信分析人员"),
            br(), br(),
            div(
              class = "section-sub",
              "当前原型面向科研和场景验证，不面向普通患者自诊，也不替代临床分期、病理、影像、治疗反应或医生综合判断。"
            )
          )
        ),
        column(
          5,
          div(
            class = "card",
            div(class = "section-title", "核心技术"),
            div(class = "feature-text", strong("MYCN × LLPS："), "用于上游生物学约束和七基因特征发现。"),
            br(),
            div(class = "feature-text", strong("多模态Fusion RSF："), "患者级输入包含年龄≥18月、MYCN、INSS和7基因表达。"),
            br(),
            div(class = "feature-text", strong("XAI + 可靠性："), "解释模型局部行为，并识别分布外、模型分歧或局部敏感病例。")
          )
        )
      ),

      div(
        class = "card footer-box",
        strong("产品定位："),
        "面向临床科研与转化研究场景的云端可交互应用原型；尚未进入临床部署阶段。"
      )
    )
  ),

  # ====================== 智能评估 ==========================
  tabPanel(
    "智能评估",
    fluidPage(
      fluidRow(
        column(
          width = 5,
          uiOutput("mobile_result_jump", class = "no-print"),
          div(
            class = "card",
            tags$h2(class = "section-title", "多模态数据输入"),
            div(
              class = "info-strip",
              "载入示例可直接查看结果。评估新样本时，请提供七基因表达并选择三项临床资料。"
            ),
            div(
              class = "mode-tabs",
              actionButton("demo_low", "低风险示例"),
              actionButton("demo_high", "高风险示例"),
              actionButton("demo_boundary", "临界示例", title = "合成样本，用于展示模型分歧和扰动翻转")
            ),
            tags$p(class = "small-note", "临界示例为合成样本，用来观察模型分歧和扰动翻转。"),

            div(class = "input-group-title", "临床与MYCN输入"),
            div(
              class = "clinical-input-grid",
              radioButtons(
                "age_group",
                "诊断年龄分层",
                choices = c("<18月" = "0", "≥18月" = "1"),
                selected = character(0),
                inline = TRUE
              ),
              radioButtons(
                "mycn_status",
                "MYCN状态",
                choices = c("未扩增" = "0", "扩增" = "1"),
                selected = character(0),
                inline = TRUE
              ),
              selectInput(
                "inss_stage",
                "INSS分期",
                choices = c("请选择 INSS 分期" = "", inss_levels),
                selected = "",
                selectize = FALSE
              )
            ),

            div(class = "input-group-title", "分子表达输入"),
            div(
              class = "upload-zone",
              fileInput(
                "csv_file",
                "上传七基因表达 CSV",
                accept = c(".csv", "text/csv"),
                buttonLabel = "选择文件",
                placeholder = "未选择文件"
              ),
              textInput(
                "sample_id",
                "样本编号（请用匿名编号）",
                value = "",
                placeholder = "例如 NB-001"
              ),
              div(
                class = "csv-downloads",
                downloadButton("download_template", "空白 CSV 模板"),
                downloadButton("download_example", "高风险示例 CSV")
              ),
              tags$details(
                class = "csv-help",
                tags$summary(class = "advanced-summary", "CSV 格式、表达尺度与精度"),
                tags$p(class = "small-note", "模板中每个基因占一行，保留 Gene 和 Expression 两列。临床资料分别在上方填写。"),
                tags$p(class = "small-note", "训练使用 GSE49710 的已处理微阵列表达。请使用与训练数据可比的处理后表达值。服务器按原值计算，原始测序计数、TPM 和 qPCR Ct 需先另行建立并验证平台映射。"),
                tags$p(class = "small-note", "示例 CSV 保留原值（最多 17 位有效数字）。请原样上传，按下列条件选择年龄、MYCN 和 INSS。用报告中舍入后的表达值重算，预测可能变化。"),
                tags$ul(
                  class = "small-note list-unstyled",
                  tags$li("低风险 · <18 月、未扩增、1 期"),
                  tags$li("高风险 · ≥18 月、扩增、3 期"),
                  tags$li("临界 · <18 月、未扩增、4S 期")
                ),
                div(
                  class = "csv-downloads",
                  downloadButton("download_example_low", "低风险示例 CSV"),
                  downloadButton("download_example_boundary", "临界示例 CSV")
                )
              )
            ),

            tags$details(
              class = "advanced-panel",
              tags$summary(class = "advanced-summary", "手动编辑七基因表达"),
              tags$p(class = "small-note", "编辑后请核对质控区，再运行评估。"),
              div(
                id = "manual_inputs",
                lapply(genes, function(g) numericInput(paste0("manual_", g), g, value = "", step = "any"))
              )
            )
          ),

          div(
            class = "card",
            tags$h2(class = "section-title", "数据质控"),
            uiOutput("qc_summary"),
            uiOutput("input_preview"),
            br(),
            actionButton(
              "run_ai",
              "运行多模态AI预后评估",
              class = "btn-primary",
              width = "100%"
            )
          )
        ),

        column(
          width = 7,
          div(
            class = "card assessment-result",
            id = "assessment_results",
            tabindex = "-1",
            tags$h2(class = "section-title", "预测、解释与可靠性"),
            uiOutput("no_prediction_hint"),
            uiOutput("prediction_area")
          )
        )
      )
    )
  ),

  # ====================== 评估报告 ==========================
  tabPanel(
    "评估报告",
    fluidPage(
      uiOutput("report_actions", class = "no-print"),
      uiOutput("report_ui")
    )
  ),

  # ====================== 应用与技术 ========================
  tabPanel(
    "验证与应用",
    fluidPage(
      div(
        id = "external_validation_summary",
        class = "validation-hero",
        tags$h2(class = "section-title", "独立外部验证"),
        div(class = "validation-hero-text", sprintf("E-MTAB-8248，%d 例完整病例，%d 个死亡事件。", external_uncertainty$n, external_uncertainty$events)),
        div(
          class = "validation-comparison",
          div("Fusion RSF C-index", strong(sprintf("%.3f", external_fusion$C_index))),
          div("临床 Cox C-index", strong(sprintf("%.3f", external_clinical$C_index)))
        ),
        div(
          class = "validation-hero-text",
          tags$p(sprintf("复赛审计复算的配对差值为 %+.3f，95%% 区间 %+.3f 至 %+.3f。",
                         external_fusion$C_index - external_clinical$C_index,
                         external_uncertainty$paired_low, external_uncertainty$paired_high)),
          sprintf("Fusion RSF 的 1 / 3 / 5 年 AUC 为 %.3f / %.3f / %.3f。", external_fusion$AUC_1y, external_fusion$AUC_3y, external_fusion$AUC_5y)
        ),
        div(
          class = "calibration-note",
          external_calibration_note
        )
      ),

      tags$details(
        id = "validation_details",
        class = "validation-details",
        tags$summary(class = "advanced-summary", "查看完整验证指标与研究方法"),
        div(
          class = "validation-details-body",
          div(
            class = "validation-chain",
            div(class = "validation-step", strong("246"), span("GSE49710\n预定义训练")),
            div(class = "validation-step", strong("247"), span("GSE49710\n内部验证")),
            div(class = "validation-step validation-step-core", strong(external_uncertainty$n), span("E-MTAB-8248\n独立外部验证")),
            div(class = "validation-step validation-step-extension", strong("417"), span("Agilent + Affymetrix\n跨平台稳健性扩展"))
          )
        ),

      div(
        class = "three-grid",
        div(
          class = "feature-card",
          div(class = "feature-title", "科研队列风险分层"),
          div(class = "feature-text", "把年龄、MYCN、INSS和7基因表达转化为统一的多模态AI风险百分位与1/3/5年生存预测。")
        ),
        div(
          class = "feature-card",
          div(class = "feature-title", "转化医学解释"),
          div(class = "feature-text", "以MYCN相关转录改变与LLPS候选空间为生物学起点，并对单患者Fusion RSF预测进行局部扰动解释。")
        ),
        div(
          class = "feature-card",
          div(class = "feature-title", "AI可靠性识别"),
          div(class = "feature-text", "同时检查训练分布覆盖、三个模型的风险方向一致性及轻微扰动下的局部稳定性。")
        )
      ),

      br(),

      div(
        class = "card",
        div(class = "section-title", "核心技术原理"),
        div(class = "section-sub", "网页只展示竞赛演示所需的关键链路；更完整的方法学和参数见项目文档。"),
        div(
          class = "tech-principle",
          div(
            class = "tech-stage",
            div(class = "tech-stage-title", "A · 生物学约束特征发现"),
            div(class = "tech-stage-sub", "MYCN与LLPS用于上游候选空间约束，不等同于直接测量液-液相分离。"),
            div(class = "tech-step", div(class = "tech-num", "01"), div(div(class = "tech-step-title", "MYCN相关转录差异"), div(class = "tech-step-text", "比较MYCN扩增与非扩增样本，获得MYCN相关差异表达特征。"))),
            div(class = "tech-step", div(class = "tech-num", "02"), div(div(class = "tech-step-title", "LLPS候选空间约束"), div(class = "tech-step-text", "与DrLLPS相关基因求交，缩小生物学候选空间。"))),
            div(class = "tech-step", div(class = "tech-num", "03"), div(div(class = "tech-step-title", "七基因特征形成"), div(class = "tech-step-text", "经生存分析与LASSO-Cox筛选形成7基因分子特征，并建立训练集锁定的最终多因素Cox参照。")))
          ),
          div(class = "tech-arrow-column", "→"),
          div(
            class = "tech-stage",
            div(class = "tech-stage-title", "B · 多模态AI与解释"),
            div(class = "tech-stage-sub", "患者级推理阶段真实输入年龄≥18月、MYCN、INSS及7基因表达。"),
            div(class = "tech-step", div(class = "tech-num", "04"), div(div(class = "tech-step-title", "Multimodal Fusion RSF"), div(class = "tech-step-text", "锁定随机生存森林联合建模临床、MYCN与分子特征的非线性/高阶关系。"))),
            div(class = "tech-step", div(class = "tech-num", "05"), div(div(class = "tech-step-title", "患者级XAI + 可靠性"), div(class = "tech-step-text", "逐特征边际扰动解释模型局部行为；并报告数据覆盖、模型一致性和局部敏感性。"), div(class = "tech-output-grid", div(class = "tech-output", "风险百分位"), div(class = "tech-output", "1 / 3 / 5年预测"), div(class = "tech-output", "局部风险驱动"), div(class = "tech-output", "三维可靠性"))))
          )
        ),
        div(
          class = "transparency-note",
          strong("MYCN在当前系统中的双重角色： "),
          "一方面作为上游特征发现的生物学锚点；另一方面作为Fusion RSF真实患者级输入，与年龄、INSS和7基因表达共同参与推理。"
        )
      ),

      div(
        class = "evidence-grid",
        div(class = "evidence-card", div(class = "evidence-number", sprintf("%d / %d", external_reliability_summary$agreement_3of3, external_uncertainty$n)), div(class = "evidence-label", "外部3/3模型方向一致")),
        div(class = "evidence-card", div(class = "evidence-number", sprintf("%d / %d", external_reliability_summary$coverage_good, external_uncertainty$n)), div(class = "evidence-label", "外部训练分布覆盖良好")),
        div(class = "evidence-card", div(class = "evidence-number", "0.914"), div(class = "evidence-label", "364例同患者跨技术7基因Spearman中位数")),
        div(class = "evidence-card", div(class = "evidence-number", "286 + 131"), div(class = "evidence-label", "Agilent / Affymetrix非重叠扩展病例"))
      ),

      br(),

      fluidRow(
        column(
          6,
          div(
            class = "card",
            div(class = "section-title", "内部验证：同一247例"),
            uiOutput("internal_perf_ui"),
            div(class = "small-note", "临床Cox本身具有较强预后能力；Fusion RSF并非在全部内部指标上最高，因此仅报告数值表现，不作显著性或全面优越性表述。")
          )
        ),
        column(
          6,
          div(
            class = "card",
            div(class = "section-title", "独立外部验证：E-MTAB-8248"),
            uiOutput("external_perf_ui"),
            div(class = "small-note", "Fusion RSF与Clinical Cox采用MYCN完整病例n=222；模型在外部结局评价后未重新调参。Final multivariable Cox为训练246例锁定的可解释分子参照。")
          )
        )
      ),

      fluidRow(
        column(
          6,
          div(
            class = "card",
            div(class = "section-title", "Bootstrap不确定性 + 预测误差"),
            div(class = "pair-row", div(class = "pair-time", "C-index"), div(class = "pair-values", div(class = "pair-chip", "Fusion RSF", strong(sprintf("%.3f", external_fusion$C_index))), div(class = "pair-chip", "95%CI", strong(external_cindex_ci)))),
            div(class = "pair-row", div(class = "pair-time", "1–5年IBS"), div(class = "pair-values", div(class = "pair-chip", "Fusion RSF", strong(sprintf("%.4f", external_prediction_error$ibs_1to5y))), div(class = "pair-chip", "Clinical Cox", strong(sprintf("%.4f", external_prediction_error$clinical_ibs))))),
            div(class = "small-note", "配对Bootstrap基于固定外部预测重采样，不重新训练或调参。Fusion相较Clinical Cox的指标差值CI均跨0，因此仅表述数值提升；IBS越低越好。")
          )
        ),
        column(
          6,
          div(
            class = "card",
            div(class = "section-title", "跨平台迁移性验证（非优效性比较）"),
            div(
              class = "crossplatform-focus",
              strong("跨技术主证据："),
              "364例同患者配对桥接中，7基因表达排序在不同技术体系下高度保留；Spearman中位数",
              span(class = "focus-number", "0.914"),
              "，且7/7基因均>0.70。"
            ),
            div(class = "pair-row", div(class = "pair-time", "桥接364"), div(class = "pair-values", div(class = "pair-chip", "7基因Spearman中位数", strong("0.914")), div(class = "pair-chip", "7/7基因", strong(">0.70")))),
            div(class = "pair-row", div(class = "pair-time", "扩展417"), div(class = "pair-values", div(class = "pair-chip", "辅助Rank Fusion RSF", strong("C-index 0.766")), div(class = "pair-chip", "临床基线Clinical Cox", strong("0.810")))),
            div(class = "small-note", strong("解释边界："), "该417例分析用于验证分子风险结构的跨技术可迁移性，而非证明辅助Fusion优于临床基线。417例由Agilent 286例和HG-U133plus2 131例构成；预定义rank-based辅助模型未超过Clinical Cox，因此仅作为稳健性扩展证据，不替代核心Fusion RSF。")
          )
        )
      ),

      fluidRow(
        column(
          6,
          div(
            class = "card",
            div(class = "section-title", "Fusion RSF全局变量重要性"),
            uiOutput("vimp_ui"),
            div(class = "small-note", "Permutation importance描述变量对模型预测性能的贡献，不代表因果效应。")
          )
        ),
        column(
          6,
          div(
            class = "card",
            div(class = "section-title", "AI可靠性审计：内部247 + 外部222"),
            div(class = "reliability-grid",
                reliability_comparison("模型一致性", "3/3方向一致",
                                       internal_reliability$model_agreement_3of3, external_reliability_summary$agreement_3of3),
                reliability_comparison("训练分布覆盖", "覆盖良好",
                                       internal_reliability$coverage_good, external_reliability_summary$coverage_good),
                reliability_comparison("局部稳定性", "14次轻微扰动无标签翻转",
                                       internal_reliability$local_label_stable, external_reliability_summary$stable))
          )
        )
      ),

      fluidRow(
        column(
          6,
          div(
            class = "card",
            div(class = "section-title", "实验支持"),
            uiOutput("qpcr_ui"),
            br(),
            div(class = "small-note", "现有qPCR仅作为表达方向支持；CHD5未可靠定量，不作直接因果结论。")
          )
        ),
        column(
          6,
          div(
            class = "card",
            div(class = "section-title", "从科研原型到应用转化"),
            div(class = "roadmap",
                div(class = "road-step road-step-current", "当前：云端科研应用原型"),
                div(class = "road-arrow", "→"),
                div(class = "road-step", "多中心回顾性验证"),
                div(class = "road-arrow", "→"),
                div(class = "road-step", "跨平台标准化与校准"),
                div(class = "road-arrow", "→"),
                div(class = "road-step", "前瞻性研究验证")),
            br(),
            div(class = "small-note", "该路线为后续转化规划，不代表当前系统已经具备临床部署资质。")
          )
        )
      )
      )
    )
  )
)

# ------------------------------------------------------------
# 6. Server
# ------------------------------------------------------------
server <- function(input, output, session) {

  observeEvent(input$brand_home, {
    updateNavbarPage(session, "tabs", selected = "首页")
  }, ignoreInit = TRUE)

  empty_clinical <- list(age_18m = NA_integer_, mycn_status = NA_integer_, inss_stage = "")
  empty_case <- list(
    values = NULL, clinical = empty_clinical, sample_id = "",
    source = "尚未选择分子数据", file_error = NULL, upload = NULL
  )
  draft <- reactiveVal(empty_case)
  prediction <- reactiveVal(NULL)
  report_preview <- reactiveVal(NULL)

  displayed_prediction <- reactive({
    current <- prediction()
    if (is.null(current)) report_preview() else current
  })

  observeEvent(input$go_assess, {
    updateNavbarPage(session, "tabs", selected = "智能评估")
  })

  replace_draft <- function(case) {
    draft(case)
    prediction(NULL)
    report_preview(NULL)
  }

  expression_values <- function(row) {
    setNames(as.numeric(unlist(row[1, genes, drop = FALSE], use.names = FALSE)), genes)
  }

  new_example <- function(name) {
    row <- switch(name, low = demo_low_row, high = demo_high_row, boundary = demo_boundary_row)
    list(
      values = expression_values(row),
      clinical = list(
        age_18m = row$age_18m[[1]],
        mycn_status = row$mycn_status[[1]],
        inss_stage = as.character(row$inss_stage[[1]])
      ),
      sample_id = switch(name, low = "TRAIN-REF-LOW", high = "TRAIN-REF-HIGH", boundary = "SYNTHETIC-BOUNDARY"),
      source = switch(name,
        low = "锁定训练数据：低风险参考模式",
        high = "锁定训练数据：高风险参考模式",
        boundary = "合成演示数据：临界模式"
      ),
      file_error = NULL, upload = NULL
    )
  }

  sync_controls <- function(case, revision, clear_file = FALSE, expression_only = FALSE) {
    clin <- case$clinical
    values <- if (is.null(case$values)) rep(NA_real_, length(genes)) else case$values[genes]
    fields <- ifelse(is.finite(values), sprintf("%.17g", values), "")
    message <- list(
      revision = revision,
      clear_file = clear_file,
      genes = as.list(setNames(fields, genes))
    )
    if (!expression_only) {
      message$age_group <- if (is.na(clin$age_18m)) "" else as.character(clin$age_18m)
      message$mycn_status <- if (is.na(clin$mycn_status)) "" else as.character(clin$mycn_status)
      message$inss_stage <- clin$inss_stage
      message$sample_id <- case$sample_id
    }
    session$sendCustomMessage("neuro-case-controls", message)
  }

  make_snapshot <- function(case, preview_only = FALSE) {
    result <- tryCatch(
      calc_prediction(case$values, case$clinical),
      error = function(e) {
        warning(conditionMessage(e), call. = FALSE)
        showNotification("模型运行失败，请重试或查看输入。", type = "error")
        NULL
      }
    )
    if (is.null(result)) return(NULL)

    result$sample_id <- case$sample_id
    result$source <- case$source
    result$generated_at <- Sys.time()
    result$model_version <- model_version
    result$app_version <- app_version
    result$preview_only <- preview_only
    result
  }

  edit_case <- function(field, value) {
    case <- draft()
    if (identical(field, "sample_id")) {
      case$sample_id <- trimws(value)
    } else if (identical(field, "age_group")) {
      case$clinical$age_18m <- if (value %in% c("0", "1")) as.integer(value) else NA_integer_
    } else if (identical(field, "mycn_status")) {
      case$clinical$mycn_status <- if (value %in% c("0", "1")) as.integer(value) else NA_integer_
    } else if (identical(field, "inss_stage")) {
      case$clinical$inss_stage <- if (value %in% inss_levels) value else ""
    } else if (field %in% paste0("manual_", genes)) {
      gene <- sub("^manual_", "", field)
      if (is.null(case$values)) case$values <- setNames(rep(NA_real_, length(genes)), genes)
      case$values[gene] <- suppressWarnings(as.numeric(value))
      case$source <- "手动输入"
      case$file_error <- NULL
      case["upload"] <- list(NULL)
    } else {
      return(invisible(NULL))
    }
    if (!identical(case, draft())) replace_draft(case)
  }

  run_current_case <- function() {
    case <- draft()
    qc <- build_qc(case$values, case$clinical)
    if (!is.null(case$file_error) || !qc$finite_ok || !qc$clinical_ok || !nzchar(case$sample_id)) {
      showNotification("请补全样本编号、临床变量和7基因数值后再运行评估。", type = "error")
      return(invisible(NULL))
    }
    prediction(make_snapshot(case))
  }

  observeEvent(input$case_action, {
    action <- input$case_action
    if (identical(action$type, "upload") && is.character(action$name) && length(action$name) == 1) {
      case <- empty_case
      case$source <- paste0("CSV：", action$name)
      case$upload <- list(name = action$name, size = action$size, revision = action$revision)
      replace_draft(case)
      sync_controls(case, revision = action$revision)
    } else if (identical(action$type, "edit") && is.character(action$field) && length(action$field) == 1 &&
               is.character(action$value) && length(action$value) == 1) {
      edit_case(action$field, action$value)
    } else if (identical(action$type, "run")) {
      run_current_case()
    } else if (identical(action$type, "demo")) {
      name <- action$name
      if (identical(name, "preview")) {
        if (is.null(displayed_prediction())) {
          report_preview(make_snapshot(new_example("low"), preview_only = TRUE))
        }
        updateNavbarPage(session, "tabs", selected = "评估报告")
      } else if (isTRUE(name %in% c("low", "high", "boundary"))) {
        case <- new_example(name)
        replace_draft(case)
        sync_controls(case, revision = action$revision, clear_file = TRUE)
        prediction(make_snapshot(case))
      }
    }
  })

  output$download_template <- downloadHandler(
    filename = "NeuroLLPSAI_7gene_expression_template.csv",
    content = function(file) {
      write.csv(data.frame(Gene = genes, Expression = NA_real_), file, row.names = FALSE, na = "")
    }
  )

  example_download <- function(name) {
    downloadHandler(
      filename = paste0(toupper(name), "_exact.csv"),
      content = function(file) {
        values <- new_example(name)$values
        writeLines(c("Gene,Expression", paste(genes, sprintf("%.17g", values[genes]), sep = ",")), file, useBytes = TRUE)
      }
    )
  }

  output$download_example <- example_download("high")
  output$download_example_low <- example_download("low")
  output$download_example_boundary <- example_download("boundary")

  observeEvent(input$csv_file, {
    file <- input$csv_file
    case <- draft()
    upload <- case$upload
    req(file, upload, identical(file$name, upload$name), isTRUE(file$size == upload$size))
    case["upload"] <- list(NULL)
    parsed <- tryCatch(
      read.csv(file$datapath, stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL
    )

    if (is.null(parsed)) {
      case$file_error <- "CSV读取失败。"
    } else {
      columns <- tolower(trimws(names(parsed)))
      gene_col <- which(columns == "gene")
      expr_col <- which(columns == "expression")
      if (length(gene_col) != 1 || length(expr_col) != 1) {
        case$file_error <- "CSV必须包含 Gene 和 Expression 两列。"
      } else {
        symbols <- toupper(trimws(as.character(parsed[[gene_col]])))
        missing <- setdiff(genes, symbols)
        duplicates <- unique(symbols[duplicated(symbols)])
        if (length(missing) || length(duplicates)) {
          messages <- c(
            if (length(missing)) paste0("缺少：", paste(missing, collapse = "、")),
            if (length(duplicates)) paste0("重复：", paste(duplicates, collapse = "、"))
          )
          case$file_error <- paste(messages, collapse = "，")
        } else {
          values <- suppressWarnings(as.numeric(parsed[[expr_col]][match(genes, symbols)]))
          case$values <- setNames(values, genes)
        }
      }
    }

    replace_draft(case)
    sync_controls(case, revision = upload$revision, expression_only = TRUE)
  })

  output$qc_summary <- renderUI({
    case <- draft()
    qc <- build_qc(case$values, case$clinical)
    if (!is.null(case$file_error)) {
      return(div(class = "warn-strip", strong("数据读取未通过："), case$file_error))
    }

    distribution <- switch(qc$coverage_status,
      green = status_badge(TRUE, "训练分布覆盖良好", ""),
      yellow = status_badge(FALSE, "", paste0("接近分布边缘：", paste(qc$outside_1_99, collapse = "、")), warn = TRUE),
      red = status_badge(FALSE, "", paste0("超训练范围：", paste(qc$outside_minmax, collapse = "、"))),
      invalid = div(class = "qc-badge qc-pending", "○", div(class = "qc-text", "训练分布尚未评估"))
    )

    tagList(
      div(class = "small-note", paste0("当前数据源：", case$source)),
      div(
        class = "qc-grid",
        status_badge(qc$clinical_ok, "三项临床变量已确认", "请确认年龄、MYCN及INSS"),
        status_badge(nzchar(case$sample_id), "样本编号已填写", "请填写匿名样本编号"),
        if (is.null(case$values)) {
          text <- if (is.null(case$upload)) "等待7基因表达" else "正在读取CSV"
          div(class = "qc-badge qc-pending", "○", div(class = "qc-text", text))
        } else {
          status_badge(qc$finite_ok, "7/7表达值有效", paste0("存在无效数值：", paste(qc$invalid_genes, collapse = "、")))
        },
        distribution
      ),
      if (qc$coverage_status %in% c("yellow", "red")) {
        div(class = "small-note", "可运行科研评估，结果和报告会保留分布范围提示。")
      }
    )
  })

  output$input_preview <- renderUI({
    case <- draft()
    if (is.null(case$values)) return(NULL)
    clin <- case$clinical
    gene_rows <- lapply(genes, function(g) {
      value <- case$values[[g]]
      tags$tr(
        tags$td(g),
        tags$td(if (is.finite(value)) sprintf("%.17g", value) else "待填写"),
        tags$td(sprintf("%.2f–%.2f", gene_q01[g], gene_q99[g])),
        tags$td(sprintf("%.2f–%.2f", gene_min[g], gene_max[g]))
      )
    })

    tagList(
      div(class = "multimodal-chip-row",
        span(class = "multimodal-chip", paste0("年龄：", if (is.na(clin$age_18m)) "待确认" else human_feature_value("age_18m", clin$age_18m))),
        span(class = "multimodal-chip", paste0("MYCN：", if (is.na(clin$mycn_status)) "待确认" else human_feature_value("mycn_status", clin$mycn_status))),
        span(class = "multimodal-chip", paste0("INSS：", if (!nzchar(clin$inss_stage)) "待确认" else clin$inss_stage))
      ),
      tags$table(
        class = "data-table",
        tags$thead(tags$tr(tags$th("Gene"), tags$th("Expression"), tags$th("训练1%–99%"), tags$th("训练min–max"))),
        tags$tbody(gene_rows)
      )
    )
  })

  output$mobile_result_jump <- renderUI({
    if (is.null(prediction())) return(NULL)
    tags$a(href = "#assessment_results", class = "btn btn-primary", "查看本次结果")
  })

  output$no_prediction_hint <- renderUI({
    if (!is.null(prediction())) return(NULL)
    div(class = "info-strip", strong("等待AI推理："), "完成临床变量选择与7基因表达输入，通过必要质控后运行多模态AI评估。")
  })

  output$prediction_area <- renderUI({
    x <- prediction()
    if (is.null(x)) return(NULL)
    overall <- overall_text(x)

    coverage_card <- if (x$coverage_status == "green") {
      reliability_card("数据覆盖", "green", "训练分布覆盖良好", "7基因均位于训练集1%–99%范围内。")
    } else if (x$coverage_status == "yellow") {
      reliability_card("数据覆盖", "yellow", "接近训练分布边缘", paste0("边缘基因：", paste(x$outside_1_99, collapse = "、")))
    } else {
      reliability_card("数据覆盖", "red", "存在训练范围外输入", paste0("超范围基因：", paste(x$outside_minmax, collapse = "、")))
    }

    agreement_card <- if (x$agreement_n == 3) {
      reliability_card("模型一致性", "green", "3/3方向一致", "Fusion RSF、Clinical Cox、Final multivariable Cox给出相同高/低风险方向。")
    } else {
      reliability_card("模型一致性", "yellow", "2/3方向一致", "三个模型存在方向分歧，建议结合完整临床资料和可靠性信息解释。")
    }

    stability_card <- if (x$sensitivity$flip_count == 0) {
      reliability_card("局部稳定性", "green", "轻微扰动下标签稳定", paste0("最大风险百分位变化约 ", sprintf("%.2f", x$sensitivity$max_change), " 个百分点；14次扰动均未翻转标签。"))
    } else {
      reliability_card("局部稳定性", "yellow", "存在局部敏感性", paste0("14次扰动中 ", x$sensitivity$flip_count, " 次发生风险标签翻转；最大变化约 ", sprintf("%.2f", x$sensitivity$max_change), " 个百分点。"))
    }

    tagList(
      div(
        class = "result-hero",
        div(class = "result-eyebrow", paste0("样本编号：", x$sample_id)),
        div(class = "result-main", paste0("Fusion RSF：", overall$level)),
        div(class = "result-sub", overall$brief),
        risk_gauge(x$fusion_pct)
      ),

      div(
        class = "model-grid three",
        div(class = "model-card", div(class = "model-name", "Multimodal Fusion RSF · 核心AI"), div(class = "model-judgement", if (x$fusion_high) "高风险倾向" else "低风险倾向"), div(class = "small-note", paste0("风险评分 = ", sprintf("%.3f", x$fusion_score))), risk_gauge(x$fusion_pct)),
        div(class = "model-card", div(class = "model-name", "Clinical Cox · 临床参照"), div(class = "model-judgement", if (x$clinical_high) "高风险" else "低风险"), div(class = "small-note", paste0("线性预测值 = ", sprintf("%.3f", x$clinical_score))), risk_gauge(x$clinical_pct)),
        div(class = "model-card", div(class = "model-name", "Final multivariable Cox · 分子参照"), div(class = "model-judgement", if (x$finalcox_high) "高风险" else "低风险"), div(class = "small-note", paste0("Risk Score = ", sprintf("%.3f", x$finalcox_score))), risk_gauge(x$finalcox_pct))
      ),

      div(
        class = "survival-summary",
        div(class = "surv-mini", div(class = "surv-year", "1年预测生存概率"), div(class = "surv-value", sprintf("%.1f%%", 100 * x$surv_1y))),
        div(class = "surv-mini", div(class = "surv-year", "3年预测生存概率"), div(class = "surv-value", sprintf("%.1f%%", 100 * x$surv_3y))),
        div(class = "surv-mini", div(class = "surv-year", "5年预测生存概率"), div(class = "surv-value", sprintf("%.1f%%", 100 * x$surv_5y)))
      ),

      div(
        class = "calibration-note",
        external_calibration_note,
        " ",
        actionLink("go_validation", "查看外部验证")
      ),

      plotOutput("assessment_survival_plot", height = "280px"),

      div(class = "section-title", "患者级局部XAI"),
      xai_table_ui(x$xai, n = 3),
      tags$details(class = "csv-help", tags$summary(class = "advanced-summary", "查看其余特征"),
                   xai_table_ui(tail(x$xai, -3))),
      div(class = "xai-note", "解释方法：保持其余输入不变，将单个特征依次替换为80个固定训练参考病例的真实取值，再观察Fusion RSF风险变化。该结果解释模型局部行为，不代表生物学因果效应，也不是SHAP。"),

      div(class = "section-title", style = "margin-top:20px;", "AI可靠性"),
      div(class = "reliability-grid", coverage_card, agreement_card, stability_card),
      div(class = "xai-note", "局部稳定性采用7基因各自训练IQR的±5%逐一扰动，共14次；它不是95%置信区间或概率置信度。"),

      div(class = "good-strip", strong("下一步："), actionLink("go_report", "生成结构化评估报告"))
    )
  })

  output$assessment_survival_plot <- renderPlot({
    x <- prediction()
    req(x)

    years <- as.numeric(x$fusion_pred$time.interest) / 365
    surv_curve <- x$fusion_pred$survival
    if (!is.null(dim(surv_curve))) surv_curve <- surv_curve[1, ]
    surv_curve <- as.numeric(surv_curve)

    par(mar = c(4.5, 4.5, 2.5, 1.5))
    plot(
      years,
      surv_curve,
      type = "s",
      lwd = 3,
      col = "#1e638f",
      xlab = "随访时间（年）",
      ylab = "预测生存概率",
      ylim = c(0, 1),
      xlim = c(0, min(8, max(years, na.rm = TRUE))),
      main = "Fusion RSF 个体预测生存曲线",
      bty = "l",
      las = 1
    )
    abline(v = c(1, 3, 5), lty = 3, col = "#9ba7b2")
    points(c(1, 3, 5), c(x$surv_1y, x$surv_3y, x$surv_5y), pch = 19, cex = 1.15, col = "#102f4f")
  })

  observeEvent(input$go_report, {
    req(prediction())
    updateNavbarPage(session, "tabs", selected = "评估报告")
  })

  observeEvent(input$go_validation, {
    updateNavbarPage(session, "tabs", selected = "验证与应用")
  })

  report_content <- function(x) {
    overall <- overall_text(x)
    time_text <- format(x$generated_at, "%Y-%m-%d %H:%M:%S UTC%z", tz = "Asia/Hong_Kong")
    coverage_text <- switch(
      x$coverage_status,
      green = "训练分布覆盖良好",
      yellow = paste0("接近训练分布边缘：", paste(x$outside_1_99, collapse = "、")),
      red = paste0("存在训练范围外输入：", paste(x$outside_minmax, collapse = "、"))
    )

    section <- function(title, ...) {
      tags$section(class = "report-section", tags$h2(class = "report-section-title", title), ...)
    }
    model_card <- function(name, score_label, score, pct, high) {
      div(
        class = "model-card",
        div(class = "model-name", name),
        div(class = "model-judgement", if (high) "高风险方向" else "低风险方向"),
        div(class = "small-note", sprintf("%s %.3f · 训练集百分位 %.2f", score_label, score, pct)),
        risk_gauge(pct)
      )
    }
    timepoints <- c("1年" = x$surv_1y, "3年" = x$surv_3y, "5年" = x$surv_5y)

    tags$article(
      class = "report-shell",
      tags$header(
        class = "report-header",
        div(
          tags$h1(class = "report-title", "NeuroLLPSAI 多模态AI预后评估报告"),
          div(class = "small-note", if (isTRUE(x$preview_only)) "报告示例 · 训练参考模式" else "科研与竞赛展示原型")
        ),
        div(
          class = "report-meta",
          div(paste0("样本编号：", x$sample_id)),
          div(paste0("数据来源：", x$source)),
          div(paste0("模型版本：", x$model_version)),
          div(paste0("应用版本：", x$app_version)),
          div(paste0("生成时间：", time_text))
        )
      ),
      section(
        "1. 核心AI风险结论",
        div(class = "result-main", overall$level),
        div(class = "result-sub", overall$brief),
        risk_gauge(x$fusion_pct)
      ),
      section(
        "2. 多模态输入",
        div(
          class = "multimodal-chip-row",
          span(class = "multimodal-chip", paste0("年龄：", human_feature_value("age_18m", x$clinical$age_18m))),
          span(class = "multimodal-chip", paste0("MYCN：", human_feature_value("mycn_status", x$clinical$mycn_status))),
          span(class = "multimodal-chip", paste0("INSS：", x$clinical$inss_stage))
        ),
        tags$table(
          class = "data-table",
          tags$thead(tags$tr(tags$th("Gene"), tags$th("Expression"))),
          tags$tbody(lapply(genes, function(g) {
            tags$tr(tags$td(g), tags$td(sprintf("%.17g", x$values[[g]])))
          }))
        ),
        div(class = "small-note", "表达值保留最多 17 位有效数字，便于按原始精度复算。")
      ),
      section(
        "3. 三模型风险参照",
        div(
          class = "model-grid three",
          model_card("Fusion RSF", "风险评分", x$fusion_score, x$fusion_pct, x$fusion_high),
          model_card("Clinical Cox", "线性预测值", x$clinical_score, x$clinical_pct, x$clinical_high),
          model_card("Final multivariable Cox", "风险评分", x$finalcox_score, x$finalcox_pct, x$finalcox_high)
        )
      ),
      section(
        "4. Fusion RSF预测生存概率",
        div(class = "survival-summary", lapply(names(timepoints), function(label) {
          div(class = "surv-mini", div(class = "surv-year", label),
              div(class = "surv-value", sprintf("%.1f%%", 100 * timepoints[[label]])))
        })),
        div(class = "small-note", external_calibration_note)
      ),
      section(
        "5. 患者级局部XAI",
        xai_table_ui(x$xai),
        div(class = "small-note", "局部扰动解释用于描述模型行为，不代表因果效应。")
      ),
      section(
        "6. AI可靠性",
        tags$ul(
          tags$li(paste0("数据覆盖：", coverage_text)),
          tags$li(paste0("模型一致性：", x$agreement_n, "/3方向一致")),
          tags$li(sprintf(
            "局部稳定性：最大风险百分位变化 %.2f 个百分点。标签翻转 %d/%d。",
            x$sensitivity$max_change, x$sensitivity$flip_count, x$sensitivity$perturbation_count
          ))
        ),
        div(class = "small-note", "这些指标描述模型可靠性线索，不表示概率置信度或统计学95%置信区间。")
      ),
      section(
        "7. 使用边界",
        div(class = "small-note", "本报告用于科研与竞赛展示，不用于临床诊断、治疗决策或个体化医疗建议。Fusion RSF 已完成独立外部验证，跨平台稳健性扩展使用辅助模型。后续需要多中心验证、跨平台标准化及校准与前瞻性研究。")
      )
    )
  }

  output$report_actions <- renderUI({
    if (is.null(displayed_prediction())) return(NULL)
    div(
      class = "report-actions no-print",
      actionButton("print_report", "打印 / 保存为PDF", onclick = "window.print();"),
      downloadButton("download_report", "下载HTML评估报告")
    )
  })

  output$report_ui <- renderUI({
    x <- displayed_prediction()
    if (is.null(x)) {
      return(div(
        class = "card",
        div(class = "section-title", "尚未生成评估报告"),
        div(class = "section-sub", "请确认当前样本的输入，在智能评估页面运行后查看报告。"),
        actionLink("back_assess", "前往智能评估")
      ))
    }

    report_content(x)
  })

  observeEvent(input$back_assess, {
    updateNavbarPage(session, "tabs", selected = "智能评估")
  })

  output$download_report <- downloadHandler(
    filename = function() {
      x <- req(displayed_prediction())
      sid <- substr(gsub("[^A-Za-z0-9_-]", "_", x$sample_id), 1, 80)
      paste0("NeuroLLPSAI_", sid, "_multimodal_report.html")
    },
    content = function(file) {
      x <- req(displayed_prediction())
      offline_style <- "
        body { margin: 0; line-height: 1.5; }
        main { max-width: 1140px; margin: 20px auto; padding: 0 12px; }
        .report-title, .report-section-title { margin-top: 0; }
        .report-title { margin-bottom: 4px; }
        @media print {
          main { margin: 0; padding: 0; }
          .report-shell { margin: 0; }
        }
      "
      document <- htmltools::renderTags(tagList(
        tags$head(
          tags$meta(charset = "utf-8"),
          tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
          tags$title("NeuroLLPSAI 多模态AI预后评估报告"),
          tags$style(HTML(css_text)),
          tags$style(HTML(offline_style))
        ),
        tags$body(tags$main(report_content(x)))
      ))
      lines <- c(
        '<!DOCTYPE html>', '<html lang="zh-CN">', '<head>', document$head,
        '</head>', document$html, '</html>'
      )
      writeLines(enc2utf8(lines), file, useBytes = TRUE)
    }
  )

  output$internal_perf_ui <- renderUI({
    model_performance_ui(internal_perf)
  })

  output$external_perf_ui <- renderUI({
    model_performance_ui(external_perf)
  })

  output$vimp_ui <- renderUI({
    vv <- head(vimp, 10)
    vmax <- max(vv$Importance, na.rm = TRUE)

    tagList(lapply(seq_len(nrow(vv)), function(i) {
      pct <- 100 * vv$Importance[i] / vmax
      label <- if (vv$Feature[i] %in% names(feature_display)) unname(feature_display[vv$Feature[i]]) else vv$Feature[i]
      div(
        class = "vimp-row",
        div(class = "vimp-head", span(label), span(sprintf("%.3f", vv$Importance[i]))),
        div(class = "vimp-track", div(class = "vimp-fill", style = paste0("width:", pct, "%;")))
      )
    }))
  })

  output$qpcr_ui <- renderUI({
    tagList(lapply(names(qpcr_result), function(g) {
      div(class = "pair-row", div(class = "pair-time", g), div(class = "pair-values", div(class = "pair-chip", qpcr_result[[g]])))
    }))
  })
}

shinyApp(ui = ui, server = server)
