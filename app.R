# ============================================================
# NeuroLLPSAI V4.6 多模态AI竞赛原型 · 示例切换彻底防闪烁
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

reliability_summary <- list(
  agreement_3of3 = 170L,
  agreement_2of3 = 77L,
  coverage_good = 217L,
  coverage_edge = 24L,
  coverage_outside = 6L,
  stable = 238L,
  flip = 9L,
  validation_n = 247L
)

# V4.2：新增锁定外部证据，仅用于展示，不参与在线推理或重新拟合
external_uncertainty <- list(
  cindex = 0.819,
  cindex_low = 0.766,
  cindex_high = 0.869,
  auc_1y = 0.789,
  auc_3y = 0.843,
  auc_5y = 0.847,
  n = 222L,
  events = 42L
)

external_reliability_summary <- list(
  agreement_3of3 = 155L,
  agreement_2of3 = 67L,
  coverage_good = 196L,
  coverage_edge = 22L,
  coverage_outside = 4L,
  stable = 211L,
  flip = 11L,
  validation_n = 222L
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

safe_html <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x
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

build_qc <- function(values, clinical, source_name = "当前输入") {
  if (is.null(values)) {
    return(NULL)
  }

  values <- as.numeric(values)
  names(values) <- genes

  gene_complete <- length(values) == length(genes) && all(genes %in% names(values))
  clinical_ok <- !is.null(clinical) &&
    clinical$age_18m %in% c(0L, 1L) &&
    clinical$mycn_status %in% c(0L, 1L) &&
    as.character(clinical$inss_stage) %in% inss_levels
  finite_ok <- all(is.finite(values))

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
    source = source_name,
    gene_complete = gene_complete,
    clinical_ok = clinical_ok,
    complete_ok = gene_complete && clinical_ok,
    finite_ok = finite_ok,
    outside_minmax = outside_minmax,
    outside_1_99 = outside_1_99,
    coverage_status = coverage_status,
    file_error = FALSE,
    message = NULL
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
  grid-template-columns:repeat(2,minmax(0,1fr));
  gap:10px;
  margin-bottom:16px;
}
.mode-tabs .btn,
.mode-tabs .shiny-download-link{
  width:100%;
  min-width:0;
  min-height:40px;
  white-space:normal;
  overflow:visible;
  text-overflow:clip;
  line-height:1.25;
  cursor:pointer;
}
.mode-tabs .shiny-download-link{
  grid-column:1 / -1;
  display:flex;
  align-items:center;
  justify-content:center;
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
  .navbar,.report-actions,.shiny-notification,.no-print{display:none !important;}
  body{background:white;}
  .container-fluid{max-width:none;}
  .report-shell{box-shadow:none;border:none;}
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
    tags$style(HTML("#use_manual{display:none !important;}")),
    tags$script(HTML("
      // AUTO_MANUAL_SYNC_V41
      $(document).on('change', 'input[id^=\"manual_\"]', function(){
        var sid = $('#sample_id').val() || '';
        if (/^(TRAIN-REF-|NB-DEMO-)/.test(sid)) {
          $('#sample_id').val('MANUAL-INPUT').trigger('change');
        }
        Shiny.setInputValue('use_manual', Date.now(), {priority:'event'});
      });
    ")),

    tags$style(HTML(css_text)),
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
        metric_card("0.819", "独立外部 C-index", "E-MTAB-8248 n=222 · Bootstrap 95%CI 0.766–0.869"),
        metric_card("0.843 / 0.847", "外部 3年 / 5年 AUC", "1年AUC 0.789"),
        metric_card("0.0929", "外部综合预测误差", "IBS 0.0929 · 越低越好"),
        metric_card("95.05%", "外部局部稳定", "211/222病例在14次轻微扰动下无标签翻转")
      ),
      div(
        class = "evidence-note",
        div(
          class = "evidence-line",
          strong("独立外部验证："),
          "E-MTAB-8248完整病例 n=222，Fusion RSF C-index 0.819（Bootstrap 95%CI 0.766–0.869）。"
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
          div(
            class = "card",
            div(class = "section-title", "01 · 多模态数据输入"),
            div(
              class = "info-strip",
              "模型真实输入为年龄分层、MYCN、INSS和7基因标准化表达。CSV只承载7基因表达，临床变量在下方单独选择。"
            ),
            br(),

            div(
              class = "mode-tabs",
              actionButton("demo_low", "低风险交互示例"),
              actionButton("demo_high", "高风险交互示例"),
              downloadButton("download_template", "下载7基因CSV模板")
            ),

            div(class = "input-group-title", "临床与MYCN输入"),
            div(
              class = "clinical-input-grid",
              radioButtons(
                "age_group",
                "诊断年龄分层",
                choices = c("<18月" = "0", "≥18月" = "1"),
                selected = "0",
                inline = TRUE
              ),
              radioButtons(
                "mycn_status",
                "MYCN状态",
                choices = c("未扩增" = "0", "扩增" = "1"),
                selected = "0",
                inline = TRUE
              ),
              selectInput(
                "inss_stage",
                "INSS分期",
                choices = inss_levels,
                selected = "1"
              )
            ),

            div(class = "input-group-title", "分子表达输入"),
            div(
              class = "upload-zone",
              fileInput(
                "csv_file",
                "上传7基因标准化表达CSV",
                accept = c(".csv", "text/csv"),
                buttonLabel = "选择文件",
                placeholder = "未选择文件"
              ),
              textInput(
                "sample_id",
                "样本编号（可匿名）",
                value = "NB-DEMO-001",
                placeholder = "例如 NB-001"
              ),
              div(
                class = "small-note",
                "CSV至少包含 Gene 和 Expression 两列；Expression需与训练数据处于可比的标准化表达尺度。"
              )
            ),

            br(),
            tags$details(
              class = "advanced-panel",
              tags$summary(class = "advanced-summary", "高级模式：手动输入7基因表达值（修改后自动采用）"),
              br(),
              uiOutput("manual_inputs"),
              actionButton("use_manual", "使用手动输入", width = "100%")
            )
          ),

          div(
            class = "card",
            div(class = "section-title", "02 · 数据质控"),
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
            class = "card",
            div(class = "section-title", "03 · AI推理、XAI与可靠性"),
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
      div(
        class = "report-actions no-print",
        actionButton("print_report", "打印 / 保存为PDF", onclick = "window.print();"),
        downloadButton("download_report", "下载HTML评估报告")
      ),
      uiOutput("report_ui")
    )
  ),

  # ====================== 应用与技术 ========================
  tabPanel(
    "验证与应用",
    fluidPage(
      div(
        class = "maturity-strip",
        div(class = "maturity-label", "当前阶段"),
        div(
          class = "maturity-text",
          strong("云端可交互科研应用原型。"),
          " 已实现标准化临床—分子输入、自动质控、多模态Fusion RSF推理、患者级XAI、三维AI可靠性提示和结构化报告输出；当前用于科研与场景验证。"
        )
      ),

      div(
        class = "validation-hero",
        div(class = "validation-hero-title", "锁定AI证据链 · 从内部验证到跨平台稳健性"),
        div(
          class = "validation-hero-text",
          "所有核心模型均在预定义训练集上锁定。E-MTAB-8248仅用于独立外部评价；Bootstrap只对固定预测进行重采样，不重新训练模型。跨平台417例采用预定义rank-based辅助模型，仅用于迁移性与稳健性扩展，不用于证明优于临床基线，也不替代核心Fusion RSF。"
        ),
        div(
          class = "validation-chain",
          div(class = "validation-step", strong("246"), span("GSE49710\n预定义训练")),
          div(class = "validation-step", strong("247"), span("GSE49710\n内部验证")),
          div(class = "validation-step validation-step-core", strong("222"), span("E-MTAB-8248\n独立外部验证")),
          div(class = "validation-step validation-step-extension", strong("417"), span("Agilent + Affymetrix\n跨平台稳健性扩展"))
        )
      ),

      div(
        class = "evidence-grid",
        div(class = "evidence-card", div(class = "evidence-number", "0.819"), div(class = "evidence-label", "外部C-index · 95%CI 0.766–0.869")),
        div(class = "evidence-card", div(class = "evidence-number", "0.843 / 0.847"), div(class = "evidence-label", "外部3年 / 5年AUC")),
        div(class = "evidence-card", div(class = "evidence-number", "0.0929"), div(class = "evidence-label", "外部综合预测误差 · IBS（越低越好）")),
        div(class = "evidence-card", div(class = "evidence-number", "95.05%"), div(class = "evidence-label", "外部局部扰动无标签翻转"))
      ),

      div(
        class = "calibration-note",
        strong("概率解释边界："),
        "外部校准显示Fusion RSF总体存在一定风险高估倾向，尤其1年时间窗。因此1/3/5年生存概率为研究级模型估计值，而非临床确定性概率；应结合风险百分位、数据覆盖、模型一致性和局部稳定性共同解读。"
      ),

      br(),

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
        div(class = "evidence-card", div(class = "evidence-number", "155 / 222"), div(class = "evidence-label", "外部3/3模型方向一致")),
        div(class = "evidence-card", div(class = "evidence-number", "196 / 222"), div(class = "evidence-label", "外部训练分布覆盖良好")),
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
            div(class = "pair-row", div(class = "pair-time", "C-index"), div(class = "pair-values", div(class = "pair-chip", "Fusion RSF", strong("0.819")), div(class = "pair-chip", "95%CI", strong("0.766–0.869")))),
            div(class = "pair-row", div(class = "pair-time", "1–5年IBS"), div(class = "pair-values", div(class = "pair-chip", "Fusion RSF", strong("0.0929")), div(class = "pair-chip", "Clinical Cox", strong("0.1022")))),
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
                reliability_card("模型一致性", "green", "68.83% → 69.82%", "3/3方向一致：内部170/247；外部155/222。"),
                reliability_card("训练分布覆盖", "green", "87.85% → 88.29%", "覆盖良好：内部217/247；外部196/222。"),
                reliability_card("局部稳定性", "green", "96.36% → 95.05%", "14次轻微扰动无标签翻转：内部238/247；外部211/222。"))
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

# ------------------------------------------------------------
# 6. Server
# ------------------------------------------------------------
server <- function(input, output, session) {

  observeEvent(input$brand_home, {
    updateNavbarPage(session, "tabs", selected = "首页")
  }, ignoreInit = TRUE)

  current_values <- reactiveVal(NULL)
  current_clinical <- reactiveVal(list(age_18m = 0L, mycn_status = 0L, inss_stage = "1"))
  current_source <- reactiveVal("尚未选择分子数据")
  current_qc <- reactiveVal(NULL)
  prediction <- reactiveVal(NULL)
  last_run_time <- reactiveVal(NULL)

  qc_step <- reactiveVal(0)
  qc_running <- reactiveVal(FALSE)
  auto_predict_after_qc <- reactiveVal(FALSE)

  # V4.6：记录由服务器示例按钮发起的临床输入同步目标。
  # updateRadioButtons/updateSelectInput会在“下一次浏览器回传”再次触发observer，
  # freezeReactiveValue只能保护当前flush，无法阻止这个后续回传。
  # 因此需要跨flush显式识别并吞掉程序化更新。
  programmatic_clinical_target <- reactiveVal(NULL)

  qc_timer <- reactiveTimer(420, session = session)

  observe({
    qc_timer()
    if (!isTRUE(qc_running())) return()

    next_step <- qc_step() + 1
    qc_step(next_step)

    if (next_step >= 4) {
      qc_running(FALSE)
      qc <- current_qc()
      vals <- current_values()
      clin <- current_clinical()

      if (
        isTRUE(auto_predict_after_qc()) &&
        !is.null(qc) &&
        !is.null(vals) &&
        isTRUE(qc$complete_ok) &&
        isTRUE(qc$finite_ok)
      ) {
        showNotification("质控完成，正在运行多模态AI与局部解释……", duration = 2)
        prediction(calc_prediction(vals, clin))
        last_run_time(Sys.time())
        showNotification("Fusion RSF、XAI与可靠性分析已完成。")
      }

      auto_predict_after_qc(FALSE)
    }
  })

  observeEvent(input$go_assess, {
    updateNavbarPage(session, "tabs", selected = "智能评估")
  })

  observeEvent(input$go_report_demo, {
    set_case(
      demo_low_row,
      "锁定训练数据：低风险参考模式",
      "TRAIN-REF-LOW"
    )
    updateNavbarPage(session, "tabs", selected = "评估报告")
  })

  observeEvent(
    list(input$age_group, input$mycn_status, input$inss_stage),
    {
      clin <- list(
        age_18m = as.integer(input$age_group),
        mycn_status = as.integer(input$mycn_status),
        inss_stage = as.character(input$inss_stage)
      )

      # V4.6关键修复：
      # 如果这次变化来自“低/高风险交互示例”的服务器程序化同步，
      # 只等待三个临床控件全部同步到目标值，不启动QC、不清空prediction。
      target <- programmatic_clinical_target()
      if (!is.null(target)) {
        same_as_target <- (
          identical(as.integer(clin$age_18m), as.integer(target$age_18m)) &&
          identical(as.integer(clin$mycn_status), as.integer(target$mycn_status)) &&
          identical(as.character(clin$inss_stage), as.character(target$inss_stage))
        )

        if (isTRUE(same_as_target)) {
          programmatic_clinical_target(NULL)
        }

        return()
      }

      # 真正由用户手动改变临床变量时，仍按原逻辑重新质控并等待重新推理。
      current_clinical(clin)

      vals <- current_values()
      if (!is.null(vals)) {
        current_qc(build_qc(vals, clin, current_source()))
        qc_step(0)
        qc_running(TRUE)
        prediction(NULL)
      }
    },
    ignoreInit = TRUE
  )

  output$manual_inputs <- renderUI({
    tagList(
      lapply(
        genes,
        function(g) {
          numericInput(
            paste0("manual_", g),
            paste0(g, "（训练范围 ", round(gene_min[g], 2), "–", round(gene_max[g], 2), "）"),
            value = round(as.numeric(demo_low_row[[g]][1]), 5),
            step = 0.001
          )
        }
      )
    )
  })

  output$download_template <- downloadHandler(
    filename = function() "NeuroLLPSAI_7gene_expression_template.csv",
    content = function(file) {
      write.csv(
        data.frame(Gene = genes, Expression = NA_real_, stringsAsFactors = FALSE),
        file,
        row.names = FALSE,
        na = ""
      )
    }
  )

  # V4.5：交互示例采用“原位刷新”，避免先清空prediction导致右侧03区域闪烁。
  # 同时冻结服务器程序化更新的临床输入，避免updateRadioButtons/updateSelectInput
  # 再次触发临床变量observer而把刚生成的结果清空。
  set_case <- function(row, source_name, sample_id, instant_predict = TRUE) {
    vals <- as.numeric(unlist(row[1, genes, drop = FALSE], use.names = FALSE))
    names(vals) <- genes
    clin <- list(
      age_18m = as.integer(row$age_18m[1]),
      mycn_status = as.integer(row$mycn_status[1]),
      inss_stage = as.character(row$inss_stage[1])
    )

    # 判断三个临床控件是否确实需要浏览器端同步。
    # 只有需要变化时才设置跨flush target，避免“值本来相同”时target长期残留。
    input_now <- isolate(list(
      age_18m = suppressWarnings(as.integer(input$age_group)),
      mycn_status = suppressWarnings(as.integer(input$mycn_status)),
      inss_stage = as.character(input$inss_stage)
    ))

    needs_clinical_sync <- !(
      identical(input_now$age_18m, as.integer(clin$age_18m)) &&
      identical(input_now$mycn_status, as.integer(clin$mycn_status)) &&
      identical(input_now$inss_stage, as.character(clin$inss_stage))
    )

    if (isTRUE(needs_clinical_sync)) {
      programmatic_clinical_target(clin)
    } else {
      programmatic_clinical_target(NULL)
    }

    # 当前flush仍使用freezeReactiveValue，防止本次服务器更新造成即时依赖失效；
    # 下一次浏览器回传则由programmatic_clinical_target负责识别。
    freezeReactiveValue(input, "age_group")
    freezeReactiveValue(input, "mycn_status")
    freezeReactiveValue(input, "inss_stage")

    current_values(vals)
    current_clinical(clin)
    current_source(source_name)
    current_qc(build_qc(vals, clin, source_name))

    updateRadioButtons(session, "age_group", selected = as.character(clin$age_18m))
    updateRadioButtons(session, "mycn_status", selected = as.character(clin$mycn_status))
    updateSelectInput(session, "inss_stage", selected = clin$inss_stage)
    updateTextInput(session, "sample_id", value = sample_id)

    if (isTRUE(instant_predict)) {
      # 示例数据来自锁定训练参考，可直接完成QC并刷新AI；
      # 不先prediction(NULL)，旧结果会保留到新结果计算完成，因此视觉上不闪空白。
      qc_step(4)
      qc_running(FALSE)
      auto_predict_after_qc(FALSE)

      new_prediction <- calc_prediction(vals, clin)
      prediction(new_prediction)
      last_run_time(Sys.time())
    } else {
      qc_step(0)
      qc_running(TRUE)
      auto_predict_after_qc(TRUE)
    }
  }

  observeEvent(input$demo_low, {
    set_case(
      demo_low_row,
      "锁定训练数据：低风险参考模式",
      "TRAIN-REF-LOW",
      instant_predict = TRUE
    )
    showNotification("低风险交互示例已载入，AI结果已刷新。", duration = 1.5)
  })

  observeEvent(input$demo_high, {
    set_case(
      demo_high_row,
      "锁定训练数据：高风险参考模式",
      "TRAIN-REF-HIGH",
      instant_predict = TRUE
    )
    showNotification("高风险交互示例已载入，AI结果已刷新。", duration = 1.5)
  })

  observeEvent(input$csv_file, {
    req(input$csv_file)

    df <- tryCatch(
      read.csv(input$csv_file$datapath, stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL
    )

    if (is.null(df)) {
      current_values(NULL)
      current_qc(list(
        source = paste0("CSV：", input$csv_file$name),
        gene_complete = FALSE,
        clinical_ok = TRUE,
        complete_ok = FALSE,
        finite_ok = FALSE,
        coverage_status = "invalid",
        outside_minmax = character(0),
        outside_1_99 = character(0),
        file_error = TRUE,
        message = "CSV读取失败。"
      ))
      prediction(NULL)
      return()
    }

    cn <- tolower(trimws(colnames(df)))
    gene_col <- which(cn == "gene")
    expr_col <- which(cn == "expression")

    if (length(gene_col) != 1 || length(expr_col) != 1) {
      current_values(NULL)
      current_qc(list(
        source = paste0("CSV：", input$csv_file$name),
        gene_complete = FALSE,
        clinical_ok = TRUE,
        complete_ok = FALSE,
        finite_ok = FALSE,
        coverage_status = "invalid",
        outside_minmax = character(0),
        outside_1_99 = character(0),
        file_error = TRUE,
        message = "CSV必须包含 Gene 和 Expression 两列。"
      ))
      prediction(NULL)
      return()
    }

    g <- toupper(trimws(as.character(df[[gene_col]])))
    e <- suppressWarnings(as.numeric(df[[expr_col]]))
    duplicate_genes <- unique(g[duplicated(g)])
    required_present <- genes %in% g
    complete_ok <- all(required_present) && length(duplicate_genes) == 0

    if (!complete_ok) {
      msg <- c()
      missing <- genes[!required_present]
      if (length(missing) > 0) msg <- c(msg, paste0("缺少：", paste(missing, collapse = "、")))
      if (length(duplicate_genes) > 0) msg <- c(msg, paste0("重复：", paste(duplicate_genes, collapse = "、")))

      current_values(NULL)
      current_qc(list(
        source = paste0("CSV：", input$csv_file$name),
        gene_complete = FALSE,
        clinical_ok = TRUE,
        complete_ok = FALSE,
        finite_ok = FALSE,
        coverage_status = "invalid",
        outside_minmax = character(0),
        outside_1_99 = character(0),
        file_error = TRUE,
        message = paste(msg, collapse = "；")
      ))
      prediction(NULL)
      return()
    }

    values <- setNames(sapply(genes, function(x) e[match(x, g)]), genes)
    current_values(values)
    current_source(paste0("CSV：", input$csv_file$name))
    current_qc(build_qc(values, current_clinical(), current_source()))
    qc_step(0)
    qc_running(TRUE)
    auto_predict_after_qc(FALSE)
    prediction(NULL)
    showNotification("CSV读取完成，正在进行多模态输入质控。")
  })

  observeEvent(input$use_manual, {
    values <- sapply(genes, function(g) input[[paste0("manual_", g)]])
    names(values) <- genes

    if (!all(is.finite(values))) {
      showNotification("请确保7个基因均填写有效数字。", type = "error")
      return()
    }

    current_values(values)
    current_source("高级模式：手动输入")
    current_qc(build_qc(values, current_clinical(), current_source()))
    qc_step(0)
    qc_running(TRUE)
    auto_predict_after_qc(FALSE)
    prediction(NULL)
    showNotification("已采用手动表达输入，正在进行多模态输入质控。")
  })

  observeEvent(input$run_ai, {
    qc <- current_qc()
    vals <- current_values()
    clin <- current_clinical()

    if (isTRUE(qc_running()) || qc_step() < 4) {
      showNotification("数据质控尚未完成，请稍候。", type = "warning")
      return()
    }

    if (is.null(qc) || !isTRUE(qc$complete_ok) || !isTRUE(qc$finite_ok)) {
      showNotification("当前多模态输入未通过必要质控，无法运行AI。", type = "error")
      return()
    }

    showNotification("正在运行Fusion RSF、局部XAI与可靠性分析……", duration = 2)
    prediction(calc_prediction(vals, clin))
    last_run_time(Sys.time())
    showNotification("多模态AI评估完成，可查看结果或生成报告。")
  })

  output$qc_summary <- renderUI({
    qc <- current_qc()
    step <- qc_step()

    pending_badge <- function(label) {
      div(class = "qc-badge qc-pending", div(class = "qc-symbol", "○"), div(class = "qc-text", label))
    }

    staged_badge <- function(index, ok, good, bad, warn = FALSE) {
      if (step < index) return(pending_badge(paste0("待检测：", good)))
      status_badge(ok, good, bad, warn = warn)
    }

    if (is.null(qc)) {
      return(tagList(
        div(class = "small-note", "当前分子数据源：尚未选择"),
        div(
          class = "qc-grid",
          pending_badge("待检测：临床+分子完整"),
          pending_badge("待检测：7/7基因"),
          pending_badge("待检测：表达数值"),
          pending_badge("待检测：训练分布")
        ),
        div(class = "small-note", "载入示例、上传CSV或确认手动输入后，系统会依次执行检查。")
      ))
    }

    if (isTRUE(qc$file_error)) {
      return(div(class = "warn-strip", strong("数据读取未通过："), qc$message))
    }

    coverage_good <- identical(qc$coverage_status, "green")
    coverage_warn <- identical(qc$coverage_status, "yellow")
    coverage_bad <- identical(qc$coverage_status, "red")
    coverage_text <- if (coverage_bad) {
      paste0("超训练范围：", paste(qc$outside_minmax, collapse = "、"))
    } else if (coverage_warn) {
      paste0("接近分布边缘：", paste(qc$outside_1_99, collapse = "、"))
    } else {
      "训练分布覆盖良好"
    }

    tagList(
      div(class = "small-note", paste0("当前数据源：", qc$source)),
      div(
        class = "qc-grid",
        staged_badge(1, qc$clinical_ok && qc$gene_complete, "临床+分子输入完整", "输入不完整"),
        staged_badge(2, qc$gene_complete, "7/7基因完整", "基因不完整"),
        staged_badge(3, qc$finite_ok, "表达值均为数值", "存在无效数值"),
        if (step < 4) {
          pending_badge("待检测：训练分布")
        } else if (coverage_bad) {
          status_badge(FALSE, "", coverage_text)
        } else if (coverage_warn) {
          status_badge(FALSE, "", coverage_text, warn = TRUE)
        } else {
          status_badge(TRUE, coverage_text, "")
        }
      ),
      if (isTRUE(qc_running())) {
        div(class = "small-note", "正在逐项检查数据，请稍候……")
      } else {
        div(class = "small-note", "必要质控完成。分布边缘/超范围提示不会自动禁止科研推理，但应在结果中谨慎解释。")
      }
    )
  })

  output$input_preview <- renderUI({
    vals <- current_values()
    if (is.null(vals)) return(NULL)
    clin <- current_clinical()

    gene_rows <- lapply(
      genes,
      function(g) {
        tags$tr(
          tags$td(g),
          tags$td(sprintf("%.5f", vals[g])),
          tags$td(paste0(round(gene_q01[g], 2), " – ", round(gene_q99[g], 2))),
          tags$td(paste0(round(gene_min[g], 2), " – ", round(gene_max[g], 2)))
        )
      }
    )

    tagList(
      div(
        class = "multimodal-chip-row",
        span(class = "multimodal-chip", paste0("年龄：", ifelse(clin$age_18m == 1, "≥18月", "<18月"))),
        span(class = "multimodal-chip", paste0("MYCN：", ifelse(clin$mycn_status == 1, "扩增", "未扩增"))),
        span(class = "multimodal-chip", paste0("INSS：", clin$inss_stage))
      ),
      tags$table(
        class = "data-table",
        tags$thead(tags$tr(tags$th("Gene"), tags$th("Expression"), tags$th("训练1%–99%"), tags$th("训练min–max"))),
        tags$tbody(gene_rows)
      )
    )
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
        div(class = "result-eyebrow", "核心多模态AI结果"),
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
        strong("概率解释提示："),
        "独立外部校准显示模型总体存在一定风险高估倾向，尤其1年时间窗。以上数值为研究级模型估计，并非临床确定性概率；请与风险百分位及下方可靠性指标联合解释。"
      ),

      plotOutput("assessment_survival_plot", height = "280px"),

      div(class = "section-title", "患者级局部XAI"),
      xai_table_ui(x$xai),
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
    updateNavbarPage(session, "tabs", selected = "评估报告")
  })

  output$report_ui <- renderUI({
    x <- prediction()

    if (is.null(x)) {
      return(div(
        class = "card",
        div(class = "section-title", "尚未生成评估报告"),
        div(class = "section-sub", "请先在“智能评估”页面完成多模态AI预后评估。"),
        actionLink("back_assess", "前往智能评估")
      ))
    }

    overall <- overall_text(x)
    sid <- if (!is.null(input$sample_id) && nzchar(input$sample_id)) input$sample_id else "未命名样本"
    time_text <- if (!is.null(last_run_time())) format(last_run_time(), "%Y-%m-%d %H:%M") else format(Sys.time(), "%Y-%m-%d %H:%M")

    coverage_text <- if (x$coverage_status == "green") {
      "训练分布覆盖良好"
    } else if (x$coverage_status == "yellow") {
      paste0("接近训练分布边缘：", paste(x$outside_1_99, collapse = "、"))
    } else {
      paste0("存在训练范围外输入：", paste(x$outside_minmax, collapse = "、"))
    }

    tagList(
      div(
        class = "report-shell",
        div(
          class = "report-header",
          div(div(class = "report-title", "NeuroLLPSAI 多模态AI预后评估报告"), div(class = "small-note", "科研与竞赛展示原型")),
          div(class = "report-meta", div(paste0("样本编号：", sid)), div(paste0("数据来源：", current_source())), div(paste0("生成时间：", time_text)))
        ),

        div(class = "report-section", div(class = "report-section-title", "1. 核心AI风险结论"), div(class = "result-main", overall$level), div(class = "result-sub", overall$brief), risk_gauge(x$fusion_pct)),

        div(
          class = "report-section",
          div(class = "report-section-title", "2. 多模态输入"),
          div(class = "multimodal-chip-row",
              span(class = "multimodal-chip", paste0("年龄：", ifelse(x$clinical$age_18m == 1, "≥18月", "<18月"))),
              span(class = "multimodal-chip", paste0("MYCN：", ifelse(x$clinical$mycn_status == 1, "扩增", "未扩增"))),
              span(class = "multimodal-chip", paste0("INSS：", x$clinical$inss_stage))),
          tags$table(class = "data-table", tags$thead(tags$tr(tags$th("Gene"), tags$th("Expression"))), tags$tbody(lapply(genes, function(g) tags$tr(tags$td(g), tags$td(sprintf("%.5f", x$values[g]))))))
        ),

        div(
          class = "report-section",
          div(class = "report-section-title", "3. 三模型风险参照"),
          div(class = "model-grid three",
              div(class = "model-card", div(class = "model-name", "Fusion RSF"), div(class = "model-judgement", if (x$fusion_high) "高风险倾向" else "低风险倾向"), risk_gauge(x$fusion_pct)),
              div(class = "model-card", div(class = "model-name", "Clinical Cox"), div(class = "model-judgement", if (x$clinical_high) "高风险" else "低风险"), risk_gauge(x$clinical_pct)),
              div(class = "model-card", div(class = "model-name", "Final multivariable Cox"), div(class = "model-judgement", if (x$finalcox_high) "高风险" else "低风险"), risk_gauge(x$finalcox_pct)))
        ),

        div(
          class = "report-section",
          div(class = "report-section-title", "4. Fusion RSF预测生存概率"),
          div(class = "survival-summary",
              div(class = "surv-mini", div(class = "surv-year", "1年"), div(class = "surv-value", sprintf("%.1f%%", 100 * x$surv_1y))),
              div(class = "surv-mini", div(class = "surv-year", "3年"), div(class = "surv-value", sprintf("%.1f%%", 100 * x$surv_3y))),
              div(class = "surv-mini", div(class = "surv-year", "5年"), div(class = "surv-value", sprintf("%.1f%%", 100 * x$surv_5y)))),
          div(class = "small-note", "外部校准显示模型总体存在一定风险高估倾向，尤其1年时间窗；以上为研究级模型估计，应结合风险百分位与可靠性信息解释。")
        ),

        div(class = "report-section", div(class = "report-section-title", "5. 患者级局部XAI"), xai_table_ui(x$xai), div(class = "small-note", "局部扰动解释用于描述模型行为，不代表因果效应。")),

        div(
          class = "report-section",
          div(class = "report-section-title", "6. AI可靠性"),
          tags$ul(
            tags$li(paste0("数据覆盖：", coverage_text)),
            tags$li(paste0("模型一致性：", x$agreement_n, "/3方向一致")),
            tags$li(paste0("局部稳定性：最大风险百分位变化 ", sprintf("%.2f", x$sensitivity$max_change), " 个百分点；标签翻转 ", x$sensitivity$flip_count, "/", x$sensitivity$perturbation_count, "。"))
          ),
          div(class = "small-note", "这些指标用于描述模型可靠性线索，不是概率置信度或统计学95%置信区间。")
        ),

        div(
          class = "report-section",
          div(class = "report-section-title", "7. 使用边界"),
          div(class = "small-note", "本报告由科研原型自动生成，不构成临床诊断、治疗决策或个体化医疗建议。模型已完成独立外部验证及跨平台稳健性扩展分析，但仍需多中心独立验证、跨平台标准化/校准与前瞻性研究。")
        )
      )
    )
  })

  observeEvent(input$back_assess, {
    updateNavbarPage(session, "tabs", selected = "智能评估")
  })

  output$download_report <- downloadHandler(
    filename = function() {
      sid <- if (!is.null(input$sample_id) && nzchar(input$sample_id)) gsub("[^A-Za-z0-9_-]", "_", input$sample_id) else "sample"
      paste0("NeuroLLPSAI_", sid, "_multimodal_report.html")
    },
    content = function(file) {
      x <- prediction()
      if (is.null(x)) {
        writeLines("<html><body><p>尚未完成AI评估。</p></body></html>", file)
        return()
      }

      overall <- overall_text(x)
      sid <- if (!is.null(input$sample_id) && nzchar(input$sample_id)) input$sample_id else "未命名样本"
      coverage_text <- if (x$coverage_status == "green") "训练分布覆盖良好" else if (x$coverage_status == "yellow") paste0("接近训练分布边缘：", paste(x$outside_1_99, collapse = "、")) else paste0("训练范围外：", paste(x$outside_minmax, collapse = "、"))

      gene_rows <- paste0("<tr><td>", genes, "</td><td>", sprintf("%.5f", x$values[genes]), "</td></tr>", collapse = "\n")
      xai_rows <- paste0(
        "<tr><td>", safe_html(x$xai$Display), "</td><td>", safe_html(x$xai$Patient_value), "</td><td>", sprintf("%+.2f", x$xai$Delta_percentile_points), "</td><td>", safe_html(x$xai$Direction), "</td></tr>",
        collapse = "\n"
      )

      html <- paste0(
'<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<title>NeuroLLPSAI Multimodal Report</title>
<style>
body{font-family:Arial,"Microsoft YaHei",sans-serif;margin:40px;color:#172033;line-height:1.7;}
h1{color:#164e72}.box{border:1px solid #dfe7ee;border-radius:12px;padding:16px;margin:14px 0}.big{font-size:28px;font-weight:800}table{border-collapse:collapse;width:100%}th,td{padding:8px;border-bottom:1px solid #e7edf3;text-align:left}.note{color:#687786;font-size:12px}
</style>
</head>
<body>
<h1>NeuroLLPSAI 多模态AI预后评估报告</h1>
<p>样本编号：', safe_html(sid), '</p>
<p>数据来源：', safe_html(current_source()), '</p>
<div class="box"><div class="big">Fusion RSF：', safe_html(overall$level), '</div><p>', safe_html(overall$brief), '</p><p>训练集风险位置第 ', round(x$fusion_pct), ' 百分位。</p></div>
<div class="box"><h3>多模态输入</h3><p>年龄：', ifelse(x$clinical$age_18m == 1, "≥18月", "<18月"), '；MYCN：', ifelse(x$clinical$mycn_status == 1, "扩增", "未扩增"), '；INSS：', safe_html(x$clinical$inss_stage), '</p><table><tr><th>Gene</th><th>Expression</th></tr>', gene_rows, '</table></div>
<div class="box"><h3>三模型风险参照</h3><p>Fusion RSF：', if (x$fusion_high) "高风险倾向" else "低风险倾向", '（第 ', round(x$fusion_pct), ' 百分位）</p><p>Clinical Cox：', if (x$clinical_high) "高风险" else "低风险", '（第 ', round(x$clinical_pct), ' 百分位）</p><p>Final multivariable Cox：', if (x$finalcox_high) "高风险" else "低风险", '（第 ', round(x$finalcox_pct), ' 百分位）</p></div>
<div class="box"><h3>Fusion RSF预测生存概率</h3><p>1年：', sprintf("%.1f%%", 100*x$surv_1y), '　3年：', sprintf("%.1f%%", 100*x$surv_3y), '　5年：', sprintf("%.1f%%", 100*x$surv_5y), '</p><p class="note">外部校准显示模型总体存在一定风险高估倾向，尤其1年时间窗；以上为研究级模型估计，应结合风险百分位与可靠性信息解释。</p></div>
<div class="box"><h3>患者级局部XAI</h3><table><tr><th>特征</th><th>当前值</th><th>风险百分位变化</th><th>方向</th></tr>', xai_rows, '</table><p class="note">单特征边际扰动用于解释模型局部行为，不代表因果效应。</p></div>
<div class="box"><h3>AI可靠性</h3><p>数据覆盖：', safe_html(coverage_text), '</p><p>模型一致性：', x$agreement_n, '/3方向一致。</p><p>局部稳定性：最大风险百分位变化 ', sprintf("%.2f", x$sensitivity$max_change), ' 个百分点；标签翻转 ', x$sensitivity$flip_count, '/', x$sensitivity$perturbation_count, '。</p><p class="note">局部稳定性不是95%置信区间或概率置信度。</p></div>
<p class="note">本报告仅用于科研与竞赛展示，不用于临床诊断、治疗决策或个体化医疗建议。核心模型已完成独立外部验证及跨平台稳健性扩展分析，仍需多中心和前瞻性研究。</p>
</body></html>'
      )

      writeLines(html, file, useBytes = TRUE)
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
