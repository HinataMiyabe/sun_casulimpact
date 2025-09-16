#################################################################
# 介入効果推定パイプライン（bsts + CausalImpact）
# ・cv_folds = 0 なら元スクリプトと同一結果を再現
# ・cv_folds > 0 にするとローリング CV を実行（最終結果が数値ブレする可能性あり）
# ・output_dir で出力先ディレクトリを指定可能
# ・is_weekly_data = True で週次データ、False で日次データで分析する
#################################################################

 suppressPackageStartupMessages({
  library(CausalImpact)
  library(bsts)
  library(zoo)
  library(grid)
})

# ===============================================================
# 補助関数（MAPE計算：本番用）
# ===============================================================
calc_mape <- function(actual, pred) {
  valid_idx <- !is.na(actual) & !is.na(pred) & (actual != 0)
  if (any(valid_idx)) {
    return(mean(abs((actual[valid_idx] - pred[valid_idx]) / actual[valid_idx])) * 100)
  } else {
    return(NA_real_)
  }
}


#===============================================================
# メイン関数
#===============================================================
run_causal_impact <- function(dat,
                              target_col,                 # KPI 列名
                              date_col        = "date",   # 日付列名
                              covariate_cols  = NULL,     # 共変量（dummy など）
                              consider_annual_component = TRUE, # TRUE で年周期フーリエ追加
                              is_weekly_data  = FALSE,    # TRUE で週次データ、FALSE で日次データ
                              pre_period,                 # c("YYYY-MM-DD","YYYY-MM-DD")
                              post_period,                # c("YYYY-MM-DD","YYYY-MM-DD")
                              niter           = 3000,     # MCMC 反復
                              seed            = 12345,    # 乱数種
                              add_weekly      = TRUE,     # 週次季節性 (7 日)
                              add_local_level = TRUE,     # ローカルレベル
                              add_local_linear_trend = FALSE,# ローカルトレンド
                              cv_folds        = 0,        # 0=CV 無効 / 1 以上で rolling CV
                              output_dir      = NULL,     # 出力先ディレクトリ
                              output_prefix   = NULL      # ファイル名プリフィックス
                              ) {  
  
  ##----------------- 0. 再現性 -----------------
  set.seed(seed)
  
  ##----------------- 1. Date 型統一 -----------------
  if (!inherits(dat[[date_col]], "Date")) {
    dat[[date_col]] <- as.Date(dat[[date_col]])
  }
  dat <- dat[order(dat[[date_col]]), ]
  
  ##----------------- 2. 年周期フーリエ追加 -----------------
  if (consider_annual_component) {
    n <- nrow(dat)
    # 引数でデータ粒度を指定
    if (is_weekly_data) {
      # 週次データの場合
      period <- 52
      message("週次データとして処理: 年周期を52週で設定")
    } else {
      # 日次データの場合
      period <- 365
      message("日次データとして処理: 年周期を365日で設定")
    }
    
    for (h in 1:3) {
      dat[[paste0("year_effect_comp", (h-1)*2 + 1)]] <- sin(2*pi*h*(1:n)/period)
      dat[[paste0("year_effect_comp", (h-1)*2 + 2)]] <- cos(2*pi*h*(1:n)/period)
    }
  }
  
  ##----------------- 3. 共変量リスト確定 -----------------
  annual_cols <- if (consider_annual_component) paste0("year_effect_comp", 1:6) else character(0)
  all_covs    <- c(covariate_cols, annual_cols)
  
  ##----------------- 4. 内部ヘルパー（BSTS→Impact） -----------------
  fit_impact <- function(ci_data, post_resp) {
    ss <- list()
    if (add_weekly && !is_weekly_data) ss <- AddSeasonal(ss, ci_data[, target_col], nseasons = 7)
    if (add_local_level)        ss <- AddLocalLevel(ss, ci_data[, target_col])
    if (add_local_linear_trend) ss <- AddLocalLinearTrend(ss, ci_data[, target_col])
    
    mdl <- bsts(as.formula(paste(target_col, "~ .")),
                ss, niter = niter, data = ci_data, seed = seed)
    CausalImpact(bsts.model = mdl, post.period.response = post_resp)
  }
  
  ##----------------- 5. ローリング CV （任意） -----------------
  if (cv_folds > 0) {
    message(sprintf("Running rolling-origin CV (%d folds)…", cv_folds))
    pre_start <- as.Date(pre_period[1]); pre_end <- as.Date(pre_period[2])
    
    # 引数でデータ粒度を指定
    if (is_weekly_data) {
      # 週次データの場合
      total_weeks <- as.integer((pre_end - pre_start + 1) / 7)
      fold_size   <- floor(total_weeks / cv_folds)
      fold_unit   <- 7  # 1週間
      message(sprintf("週次データでCV実行: %d週を%d foldに分割", total_weeks, cv_folds))
    } else {
      # 日次データの場合
      total_days <- as.integer(pre_end - pre_start + 1)
      fold_size  <- floor(total_days / cv_folds)
      fold_unit  <- 1   # 1日
      message(sprintf("日次データでCV実行: %d日を%d foldに分割", total_days, cv_folds))
    }
    
    rmse_vec <- numeric(cv_folds)
    mape_vec <- numeric(cv_folds)
    
    for (i in seq_len(cv_folds)) {
      fold_train_end  <- pre_start + fold_size * fold_unit * i - fold_unit
      fold_post_start <- fold_train_end + fold_unit
      fold_post_end   <- pmin(fold_train_end + fold_size * fold_unit, pre_end)
      
      ci_fold <- zoo(
        cbind(dat[[target_col]], dat[, all_covs, drop = FALSE]),
        order.by = dat[[date_col]]
      )
      colnames(ci_fold)[1] <- target_col
      
      post_idx       <- index(ci_fold) >= fold_post_start & index(ci_fold) <= fold_post_end
      post_resp_fold <- coredata(ci_fold[post_idx, target_col])
      ci_fold[post_idx, target_col] <- NA
      
      imp_fold <- fit_impact(ci_fold, post_resp_fold)
      pred   <- imp_fold$series[post_idx, "point.pred"]
      actual <- imp_fold$series[post_idx, "response"]
      rmse_vec[i] <- sqrt(mean((actual - pred)^2, na.rm = TRUE))
      #追加
      mape_vec[i] <- calc_mape(actual, pred)
      message(sprintf("  Fold %d RMSE: %.3f, MAPE: %.3f", i, rmse_vec[i], mape_vec[i]))
    }
    message(sprintf("Mean CV RMSE: %.3f", mean(rmse_vec)))
    # NOTE: CV を回すと乱数消費が増えるため、最終モデルの推定値は
    #       元スクリプトと完全には一致しない場合があります。
  } else {
    message("cv_folds = 0 →　CV は実行せず")
  }
  
  ##----------------- 6. 本番推定 -----------------
  ci_full <- zoo(
    cbind(dat[[target_col]], dat[, all_covs, drop = FALSE]),
    order.by = dat[[date_col]]
  )
  colnames(ci_full)[1] <- target_col
  post_resp_full <- coredata(ci_full[index(ci_full) >= as.Date(post_period[1]), target_col])
  ci_full[index(ci_full) >= as.Date(post_period[1]), target_col] <- NA
  impact <- fit_impact(ci_full, post_resp_full)
  
  #追加部分(全期間)
  actual <- impact$series[, "response"]
  pred   <- impact$series[, "point.pred"]
  mape <- calc_mape(actual, pred)
  message(sprintf("本番推定のMAPE: %.2f%%", mape))
  
  #（pre期間のみ）
  pre_idx <- index(impact$series) >= as.Date(pre_period[1]) &
    index(impact$series) <= as.Date(pre_period[2])
  mape_pre <- calc_mape(actual[pre_idx], pred[pre_idx])
  message(sprintf("MAPE (pre only): %.2f%%", mape_pre))
  
  ##----------------- 7. 出力 -----------------
  if (!is.null(output_prefix)) {
    if (!is.null(output_dir)) {
      dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
      output_dir_abs <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
      base <- file.path(output_dir_abs, output_prefix)
    } else {
      base <- normalizePath(output_prefix, winslash = "/", mustWork = FALSE)
    }
    date_freq <- if (is_weekly_data) "weekly" else "daily"
    png_path     <- paste0(base, "_", date_freq, ".png")
    summary_path <- paste0(base, "_", date_freq, "_ci_summary.txt")
    csv_path     <- paste0(base, "_", date_freq, "_ci.csv")
    mape_path <- paste0(base, "_", date_freq, "_mape.txt")
    
    
    # ---- PNG 保存 ----
    png(filename = png_path, width = 10, height = 6, units = "in", res = 300)
    print(plot(impact))  # ← これで描画される（返り値チェックなし）
    dev.off()
    
    if (!file.exists(png_path)) {
      stop(paste("PNG ファイルが生成されませんでした: ", png_path))
    }
    message("Saved PNG to: ", normalizePath(png_path, mustWork = TRUE))
    
    # ---- Summary 出力 ----
    capture.output(summary(impact), file = summary_path)
    
    message("Saved summary to: ", normalizePath(summary_path, mustWork = TRUE))
    
    # ---- CSV 出力 ----
    write.csv(
      data.frame(Date = index(impact$series),
                 Value = coredata(impact$series)),
      csv_path,
      row.names = FALSE
    )
  }
  #追加
  mape_lines <- c(
    "==== MAPE (Actual vs Pred) ====",
    sprintf("All periods: %s", if (is.na(mape)) "NA" else sprintf("%.2f%%", mape)),
    sprintf("Pre period only (%s to %s): %s",
            pre_period[1], pre_period[2],
            if (is.na(mape_pre)) "NA" else sprintf("%.2f%%", mape_pre))
  )
  writeLines(mape_lines, con = mape_path)
  message("Saved MAPE to: ", normalizePath(mape_path, mustWork = TRUE))
    
  ##----------------- 8. 戻り値 -----------------
  invisible(impact)
}

#################################################################
# 【実行例】各呼び出しは, ci_bsts_template_v3_需要期フラグ.rを参照した. 
#################################################################

# --------- 1. データ読み込み & 前処理 ---------
dat <- read.csv("test_240501-241226_250325_daily.csv")
dat <- dat[1:329, ]                       # 解析対象期間だけ使う
dat$date <- as.Date(dat$date)             # 日付列を Date 型に
dat$dummy_event <- ifelse(
  dat$date >= as.Date("2024-11-22") &
    dat$date <= as.Date("2024-12-26"), 1, 0)

# --------- 3. パラメータ設定 ---------
pre_period  <- c("2024-05-01", "2025-03-03") # 【週次集計データ場合の変更箇所】　週次集計後の週単位の日付で指定する
post_period <- c("2025-03-04", "2025-03-25")

# --------- 4. 関数呼び出し ---------
impact_obj <- run_causal_impact(
  dat              = dat,
  target_col       = "cv",          # KPI 列
  date_col         = "date",
  covariate_cols   = c("dummy_event"),
  consider_annual_component = FALSE, # 年周期の成分を考慮するかどうかのフラグ
  is_weekly_data   = FALSE,         # 【週次集計データ場合の変更箇所】　(TRUE : 週次データ, FALSE : 日次データ)
  pre_period       = pre_period,
  post_period      = post_period,
  cv_folds         = 0,              # (0 : 元スクリプトと同一, 1以上で, cvを行えるように追加実装)
  output_prefix    = "cv",     # cv_daily.png / cv_daily_ci_summary.txt / cv_daily_ci.csv が出力
  output_dir = "tmp"                 # 結果出力を行うディレクトリ名. tmp/cv_daily.png等で出力
)

# --------- 6. 結果確認 ---------
summary(impact_obj) 



