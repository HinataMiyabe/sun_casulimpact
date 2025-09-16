## Causal Impact Analysis Scripts

- 本リポジトリは、広告施策の因果効果を推定するための R スクリプト群（Causal Impact ベース）を管理している
- pj_sun(opt様)への共有用マスターとして運用し、常に最新版を `main` ブランチに保持する。

---

### 背景

#### 案件背景

- **対象**: projest sun（クライアント: opt様）
- **目的**: 広告施策の効果検証（因果効果の定量化）
- **手法**: Google 社開発の時系列因果推論パッケージ **Causal Impact** を用いた推定

#### 本リポジトリの役割

- オプト様へ共有する **R スクリプトのマスター** を保持
- 案件に応じた改善を随時反映し、最新版を `main` に集約

#### なぜ GitHub 管理か（意義）

- **共同開発**: レビュー/PR ベースの変更合意、チーム内での共有
- **変更履歴の維持**: 変更履歴・差分・ロールバックが容易。再現性の担保
- **最新版の担保**: 常に最新版をメインに保持し、クライアント共有の手戻りを削減

#### 運用フロー

1. **アップデート事項の決定**: opt様の依頼 or 弊社提案に基づき改善項目を確定
2. **実装**: 本リポジトリでスクリプトを修正/追加
3. **マージ**: リモートにプッシュし `main` へマージ（レビュー・動作確認後）
4. **共有**: `main` 上の最新版スクリプトをオプト様へ共有


---

## リポジトリ構成（抜粋）

```
sun_causalImpact/
├─ main.R                # R 実装（bsts + CausalImpact）実行例付き
├─ test_*.csv            # サンプルデータ（日次/週次）（.gitignore）
└─ tmp/                  # 画像・サマリ・CSV の出力先（.gitignore）
```

---

## 動作環境と依存パッケージ

- **R**（推奨: R 4.x）/ 推奨 IDE: [RStudio](https://posit.co/download/rstudio-desktop/)

### R 依存

- `CausalImpact`, `bsts`, `zoo`, `grid`

インストール例（R コンソール）:

```r
install.packages(c("CausalImpact", "bsts", "zoo"))
# grid は R 標準パッケージ
```

---

## 入出力仕様（共通の考え方）

- **入力**: 時系列 CSV（最低限 `date` 列と目的変数列）。共変量（ダミー等）は任意
- **期間**: `pre_period` と `post_period` を `YYYY-MM-DD` で指定
- **粒度**: `is_weekly_data` で週次/日次を切替
- **出力**（`output_prefix` を付与; `output_dir` に保存）
  - 可視化: `{prefix}_{daily|weekly}.png`
  - サマリー: `{prefix}_{daily|weekly}_ci_summary.txt`
  - 推定系列 CSV: `{prefix}_{daily|weekly}_ci.csv`

補足:
- R は `bsts` による構造時系列モデルを明示構築してから `CausalImpact` に供給
- 任意のローリング CV（R）は、予測 RMSE による補助評価で最終推定とは独立

---

## 実行方法（R）

最も手軽な実行:

```bash
Rscript main.R
```

実行後、`tmp/` 配下に以下が作成される
- （例: `cv_daily.*`）。