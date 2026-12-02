# MC 分子批准 / 臨床試驗核對：進度記錄

目標：逐個核對 `[TOP]ApprovedDrug_CT_2026Nov_MC_only.csv` 裡 281 個大環分子在
FDA / EMA / EU_National / NMPA / PMDA / ANVISA 的批准與臨床試驗進度，並附上資料來源。

用戶定的規則（2026-12-02，原本交給 Gemini，Gemini 用完額度後由 Claude 接手）：
- 只核對、更新現有 6 個監管機構欄，不新增其他地區欄。
- 新增 `FDA_Source, EMA_Source, EU_National_Source, NMPA_Source, PMDA_Source, ANVISA_Source`
  （寫批准文號 / NDA / EPAR / 國家註冊號 / NCT 編號或官方連結）和 `Note`。
- 281 列全部保留，列數和順序不變；重複或結構問題只寫在 `Note`。
- 不刪除金屬 / 鈷胺素、影像 / 放射配體、環糊精類分子。
- 不要花算力在非 MC 分子上。
- CSV 用 UTF-8 with BOM 寫回（Excel 才能正確顯示中文）。

## 流程（work_mc_verify/）
1. `verify_local.py`：逐個分子收集證據，來源是本地資料庫（Drugs@FDA、EMA EPAR、ANSM、AEMPS CIMA、
   EMA Art.57、NMPA 國產 / 進口、KEGG Japan、ANVISA）加上 ClinicalTrials.gov 即時 API。
   每個分子存一個檢查點：`out/evidence/NNN_<name>.json`。
2. `decide.py`：把證據和現有格子比對，產生建議值和需要聯網複查的清單（`out/flags.csv`）。
3. 聯網複查：需要複查的分子每查完一個存一個 `out/web/NNN_<name>.json`。
4. `apply.py`：合併寫回 `[TOP]ApprovedDrug_CT_2026Nov_MC_only.csv`（和 `App_CT_MC/` 的副本）。

續跑方法：直接重跑該步驟的腳本，已有檢查點的分子會自動跳過。

## 目前進度
（由腳本自動更新於下方）

<!-- PROGRESS -->
- 步驟 1 完成：281/281 個分子的證據在 `out/evidence/`。（CIMA 日期已改用馬德里時區，398 筆已修正。）
- 步驟 2 完成：`decide.py` 產生 `out/decisions.json`、`out/flags.csv`。
- 步驟 3 完成：104/104 個分子的聯網核對結果在 `out/web/`（8 批，`out/web_batch_1..8.json`）。
- 步驟 4 完成（2026-12-02）：`apply.py` 已寫回 `[TOP]ApprovedDrug_CT_2026Nov_MC_only.csv` 和 `App_CT_MC/` 的副本。
  281 列、順序不變，117 格改動（清單在 `out/changes.csv`），867/867 個非 NA 格都有來源。
  改動前的備份：`out/backup_MC_only_before_verify.csv`。
- 用戶決定（2026-12-02）：重複／結構錯誤的列（Azitromycin、Rifandin、Rifandine、Hydroxocobalamin acetate、Mannatide、
  Isotetrandrine、Flotufolastat）保留，只在 Note 標註，不合併、不刪除。README 還沒有更新；尚未 commit。
<!-- /PROGRESS -->
