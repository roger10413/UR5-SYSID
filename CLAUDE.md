# CLAUDE.md：UR5-SYSID（給 Claude Code 讀）

UR5 CB3 各關節（J0～J5）摩擦與慣量鑑別，目標是關節健康監測（PHM）。方法、各程式的姿態與上機紀錄以 [`README.md`](README.md) 為準；本檔只寫 Claude 在這個 repo 工作時必須遵守的規則。若與使用者當下的指示衝突，以使用者為準。

本 repo 是公開的：只放程式、文件與技術說明，不放真機資料（`*.csv`、`*.mat` 已在 `.gitignore`）、人名或個人筆記。

## 1. ⚠️ 安全規則（最優先）

1. **Claude 不執行 `robot/` 的上機腳本**（也不執行 `sensor-code` 等其他資料夾的 `ur5_*.py`）。這些腳本經 URScript port 30002 直接驅動真的機械臂；連 `ur5_goto_pose.py`、`ur5_home_pose.py` 也一樣。只有 `ur5_tap_test_record.py` 不送運動指令，但同樣由使用者執行。
   - 可以做的：讀檔、`python -m py_compile`、`import` 取用函式（不呼叫 `main()`）、跑 `tests/`（測試封鎖網路並使用假的 RTDE）。
   - 需要上機時，把完整指令交給使用者，由使用者在自己的終端機執行。使用者的全域設定有一個 PreToolUse hook 會擋下這類指令；**不要改寫指令繞過它**。
2. **不得更動（會改變實驗的物理意義，且已通過審查）**，要改必須先跟使用者討論：
   - 軌跡生成：各程式的 `build_urscript`、`build_full_urscript`、`build_block_urscript`、`build_end_urscript`、`build_movej_script` 的運動段（速度、角度窗口、調變條件）。
   - 回歸模型（六軸、暖機、取放用的在 `analysis/lib/`，單軸程式各自有一份）：`analyze_angle_window`、`combine_directions`、各 `analyze_*_velocity_modulation`、`analyze_const_accel_v3` 的模型式（例如 `tau = B·qd + Tc·sign(qd)`、`tau = J·qdd + B·qd + Tc·sign(qd)` 與重力項 `G_s·sin q + G_c·cos q`）。
   - 常數：`KT_OUT`、`SPEED_LEVELS`、`CONDITIONS`、`T_MOD`、`POSES`（`ur5_goto_pose.py` 的姿態必須與各程式的 `POSES` 完全相同，離線測試會逐一比對）。
   - URScript 結構：第一行 `def` 頂格，其餘行至少縮排一格；用 `speedj` / `stopj` / `movej`。
3. **安全相關的修改要先跟使用者討論**：`safety_check`、`send_abort`、`wait_for_motion_complete`、`check_speed_fraction`、`check_pose`、`check_start_position`、`check_payload_setting`、`check_payload_entry`、`check_initial_move`、`check_j0_window`、`check_flange_speed`、`temperature_abort`，以及 `J0_SAFE_*`～`J5_SAFE_*`、`MAX_INITIAL_MOVE_DEG`、`MAX_EXCURSION_DEG`、`PAYLOAD_KG`、法蘭高度（≥ 0.40 m）與線速度上限。
4. **新增的安全檢查一律「預設拒絕」**：未設定或讀不到就中止，不可預設放行（例如 `J1_SAFE_MIN_DEG = None` 時程式直接中止；速度滑桿讀不到也中止）。
5. 正轉、反轉分開執行，不要自動連續做；每個方向結束後要有人工確認。新程式或新條件依 `TEST_STAGE` = QUICK → MID → FULL。
6. 改完上機腳本，在交給使用者前先用 `ur5-safety-reviewer` subagent 審一次改動。

## 2. 測試

```powershell
$env:UV_PYTHON_INSTALL_DIR='F:\tools\uv-python'; $env:UV_CACHE_DIR='F:\tools\uv-cache'
uv run --no-project --python 3.11 --with numpy --with pandas python -m unittest tests.test_six_axis_offline   # 單一檔
uv run --no-project --python 3.11 --with numpy --with pandas python -m unittest discover -s tests            # 全部，約 6.5 分鐘
```

- 測試需要 numpy 與 pandas（取放程式的 `load_csv` 用 pandas）。
- 使用者的全域設定有一個 PostToolUse hook：Claude 改了這個 repo 的 `.py` 後，會在背景只跑提到該模組名稱的測試，失敗才回報。commit 前仍要自己跑一次相關測試；改動範圍大時跑全部。

## 3. 程式與輸出慣例

- 一律繁體中文（回覆、註解、文件），不要混入簡體字或日文漢字；寫完自己檢查字形相近的錯字。
- 讀 CSV 要**自動從資料夾抓**，不寫死檔名；輸出**自動建立含時間戳的資料夾**；CSV 檔名自動且唯一（含方向、階段、時間戳）。同名檔案曾經覆蓋而遺失資料。
- 圖：用程式（Python 或 MATLAB）產生，標題簡短、圖要放大、**圖檔用英文檔名**；同一個 x 不要左右錯開，振幅不同就分子圖並附誤差棒。
- 報告用正式語氣；殘差與異常如實呈現，不挑一組好看的當結果。不確定就說不確定。
- 用語：已知質量寫「砝碼」；換算比例 13.64 寫「文獻值 13.64」。
- 週報不放在 repo：用 `/weekly-report` 產生 Notion 頁面。`analysis/<上機日期>/` 放該次的分析與報告圖程式。

## 4. 目錄

- `robot/`：上機腳本（會送指令給機械臂）。舊的單軸程式還含離線分析函式；六軸、暖機、取放三支（12/10 起）只負責上機，
  跑完不做分析（取放只做動作檢查、暖機每批看溫度決定停不停，這兩件事 import `analysis/lib/`）。
- `analysis/lib/`：分析函式（`constvel_fit`、`velmod_fit`、`arm_model`、`warmup_fit`、`pick_place_fit`），**不得 import `robot/`**；
  和上機程式重複的常數由 `tests/test_analysis_lib.py` 逐一比對。改 `constvel_fit.analyze_constvel`、`warmup_fit.compensate`、
  `warmup_fit.temperature_settled`／`temp_rates`／`b30_spread`、`pick_place_fit.run_check`／`trim_approach` 會改到上機時的判斷：
  要跑測試、3080 要 `git pull`；其他分析改動不用動上機程式。
- `analysis/analyze_run.py`：上機資料夾的離線分析（取代以前上機程式跑完印的結果），`python analysis/analyze_run.py <資料夾>`。
- `tests/`：離線測試（假 RTDE、封鎖網路）。
- `analysis/<日期>/`：各次上機的分析；`analysis/six_axis/` 是六軸模擬。
- `docs/`：上機計畫、審查說明、實驗規劃。
- `matlab/`：MATLAB 版分析（需能在 Octave 跑）。

## 5. 已知的坑

- `ur_rtde` 只能 Receive（Robotiq Copilot URCap 佔用控制通道）；控制一律走 URScript port 30002，不可實例化 `RTDEControlInterface`。`actual_q` 是輸出端角度。
- 教導器速度滑桿不是 100% 時資料作廢（10/22 冷機定速因滑桿停在 52% 而作廢），所有會動手臂的程式都檢查 `target_speed_fraction`。
- J0 速度要低於約 0.32 rad/s，否則每馬達一圈 12 次的電流漣波在 125 Hz 取樣下會混疊。
- 實驗室有兩台 UR5 CB3；第二台（二手裸機）只改 `ROBOT_IP`，`PAYLOAD_KG = 0`。
