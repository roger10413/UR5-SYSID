# UR5-SYSID：UR5 CB3 J0 摩擦與慣量鑑別

以 UR5（CB3）底座關節 J0 為對象，鑑別單軸摩擦與等效慣量，作為關節健康監測（PHM）的基準。

模型：

```
tau = J·qdd + B·qd + Tc·sign(qd),   tau = i × Kt × 101
```

- **定速法**：單一方向、穩態（qdd ≈ 0），多個定速值做線性回歸 → `B`、`Tc`
- **定加速度法**：同一速度下「加速段 − 減速段」消去摩擦 → `J`。10/13 實測減速段摩擦比加速段多一個與加速度無關的常數，故以多個加速度檔做含截距回歸（斜率 = `J`）
- **速度調變法**：巡航速度上疊加正弦速度（速度不歸零、不反向），力矩中與加速度同相的成分 → `J`，與速度同相的成分 → 局部摩擦斜率；以 6 種頻率、振幅檢查 `J` 是否隨頻率或振幅改變（10/22 跑前 4 種，10/29 跑 6 種）。可改在手臂外伸姿態（`POSE = "EXT45"`）執行，比較兩個姿態的 `J`；並記錄控制器的 `target_moment`，得到控制器模型的慣量 `J_model` 作對照。末端加已知質量前後各跑一次時，兩次 `J` 的差應等於 m·r²（r 為質量塊重心離 J0 軸的距離），可直接檢查力矩換算比例
- **J1 定速法**（2026/11 起）：J1 為水平軸，定速時電流含重力力矩；正反轉以定速掃過同一段角度，兩方向合併消去重力 → J1 的 `B`、`Tc`。以手臂朝上（`UP`，窗口中心在重力零點，兩方向受力對稱）為主，診斷原點（`DIAG`）作有負載的對照
- **J1 速度調變法**（2026/11/05 起）：同 J0 速度調變，姿態 `UP`、調變段中心在重力零點；模型多一組重力項（`G_s·sin q + G_c·cos q`）→ J1 的 `J`，並以 `target_moment` 得到控制器的 J1 `J_model` 作對照
- **J2 定速法、J2 速度調變法**（2026/11/09 新增，2026/11/12 `UP` 上機）：J2（肘關節）同 J1 做法。以手臂朝上（`UP`，窗口與調變段中心在 J2 重力零點 −5.7°）為主，診斷原點（`DIAG`，前臂接近水平、重力約 +22.7 N·m）作有負載的對照；J2 的慣量與 J1 角度無關，兩個姿態的慣量相同（官方連桿 + 末端工具約 1.01 kg·m²）
- **J1 低頻速度調變**（2026/11/16 新增，尚未上機）：J1 速度調變程式的條件組 `CONDITION_SET = "LOWF"`（0.5～2 Hz，調變 4 s），檢查 J 隨頻率上升是否來自 4～6 Hz 的彈性模態；預設仍為 11/5、11/12 的 `STD`
- **J3 定速法**（2026/11/16 新增，尚未上機）：J3（手腕 1）同 J1、J2 定速。以手臂朝上、J3 轉到 −130°（`UP`，窗口中心在 J3 重力零點 −131.2°）為主，診斷原點（`DIAG`，窗口中心 −109°，重力約 +3.3 N·m）作對照；J3 的換算比例未知，`B`、`Tc` 暫以 J0～J2 的 13.64 換算
- **J3 速度調變法**（2026/11/17 新增，尚未上機）：J3 同 J2 速度調變，模型含重力項 → J3 的 `J`。J3 慣量小（官方連桿 + 末端工具約 0.06 kg·m²），速度振幅改為 J2 的 1.5 倍（最大加速度 1.70 rad/s²）；以診斷原點（`DIAG`，調變段中心 −109°，重力對角度的斜率小）為主，`UP`（J3 = −130°，中心在重力零點）作對照
- **J4、J5 定速法與速度調變法**（2026/11/19 新增，尚未上機）：J4（手腕 2）、J5（手腕 3）由 J3 的兩支程式改寫，定速同樣 9 檔速度、速度調變同 J3 的條件。各選一個重力恆為 0 的姿態為主：J4 用手臂朝上、工具朝前水平（`UP`，同 J1 速度調變的 UP，J4 轉軸垂直），J5 用診斷原點（`DIAG`，J5 轉軸垂直）；另一個姿態作對照（J4 `DIAG` 像單擺，重力最大 2.34 N·m；J5 `UP` 重力 ≤ 0.02 N·m，但工具重量橫向壓在軸承上）

本 repo 只含程式與文件，不含真機量測資料。

## ⚠️ 安全須知

`robot/` 內的腳本**會透過 URScript（port 30002）直接驅動真實機械臂**。

- 2026/11/16～19 新增的 `ur5_j3_const_velocity_ident.py`、`ur5_j3_velocity_modulation_ident.py`、J4、J5 的定速與速度調變（`ur5_j4_*`、`ur5_j5_*`）與 J1 速度調變的 `LOWF` 條件組只通過離線測試、尚未上機，本週上機計畫見 [`docs/RUN_PLAN_1119.md`](docs/RUN_PLAN_1119.md)，待審查的內容見 [`docs/REVIEW_1117.md`](docs/REVIEW_1117.md)。其餘上機程式都已通過審查。最近三次上機：2026/10/29 暖機、定速、速度調變 6 個條件（`DIAG`、`EXT45`，含夾砝碼）、J1 靜止電流；2026/11/05 在手臂朝上 `UP`：J1 定速、J1 速度調變（各 QUICK、FULL 正反轉）、J0 速度調變（FULL 正轉）；2026/11/12：J1 定速（`DIAG` FULL 正反轉、`UP` FULL 正轉）、J1 速度調變 `UP`（FULL 正反轉，末端工具 1.30 kg 與加紙杯砝碼 2.31 kg）、J2 定速 `UP`（FULL 正反轉）、J2 速度調變 `UP`（FULL 正反轉，1.30 與 2.31 kg）、敲擊測試 `UP`。
- `ur5_velocity_modulation_ident.py`（2026/10/19 新增）：前 4 個條件與 `EXT45` 為 commit `72591a7`，2026/10/22 上機；條件 5、6、負載確認、教導器速度滑桿檢查為 commit `130be1d`，2026/10/29 上機（`DIAG`、`EXT45`，含夾砝碼）；姿態 `UP` 2026/11/05 上機（FULL 正轉）。新的條件或姿態仍請依 `TEST_STAGE` = QUICK → MID → FULL 執行。
  - 姿態 `POSE` 預設 `DIAG`（診斷原點）。`EXT45`（J1、J2 = −45°、45°，法蘭離 J0 軸約 0.80 m）、`UP`（只把 J2 轉到 0°，手臂朝上、工具朝水平，法蘭在底座上方約 1.0 m、離 J0 軸約 0.14 m）時程式**不移動 J1~J5**：須先以教導器擺好、確認 J0 掃過的扇形範圍淨空並輸入姿態名稱；連上 RTDE 後以實際角度檢查 J1~J5（±0.5°），不符或姿態名稱未知即中止。結束後 J1~J5 仍在該姿態，請以教導器移回。
  - `UP` 用來直接確認控制器模型中的 1.915 kg·m² 是否在電流中：官方連桿 + 末端工具只有約 0.19 kg·m²，控制器 `J_model` 約 2.10；實測 `J` 約 0.25 表示不在，約 2.6 以上表示在。2026/11/05 實測 0.09～0.37：J0 電流中沒有 1.915。
  - 負載 `PAYLOAD_KG`：未設定（`None`）或不是 ≥ 0 的數值即中止；送出前要輸入教導器上設定的負載質量，與 `PAYLOAD_KG` 相差超過 0.005 kg 即中止。資料夾名稱含負載標記（1.30 kg → `p130`）。加減質量後必須先在教導器更新負載質量與重心。
- `ur5_j1_static_current.py`（2026/10/27 新增，commit `735deea`，2026/10/29 上機）：J0、J2~J5 不動，J1 來回 ±0.5°（0.05 rad/s），從兩個方向靠近同一角度後各靜止 4 s。六軸姿態（含 J0 = 180°）以實際角度檢查、負載確認、速度滑桿檢查同速度調變；移動角度、速度、加速度有上限，結束時回到開始位置。
- `ur5_j1_const_velocity_ident.py`（2026/11/02 新增；2026/11/05 `UP` 上機：QUICK、FULL 正反轉；2026/11/12 `DIAG` 上機：FULL 正反轉）：J1 固定角度窗口定速。J0、J2~J5 不動，只轉 J1，結束時回到 −90°。姿態 `POSE` 預設 `UP`（手臂朝上：從診斷原點以教導器把 J2 轉到 0°；FULL 時 J1 在 −110.7°～−73.3°，法蘭離底座安裝面 0.94～1.00 m）；對照為 `DIAG`（診斷原點；J1 在 −127.7°～−90°，不低於診斷原點）。程式不會擺姿態：連上 RTDE 後以實際角度檢查六軸（含 J0 = 180°，±0.5°），不符或姿態名稱未知即中止；須輸入姿態名稱確認擺動範圍淨空。J1 安全視窗（`J1_SAFE_MIN_DEG` / `J1_SAFE_MAX_DEG`，未設定即中止）；以 UR5 官方 DH 計算規劃範圍內的法蘭高度（須 ≥ 0.40 m）與法蘭線速度（法蘭離 J1 軸距離 × 最高速度，須 ≤ 0.25 m/s，同速度調變；UP 為 0.18 m/s）；負載確認、速度滑桿檢查同速度調變。UP 跑完後 J2 仍在 0°，請以教導器轉回 90°。
- `ur5_j1_velocity_modulation_ident.py`（2026/11/05 新增，同日 `UP` 上機：QUICK、FULL 正反轉）：J1 速度調變，鑑別 J1 的慣量。做法同 J0 速度調變（巡航 0.08 rad/s 上疊加正弦，6 個條件 1～3 Hz，調變 3 s），姿態 `UP`（同 J1 定速，調變段中心在重力零點 −92°）。J0、J2~J5 不動，結束時 J1 回到 −90°。條件組 `CONDITION_SET`（2026/11/16 新增）：`STD`（預設，上述 6 個條件）或 `LOWF`（0.5、0.75、1、1.5、2 Hz，調變 4 s，1～2 Hz 的加速度振幅都是 0.25 rad/s²；FULL 每個方向 35 段、約 5.2 分鐘，兩方向合計含餘裕約 −108.7°～−75.3°），`LOWF` 的輸出資料夾名稱多 `lowf_`，分析時傳 `CONDITION_SETS["LOWF"]["conditions"]`。分析加重力項 G_s·sin q + G_c·cos q（調變造成的角度振盪會讓重力變成 −K_g/ω² 的假慣量；手臂朝上像倒立的擺，重力對角度的斜率 K_g 是負的，所以假慣量是正的，1 Hz 約 +1.7～+2.0 kg·m²；11/5 實測不放重力項時 1 Hz 的 J 偏高 +2.1～+2.4）。安全檢查同 J1 定速：六軸姿態、J1 安全視窗（FULL 兩方向合計約 −106.4°～−77.6°）、法蘭高度與線速度、負載、速度滑桿。離線測試 `tests/test_j1_velmod_offline.py`。
- `ur5_j2_const_velocity_ident.py`（2026/11/09 新增；2026/11/12 `UP` 上機：FULL 正反轉，`DIAG` 尚未上機）：J2 固定角度窗口定速，做法同 J1 定速（6 個馬達圈、6 個速度）。J0、J1、J3~J5 不動，只轉 J2，結束時回到開始角度（UP 0°、DIAG 90°）。姿態 `POSE` 預設 `UP`（從診斷原點以教導器把 J2 轉到 0°；FULL 時 J2 在 −24.41°～+13.01°，法蘭離底座安裝面 0.96～1.01 m）；對照為 `DIAG`（診斷原點；J2 在 52.29°～89.71°，不超過 90°，法蘭 0.43～0.75 m）。六軸姿態檢查、姿態名稱、J2 安全視窗（`J2_SAFE_MIN_DEG` / `J2_SAFE_MAX_DEG`，未設定即中止）、法蘭高度（≥ 0.40 m）與線速度（法蘭離 J2 軸 0.49 m，0.20 rad/s 時 0.10 m/s）、負載、速度滑桿、第一次 movej 距離上限都同 J1 定速。UP 跑完後請以教導器把 J2 轉回 90°。離線測試 `tests/test_j2_constvel_offline.py`。
- `ur5_j2_velocity_modulation_ident.py`（2026/11/09 新增；2026/11/12 `UP` 上機：FULL 正反轉，1.30 與 2.31 kg）：J2 速度調變，做法同 J1 速度調變（模型加重力項）；J2 的慣量比 J1 小，巡航速度與 6 個條件用 J0 的（0.12 rad/s，加速度振幅 0.19～1.13 rad/s²），調變 3 s。調變段中心 UP −5.7°、DIAG 71°，規劃範圍都在 J2 定速 FULL 的範圍內（FULL 兩方向合計含餘裕：UP 約 −25.9°～+14.5°，DIAG 約 50.8°～91.2°）。UP 不放重力項時 1 Hz 的 J 會偏高約 +0.59 kg·m²（J1 約 +1.7）。安全檢查同 J2 定速。離線測試 `tests/test_j2_velmod_offline.py`。
- `ur5_j3_const_velocity_ident.py`（2026/11/16 新增，尚未上機）：J3（手腕 1）固定角度窗口定速，做法同 J2 定速（6 個馬達圈、6 個速度）。J0~J2、J4、J5 不動，只轉 J3，結束時回到開始角度（UP −130°、DIAG −90°）。姿態 `POSE` 預設 `UP`（從診斷原點以教導器把 J2 轉到 0°、J3 轉到 −130°；FULL 時 J3 在 −149.91°～−112.49°，工具朝前上方 22°～60°，法蘭離底座安裝面 1.02～1.03 m）；對照為 `DIAG`（診斷原點；J3 在 −127.71°～−90.29°，只往工具前傾的一側轉，法蘭 0.43～0.51 m）。六軸姿態檢查、姿態名稱、J3 安全視窗（`J3_SAFE_MIN_DEG` / `J3_SAFE_MAX_DEG`，未設定即中止）、法蘭高度（≥ 0.40 m）與線速度（法蘭離 J3 軸 0.125 m，0.20 rad/s 時 0.025 m/s）、負載、速度滑桿、第一次 movej 距離上限都同 J2 定速。`KT_OUT` 暫用 J0～J2 的值，減速比 101 也是沿用（待確認）。UP 跑完後請以教導器把 J3 轉回 −90°、J2 轉回 90°。離線測試 `tests/test_j3_constvel_offline.py`。
- `ur5_j3_velocity_modulation_ident.py`（2026/11/17 新增，尚未上機）：J3 速度調變，做法同 J2 速度調變（巡航 0.12 rad/s、調變 3 s、6 個條件 × 7 次）。J3 慣量小，速度振幅為 J2 的 1.5 倍：(1 Hz, 0.09)、(2 Hz, 0.09)、(3 Hz, 0.09)、(2 Hz, 0.045)、(1 Hz, 0.045)、(3 Hz, 0.06) rad/s，加速度振幅 0.57～1.70 rad/s²，調變段 speedj 加速度上限 2.0 rad/s²（J0～J2 為 1.5）。姿態 `POSE` 預設 `DIAG`（調變段中心 −109°；FULL 時 J3 在 −127.2°～−90.8°，不超過 −90°）；對照為 `UP`（同 J3 定速 UP，中心 −131.2°；J3 在 −149.4°～−113.0°）。兩個姿態的範圍都在 J3 定速 FULL 範圍內，安全視窗與各項檢查同 J3 定速。`KT_OUT` 暫用 13.64，`J` 先當相對值，控制器的 `J_model` 可作對照。離線測試 `tests/test_j3_velmod_offline.py`。
- `ur5_j4_const_velocity_ident.py`、`ur5_j4_velocity_modulation_ident.py`、`ur5_j5_const_velocity_ident.py`、`ur5_j5_velocity_modulation_ident.py`（2026/11/19 新增，尚未上機）：由 J3 的兩支程式改寫，只轉 J4 或 J5，結束時回到開始角度（J4 −90°、J5 0°）。兩個姿態的窗口與調變段中心相同（J4 −90°、J5 0°），所以安全視窗也相同：定速 FULL 含餘裕 J4 為 −110.71°～−69.29°（例如 −112、−68），J5 為 −20.71°～+20.71°（例如 −22、22），速度調變的範圍在其內。各項檢查同 J3（六軸姿態、姿態名稱、`J4_SAFE_*` / `J5_SAFE_*` 未設定即中止、法蘭高度與線速度、負載、速度滑桿、第一次 movej 距離）。J5 轉動會扭到工具線材，執行前確認線材有餘裕。`UP` 跑完後請以教導器把 J2 轉回 90°。離線測試 `tests/test_j4j5_constvel_offline.py`、`tests/test_j4j5_velmod_offline.py`。
- `ur5_six_axis_ident.py`（2026/11/25 新增，雛形，尚未上機）：六軸同時鑑別。六軸沿同一條關節空間直線同步移動，從姿態 `SIX`（180, −90, 70, −70, −90, 0）開始。`MODE = "CONSTVEL"`：六軸同速掃過各自的窗口（6 個馬達圈），去程、回程在同一次執行交替、走同一條路，重力和科氏力在正反轉合併時消掉，每軸沿用單軸的 `analyze_angle_window`、`combine_directions` 得到 B、Tc。`MODE = "VELMOD"`：六軸各用不同頻率（基準 1、2、3 Hz 加各軸偏移，0.25 Hz 間隔；T_MOD = 4 s 為整數週期，各軸加速度互相正交），每軸沿用單軸速度調變回歸得到 J；分析前先扣掉名目重力（官方連桿質量 + 負載），避免其他軸造成的重力變化帶進 J。手腕巡航提高到 0.15 rad/s，最低速度 0.09。FULL 約 13 分（定速）＋ 4.5 分（速度調變）。六軸角度視窗須由操作者填寫；沿路徑檢查法蘭高度（≥ 0.40 m）、工具尖端高度、法蘭線速度。模擬驗證 `analysis/six_axis/sim_six_axis.py`（剛體模型 + 已知摩擦：B、Tc 誤差 < 0.5%，J 大多 ±3%）；離線測試 `tests/test_six_axis_offline.py`。
- `ur5_goto_pose.py`（2026/11/19 新增）：自動換姿態，取代用教導器手動擺。`python robot/ur5_goto_pose.py UP`（J1 速度調變、J4/J5 的 UP）、`UP_J3`（J3 定速／速度調變的 UP，J3 = −130°）、`SIX`（六軸同時鑑別）、`DIAG`。姿態和各鑑別程式的 `POSES` 完全相同（離線測試逐一比對）。一次慢速 movej（0.3 rad/s、0.3 rad/s²）；差值換到 ±180° 內，不會整圈轉；任一軸轉超過 100° 或路徑上前臂、手腕、法蘭低於 0.30 m 就拒絕；印出各軸轉動量後輸入 y 才動；Ctrl+C 或逾時送 stopj。離線測試 `tests/test_goto_pose_offline.py`。
- `ur5_tap_test_record.py`（2026/11/10 新增；2026/11/12 `UP` 上機：1.30 kg 的 none、fb、lr，2.31 kg 的 fb、lr）：敲擊測試，**只記錄、不送任何指令**（只用 RTDE 讀取，程式裡沒有運動指令，也不開送指令用的連線）。手臂停在指定姿態（`UP`、`DIAG`、`EXT45`，沒有程式在跑、伺服保持），操作者照畫面提示輕敲工具，記錄 14 s 的六軸角度、電流、工具端加速度計等，結束後列出各訊號的餘振峰值頻率。執行前檢查六軸姿態（±0.5°）、手臂靜止、機器人在一般模式（robot_mode = 7）、安全模式正常（safety_mode = 1）、負載確認；記錄中若觸發保護性停止或有軸角度變化超過 0.5°，結束後警告這次資料不可用。離線測試 `tests/test_tap_test_offline.py`。
- 教導器速度滑桿（2026/10/26 起，所有會動手臂的上機程式都有）：連上 RTDE 後讀 `target_speed_fraction`，不是 100% 或讀不到即中止（10/22 冷機定速因滑桿停在 52% 而作廢）；暖機每批送出前再檢查一次。執行中的值逐列寫進 CSV（`target_speed_fraction` 欄），最低值寫進摘要，低於 100% 時結束後警告這次的資料不可用。
- 在能連到機台的電腦上，請勿直接執行主程式；離線檢查請只用 `py_compile` 或 `tests/`（測試會封鎖網路並使用假的 RTDE）。
- 執行前務必確認 `ROBOT_IP`、J0 安全視窗（`J0_SAFE_MIN_DEG` / `J0_SAFE_MAX_DEG`；J1～J5 的程式為 `J1_SAFE_*`～`J5_SAFE_*`，未設定時程式會中止）、手臂周圍淨空，並有人在緊急停止按鈕旁。
- 正轉、反轉分開執行，每個方向結束後人工確認。

## 目錄

```
robot/                                   上機腳本（會送指令給機械臂）
  ur5_const_velocity_angle_ident.py      固定角度窗口定速實驗：所有速度、正反轉都掃過同一段 J0 角度（10 個馬達圈）
  ur5_j0_warmup.py                       暖機：J0 來回轉動，溫度與摩擦指標穩定後自動結束
  ur5_const_accel_ident_v3.py            定加速度 v3：三角形速度（定速段 0）＋起始角錯開 1/20 馬達圈，並含離線分析函式
  ur5_const_accel_ident_v3_trapezoid.py  定加速度 v3 梯形對照版：只改定速段為 4 個馬達圈與輸出前綴 constaccel_v3trap_
  ur5_velocity_modulation_ident.py       速度調變實驗：巡航 0.12 rad/s 上疊加正弦（6 種頻率、振幅 × 7 次，起點錯開 1/7 馬達圈），並含離線分析函式
  ur5_j1_static_current.py               J1 靜止電流：兩方向靠近同一角度消去靜摩擦，夾砝碼前後的電流差校正 Kt × 減速比，並含離線分析函式
  ur5_j1_const_velocity_ident.py         J1 固定角度窗口定速：正反轉掃過同一段 J1 角度（6 個馬達圈）消去重力 → J1 的 B、Tc，並含離線分析函式
  ur5_j1_velocity_modulation_ident.py    J1 速度調變：手臂朝上、調變段中心在重力零點，模型加重力項 → J1 的 J，並含離線分析函式
  ur5_j2_const_velocity_ident.py         J2 固定角度窗口定速：同 J1 定速，手臂朝上時窗口中心在 J2 重力零點 → J2 的 B、Tc，並含離線分析函式
  ur5_j2_velocity_modulation_ident.py    J2 速度調變：同 J1 速度調變，條件同 J0 → J2 的 J，並含離線分析函式
  ur5_j3_const_velocity_ident.py         J3 固定角度窗口定速：手臂朝上、J3 轉到 −130° 時窗口中心在 J3 重力零點 → J3 的 B、Tc，並含離線分析函式
  ur5_j3_velocity_modulation_ident.py    J3 速度調變：同 J2 速度調變，振幅 1.5 倍（J3 慣量小），以診斷原點為主 → J3 的 J，並含離線分析函式
  ur5_j4_const_velocity_ident.py         J4 固定角度窗口定速：手臂朝上、工具朝前水平時 J4 轉軸垂直、沒有重力 → J4 的 B、Tc
  ur5_j4_velocity_modulation_ident.py    J4 速度調變：同 J3 速度調變，以手臂朝上（無重力）為主 → J4 的 J
  ur5_j5_const_velocity_ident.py         J5 固定角度窗口定速：診斷原點時 J5 轉軸垂直、沒有重力 → J5 的 B、Tc
  ur5_j5_velocity_modulation_ident.py    J5 速度調變：同 J3 速度調變，以診斷原點為主 → J5 的 J
  ur5_tap_test_record.py                 敲擊測試（只記錄、不送指令）：手臂靜止時輕敲工具，由餘振找手臂的固有頻率，並含離線分析函式
  ur5_home_pose.py                       診斷原點姿態檢查（預設只檢查、不移動）
  ur5_six_axis_ident.py                  六軸同時鑑別：六軸同步定速（B、Tc）與分頻速度調變（J），一次動作量六軸（只上機，不含分析）
  ur5_six_axis_warmup.py                 六軸暖機：每批看溫度，J0～J2 溫升變慢才停（12/14 版尚未上機；判定與回歸用 analysis/lib）
  ur5_six_axis_repeat.py                 六軸定速 MID 自動連跑 N 輪（開頭確認一次，每輪檢查姿態、滑桿、時間、溫度；12/28 已上機 2＋12 輪）
  ur5_pick_place_ident.py                取放情境（機台上下料，六軸都動）：跑完只做動作檢查，規劃存 plan.json
  ur5_goto_pose.py                       自動換姿態：python robot/ur5_goto_pose.py UP | UP_J3 | SIX | DIAG（慢速 movej，先檢查轉動量與路徑高度，輸入 y 才動）
tests/                                   離線測試（假 RTDE、封鎖網路）
docs/
  EXPERIMENT_PLAN_ANGLE.md               固定角度窗口定速實驗規劃
  EXPERIMENT_PLAN_ACCEL_V3.md            定加速度 v3 規劃與合成資料驗證
  RUN_PLAN_1119.md                       本週上機計畫：J1 低頻速度調變（含紙杯）、J2 DIAG 定速、J3 定速與速度調變、DIAG 敲擊測試
  REVIEW_1117.md                         待審查程式的說明（J3 定速、J3 速度調變、J1 LOWF）
  REPORT_1118.md                         11/18 週報（11/12 上機結果）；圖在 report_1118/
analysis/
  analyze_run.py                         上機資料的離線分析（六軸定速、速度調變、取放、暖機）：python analysis/analyze_run.py <資料夾>
  lib/                                   分析函式（從六軸、暖機、取放程式拆出來；不 import 上機程式）：constvel_fit、velmod_fit、
                                         arm_model、warmup_fit、pick_place_fit
  health/                                健康指標（health_index.py）、暖機尾段 vs 六軸 FULL（warmup_vs_full.py）
  1013/                                  10/13 實驗分析（Python）：定速 3 輪比較、定加速度 v3、報告圖
  1015/                                  10/15 實驗分析（Python）：定速溫度效應、三角形 vs 梯形 v3、卡爾曼濾波殘差分解
  1022/                                  10/22 實驗分析（Python）：速度調變兩姿態 J、控制器 J_model、力矩換電流比值
  1029/                                  10/29 實驗分析（Python）：已知質量校正 J0 換算比例、控制器 J_model 組成、J1 靜止電流
  1104/                                  10/29 資料的離線分析（Python）：6 軸剛體模型、控制器各訊號有沒有 1.915、回授組成、11/4 報告圖
  1105/                                  11/5 實驗分析（Python）：手臂朝上的 J0 速度調變、J1 定速、J1 速度調變，11/11 報告圖
  1112/                                  11/12 實驗分析（Python）：J1 重複與紙杯砝碼、J2 定速與速度調變、敲擊測試，11/18 報告圖
matlab/
  constvel/                              定速法分析與共用函式
  analysis_1007/                         定速重複實驗與定加速度（v2）分析
```

## J0 已知質量重做（延後）

本週上機改做 J1 低頻速度調變、J2 DIAG 定速、J3 定速與速度調變（[`docs/RUN_PLAN_1119.md`](docs/RUN_PLAN_1119.md)）；J1、J2 已用重力斜率得到換算比例約 12.1，J0 的已知質量重做等 J1 低頻的結果再決定。下面為原本的規劃。

10/29 第一次做已知質量（2F-85 夾 1 kg 圓柱砝碼，`DIAG`、`EXT45`），結果見 `analysis/1029/`。當天夾砝碼時教導器負載與 `PAYLOAD_KG` 設成 1.40 kg（應為 2.30）：J0 的 `J` 由實測電流計算，不受影響；J1 靜止電流可能受影響。這次用正確的負載重做，確認換算比例隔週能否重複，並重做 J1 靜止電流。

執行前：

- 教導器速度滑桿調到 100%（程式也會檢查）。
- 末端工具（FT300、夾爪、3D 相機；教導器負載 1.30 kg、重心 (1, 1, 74) mm）不拆。
- 砝碼和 10/29 一樣橫向夾在 Robotiq 2F-85 指間（摩擦夾持額定 5 kg；夾持力設最大，砝碼表面乾淨無油），另用束帶從砝碼底下兜過、兩端固定在夾爪本體，滑落時不會掉下。末端工具加砝碼約 2.3 kg，低於 UR5 額定負載 5 kg。
- 夾好後拍照（旁邊放尺），量砝碼兩端到指尖中心線的距離：橫向夾時砝碼重心可能偏離工具軸線，會改變 r。
- 夾上、放下砝碼後，先在教導器更新負載質量（1.30 + m），再改 `PAYLOAD_KG`；程式會要求輸入教導器上的負載質量，不符即中止。重心可不改（工具垂直朝下時，重心高度不影響 J0、J1 的結果）。
- 砝碼有機會就秤重；`analysis/1029/known_mass_1029.py` 的第一個參數就是砝碼質量。

順序（速度調變只跑反轉；每一列速度調變跑完、J0 回到 180° 後，同姿態、同負載接著跑 `ur5_j1_static_current.py` FULL）：

| # | 姿態 | 法蘭負載（`PAYLOAD_KG`） | 程式 |
|---|------|------|------|
| 1 | DIAG | 末端工具（—） | `ur5_j0_warmup.py` FULL |
| 2 | DIAG | 末端工具（—） | `ur5_const_velocity_angle_ident.py` FULL 正、反轉（例行追蹤，時間不夠可省略） |
| 3 | DIAG | 末端工具（1.30） | `ur5_velocity_modulation_ident.py` FULL 反轉 → J1 靜止 |
| 4 | DIAG | 末端工具 + 砝碼（1.30 + m） | 同上 |
| 5 | EXT45 | 末端工具 + 砝碼（1.30 + m） | 同上 |
| 6 | EXT45 | 末端工具（1.30） | 同上 |

- #5 前以教導器把 J1、J2 擺到 −45°、45°，量砝碼最低點離桌面的距離，並確認 J0 掃過的扇形（反轉約 157°～207°）淨空；#6 結束後移回診斷原點（程式不動 J1~J5）。
- 加減質量的兩次在時間上相鄰（#3 與 #4、#5 與 #6），溫度變化對差值的影響較小。
- 時間夠就加速度調變正轉（`DIRECTION = +1`，J0 約 153°～203°）：先 #3、#4，再 #5、#6。
- 速度調變 FULL 每個方向約 8.6 分鐘；必做項目含暖機與換裝約 1.5～2 小時。

## J1 定速（`ur5_j1_const_velocity_ident.py`）

J1 是水平軸，定速時電流除了摩擦，還包含撐住手臂重力的力矩 H(q1)。沿用 J0 的固定角度窗口：所有速度、正反轉都以定速掃過同一段 J1 角度（6 個馬達圈 = 21.39°），各段取窗口內的平均，重力項對每一段都相同。每個方向分開回歸 `tau = B·qd + C·d`：正轉 `C₊ = Tc + H̄`、反轉 `C₋ = Tc − H̄`，兩方向合併得 `Tc = (C₊ + C₋)/2` 與窗口平均重力保持力矩 `H̄ = (C₊ − C₋)/2`，不需要連桿質量模型（`combine_directions`）。另記錄控制器的 `target_moment`（官方連桿質量 + 教導器負載的重力模型）；`H̄` 與其窗口平均之比（DIAG）、窗口內兩者對角度的斜率之比（兩個姿態），可作為 J1 換算比例的參考（推測用：前提是控制器的重力模型正確）。

姿態（`POSE`；J0 = 180°，J1 = −90° 時上臂直立，J1 角度減少往後仰、增加往前傾）：

| 姿態 | J2 | 窗口 | 窗口內重力力矩 | J1 活動範圍（FULL） | 法蘭離底座安裝面 | 用途 |
|---|---|---|---|---|---|---|
| `UP`（預設） | 0° | [−102.69°, −81.31°]，中心 −92° = 重力零點 | −12.4～+12.4 N·m，平均 0 | −110.7°～−73.3° | 0.94～1.00 m | 主要 |
| `DIAG` | 90° | [−119.69°, −98.31°] | −0.2～+17.1 N·m，平均 +8.6 | −127.7°～−90°（不低於診斷原點） | 0.43～0.66 m | 有負載的對照 |

- 重力力矩以 UR 官方連桿質量與重心 + 末端工具 1.30 kg 計算。兩個姿態都從 J1 = −90° 開始、結束時回到 −90°。
- 為什麼以 UP 為主：上面的相消假設兩個方向的摩擦一樣大。減速機的摩擦一般會隨傳遞的力矩改變（UR5 的大小未知，推測）。DIAG 窗口內重力都在同一邊，往上抬與往下放的受力不同（以摩擦 12 N·m 估，平均約 21 與 5 N·m），`Tc` 與 `H̄` 會互相混入；UP 窗口內重力正負對稱，兩個方向受力相同，`H̄` 應約為 0，正、反轉各自的 `C` 都應等於 `Tc`，可互相檢查。合成資料（摩擦加上 0.1 × |傳遞力矩|）：UP 的 `H̄` 不受影響，DIAG 的 `H̄` 偏約 9%。兩個姿態的 `Tc` 相比，可看摩擦隨負載改變多少。
- 以摩擦 12 N·m 估，UP 兩個方向的馬達力矩都只在掃過窗口的最後一小段換正負號（減速機受力面換邊），兩方向對稱；DIAG 正轉在窗口後段換邊，反轉不換邊。
- UP 時法蘭離 J1 軸 0.92 m（0.20 rad/s 時法蘭線速度 0.18 m/s），法蘭在 J0 軸後方 0.22 m 到前方 0.36 m 之間，工具尖端最高約 1.05 m。

執行前：

- 以教導器擺好姿態（UP：從診斷原點只把 J2 轉到 0°；J0 = 180°）；確認手臂擺動範圍淨空（UP：底座上方約 1.2 m、底座後方約 0.3 m 以內），J1 附近線材不會被拉扯。
- `POSE` 改成要跑的姿態；填 `J1_SAFE_MIN_DEG` / `J1_SAFE_MAX_DEG`（未設定即中止）：須包含規劃範圍加 2° 餘裕，FULL 時 UP 為 −112.71°～−71.29°（例如 −114、−70），DIAG 為 −129.71°～−88.00°（例如 −131、−87）。
- `PAYLOAD_KG = 1.30`（不夾砝碼）；教導器速度滑桿 100%。程式會要求輸入姿態名稱（`UP` 或 `DIAG`）。

順序（每個姿態）：QUICK 正轉 → QUICK 反轉 → MID 正、反轉 → FULL 正、反轉；每個方向跑完人工確認後再改 `DIRECTION`。FULL 每個方向 12 段、約 2.4 分鐘。UP 全部跑完後以教導器把 J2 轉回 90°。輸出資料夾名稱含姿態（例如 `j1constvel_up_pos_p130_full_…`）。正、反轉 FULL 都跑完後：

```python
import ur5_j1_const_velocity_ident as j1
ta, tb = j1.window_bounds_deg(j1.POSES["UP"]["center_deg"], j1.N_MOTOR_REVS_WINDOW, j1.GEAR_RATIO)   # 姿態填實際跑的
rp = j1.analyze_angle_window("正轉 FULL 的 CSV 路徑", 1, j1.KT_OUT, +1, j1.SPEED_LEVELS, ta, tb)
rn = j1.analyze_angle_window("反轉 FULL 的 CSV 路徑", 1, j1.KT_OUT, -1, j1.SPEED_LEVELS, ta, tb)
j1.combine_directions(rp, rn)
```

## J2 定速與速度調變（`ur5_j2_const_velocity_ident.py`、`ur5_j2_velocity_modulation_ident.py`）

J2（肘關節）和 J1 一樣是水平軸，重力只來自前臂以後的部分（J1 固定在 −90°）。兩支程式的做法、檢查與輸出格式同 J1，只轉 J2。

姿態（J0 = 180°、J1 = −90°；J2 = 0° 時前臂直立朝上，J2 角度減少往後仰、增加往前傾）：

| 姿態 | J2 開始角度 | 定速窗口（6 個馬達圈） | 窗口內重力力矩 | 速度調變段中心 | 用途 |
|---|---|---|---|---|---|
| `UP`（預設） | 0° | [−16.39°, +4.99°]，中心 −5.7° = 重力零點 | −4.3～+4.4 N·m，平均約 0 | −5.7° | 主要 |
| `DIAG` | 90° | [60.31°, 81.69°] | +21.4～+23.4 N·m，平均 +22.7 | 71° | 有負載的對照 |

- 重力力矩以 UR 官方連桿質量與重心 + 末端工具 1.30 kg 計算。UP 的重力零點在 −5.7°（末端工具朝前伸出，前臂往後仰 5.7° 時重心才在手肘正上方）；撐住重力的力矩對角度的斜率約 −0.41 N·m/°（J1 的 UP 約 −1.17）。DIAG 的窗口不超過 90°（越過 90° 前臂往下、法蘭變低）。
- 速度調變：J2 的慣量只和 J3～J5 有關，UP 與 DIAG 的官方值相同（約 1.01 kg·m²）。兩個姿態的重力差很多（約 0 與 +22.7 N·m），兩個姿態的 `J` 一致表示重力項扣對了、`J` 不受負載影響。重力對角度的斜率造成的假慣量（不放重力項時）：UP 1 Hz 約 +0.59、2 Hz +0.15、3 Hz +0.07 kg·m²；DIAG 1 Hz 約 +0.1。

執行前：

- 以教導器擺好姿態（UP：從診斷原點只把 J2 轉到 0°；DIAG：診斷原點）；確認前臂擺動範圍淨空，J2 附近線材不會被拉扯。
- `POSE` 改成要跑的姿態；填 `J2_SAFE_MIN_DEG` / `J2_SAFE_MAX_DEG`（未設定即中止）：須包含規劃範圍加 2° 餘裕。定速 FULL 時 UP 為 −26.41°～+15.01°（例如 −28、17），DIAG 為 50.29°～92.00°（例如 48、93）；速度調變的範圍在其內，同一組視窗兩支程式都可用。
- `PAYLOAD_KG = 1.30`（不夾砝碼）；教導器速度滑桿 100%。程式會要求輸入姿態名稱（`UP` 或 `DIAG`）。

順序：定速 QUICK 正、反轉 → MID 正、反轉 → FULL 正、反轉（每個方向 12 段、約 2.4 分鐘），再跑速度調變 QUICK → MID → FULL（每個方向 42 段、約 6 分鐘）；每個方向跑完人工確認後再改 `DIRECTION`。UP 全部跑完後以教導器把 J2 轉回 90°。輸出資料夾 `j2constvel_up_pos_p130_full_…`、`j2velmod_up_p130_pos_full_…`。分析：

```python
import ur5_j2_const_velocity_ident as j2
ta, tb = j2.window_bounds_deg(j2.POSES["UP"]["center_deg"], j2.N_MOTOR_REVS_WINDOW, j2.GEAR_RATIO)   # 姿態填實際跑的
rp = j2.analyze_angle_window("正轉 FULL 的 CSV 路徑", 2, j2.KT_OUT, +1, j2.SPEED_LEVELS, ta, tb)
rn = j2.analyze_angle_window("反轉 FULL 的 CSV 路徑", 2, j2.KT_OUT, -1, j2.SPEED_LEVELS, ta, tb)
j2.combine_directions(rp, rn)

import ur5_j2_velocity_modulation_ident as v2
r = v2.analyze_j2_velocity_modulation("速度調變 FULL 的 CSV 路徑", 2, v2.KT_OUT, +1, v2.CONDITIONS, v2.V_CRUISE)   # 反轉用 -1
```

## J3 定速（`ur5_j3_const_velocity_ident.py`）

J3（手腕 1）和 J1、J2 平行，也是水平軸；重力只來自手腕 2、手腕 3 與末端工具，最大約 3.6 N·m，只和 J1 + J2 + J3 的和（手腕俯仰）有關。做法、檢查與輸出格式同 J2 定速，只轉 J3。

| 姿態 | J3 開始角度 | 定速窗口（6 個馬達圈） | 窗口內重力力矩 | 用途 |
|---|---|---|---|---|
| `UP`（預設） | −130°（J2 = 0°） | [−141.89°, −120.51°]，中心 −131.2° = 重力零點 | −0.66～+0.66 N·m，平均約 0 | 主要 |
| `DIAG` | −90°（診斷原點） | [−119.69°, −98.31°] | +2.98～+3.48 N·m，平均 +3.27 | 有負載的對照 |

- 重力力矩以 UR 官方連桿質量與重心 + 末端工具 1.30 kg 計算（2.31 kg 時 UP 的重力零點移到 −137.2°）。UP 時 J3 = −90° 工具朝前水平，J3 減少工具往上仰；DIAG 只往工具前傾的一側轉（J3 ≤ −90°），法蘭不低於診斷原點。
- 換算比例未知：J3～J5 的馬達與減速機較小，`KT_OUT` 暫用 J0～J2 的 13.64，`B`、`Tc` 先當相對值。DIAG 的 target_moment 窗口平均約 −3.3 N·m，`combine_directions` 會算 `K_mean` 作參考；UP 的重力斜率約 −0.062 N·m/°（J2 的 1/7），`K_slope` 誤差大。減速比 101 沿用，分析時檢查漣波是否鎖定在 101 × 關節角。
- 安全視窗：須包含規劃範圍加 2° 餘裕，FULL 時 UP 為 −151.91°～−110.49°（例如 −153、−109），DIAG 為 −129.71°～−88.00°（例如 −131、−87）。

```python
import ur5_j3_const_velocity_ident as j3
ta, tb = j3.window_bounds_deg(j3.POSES["UP"]["center_deg"], j3.N_MOTOR_REVS_WINDOW, j3.GEAR_RATIO)   # 姿態填實際跑的
rp = j3.analyze_angle_window("正轉 FULL 的 CSV 路徑", 3, j3.KT_OUT, +1, j3.SPEED_LEVELS, ta, tb)
rn = j3.analyze_angle_window("反轉 FULL 的 CSV 路徑", 3, j3.KT_OUT, -1, j3.SPEED_LEVELS, ta, tb)
j3.combine_directions(rp, rn)
```

## J3 速度調變（`ur5_j3_velocity_modulation_ident.py`）

做法、檢查與輸出格式同 J2 速度調變，只轉 J3。

| 姿態 | J3 開始角度 | 調變段中心 | 重力對角度的斜率 | 假慣量（不放重力項，1 Hz） | 用途 |
|------|-------------|------------|------------------|----------------------------|------|
| `DIAG` | −90° | −109.0° | 約 +1.3 N·m/rad | 約 −0.03 kg·m² | 主要（接在 J3 定速 DIAG 之後） |
| `UP` | −130°（J2 = 0°） | −131.2°（重力零點） | 約 −3.55 N·m/rad | 約 +0.09 kg·m² | 對照 |

- 慣量只和 J4、J5 與末端工具有關，兩個姿態相同（官方連桿 + 末端工具約 0.06 kg·m²，不含馬達轉子）。兩個姿態的假慣量正負相反，`J` 一致表示重力項扣對了。
- 慣性力矩只有約 0.1～0.3 N·m，所以速度振幅為 J2 的 1.5 倍。合成資料（J = 0.15、雜訊同 J2 測試）每個條件的標準差：1 Hz ±0.07、2 Hz ±0.03、3 Hz ±0.015 kg·m²。
- 換算比例未知：`J` 暫以 13.64 換算，先當相對值。

```python
import ur5_j3_velocity_modulation_ident as v3
r = v3.analyze_j3_velocity_modulation("FULL 的 CSV 路徑", 3, v3.KT_OUT, +1, v3.CONDITIONS, v3.V_CRUISE)   # 反轉用 -1
```

## J4、J5 定速與速度調變（`ur5_j4_*`、`ur5_j5_*`）

做法、檢查與輸出格式同 J3 定速與 J3 速度調變，只轉 J4 或 J5。重力以 UR 官方連桿質量與重心 + 末端工具 1.30 kg（重心 (1, 1, 74) mm）計算。

| 軸 | 姿態 | 六軸開始角度 | 窗口 / 調變段中心 | 重力 | 用途 |
|---|---|---|---|---|---|
| J4 | `UP`（預設） | J2 = 0°、J3 = −90°（同 J1 速度調變的 UP，工具朝前水平） | −90° | J4 轉軸垂直，恆為 0 | 主要 |
| J4 | `DIAG` | 診斷原點 | −90°（工具朝下；重力零點 −89.7°） | 像單擺，最大 2.34 N·m；窗口內 −0.42～+0.45 N·m；1 Hz 假慣量約 −0.06 kg·m² | 對照 |
| J5 | `DIAG`（預設） | 診斷原點 | 0° | J5 轉軸垂直，恆為 0 | 主要 |
| J5 | `UP` | 同 J4 的 UP | 0° | ≤ 0.02 N·m（工具重心離軸 1.4 mm），但工具重量橫向壓在軸承上 | 對照 |

- 慣量：J4 帶動手腕 3 與末端工具（當成質點約 0.033 kg·m²，工具本身的轉動慣量未計）；J5 只有工具繞自身軸的轉動慣量（未知）。兩者都另加馬達轉子，兩個姿態相同。J5 的慣性力矩可能很小，QUICK、MID 跑完先看 `J` 的標準差。
- 換算比例未知：`KT_OUT` 暫用 13.64（CSV 存原始電流，事後可重算）。重力都太小，不能估換算比例：`combine_directions` 只在 target_moment 對角度的斜率 ≥ 0.02 N·m/° 時算 `K_slope`（只有 J4 `DIAG` 會算，只作參考）。
- 時間（每個方向）：定速 FULL 18 段約 7.1 分鐘；速度調變 FULL 42 段約 6 分鐘。

```python
import ur5_j4_const_velocity_ident as j4                     # J5 把 4 換成 5
ta, tb = j4.window_bounds_deg(j4.POSES["UP"]["center_deg"], j4.N_MOTOR_REVS_WINDOW, j4.GEAR_RATIO)
rp = j4.analyze_angle_window("正轉 FULL 的 CSV 路徑", 4, j4.KT_OUT, +1, j4.SPEED_LEVELS, ta, tb)
rn = j4.analyze_angle_window("反轉 FULL 的 CSV 路徑", 4, j4.KT_OUT, -1, j4.SPEED_LEVELS, ta, tb)
j4.combine_directions(rp, rn)

import ur5_j4_velocity_modulation_ident as v4
r = v4.analyze_j4_velocity_modulation("FULL 的 CSV 路徑", 4, v4.KT_OUT, +1, v4.CONDITIONS, v4.V_CRUISE)   # 反轉用 -1
```

## 敲擊測試（`ur5_tap_test_record.py`）

速度調變量到的 `J` 隨頻率上升（J0 各姿態與 J1 都有）。控制器回報的角度是減速機輸出側，該關節自己的減速機彈性不會改變「力矩 ÷ 輸出側加速度」；剩下的可能之一是輸出側編碼器之後還有彈性（連桿、外側關節、底座或桌子），這需要 7～9 Hz 左右的固有頻率（推測，待這個測試確認）。敲擊後的餘振可以直接讀出固有頻率。

- 程式只讀 RTDE，不會讓手臂動。以教導器擺好姿態、停止所有程式後執行；`POSE` 填姿態、`PAYLOAD_KG` 填教導器負載、`TAP_LABEL` 填敲的方向：
  `none`（不敲，量背景，第一次先跑這個）、`fb`（前後，J1 轉動時工具移動的方向）、`lr`（左右，J0 轉動時工具移動的方向）、`ud`（上下）。
- 記錄 14 s，畫面在第 2、5、8、11 s 提示「敲」，每次敲一下、敲完手離開。敲手腕 3 的金屬外殼或工具法蘭側面，不要敲 FT300、夾爪手指、相機；力道以手臂看得出輕微晃動為準，太大力會觸發保護性停止（那次資料不可用）。
- 輸出 `outputs/taptest_{姿態}_p{負載}_{方向}_{日期}_{時間}/`。分析：

```python
import ur5_tap_test_record as tt
r = tt.analyze_tap_test("敲擊測試的 CSV 路徑")   # 找出每一下敲擊，取餘振做頻譜，列出各訊號 3～45 Hz 的峰值頻率
```

## 離線測試

```bash
pip install numpy
python -m unittest discover -s tests -v
```

## 速度調變實驗的分析

```python
import ur5_velocity_modulation_ident as vm
r = vm.analyze_velocity_modulation(csv_path, 0, vm.KT_OUT, +1, vm.CONDITIONS, vm.V_CRUISE)   # 反轉用 -1
```

- 每個條件分開回歸：`J`、`B_local` ± 標準差（考慮段內殘差自相關）、實測加速度振幅、追隨增益與延遲；並以不同模型寫法（無漣波項、只取主要諧波、無 v²、行程項改為共用曲線、無行程項）重算 `J`。
- 跨條件：`J` 加權平均與卡方（各條件是否一致）、`J` 對 1/A 回歸（減速時摩擦較大時 `J` 會隨振幅變化）、`B_local` 對 ω² 回歸（電流相對編碼器的延遲）。
- 每個條件至少要 2 段才回歸，QUICK、MID 的資料只列出各段的頻率、振幅與追隨情形。
- 條件以擬合的頻率、振幅辨認，`vm.CONDITIONS`（6 個條件）也可分析 10/22 的資料（只有前 4 個條件），資料中沒有的條件會略過。
- CSV 有 `target_moment`、`target_qdd` 欄位時，另以 `target_moment` 對 `target_qdd`、`target_qd` 回歸，得到控制器模型在該姿態的 J0 慣量 `J_model`（目標值沒有量測雜訊，QUICK 也可算）。`J ÷ J_model` 不是 1 時，可能是 `Kt` 不準，也可能是控制器模型與實際不同，須比較多個姿態才能分開。

## Python 分析（`analysis/1013/`）

- `constvel_rounds.py`：固定角度窗口定速各次的 `B`、`Tc`、升降趟、力矩對角度斜率、正反轉差。
- `accel_v3_analysis.py`：定加速度 v3 標準算法、含截距回歸 `J`（bootstrap 誤差）、換階段跳過時間敏感度。
- `check_intercept.py`：含截距回歸 `J` 的離線檢查：電流與速度的時間對齊、時間錯位敏感度、共同速度範圍、Δ 對速度與加速度、拿掉一檔、換階段步階、速度範圍組合。
- `report_figs_1013.py`：報告圖（需 matplotlib 與中文字型 Microsoft JhengHei）。
- 資料路徑寫在 `BASE`，請改成自己的資料夾（內含各次實驗的 `constvel_angle_*`、`constaccel_v3_*` 子資料夾）。

## Python 分析（`analysis/1015/`）

需要 numpy、scipy、matplotlib。資料路徑寫在 `data_1015.py` 的 `BASE`（內含各次 `constvel_angle_*`、`constaccel_v3_*`、`constaccel_v3trap_*` 子資料夾），結果存到 `BASE/analysis_1015/`。

- `data_1015.py`：檔案清單、讀檔、逐樣本運動特徵（方向、起步後行程、加減速階段、馬達角）。
- `constvel_1015.py`：定速 3 輪的 `B`、`Tc`，以及各速度檔力矩對溫度的回歸。
- `accel_v3_1015.py`：三角形與梯形 v3 的含截距回歸（沿用 `../1013/accel_v3_analysis.py`）；摩擦基準取同日定速對溫度回歸在該次溫度的值。
- `kalman_1015.py`：卡爾曼濾波＋RTS 平滑，狀態為角度、速度、加速度與模型外力矩 `d`；雜訊參數以新息對數概似最大化調整。
- `kalman_residual_1015.py`：殘差分解——依序加入馬達角漣波、溫度、速度非線性、起步後行程、加減速階段，以運動段重抽樣估計係數標準差；並檢查 J 是否隨運動類型改變、角度與行程能否分開、行程與時間哪個較能解釋、漣波是否隨速度改變、J 對行程項節點的敏感度；再把鑑別出的各項放回濾波器重跑。
- `report_figs_1015.py`、`kalman_figs_1015.py`：報告圖。
- 執行順序：`constvel_1015.py` → `accel_v3_1015.py` → `report_figs_1015.py`；`kalman_residual_1015.py` → `kalman_figs_1015.py`（濾波結果快取在 `analysis_1015/kf_cache/`）。

## Python 分析（`analysis/1022/`）

需要 numpy、matplotlib。資料路徑寫在 `velmod_1022.py` 的 `BASE`（內含各次 `velmod_*`、`constvel_angle_*`、`warmup_*` 子資料夾），結果存到 `BASE` 的上一層 `analysis_1022/`。執行時封鎖網路。

- `velmod_1022.py`：速度調變 5 次（DIAG 正、反轉與重跑，EXT45 正、反轉）的各條件 `J`（固定用 10/22 的 4 個條件 `CONDS`）；把電流換成 `target_moment` 以同一套分析重算（檢查分析流程）；各姿態合併、`J` 對加速度振幅（`J∞ + k/A` 與直線兩種寫法）、兩姿態差 `ΔJ` 與控制器模型比較；控制器的力矩換電流比值（`target_current` 對 `target_moment` 回歸）與 J1 靜止電流；同日定速的實際速度比例與暖機各批結果。
- `report_figs_1022.py`：報告圖（`J` 對加速度振幅；實測 `J` 與 `J_model`、`ΔJ`）。
- 執行順序：`velmod_1022.py` → `report_figs_1022.py`。

## Python 分析（`analysis/1029/`）

需要 numpy、matplotlib。資料路徑寫在 `known_mass_1029.py` 的 `BASE`（內含 10/29 各次 `velmod_*`、`j1static_*`、`constvel_angle_*` 子資料夾），結果存到 `BASE` 的上一層 `analysis_1029/`。執行時封鎖網路。

- `known_mass_1029.py`：10/29 已知質量（2F-85 橫夾 1 kg 砝碼）分析——各次各條件的 `J`；官方點質量模型（UR 官方 DH 頁面的連桿質量與重心 + 末端工具 + 砝碼 m·r²）；控制器 `J_model` 扣掉官方連桿與教導器負載後剩下的常數；夾砝碼 − 不夾的 `ΔJ ÷ m·r²` 與換算比例 K；反轉 4 次的合併擬合 `J = c·X + J_d`（並與強制含 1.915 的擬合比較）；J1 靜止電流的 K；與 10/22 比較；同日定速 `B`、`Tc` 與 10/13、10/15 對照。第一個參數為砝碼質量（預設 1.000 kg，例如 `python known_mass_1029.py 1.002`）。
- 與 10/22 比較讀 `analysis_1022/velmod_1022.json`（先執行 `../1022/velmod_1022.py`，沒有就略過）；10/13、10/15 定速對照讀 `BASE` 上一層的 `constvel_angle_*_full_2026101[35]_*`。
- `report_figs_1029.py`：報告圖（已知質量的比例；實測 `J` 對官方點質量模型；與 10/22 比較）。
- `report_figs_1104.py`：11/4 報告第 3 節的圖（砝碼造成的 `J` 增加量；校正後的 `J` 與官方模型、控制器模型比較；比例 c 與頻率）。
- 執行順序：`known_mass_1029.py` → `report_figs_1029.py`、`report_figs_1104.py`。

## Python 分析（`analysis/1104/`）

需要 numpy、matplotlib。讀 10/29 的資料（`../1029/known_mass_1029.py` 的 `BASE`）與 `analysis_1029/known_mass_1029.json`（先執行 `known_mass_1029.py`），結果存到 `BASE` 的上一層 `analysis_1104/`；畫圖程式的路徑寫在檔案開頭的 `OUT`。執行時封鎖網路。

- `arm_model_1104.py`：UR5 6 軸剛體模型（UR 官方 DH 頁面的連桿點質量 + 教導器負載 + J0～J2 的 1.915；可另加 Clochiatti 2024 的連桿轉動慣量作對照），與控制器 `target_moment` 對照，並列出常用姿態的慣量與重力力矩。
- `current_signals_1104.py`：同樣的速度調變回歸換成 4 種訊號（`actual_current`、`target_current`、`joint_control_output`、`target_moment`），各擬合 `J = c·X + J_d`，看固定項有沒有 1.915；並把實際與目標加速度分開回歸。
- `feedback_1104.py`：`joint_control_output − target_current`（前饋以外的電流）的組成，以及和追隨誤差的關係。
- `fig_flow_1104.py`、`fig_formula_1104.py`、`fig_signals_1104.py`：報告圖（計算流程；`J = c·X + J_d` 的意思；4 種訊號的固定項）。
- 執行順序：`current_signals_1104.py` → `fig_formula_1104.py`、`fig_signals_1104.py`；`arm_model_1104.py`、`feedback_1104.py`、`fig_flow_1104.py` 各自獨立。

## Python 分析（`analysis/1105/`）

需要 numpy、matplotlib。資料與輸出路徑寫在 `report_figs_1111.py` 開頭（`DATA`、`OUT`）；另讀 `analysis_1104/current_signals_1104.json`（10/29 的直線，先執行 `../1104/current_signals_1104.py`）。執行時封鎖網路。

- `report_figs_1111.py`：11/5 上機（手臂朝上 `UP`）的分析與 11/11 報告圖——圖 1：J1 定速正反轉的窗口平均力矩（`B`、`Tc`）；圖 2：J1 速度調變各條件兩個方向的 `J`。另存（報告不放）：J0 速度調變的 `J` 與 10/29 直線在 `UP` 的預測、控制器 `J_model`。分析用 `robot/` 內的分析函式，結果快取在 `OUT/results_1105.json`。

## Python 分析（`analysis/1112/`）

需要 numpy、matplotlib、scipy。資料在 `D:\cluade_code\ur5\data_1112`，結果與圖存到 `D:\cluade_code\ur5\analysis_1112`。執行時封鎖網路，不連手臂。報告見 [`docs/REPORT_1118.md`](docs/REPORT_1118.md)。

- `j1_1112.py` → `j1_1112_b.py`、`j1_1112_fit.py`：J1 定速 DIAG、速度調變兩週重複、紙杯砝碼的 ΔJ 與重力斜率（換算比例 12.03）、單一彈簧模型擬合。
- `j2_1112.py`、`j2_cup_1112.py`：J2 定速、速度調變，紙杯砝碼的 ΔJ 與重力斜率（換算比例 12.10）。
- `tap_fit_1112.py`、`tap_spec_1112.py`、`tap_where_1112.py`：敲擊測試的餘振頻率與頻譜。
- `report_figs_1118.py`：11/18 報告圖 1～5（讀上面各程式存的 json），另複製到 `docs/report_1118/`。

## MATLAB 分析（R2025a）

- `matlab/constvel/plot_constvel_analysis.m`：定速法主程式（回歸、漣波、頻譜、角度域濾波等圖），讀取 `DATA_FOLDER` 內的 `constvel_data_pos.csv`、`constvel_data_neg.csv`。
- `fit_constvel.m`：定速法統一算法——依指令速度切平台期、去掉起始 0.5 s、取尾端整數個馬達圈、6 檔平均點回歸。
- `remove_angle_ripple.m`、`ripple_vs_motor_angle.m`、`validate_ripple_model.m`：電流中鎖定在馬達角度（關節角 × 101）的漣波分析與角度域濾波。
- `sim_realistic_constvel.m`：以實測運動與漣波建立的蒙地卡羅模擬，檢驗算法偏差。
- `matlab/analysis_1007/` 的程式會自動加入 `../constvel` 路徑；資料路徑寫在各檔開頭（`base`、`file`），請改成自己的資料夾。

CSV 欄位（RTDE 125 Hz 記錄）：`timestamp`，以及各關節 `actual_q_k`、`actual_qd_k`、`actual_current_k`、`target_qd_k`、`joint_temp_k`（k = 0～5）。速度調變實驗另記錄 `target_qdd_k`、`target_moment_k`、`target_current_k`、`joint_control_output_k`（控制器或 ur_rtde 不支援時留空）。2026/10/26 起五支上機程式都另記錄 `target_speed_fraction`（教導器速度滑桿，0～1；讀不到時留空）。

上機程式的輸出資料夾（`velmod_*`、`j1static_*`、`warmup_*` 等）存在程式所在資料夾裡的 `outputs/`（例如 `robot/outputs/`；2026/11/05 起，之前 3e8e8ee 存在程式上一層的 `outputs/`，更早存在執行時的目前目錄），與執行時終端機在哪個資料夾無關，`outputs/` 不進 git。

## 備註

- `Kt = 0.135 N·m/A` 與減速比 101 借自文獻數值；`B`、`Tc`、`J` 的絕對值會隨換算比例等比例改變。10/29 以已知質量得到 J0 速度調變的等效換算比例約 10.8 N·m/A（本研究用 0.135 × 101 = 13.64），且隨調變頻率改變（各條件 9.7～11.1），原因未明，尚未用來改寫 `B`、`Tc`。
- 控制器內部的力矩換電流比值（10/22 資料，`target_current` = `target_moment` ÷ 比值 + 摩擦前饋）：J0 為 12.44、J1 為 12.05、J2 為 12.17 N·m/A。
- 控制器 `target_moment` 對應的 J0 慣量 `J_model` = 1.915 kg·m²（常數，與 Gnad 2026 表 3 UR5e 的驅動端慣量相同）+ 官方 DH 頁面連桿點質量 + 教導器負載點質量，兩個姿態、兩種負載設定都成立。實測 `J` 經已知質量校正後與後兩項一致，1.915 在 J0 電流中看不到（見 `analysis/1029/`）。
- 減速比 101 已由資料驗證：以 101 換算馬達角時，各速度檔的電流漣波對齊最好。
