# OpenSim 4.6 跑台跑步生物力学标准计算流程总结
**（从原始 C3D 数据核查到个体化肌肉力与膝、踝关节接触力）**

> **适用范围**：Vicon 运动捕捉系统（Plug-in Gait 39 标记点，200 Hz）+ 跑台单力台（8 号力台 Type 2，1000 Hz）+ 人体测量表（`Body_Measurement.xlsx`）
> **仿真引擎**：OpenSim 4.6 (`opensim-cmd`) + `RajagopalLaiUhlrich2023.osim`（80 块下肢肌肉、全身 39 自由度）
> **自动化源码包**：`Results\OpenSim_Running_Pipeline_Package\`｜**全局 Skill**：`opensim-treadmill-running`

---

## 一、最终选用的肌肉骨骼模型及选型依据

本流程最终选用 OpenSim 4.6 官方 **`RajagopalLaiUhlrich2023.osim`** 模型（由 Rajagopal 2016 → Lai 2017 → Uhlrich 2022/2023 迭代完善），并针对跑台跑步实验数据进行了个体化结构配置，核心依据如下：

1. **专为跑步与大屈膝角优化**：
   经典步行模型（如 `Gait2392`）在膝关节屈曲超过 `90°` 时，股四头肌与腘绳肌的包裹路径及力臂容易产生失真。跑步摆动期膝屈曲普遍达到 `100°–135°`，`RajagopalLaiUhlrich2023` 专门修正了深屈膝范围的肌肉几何路径与力臂曲线，确保高速跑步肌力解算准确。
2. **全身 39 自由度（含双臂惯性）+ 80 块下肢肌肉**：
   实验采集了全身 39 个 Plug-in Gait 标记点（包含躯干与双上肢）。跑步时摆臂角动量对平衡骨盆扭转力矩（`pelvis_rotation`）至关重要，保留上肢质量与惯性能够大幅降低逆动力学与 RRA 阶段的骨盆残余力矩。
3. **个体化解剖自由度配置**：
   - **解锁距下关节（`subtalar_angle_l/r`）**：允许足部内外翻运动，同时保持 `mtp`（跖趾）与 `wrist`（腕）锁定以避免欠约束。
   - **写入静息胫骨外旋角**：从每个受试者的静息站立试验（`*_Static.c3d`）自动计算足偏角，分别写入 `ankle_l`（`tibia_l_offset`）与 `ankle_r`（`tibia_r_offset`），消除高屈膝摆动期脚尖标记点的投影误差。

---

## 二、完整计算流程（7 步闭环流水线）

### Step 0：原始 C3D 与人体测量元数据核查
- **人体参数核查**：读取 `Body_Measurement.xlsx` 中的身高（`Height`, m）、体重（`Weight`, kg）与左右腿长（`Leg Length`, m），并执行生理合理性校验（`1.20 ≤ Height ≤ 2.20 m`、`30.0 ≤ Weight ≤ 150.0 kg`），提前拦截如早期 `Sub13` 体重录入异常或单位错误等问题。
- **C3D 数据质量审计**：解析静态与动态 `.c3d` 二进制文件，核查采样率（标记点 `200 Hz`、模拟通道 `1000 Hz`）、统计核心窗口内 24 个骨性标志点的缺失帧率（如标记丢点严重试次 `S02` 第 3 配速、`S15` 第 5 配速），确认 `FORCE_PLATFORM` 中 **8 号力台**（Type 2，模拟通道 43–48）完整存在。
- **物理零点与牛顿第二定律校验**：确认 8 号力台全段水平力均值接近零、垂向力均值与体重 `m·g` 一致（不做会引入负向偏置的飞行期中位数扣除），并用质心加速度二阶微分验证力台与运动捕捉零时间滞后对齐。

### Step 1：实验室坐标系严格对齐与 `.trc` / `_GRF.mot` 生成
- **右手正交坐标系对齐**：
  Vicon 实验室坐标系定义为 `(X 前进, Y 向左, Z 向上)`，而 OpenSim 默认地面坐标系为 `(X 前进, Y 向上, Z 右侧)`。通过行列式 `det = +1` 的纯右手正交旋转矩阵将全部三维点位与力/力矩矢量同步变换：
  $$X_{\text{OpenSim}} = X_{\text{Vicon}}, \quad Y_{\text{OpenSim}} = Z_{\text{Vicon}}, \quad Z_{\text{OpenSim}} = -Y_{\text{Vicon}}$$
- **力台原点居中**：将 8 号力台跑带表面的几何中心平移至 OpenSim 原点 `(0, 0, 0) m`（使跑带表面严格位于 `Y = 0 m`），静态与动态标记点及压力中心（COP）采用完全一致的原点平移。
- **8 号力台外力重建与左右足拆分**：
  1. 提取 8 号力台原始三维力 `F` 与力矩 `M`，先施以 **`12 Hz` 四阶零相位 Butterworth 低通滤波**（`butter` + `filtfilt`），再基于力台四角坐标旋转至实验室/OpenSim 系计算压力中心 `COP` 与地面垂直自由力矩 `Ty`；
  2. 对支撑边缘低垂向力（`< 50 N`）采用线性插值保护，防止 COP 除零跳变；
  3. 以 `Fy > 20 N`（持续 `≥ 60 ms`）识别每一步支撑相，依据支撑中点左右脚标记点高度 `Y_OpenSim`（注意：**必须比较垂向 `Y` 轴而非左右 `Z` 轴**）自动将外力分配至左脚（`calcn_l`）或右脚（`calcn_r`），导出 `<trial>.trc` 与 `<trial>_GRF.mot`。

### Step 2：个体化模型缩放与静态拟合（`ScaleTool`）
- **对称节段缩放与肩宽适配**：结合 `Body_Measurement.xlsx` 的身高体重（启用 `preserve_mass_distribution = true` 保持各刚体质量比例）：
  - 骨盆宽（`Z`）由 `LASI–RASI` 缩放，骨盆深/高（`X, Y`）由 `LASI–LPSI` 与 `RASI–RPSI` 缩放；
  - 躯干左右宽（`torso Z`）按静息 `LSHO–RSHO` 肩宽比例缩放，躯干高度（`X, Y`）按骨盆中点至肩峰高度缩放；
  - 左右股骨/胫骨/足部采用**左右对称缩放**（依据 `LASI–LANK` 与 `RASI–RANK` 均值并保持 `0.95 : 1.05` 生理比例），避免单侧贴点微小高低差导致长短腿伪影。
- **静息姿态贴点（`MarkerPlacer`）与静态验证**：约束静息站立 `hip_rotation = 0`、`pelvis_list = 0`、`knee_angle = 0` 后将 39 个标记点拟合至体表，并运行静态骨性标志点 IK 检验，确保静态误差 **RMS `< 10 mm`、Max `< 20 mm`**（S26 实测为 `RMS = 1.49 mm`、`Max = 4.08 mm`）。

### Step 3：骨性标志点优先的逆运动学（`InverseKinematicsTool`）
- **忽略软组织追踪点、以 24 个核心骨性标志点为准**：
  因跑步时大腿/小腿/上臂/前臂追踪点（`LTHI, RTHI, LTIB, RTIB, LUPA, RUPA, LFRM, RFRM, RBAK`）受肌肉软组织晃动干扰较大，且头部（`LFHD/RFHD/LBHD/RBHD`）与手指（`LFIN/RFIN`）在模型中无独立关节，IK 阶段**仅启用 24 个核心骨性标志点**：
  - 骨盆（权重 `10`）：`LASI, RASI, LPSI, RPSI`
  - 躯干与肩（权重 `3–5`）：`C7, CLAV, STRN, T10, LSHO, RSHO`
  - 肘与腕（权重 `3–4`）：`LELB, LWRA, LWRB, RELB, RWRA, RWRB`
  - 膝、踝与足（权重 `6–10`）：`LKNE, RKNE`（`6`）；`LANK, RANK, LHEE, RHEE, LTOE, RTOE`（`10`）
- **缺帧容错与缓冲窗口**：计算 `10.0–20.0 s`（`2,001` 帧，为后续 `12.0–17.0 s` 核心窗口预留充足滤波缓冲）；若某试次单个骨性点缺失率 `> 5%` 则自动跳过并写入日志，确保动态 IK 满足 **RMS `< 20 mm`**、**P95/Max `< 40 mm`**。

### Step 4：两轮紧致残余缩减算法（2-Pass `RRATool`）
为消除实测运动学、外力与刚体模型惯性之间的动力学不一致（原始 IK 直接跑逆动力学时骨盆残余力高达 `17%–20% GRF`），在 `11.7–17.3 s`（含前后 `0.3 s` 缓冲，`12 Hz` 坐标滤波）执行标准**两轮紧致 RRA**：
- **第 1 轮 RRA（质心调整）**：设置 `adjust_com_to_reduce_residuals = true`（调整 `torso` 质心），骨盆残余力/力矩执行器权重设低（`FX/FY/FZ opt = 2.0 N`、`MX/MY/MZ opt = 1.0 Nm`），关节跟踪采用紧致 PD 增益（`knee: w=4000, kp=4000`；`hip/ankle/subtalar: w=2500, kp=3600`）。
- **模型惯性回写（保留全部 80 块肌肉）**：*注意 RRA 原生输出的 `.osim` 仅含驱动器而丢失肌肉*，因此脚本仅提取第 1 轮优化后的 `torso` `mass_center` 写回至 `Scaled.osim`，生成保留完整 80 块肌肉的 **`<trial>_RRA_Model.osim`**。
- **第 2 轮 RRA（紧致跟踪与重采样）**：基于 `<trial>_RRA_Model.osim` 关闭质心调整再跑一轮 RRA，输出均匀重采样至 `200 Hz` 的动力学一致运动学 **`<trial>_RRA_Kinematics.mot`** 及残余力记录 `<trial>_RRA_Residuals.sto`。

### Step 5：逆动力学（`ID`）与静态优化（`StaticOptimization`）
- **严禁二次低通滤波（关键细节）**：RRA 输出的运动学已包含用于抵消足着地高频冲击的微幅动力学加速度，因此后续 ID、SO 与关节接触力分析中必须设置 **`lowpass_cutoff_frequency_for_coordinates = -1`**，避免二次滤波重新引入虚假残余力。
- **逆动力学（ID）**：在核心窗口 `12.0–17.0 s`（`1,001` 帧）计算下肢与躯干净关节力矩（`<trial>_ID.sto`），并同步保存未做 RRA 的 `<trial>_ID_IK_raw.sto` 用于前后对比。
- **静态优化（SO）**：
  - 目标函数为肌肉激活度平方和最小化（`activation_exponent = 2`），下肢 12 自由度储备执行器设 `optimal_force = 2.0 Nm`（`opt_max_iterations = 500`）。
  - 高速跑步推蹬期踝跖屈角速度可达 `~600°/s`，关闭刚性肌腱力-速度惩罚（`use_muscle_physiology = false`，保留力臂几何与 `F_max` 约束）可消除比目鱼肌高速塌陷与虚假储备激增，实现全步态 **0 优化失败帧**。
  - 导出严格筛选的 **80 块肌肉力学表**（`<trial>_MuscleForces_N.csv`）、激活度表（`<trial>_MuscleActivations.csv`）及 **10 大核心功能肌群合力与按重要度分类的 80 块单肌表表**（`<trial>_MuscleGroupForces_N.csv`：股四头肌、腘绳肌、臀大肌、臀中/小肌、髂腰肌屈髋群、内收肌群、比目鱼肌、腓肠肌、小腿三头肌总合力、胫前肌群、深层跖屈内翻肌群、腓骨肌外翻群）。

### Step 6：膝、踝关节接触力计算（`JointReaction`）
- 在 OpenSim 4.6 `AnalyzeTool` 中调用原生 **`JointReaction`** 模块（窗口 `12.0–17.0 s`，`lowpass = -1`），传入 `<trial>_RRA_Model.osim`、`<trial>_RRA_Kinematics.mot`、`<trial>_ExternalLoads.xml` 以及 Step 5 求得的 `<trial>_SO_force.sto`（含全部 80 块肌肉力与储备力矩）。
- 设置 `<joint_names>walker_knee_r walker_knee_l ankle_r ankle_l</joint_names>`、`<apply_on_bodies>child</apply_on_bodies>`、`<express_in_frame>child</express_in_frame>`（即求作用在胫骨 `tibia` 与距骨 `talus` 上并表达在子刚体解剖局部坐标系下的三维关节反力）。
- 导出原生 `<trial>_JRF_ReactionLoads.sto` 及整理好的 **`<trial>_KneeAnkle_ContactForces.csv`**（含左右膝、踝三维分量 `fx/fy/fz`、轴向压缩力与合接触力 `resultant`，同步给出 `N` 与体重倍数 `BW`）。

---

## 三、官方质量评估标准（OpenSim Checklist + RRA Evaluating Results）

每名受试者计算完成后，质控模块（`src/qc_and_report.py`）自动依据以下官方双重标准评分并输出 5 张汇总表与 5 张高清 PNG 图表：

| 评估阶段 | 核验指标 | 官方达标 / Good / Okay 标准 | 跑步文献参考说明 |
| :--- | :--- | :--- | :--- |
| **静态缩放** | 静态骨性点 IK 误差 | `RMS < 10 mm`，`MAX < 20 mm` | 检查标定贴点与比例是否合理 |
| **逆运动学 (IK)** | 动态骨性点跟踪误差 | `RMS < 20 mm`，`MAX < 40 mm` | 摆动期高屈膝下仍保持连续生理关节角 |
| **RRA 残余力** | `FX / FY / FZ`（单轴 Max / RMS） | 步行 `0–10 / 0–5 N`（Good）；跑步 **`< 5% Peak GRF`** | Hicks et al. (2015) 跑步标准约 `< 70–75 N` |
| **RRA 残余力矩** | `MX / MY / MZ`（单轴 Max / RMS） | **Good**: `< 50 / < 30 Nm`；**Okay**: `< 75 / < 50 Nm` | 超过 `75 / 50 Nm` 为 Bad |
| **RRA 跟踪误差** | 平移 / 角度偏差（vs 原始 IK） | 平移 `RMS < 2 cm`；角度 `RMS < 2°` (Good) / `< 5°` (Okay) | 避免 RRA 为降残余而过度扭曲关节运动 |
| **静态优化 (SO)** | 失败帧数与下肢储备力矩 | 失败帧 `= 0`；下肢储备力矩 `< 5%` 峰值净关节力矩 | 肌肉激活时序应吻合跑步 EMG 文献窗 |
| **关节接触力 (JRF)** | 膝、踝接触力曲线与量级 | 单峰支撑相主导，慢跑至快跑峰值约 `8–15 BW` | 验证肌力合力与外部地面反作用力协调一致 |

---

## 四、一键复用指南（单人试次 / 全队列批处理）

所有算法均已封装至独立纯英文路径的 **`Results\OpenSim_Running_Pipeline_Package\`**，并配套全局 Antigravity Skill（`opensim-treadmill-running`）：

```powershell
# 1. 运行单名受试者单条试次（快速验证）
python "pipeline\run_subject.py" --subject S26 --trial S26_15-1kph

# 2. 运行单名受试者全部配速（5 线程并行）并自动生成 Summary 报告与 5 张图表
python "pipeline\run_subject.py" --subject S26 --workers 5

# 3. 批量运行全队列（S01–S30）或指定受试者子集
python "pipeline\run_batch_all.py"
```

### 4.1 在 VS Code 中手动运行（0 Token 消耗，推荐大批量处理）

日常批量处理剩余受试者时，直接在 VS Code 中运行本地脚本与 AI 调用结果完全一致，且 **0 Token 消耗**，操作步骤如下：

1. **打开源码包目录**：在 VS Code 中点击 `File` → `Open Folder...`，选择目录：
   `pipeline`
   （本机路径已在 `config.py` 中预设完成，无需重复修改。）
2. **打开集成终端**：使用快捷键 `` Ctrl + ` ``（或顶部菜单 `Terminal` → `New Terminal`）打开 PowerShell 终端。
3. **运行计算命令**（若 5 线程并行导致 CPU 满载卡顿，可将 `--workers 5` 调整为 `--workers 3`）：
   ```powershell
   # 单人单速快速验证
   python run_subject.py --subject S04 --trial S04_12-0kph

   # 单人全配速并行计算（推荐 5 线程，约 10 分钟/人）
   python run_subject.py --subject S04 --workers 5

   # 分批运行指定多位受试者（推荐每批 5–10 人）
   python run_batch_all.py --subjects S04 S05 S06 S07 S08 S09 S10 --workers 5

   # 一键批量处理全队列剩余受试者
   python run_batch_all.py --workers 5

   # 重算指定受试者（如重算 S26）
   python run_subject.py --subject S26 --workers 5
   ```
4. **批处理汇总与异常跳过机制**：批量运行完成后，程序会自动在 `Results\All_Subjects_Checklist_Summary.csv` 汇总所有成功受试者的官方质控指标；若遇到力台通道为空（如 `S01`）或极端缺失试次，脚本会自动将异常信息记录至 `Results\Batch_Failures.csv` 并安全跳过继续下一位受试者，不会中断整批计算任务。
