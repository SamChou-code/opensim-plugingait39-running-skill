# OpenSim 4.6 跑步台生物力学建模与分析算法源码包说明 (`pipeline`)

本源码包实现了从 **Vicon 原始 C3D 文件（Plug-in Gait 39 标记点 + 8 号跑台力台）** 到 **个体化缩放模型、逆运动学（IK）、两轮残余缩减（2-Pass RRA）、逆动力学（ID）、静态优化（SO：80 块肌肉力与主要下肢肌群合力）以及膝/踝关节接触力（JointReaction）** 的全自动闭环计算与质控报告生成。

---

## 一、运行环境与依赖

1. **OpenSim 4.6**：安装 OpenSim 4.6 并确保可执行 `opensim-cmd.exe`，同时准备好基础模型 `RajagopalLaiUhlrich2023.osim`。可通过环境变量或编辑 `config.py` 配置路径：
   - `OPENSIM_CMD`（默认 `C:\OpenSim 4.6\bin\opensim-cmd.exe`）
   - `OPENSIM_BASE_MODEL`（默认 `~/Documents/OpenSim/4.6/Models/Rajagopal/RajagopalLaiUhlrich2023.osim`）
   - `OPENSIM_DATA_ROOT`（默认 `.\data`）
   - `OPENSIM_RESULTS_ROOT`（默认 `.\Results`）
2. **Python 3.10+**，安装依赖：
   ```powershell
   pip install -r requirements.txt
   ```
   （**无需安装第三方 C3D 二进制插件**，内置纯 Python `struct` 高速 C3D 解析器。）

---

## 二、目录结构与源代码模块说明

| 文件路径 | 核心功能说明 |
| :--- | :--- |
| `config.py` | 全局路径配置（支持环境变量覆盖）、8 号力台索引、`12 Hz` 滤波参数、24 个核心骨性标志点 IK 权重表、80 块肌肉至下肢主要功能肌群映射字典 |
| `src/c3d_converter.py` | 1. 原始 `.c3d` 二进制解析（点位 + 模拟通道 + `FORCE_PLATFORM` 参数）<br>2. 仅提取 8 号力台（Type 2），做 `12 Hz` 四阶零相位 Butterworth 滤波后再算 COP 与自由力矩 `Ty`<br>3. 严格执行右手正交旋转对齐（Vicon `(X前, Y左, Z上)` → OpenSim `(X前, Y上, Z右)`，原点平移至 8 号跑台中心）<br>4. 骨性标志点缺帧审计与左右脚支撑相自动拆分，导出 `.trc` 与 `_GRF.mot` |
| `src/model_scaler.py` | 读取 `Body_Measurement.xlsx`（校核身高/体重范围），由静息 `.trc` 自动估算左右胫骨外旋角、肩宽（`torso Z`）及对称下肢缩放比例，基于 `RajagopalLaiUhlrich2023.osim` 解锁距下关节并运行 `ScaleTool` 与静态 IK 验证 |
| `src/opensim_pipeline.py` | 单试次全流程核心引擎：<br>1. **IK**：24 个核心骨性标志点优先追踪（忽略易产生软组织晃动误差的追踪点，遇缺帧>5%自动降级跳过）<br>2. **2-Pass RRA**：第 1 轮自动调整躯干质心并回写至保留 80 块肌肉的 `_RRA_Model.osim`，第 2 轮紧致 PD 增益跟踪，重采样至均匀 `200 Hz`<br>3. **ID & SO**：关闭二次滤波（`-1`），计算净关节力矩、80 块肌肉力/激活度及下肢主要功能肌群合力<br>4. **JointReaction**：计算左右膝关节（`walker_knee_r/l`）与踝关节（`ankle_r/l`）三维接触力与合接触力 |
| `src/qc_and_report.py` | 对照 OpenSim 官方 `Checklist` 及 `Getting Started with RRA -> Evaluating your Results` 指标完成质控评分，输出 5 张汇总 CSV 与 5 张步态周期/质控 PNG 图表 |
| `run_subject.py` | 单名受试者 CLI 入口（支持全速并行或 `--trial` 单条测试） |
| `run_batch_all.py` | 全队列（`S01–S30`）批量处理 CLI 入口 |

---

## 三、快速运行命令

```powershell
# 1. 运行单个受试者单条试次验证
python run_subject.py --subject S26 --trial S26_15-1kph

# 2. 运行单个受试者全部 5 档跑速（5 线程并行）+ 自动生成 Summary 报告与图表
python run_subject.py --subject S26

# 3. 批量运行指定多名受试者（或省略 --subjects 运行全部受试者）
python run_batch_all.py --subjects S01 S02 S26
```

---

## 四、主要交付结果文件（每条跑速目录下）

- **个体化肌肉骨骼模型**：`Model/<Sub>_Scaled.osim` 及各速度动力学一致模型 `<trial>_RRA_Model.osim`
- **下肢肌肉力（80 块）**：`<trial>_MuscleForces_N.csv`（牛顿 `N`）、`<trial>_MuscleActivations.csv`（`0–1`）及按跑步重要度 `1→10` 分类排序的 **`<trial>_MuscleForces_Classified_N.csv`**（列名带 `G01_TricepsSurae_r__soleus_r` 分组标签）
- **下肢主要功能肌群合力（10 大核心肌群按重要度排序）**：`<trial>_MuscleGroupForces_N.csv`（逐帧标量求和，涵盖 `TricepsSurae`、`Quadriceps`、`Hamstrings`、`HipAbductors_GluteMedMin`、`GluteusMaximus`、`HipFlexors_Iliopsoas`、`HipAdductors`、`AnkleDorsiflexors`、`AnkleInvertors_DeepPF`、`AnkleEvertors_Peroneals`，100% 覆盖单侧 40 / 双侧 80 块肌肉且互不重叠）
- **膝、踝关节接触力**：`<trial>_KneeAnkle_ContactForces.csv`（含左右膝/踝三维分量 `fx/fy/fz` 与合接触力 `resultant`，同时提供 `N` 与体重倍数 `BW`）
- **质控与汇总（`Summary/` 目录下）**：`<Sub>_OpenSim_Checklist_Report.csv`、`<Sub>_Reserve_Summary.csv`、`<Sub>_Muscle_Force_Summary_<N>Speeds.csv`、`<Sub>_Muscle_Force_Classified_Summary_<N>Speeds.csv`、`<Sub>_MuscleGroup_Force_Summary_<N>Speeds.csv`、`<Sub>_KneeAnkle_ContactForce_Summary_<N>Speeds.csv` 及 5 张高清 PNG 曲线看板。
