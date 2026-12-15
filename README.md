# OpenSim 4.6 Plug-in Gait 39-Marker Treadmill Running Skill & Pipeline

面向 **Vicon Plug-in Gait（39 标记点，200 Hz）+ 跑台 8 号力台（Type 2，1000 Hz）+ `Body_Measurement.xlsx`** 的 **OpenSim 4.6** 全流程自动化生物力学建模 Skill 与 Python 源码包。

实现从原始 `.c3d` 数据审计、实验室坐标系严格对齐、个体化缩放（含静息胫骨外旋角）、骨性标志点优先逆运动学（IK）、两轮紧致残余缩减（2-Pass RRA）、逆动力学（ID）、静态优化（SO：80 块肌肉力 + 下肢主要功能肌群合力）到 **膝/踝关节接触力（`JointReaction`）** 与官方质控评分（`OpenSim Checklist` + `Getting Started with RRA -> Evaluating your Results`）的一键闭环。

---

## 目录结构 / Repository Structure

```text
opensim-plugingait39-running-skill/
├── SKILL.md                                        # Agent Skill 规范入口（可直接安装使用）
├── skills/
│   └── opensim-treadmill-running/
│       └── SKILL.md                                # 标准目录结构版 Skill（可直接复制到 ~/.gemini/config/skills/）
├── pipeline/                                       # 独立 Python 算法源码包
│   ├── config.py                                   # 参数配置（支持环境变量覆盖路径）
│   ├── requirements.txt                            # Python 依赖（无第三方 C3D 二进制插件依赖）
│   ├── README_CN.md                                # 源码包中文详细说明
│   ├── run_subject.py                              # 单名受试者 CLI 入口
│   ├── run_batch_all.py                            # 多受试者批量运行 CLI 入口
│   └── src/
│       ├── __init__.py
│       ├── c3d_converter.py                        # 纯 Python 二进制 C3D 解析、8 号力台滤波与坐标系对齐
│       ├── model_scaler.py                         # 人体测量加载、胫骨外旋估算与 ScaleTool 静态检验
│       ├── opensim_pipeline.py                     # 24 骨性点 IK -> 2-Pass RRA -> ID -> SO -> JointReaction
│       └── qc_and_report.py                        # 官方标准质控评分与 5 CSV + 5 PNG 可视化报告
└── docs/
    ├── OpenSim_Running_Workflow_Summary_CN.md      # 完整计算流程总结（模型选型与 7 步核心细节）
    └── Running_Muscle_Group_Classification_Guide.csv # 跑步 10 大功能肌群重要度分类依据与文献对照表
```

> **数据隐私说明**：本仓库仅包含算法源代码、Skill 规范、技术文档与肌群分类参考表（[Running_Muscle_Group_Classification_Guide.csv](docs/Running_Muscle_Group_Classification_Guide.csv)），**不包含任何受试者原始 `.c3d`、人体测量表或仿真输出数据**。

---

## 一、如何安装为 Antigravity Skill

在其他电脑或新工作区复用本流程时，将 `skills/opensim-treadmill-running` 文件夹复制到以下任一目录即可自动识别：

- **全局生效（推荐）**：`~/.gemini/config/skills/opensim-treadmill-running/SKILL.md`
- **当前工作区生效**：`<workspace>/.agents/skills/opensim-treadmill-running/SKILL.md`

---

## 二、Python 源码包运行环境与快速开始

### 1. 先决条件
1. 安装 **OpenSim 4.6**，确认具备 `opensim-cmd.exe` 与基础模型 `RajagopalLaiUhlrich2023.osim`。
2. 安装 **Python 3.10+** 及科学计算库：
   ```powershell
   pip install -r pipeline/requirements.txt
   ```

### 2. 配置路径（环境变量或修改 `pipeline/config.py`）
在运行前设置本机 OpenSim 与实验数据路径（也可直接修改 `pipeline/config.py` 默认值）：

```powershell
$env:OPENSIM_CMD = "D:\OpenSim 4.6\bin\opensim-cmd.exe"
$env:OPENSIM_BASE_MODEL = "C:\Path\To\RajagopalLaiUhlrich2023.osim"
$env:OPENSIM_DATA_ROOT = "C:\Path\To\C3D_Data"
$env:OPENSIM_RESULTS_ROOT = "C:\Path\To\Results"
```

输入数据目录（`OPENSIM_DATA_ROOT`）需包含 `Body_Measurement.xlsx` 及各受试者子目录（例如 `S01/`, `S26/`，内含 `*_Static.c3d` 与各速度动态 `.c3d`）。

### 3. 运行命令

```powershell
# 1. 单受试者单条试次快速验证
python pipeline/run_subject.py --subject S26 --trial S26_15-1kph

# 2. 单受试者全部配速并行计算 + 生成 Summary CSV 与 5 张 PNG 图表
python pipeline/run_subject.py --subject S26 --workers 5

# 3. 批量运行指定多名受试者（或省略 --subjects 运行目录下全部受试者）
python pipeline/run_batch_all.py --subjects S01 S02 S26
```

> **VS Code 手动运行提示（0 Token 消耗）**：在 VS Code 中打开 `pipeline/` 文件夹后，使用 `` Ctrl + ` `` 打开集成终端即可直接运行上述命令（若 5 线程并发导致 CPU 满载，可将 `--workers 5` 调整为 `--workers 3`）。

---

## 三、核心算法设计要点

1. **坐标系严格右手对齐与 8 号力台滤波**：Vicon `(X_fwd, Y_left, Z_up)` → OpenSim `(X_fwd, Y_up, Z_right)`（`det = +1`），仅提取 8 号力台（索引 `7`，含空力台通道拦截校验），不做引入负偏置的飞行期中位数扣除；先做 `12 Hz` 零相位 Butterworth 滤波再算 COP 与自由力矩 `Ty`，并以脚部垂直高度 `Y_os`（索引 `1`）划分左右支撑相。
2. **24 个核心骨性标志点优先 IK**：忽略软组织晃动大的大腿/小腿/上臂/前臂追踪点（`LTHI/RTHI/LTIB/RTIB/...`）及头/手指点，若个别骨性点缺帧 `> 5%` 自动降级跳过。
3. **两轮紧致 RRA + 80 肌肉模型回写**：RRA 第 1 轮调整躯干质心后写回 `Scaled.osim`（避免丢失 80 块肌肉），第 2 轮紧致跟踪后均匀重采样至 `200 Hz`。
4. **禁止二次滤波、10 大功能肌群分类与关节接触力**：ID / SO / `JointReaction` 均设 `lowpass_cutoff_frequency_for_coordinates = -1`，SO 针对高速跑步关闭刚性肌腱 F-V 衰减（`use_muscle_physiology = false`），导出 80 块单肌 CSV、按跑步重要度 `1→10` 分类排序的 `<trial>_MuscleForces_Classified_N.csv` 及标量求和的 `<trial>_MuscleGroupForces_N.csv`（依据 Hamner et al. 2010、Dorn et al. 2012、Hamner & Delp 2013 等文献），随后在 `child` 局部坐标系下输出左右膝（`walker_knee_r/l`）与踝（`ankle_r/l`）三维及合接触力（`N` 与 `BW`）。
