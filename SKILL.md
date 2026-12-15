---
name: opensim-treadmill-running
description: >-
  End-to-end OpenSim 4.6 musculoskeletal modeling and simulation workflow for Vicon treadmill
  running C3D datasets (Force Plate #8 Type 2, Plug-in Gait markers, Body_Measurement.xlsx):
  performs data quality audit, Vicon-to-OpenSim coordinate alignment, ScaleTool with bony
  landmarks and tibial torsion, bony-landmark-first IK, 2-pass tightened RRA, ID, Static
  Optimization (80 muscles + 10 importance-ranked muscle groups), Knee/Ankle JointReaction contact
  forces, and official OpenSim Checklist + RRA Evaluating Results QC. Use when processing new
  subjects, additional running speeds, or batch-running treadmill running datasets in OpenSim.
---

# OpenSim Treadmill Running Pipeline (`opensim-treadmill-running`)

This skill standardizes the verified OpenSim 4.6 workflow packaged in `./pipeline/` (set `OPENSIM_DATA_ROOT`, `OPENSIM_RESULTS_ROOT`, `OPENSIM_CMD`, and `OPENSIM_BASE_MODEL` or edit `pipeline/config.py`).

## 1. When to Use
Activate this skill when the user asks to:
- Process a single subject (`S01`–`S30`) or single trial C3D file through OpenSim Scale, IK, RRA, ID, SO, or Knee/Ankle Joint Contact Forces (`JointReaction`).
- Batch-process subjects in `<DATA_ROOT>`.
- Evaluate OpenSim simulation quality against `Checklist - Evaluating your Simulation` or `Getting Started with RRA -> Evaluating your Results`.

## 2. Core Engineering Rules (Must Preserve)
1. **Force Plate #8 Only & No Flight-Median Bias Subtraction**:
   - Extract `FORCE_PLATFORM` index `7` (0-based, i.e., Vicon Force Plate #8, Type 2, channels 43–48).
   - Guard against empty FP#8 channels: if `max(|F_fp|) < 50.0 N` (e.g., `S01`, which uses external `.txt` force-plate files), raise an explicit error and skip dynamics rather than writing zero-GRF outputs.
   - Reaction force/moment on runner in lab frame: `F_lab = (+F_fp) @ R.T`, `M_lab = (+M_fp @ R.T) / 1000.0` (Nm). Do **not** subtract flight-phase median values (raw FP#8 is already zero-calibrated; flight noise is vibration).
   - Apply 12 Hz 4th-order zero-lag Butterworth filter (`butter(2, 12/(0.5*fs))` + `filtfilt`) to `F` and `M` **before** computing COP and free torque `Ty`. Guard low-force edges (`Fy < 50 N`) via linear interpolation of COP.
2. **Coordinate System Alignment**:
   - Vicon `(X_fwd, Y_left, Z_up)` -> OpenSim `(X_fwd, Y_up, Z_right)` via proper right-handed rotation (`det = +1`): `X_os = X_v, Y_os = Z_v, Z_os = -Y_v`.
   - Translate origin so Force Plate #8 top surface center is `(0, 0, 0) m` (`Y_os = 0` is belt surface).
   - When splitting L/R stance bouts, compare foot midpoint vertical coordinate **`Y_os` (index `1`)**, never index `2`.
3. **Model & Scaling (`RajagopalLaiUhlrich2023.osim`)**:
   - Unlock `subtalar_angle_l/r`; keep `mtp_angle_l/r` and `wrist_*` locked.
   - Use adaptive static time range based on `static_trc` duration (`>=3.0s -> 0.5..3.0`, `>=0.8s -> 0.2..t_end-0.05`, `<0.8s -> t0..t_end` for short captures like `0.28s`).
   - Estimate static foot external progression (`ankle_l/r` tibial torsion), shoulder width (`torso Z`), and symmetric leg scale (`0.95/1.05` femur/tibia ratio) from `*_Static.c3d` + `Body_Measurement.xlsx` (verify `1.2 <= H <= 2.2 m`, `30 <= M <= 150 kg`).
4. **Bony-Landmark-First IK & 2-Pass Tightened RRA**:
   - IK uses the **24 core bony landmarks** (`LASI/RASI/LPSI/RPSI`, `C7/CLAV/STRN/T10/LSHO/RSHO`, `LELB/RELB/LWRA/LWRB/RWRA/RWRB`, `LKNE/RKNE/LANK/RANK/LHEE/RHEE/LTOE/RTOE`), ignoring soft-tissue tracking wands (`LTHI/RTHI/LTIB/RTIB/LUPA/RUPA/LFRM/RFRM/RBAK`) and head/finger markers. Auto-skip any bony marker missing `> 5%` of frames.
   - Run **2-Pass RRA** (`11.7–17.3 s`, `12 Hz`): Pass 1 adjusts `torso` COM and writes `mass_center` back into `Sxx_Scaled.osim` -> `<trial>_RRA_Model.osim` (**preserving all 80 muscles!**); Pass 2 tracks with tightened PD gains (`knee kp=4000`, `hip/ankle/subtalar kp=3600`) and resamples `Kinematics_q.sto` onto uniform `200 Hz`.
5. **No Double Filtering in ID / SO / JointReaction & 10-Group Muscle Classification**:
   - Set `<lowpass_cutoff_frequency_for_coordinates>-1</lowpass_cutoff_frequency_for_coordinates>` in ID, SO, and `JointReaction` because `<trial>_RRA_Kinematics.mot` already contains RRA's dynamic impact compensation.
   - Use `use_muscle_physiology = false` in SO for fast running to prevent rigid-tendon force-velocity collapse of `soleus` at high plantarflexion velocities (`> 500 deg/s`), with `res_* optimal_force = 2.0 Nm`.
   - Export dual muscle CSVs covering 100% of unilateral 40 / bilateral 80 muscles with zero overlap, ranked 1→10 by running biomechanical importance (`TricepsSurae`, `Quadriceps`, `Hamstrings`, `HipAbductors_GluteMedMin`, `GluteusMaximus`, `HipFlexors_Iliopsoas`, `HipAdductors`, `AnkleDorsiflexors`, `AnkleInvertors_DeepPF`, `AnkleEvertors_Peroneals`; see `docs/Running_Muscle_Group_Classification_Guide.csv`):
     - `<trial>_MuscleGroupForces_N.csv`: scalar sum ($\sum F_i$, N) per functional group (Hamner et al., 2010; Dorn et al., 2012; Hamner & Delp, 2013).
     - `<trial>_MuscleForces_Classified_N.csv`: all 80 individual muscles sorted by side and group rank with `G{rank:02d}_{group}_{side}__{muscle}` headers.
     - `Summary/<Sub>_Muscle_Force_Classified_Summary_<N>Speeds.csv` & `<Sub>_MuscleGroup_Force_Summary_<N>Speeds.csv` (dynamic speed count `N`).
   - Run `JointReaction` on `walker_knee_r walker_knee_l ankle_r ankle_l` (`apply_on_bodies = child`, `express_in_frame = child`, `<forces_file><trial>_SO_force.sto</forces_file>`).
6. **Windows Execution & ASCII Naming Rules**:
   - Always use relative paths inside OpenSim XMLs (`cwd = trial_dir`) so spaces in Windows user paths never break `opensim-cmd`.
   - Use retry helpers (`_retry_io`) for transient `WinError 32` locks; ensure **all output directory and file names contain strictly ASCII characters (no Chinese characters in paths)**.

## 3. CLI Execution Commands
```powershell
# Single trial smoke test
python pipeline/run_subject.py --subject S26 --trial S26_15-1kph

# Full subject (all speeds in parallel + Summary CSVs & 5 PNG figures)
python pipeline/run_subject.py --subject S26 --workers 5

# Batch subjects (all or subset)
python pipeline/run_batch_all.py --subjects S02 S03 S26
```

## 4. Verification & Known Dataset Exceptions
- **Quality Thresholds**:
  - Static IK: `RMS < 10 mm`, `MAX < 20 mm`; Dynamic IK: `RMS < 20 mm`, `MAX < 40 mm` (or p95 `< 40 mm`).
  - RRA (`Evaluating your Results` + Hicks 2015): `F_max < 5% peak GRF`, `M_max < 75 Nm` (`< 50 Good`, `50–75 Okay`), `M_rms < 30–50 Nm`, `Trans RMS < 2 cm`, `Rot RMS < 2–5°`.
  - SO: `0` failed frames, `0` NaNs, lower-limb reserve RMS `< 5%`.
  - JointReaction: knee & ankle resultant compressive forces peaking during stance (`~8–15 BW`), smooth gait-cycle profile.
- **Known Dataset Exceptions**:
  - `S01`: verify FP#8 C3D channels against any external `.txt` force-plate files (`GRFz -> Fz`, `GRFy -> Fx`, `GRFx -> -Fy`).
  - `S02` (4 speeds only) & `S15` (5th speed): severe marker dropouts noted in experiment logs — check `skipped_markers` and IK errors.
  - `Sub13`: verify `Weight` in `Body_Measurement.xlsx` is realistic (`>= 30 kg`, validated by `load_subject_anthropometrics`).
