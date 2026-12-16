"""
Configuration for the OpenSim 4.6 Treadmill Running Musculoskeletal Pipeline.
Designed for Vicon Plug-in Gait 39-marker + Force Plate #8 (Type 2) C3D datasets.

Override paths via environment variables or edit the defaults below before running:
  OPENSIM_CMD         Path to opensim-cmd executable
  OPENSIM_BASE_MODEL  Path to RajagopalLaiUhlrich2023.osim
  OPENSIM_DATA_ROOT   Directory containing subject C3D folders (S01, S02, ...) and Body_Measurement.xlsx
  OPENSIM_RESULTS_ROOT Output directory for simulation results
"""

import os

OPENSIM_CMD = os.environ.get("OPENSIM_CMD", r"C:\OpenSim 4.6\bin\opensim-cmd.exe")
BASE_MODEL = os.environ.get(
    "OPENSIM_BASE_MODEL",
    os.path.join(
        os.path.expanduser("~"),
        "Documents",
        "OpenSim",
        "4.6",
        "Models",
        "Rajagopal",
        "RajagopalLaiUhlrich2023.osim",
    ),
)

DATA_ROOT = os.environ.get("OPENSIM_DATA_ROOT", os.path.abspath(r".\data"))
RESULTS_ROOT = os.environ.get("OPENSIM_RESULTS_ROOT", os.path.abspath(r".\Results"))
BODY_MEASUREMENT_XLSX = os.path.join(DATA_ROOT, "Body_Measurement.xlsx")

# Force plate & signal processing parameters
FORCE_PLATE_INDEX = 7          # 0-based index for Vicon Force Plate #8
# Calibrated lab Force Plate #8 corners (mm) fallback when C3D headers are reset/uncalibrated
CALIBRATED_FP8_CORNERS_MM = [
    [3295.37451172, -1449.94079590, 100.0],
    [3304.53735352, -2499.90063477, 100.0],
    [ 994.62554932, -2520.05932617, 100.0],
    [ 985.46252441, -1470.09924316, 100.0],
]
GRF_CUTOFF_HZ = 12.0           # 4th-order zero-lag Butterworth cutoff before COP
FZ_STANCE_THRESH_N = 20.0      # Vertical GRF threshold for stance phase detection
MIN_STANCE_MS = 60.0           # Minimum valid stance duration (ms)
COP_EDGE_FY_N = 50.0           # Minimum vertical GRF for direct COP division

# Time windows (seconds)
IK_TIME_RANGE = (10.0, 20.0)   # 2001 frames @ 200 Hz (includes filter buffer)
RRA_TIME_RANGE = (11.7, 17.3)  # 0.3 s buffer around core analysis window
CORE_TIME_RANGE = (12.0, 17.0) # 1001 frames @ 200 Hz (~6-8 full bilateral strides)

# All 39 physical Vicon Plug-in Gait markers
PIG_39_MARKERS = [
    'LFHD', 'RFHD', 'LBHD', 'RBHD',
    'C7', 'T10', 'CLAV', 'STRN', 'RBAK',
    'LSHO', 'LUPA', 'LELB', 'LFRM', 'LWRA', 'LWRB', 'LFIN',
    'RSHO', 'RUPA', 'RELB', 'RFRM', 'RWRA', 'RWRB', 'RFIN',
    'LASI', 'RASI', 'LPSI', 'RPSI',
    'LTHI', 'LKNE', 'LTIB', 'LANK', 'LHEE', 'LTOE',
    'RTHI', 'RKNE', 'RTIB', 'RANK', 'RHEE', 'RTOE',
]

# Template local coordinates on RajagopalLaiUhlrich2023.osim (before MarkerPlacer)
PIG_MODEL_MARKER_TEMPLATE = {
    'LFHD': ('torso', [ 0.075, 0.635, -0.065]),
    'RFHD': ('torso', [ 0.075, 0.635,  0.065]),
    'LBHD': ('torso', [-0.075, 0.635, -0.065]),
    'RBHD': ('torso', [-0.075, 0.635,  0.065]),
    'C7':   ('torso', [-0.085, 0.435,  0.000]),
    'T10':  ('torso', [-0.125, 0.210,  0.000]),
    'CLAV': ('torso', [ 0.045, 0.375,  0.000]),
    'STRN': ('torso', [ 0.095, 0.215,  0.000]),
    'RBAK': ('torso', [-0.115, 0.330,  0.065]),
    'LSHO': ('torso', [-0.003, 0.425, -0.155]),
    'RSHO': ('torso', [-0.003, 0.425,  0.155]),
    'LUPA': ('humerus_l', [ 0.000, -0.150, -0.040]),
    'LELB': ('humerus_l', [ 0.015, -0.280, -0.045]),
    'LFRM': ('ulna_l',    [ 0.005, -0.120, -0.040]),
    'LWRA': ('radius_l',  [ 0.005, -0.230, -0.045]),
    'LWRB': ('radius_l',  [-0.022, -0.230,  0.025]),
    'LFIN': ('hand_l',    [ 0.015, -0.065, -0.015]),
    'RUPA': ('humerus_r', [ 0.000, -0.150,  0.040]),
    'RELB': ('humerus_r', [ 0.015, -0.280,  0.045]),
    'RFRM': ('ulna_r',    [ 0.005, -0.120,  0.040]),
    'RWRA': ('radius_r',  [ 0.005, -0.230,  0.045]),
    'RWRB': ('radius_r',  [-0.022, -0.230, -0.025]),
    'RFIN': ('hand_r',    [ 0.015, -0.065,  0.015]),
    'LASI': ('pelvis', [ 0.0095, 0.0181, -0.1285]),
    'RASI': ('pelvis', [ 0.0095, 0.0181,  0.1285]),
    'LPSI': ('pelvis', [-0.1550, 0.0350, -0.0450]),
    'RPSI': ('pelvis', [-0.1550, 0.0350,  0.0450]),
    'LTHI': ('femur_l', [ 0.000, -0.200, -0.065]),
    'LKNE': ('femur_l', [ 0.000, -0.404, -0.050]),
    'LTIB': ('tibia_l', [ 0.000, -0.200, -0.050]),
    'LANK': ('tibia_l', [-0.005, -0.3888, -0.053]),
    'LHEE': ('calcn_l', [-0.025, 0.025,  0.000]),
    'LTOE': ('calcn_l', [ 0.195, 0.030,  0.000]),
    'RTHI': ('femur_r', [ 0.000, -0.200,  0.065]),
    'RKNE': ('femur_r', [ 0.000, -0.404,  0.050]),
    'RTIB': ('tibia_r', [ 0.000, -0.200,  0.050]),
    'RANK': ('tibia_r', [-0.005, -0.3888,  0.053]),
    'RHEE': ('calcn_r', [-0.025, 0.025,  0.000]),
    'RTOE': ('calcn_r', [ 0.195, 0.030,  0.000]),
}

# 24 Core Bony Landmark Markers for IK (excludes soft-tissue wands LTHI/RTHI/LTIB/RTIB/LUPA/RUPA/LFRM/RFRM/RBAK, head, fingers)
BONY_IK_WEIGHTS = {
    'LASI': 10.0, 'RASI': 10.0, 'LPSI': 10.0, 'RPSI': 10.0,
    'C7':   5.0,  'CLAV': 5.0,  'STRN': 4.0,  'T10':  4.0,  'LSHO': 3.0, 'RSHO': 3.0,
    'LELB': 4.0,  'LWRA': 4.0,  'LWRB': 3.0,
    'RELB': 4.0,  'RWRA': 4.0,  'RWRB': 3.0,
    'LKNE': 6.0,  'LANK': 10.0, 'LHEE': 10.0, 'LTOE': 10.0,
    'RKNE': 6.0,  'RANK': 10.0, 'RHEE': 10.0, 'RTOE': 10.0,
}

LEG_12_COORDS = [
    'hip_flexion_r', 'hip_adduction_r', 'hip_rotation_r', 'knee_angle_r', 'ankle_angle_r', 'subtalar_angle_r',
    'hip_flexion_l', 'hip_adduction_l', 'hip_rotation_l', 'knee_angle_l', 'ankle_angle_l', 'subtalar_angle_l',
]

# Major lower-limb functional muscle groups ranked by running biomechanical importance (1->10)
# Covers 100% of unilateral 40 / bilateral 80 muscles in RajagopalLaiUhlrich2023.osim with zero overlap
MUSCLE_GROUPS_BASE = {
    'TricepsSurae': ['soleus', 'gasmed', 'gaslat'],
    'Quadriceps': ['vaslat', 'vasmed', 'vasint', 'recfem'],
    'Hamstrings': ['bflh', 'bfsh', 'semimem', 'semiten'],
    'HipAbductors_GluteMedMin': ['glmed1', 'glmed2', 'glmed3', 'glmin1', 'glmin2', 'glmin3', 'piri'],
    'GluteusMaximus': ['glmax1', 'glmax2', 'glmax3'],
    'HipFlexors_Iliopsoas': ['iliacus', 'psoas', 'sart', 'tfl'],
    'HipAdductors': ['addbrev', 'addlong', 'addmagProx', 'addmagMid', 'addmagDist', 'addmagIsch', 'grac'],
    'AnkleDorsiflexors': ['tibant', 'edl', 'ehl'],
    'AnkleInvertors_DeepPF': ['tibpost', 'fdl', 'fhl'],
    'AnkleEvertors_Peroneals': ['perlong', 'perbrev'],
}

MUSCLE_GROUP_RANK = {gname: i + 1 for i, gname in enumerate(MUSCLE_GROUPS_BASE)}
MUSCLE_GROUPS = {}
MUSCLE_TO_GROUP = {}
for side in ('r', 'l'):
    for gname, stems in MUSCLE_GROUPS_BASE.items():
        cols = [f"{s}_{side}" for s in stems]
        MUSCLE_GROUPS[f"{gname}_{side}"] = cols
        for c in cols:
            MUSCLE_TO_GROUP[c] = (MUSCLE_GROUP_RANK[gname], gname, side)
