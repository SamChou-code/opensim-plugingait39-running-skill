"""
OpenSim 4.6 Running Simulation Pipeline:
IK (24 bony landmarks) -> 2-Pass Tightened RRA -> ID -> Static Optimization -> Knee/Ankle JointReaction.
"""

import os
import shutil
import time
import subprocess
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd

from config import (
    OPENSIM_CMD,
    IK_TIME_RANGE,
    RRA_TIME_RANGE,
    CORE_TIME_RANGE,
    BONY_IK_WEIGHTS,
    LEG_12_COORDS,
    MUSCLE_GROUPS_BASE,
    MUSCLE_GROUP_RANK,
    MUSCLE_GROUPS,
)
from src.model_scaler import read_sto


def _retry_io(fn, *args, retries=8, delay=0.5, **kwargs):
    """Retry file operations on transient Windows WinError 32 file locks."""
    for i in range(retries):
        try:
            return fn(*args, **kwargs)
        except PermissionError:
            if i == retries - 1:
                raise
            time.sleep(delay)


def export_muscle_group_tables(df_f, tdir, trial_id):
    """
    Export both:
      1) <trial>_MuscleGroupForces_N.csv: summed scalar force (N) per importance-ranked group (20 cols).
      2) <trial>_MuscleForces_Classified_N.csv: all 80 individual muscles sorted and tagged by group rank.
    """
    grp_df = pd.DataFrame({'time': df_f['time']})
    for gname, cols in MUSCLE_GROUPS.items():
        valid_cols = [c for c in cols if c in df_f.columns]
        grp_df[gname] = df_f[valid_cols].sum(axis=1)
    grp_df.to_csv(os.path.join(tdir, f"{trial_id}_MuscleGroupForces_N.csv"), index=False)

    cls_data = {'time': df_f['time']}
    for side in ('r', 'l'):
        for gname, stems in MUSCLE_GROUPS_BASE.items():
            rank = MUSCLE_GROUP_RANK[gname]
            for s in stems:
                col = f"{s}_{side}"
                if col in df_f.columns:
                    cls_data[f"G{rank:02d}_{gname}_{side}__{col}"] = df_f[col].values
    cls_df = pd.DataFrame(cls_data)
    cls_df.to_csv(os.path.join(tdir, f"{trial_id}_MuscleForces_Classified_N.csv"), index=False)
    return grp_df, cls_df


def write_mot_from_df(path, df, title="Coordinates"):
    """Write a uniform-grid OpenSim .mot coordinate file (inDegrees=yes)."""
    cols = list(df.columns)
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(f"{title}\nversion=1\nnRows={len(df)}\nnColumns={len(cols)}\ninDegrees=yes\nendheader\n")
        f.write("\t".join(cols) + "\n")
        lines = ["\t".join(f"{v:.8f}" for v in row) for row in df.values]
        f.write("\n".join(lines) + "\n")


def write_external_loads_xml(path, trial_id, grf_mot_fn):
    """Write OpenSim ExternalLoads XML pointing to the local GRF .mot file."""
    with open(path, 'w', encoding='utf-8') as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40500">
  <ExternalLoads name="{trial_id}_ExternalLoads">
    <objects>
      <ExternalForce name="right_grf">
        <applied_to_body>calcn_r</applied_to_body>
        <force_expressed_in_body>ground</force_expressed_in_body>
        <point_expressed_in_body>ground</point_expressed_in_body>
        <force_identifier>ground_force_r_v</force_identifier>
        <point_identifier>ground_force_r_p</point_identifier>
        <torque_identifier>ground_torque_r_</torque_identifier>
      </ExternalForce>
      <ExternalForce name="left_grf">
        <applied_to_body>calcn_l</applied_to_body>
        <force_expressed_in_body>ground</force_expressed_in_body>
        <point_expressed_in_body>ground</point_expressed_in_body>
        <force_identifier>ground_force_l_v</force_identifier>
        <point_identifier>ground_force_l_p</point_identifier>
        <torque_identifier>ground_torque_l_</torque_identifier>
      </ExternalForce>
    </objects>
    <datafile>{grf_mot_fn}</datafile>
  </ExternalLoads>
</OpenSimDocument>""")


def write_rra_files(tdir, trial_id, mass_kg=65.0):
    """Write RRA actuator set and tightened PD tracking tasks XMLs (mass-adaptive pelvis weights)."""
    rra_act_fn = f"{trial_id}_RRA_Actuators.xml"
    rra_tasks_fn = f"{trial_id}_RRA_Tasks.xml"

    is_heavy = float(mass_kg) > 80.0

    act_lines = []
    def add_a(name, coord, opt):
        act_lines.append(
            f'      <CoordinateActuator name="{name}"><coordinate>{coord}</coordinate>'
            f'<optimal_force>{opt}</optimal_force><min_control>-10000</min_control>'
            f'<max_control>10000</max_control></CoordinateActuator>'
        )

    add_a('FX', 'pelvis_tx', 2.0)
    add_a('FY', 'pelvis_ty', 2.0)
    add_a('FZ', 'pelvis_tz', 2.0)
    add_a('MX', 'pelvis_list', 1.0)
    add_a('MY', 'pelvis_rotation', 1.0)
    add_a('MZ', 'pelvis_tilt', 1.0)
    for c in LEG_12_COORDS + [
        'lumbar_extension', 'lumbar_bending', 'lumbar_rotation',
        'arm_flex_r', 'arm_add_r', 'arm_rot_r', 'elbow_flex_r', 'pro_sup_r',
        'arm_flex_l', 'arm_add_l', 'arm_rot_l', 'elbow_flex_l', 'pro_sup_l',
    ]:
        add_a(f'act_{c}', c, 500.0)

    with open(os.path.join(tdir, rra_act_fn), 'w', encoding='utf-8') as f:
        f.write('<?xml version="1.0" encoding="UTF-8" ?><OpenSimDocument Version="40500">'
                '<ForceSet name="RRA_Actuators"><objects>\n' + "\n".join(act_lines) +
                '\n</objects></ForceSet></OpenSimDocument>')

    # Tightened PD gains so high-speed running knee swing stays < 5 deg MAX error;
    # moderate pelvis tracking boost for heavy subjects (>80 kg) prevents drift without inflating MX/MZ.
    pelvis_specs = (
        [('pelvis_tx', 20, 625), ('pelvis_ty', 40, 625), ('pelvis_tz', 20, 625),
         ('pelvis_tilt', 15, 625), ('pelvis_list', 15, 625), ('pelvis_rotation', 15, 625)]
        if is_heavy else
        [('pelvis_tx', 15, 625), ('pelvis_ty', 30, 625), ('pelvis_tz', 15, 625),
         ('pelvis_tilt', 5, 625), ('pelvis_list', 5, 625), ('pelvis_rotation', 5, 625)]
    )
    task_specs = pelvis_specs + [
        ('hip_flexion_r', 2500, 3600), ('hip_adduction_r', 2500, 3600), ('hip_rotation_r', 2500, 3600),
        ('knee_angle_r', 4000, 4000), ('ankle_angle_r', 2500, 3600), ('subtalar_angle_r', 2500, 3600),
        ('hip_flexion_l', 2500, 3600), ('hip_adduction_l', 2500, 3600), ('hip_rotation_l', 2500, 3600),
        ('knee_angle_l', 4000, 4000), ('ankle_angle_l', 2500, 3600), ('subtalar_angle_l', 2500, 3600),
        ('lumbar_extension', 100, 1600), ('lumbar_bending', 100, 1600), ('lumbar_rotation', 100, 1600),
        ('arm_flex_r', 40, 1200), ('arm_add_r', 40, 1200), ('arm_rot_r', 40, 1200), ('elbow_flex_r', 40, 1200), ('pro_sup_r', 40, 1200),
        ('arm_flex_l', 40, 1200), ('arm_add_l', 40, 1200), ('arm_rot_l', 40, 1200), ('elbow_flex_l', 40, 1200), ('pro_sup_l', 40, 1200),
    ]
    task_lines = []
    for c, w, kp in task_specs:
        kv = int(round(2.0 * np.sqrt(kp)))
        task_lines.append(
            f'      <CMC_Joint name="{c}"><on>true</on><weight>{w}</weight>'
            f'<active>true false false</active><kp>{kp}</kp><kv>{kv}</kv>'
            f'<ka>0</ka><coordinate>{c}</coordinate><limit>0</limit></CMC_Joint>'
        )
    with open(os.path.join(tdir, rra_tasks_fn), 'w', encoding='utf-8') as f:
        f.write('<?xml version="1.0" encoding="UTF-8" ?><OpenSimDocument Version="40500">'
                '<CMC_TaskSet name="RRA_Tasks"><objects>\n' + "\n".join(task_lines) +
                '\n</objects></CMC_TaskSet></OpenSimDocument>')

    return rra_act_fn, rra_tasks_fn


def run_trial_pipeline(trial_id, tdir, scaled_osim_path, mass_kg, missing_bony_pct=None):
    """Execute IK -> 2-Pass RRA -> ID -> SO -> JointReaction for a single dynamic running trial."""
    t_start = time.time()
    rel_scaled_osim = os.path.relpath(scaled_osim_path, tdir).replace('\\', '/')
    bw_N = mass_kg * 9.80665

    # Parse exact 80 muscle names from scaled model
    m_root = ET.parse(scaled_osim_path).getroot()
    m80 = [el.attrib['name'] for el in m_root.findall('.//ForceSet/objects/*') if 'Muscle' in el.tag]

    # 1. ExternalLoads XML
    ext_fn = f"{trial_id}_ExternalLoads.xml"
    write_external_loads_xml(os.path.join(tdir, ext_fn), trial_id, f"{trial_id}_GRF.mot")

    # 2. Inverse Kinematics (24 Core Bony Landmarks; skip any marker missing >5% frames)
    skipped_markers = []
    active_weights = {}
    for m, w in BONY_IK_WEIGHTS.items():
        if missing_bony_pct and missing_bony_pct.get(m, 0.0) > 5.0:
            skipped_markers.append(f"{m}({missing_bony_pct[m]:.1f}%)")
        else:
            active_weights[m] = w

    ik_setup_fn = f"{trial_id}_IK_Setup.xml"
    ik_mot_fn = f"{trial_id}_IK.mot"
    tasks_xml = "\n".join(
        f'          <IKMarkerTask name="{m}"><apply>true</apply><weight>{w}</weight></IKMarkerTask>'
        for m, w in active_weights.items()
    )
    with open(os.path.join(tdir, ik_setup_fn), 'w', encoding='utf-8') as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40500">
  <InverseKinematicsTool name="{trial_id}">
    <model_file>{rel_scaled_osim}</model_file>
    <IKTaskSet><objects>
{tasks_xml}
    </objects></IKTaskSet>
    <marker_file>{trial_id}.trc</marker_file>
    <time_range>{IK_TIME_RANGE[0]} {IK_TIME_RANGE[1]}</time_range>
    <output_motion_file>{ik_mot_fn}</output_motion_file>
    <report_errors>true</report_errors>
    <report_marker_locations>false</report_marker_locations>
  </InverseKinematicsTool>
</OpenSimDocument>""")

    r_ik = subprocess.run([OPENSIM_CMD, "run-tool", ik_setup_fn], capture_output=True, text=True, cwd=tdir, timeout=600)
    if r_ik.returncode != 0:
        raise RuntimeError(f"IK failed for {trial_id}: {r_ik.stderr}")
    ik_err_src = os.path.join(tdir, f"{trial_id}_ik_marker_errors.sto")
    if not os.path.exists(ik_err_src):
        ik_err_src = os.path.join(tdir, "_ik_marker_errors.sto")
    ik_err_dst = os.path.join(tdir, f"{trial_id}_IK_marker_errors.sto")
    if os.path.exists(ik_err_src) and ik_err_src != ik_err_dst:
        shutil.move(ik_err_src, ik_err_dst)

    # 3. 2-Pass Tightened RRA
    rra_act_fn, rra_tasks_fn = write_rra_files(tdir, trial_id, mass_kg)
    rra_work1 = os.path.join(tdir, "rra_pass1")
    rra_work2 = os.path.join(tdir, "rra_pass2")
    for rw in (rra_work1, rra_work2):
        if os.path.exists(rw):
            shutil.rmtree(rw)
        os.makedirs(rw, exist_ok=True)

    # Pass 1: COM adjustment enabled
    rra1_setup = f"{trial_id}_RRA_Pass1_Setup.xml"
    with open(os.path.join(tdir, rra1_setup), 'w', encoding='utf-8') as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40500">
  <RRATool name="{trial_id}_RRA1">
    <model_file>{rel_scaled_osim}</model_file>
    <replace_force_set>true</replace_force_set>
    <force_set_files>{rra_act_fn}</force_set_files>
    <results_directory>rra_pass1</results_directory>
    <output_precision>8</output_precision>
    <initial_time>{RRA_TIME_RANGE[0]}</initial_time>
    <final_time>{RRA_TIME_RANGE[1]}</final_time>
    <solve_for_equilibrium_for_auxiliary_states>false</solve_for_equilibrium_for_auxiliary_states>
    <maximum_number_of_integrator_steps>100000</maximum_number_of_integrator_steps>
    <maximum_integrator_step_size>1</maximum_integrator_step_size>
    <minimum_integrator_step_size>1e-08</minimum_integrator_step_size>
    <integrator_error_tolerance>1e-05</integrator_error_tolerance>
    <external_loads_file>{ext_fn}</external_loads_file>
    <desired_kinematics_file>{ik_mot_fn}</desired_kinematics_file>
    <task_set_file>{rra_tasks_fn}</task_set_file>
    <lowpass_cutoff_frequency>12.0</lowpass_cutoff_frequency>
    <optimizer_algorithm>ipopt</optimizer_algorithm>
    <numerical_derivative_step_size>0.0001</numerical_derivative_step_size>
    <optimization_convergence_tolerance>1e-05</optimization_convergence_tolerance>
    <adjust_com_to_reduce_residuals>true</adjust_com_to_reduce_residuals>
    <adjusted_com_body>torso</adjusted_com_body>
    <output_model_file>rra_pass1/{trial_id}_RRA1_raw.osim</output_model_file>
  </RRATool>
</OpenSimDocument>""")
    r1 = subprocess.run([OPENSIM_CMD, "run-tool", rra1_setup], capture_output=True, text=True, cwd=tdir, timeout=600)
    if r1.returncode != 0:
        raise RuntimeError(f"RRA Pass 1 failed for {trial_id}: {r1.stderr}")

    # Copy Pass 1 torso COM (and recommended body mass adjustments if needed, keeping 80 muscles intact!)
    rra1_root = ET.parse(os.path.join(rra_work1, f"{trial_id}_RRA1_raw.osim")).getroot()
    torso_com_txt = None
    for b in rra1_root.findall('.//BodySet/objects/Body'):
        if b.attrib.get('name') == 'torso':
            torso_com_txt = b.find('mass_center').text
            break
    model_tree = ET.parse(scaled_osim_path)
    model_root = model_tree.getroot()
    for b in model_root.findall('.//BodySet/objects/Body'):
        if b.attrib.get('name') == 'torso' and torso_com_txt is not None:
            b.find('mass_center').text = torso_com_txt
            break
    rra_model_fn = f"{trial_id}_RRA_Model.osim"
    model_tree.write(os.path.join(tdir, rra_model_fn), encoding='utf-8', xml_declaration=True)

    # Pass 2: Run RRA on updated RRA_Model.osim (COM fixed, refined tracking & residuals)
    rra2_setup = f"{trial_id}_RRA_Setup.xml"
    with open(os.path.join(tdir, rra2_setup), 'w', encoding='utf-8') as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40500">
  <RRATool name="{trial_id}_RRA">
    <model_file>{rra_model_fn}</model_file>
    <replace_force_set>true</replace_force_set>
    <force_set_files>{rra_act_fn}</force_set_files>
    <results_directory>rra_pass2</results_directory>
    <output_precision>8</output_precision>
    <initial_time>{RRA_TIME_RANGE[0]}</initial_time>
    <final_time>{RRA_TIME_RANGE[1]}</final_time>
    <solve_for_equilibrium_for_auxiliary_states>false</solve_for_equilibrium_for_auxiliary_states>
    <maximum_number_of_integrator_steps>100000</maximum_number_of_integrator_steps>
    <maximum_integrator_step_size>1</maximum_integrator_step_size>
    <minimum_integrator_step_size>1e-08</minimum_integrator_step_size>
    <integrator_error_tolerance>1e-05</integrator_error_tolerance>
    <external_loads_file>{ext_fn}</external_loads_file>
    <desired_kinematics_file>{ik_mot_fn}</desired_kinematics_file>
    <task_set_file>{rra_tasks_fn}</task_set_file>
    <lowpass_cutoff_frequency>12.0</lowpass_cutoff_frequency>
    <optimizer_algorithm>ipopt</optimizer_algorithm>
    <numerical_derivative_step_size>0.0001</numerical_derivative_step_size>
    <optimization_convergence_tolerance>1e-05</optimization_convergence_tolerance>
    <adjust_com_to_reduce_residuals>false</adjust_com_to_reduce_residuals>
    <adjusted_com_body>torso</adjusted_com_body>
    <output_model_file>rra_pass2/{trial_id}_RRA2_raw.osim</output_model_file>
  </RRATool>
</OpenSimDocument>""")
    r2 = subprocess.run([OPENSIM_CMD, "run-tool", rra2_setup], capture_output=True, text=True, cwd=tdir, timeout=600)
    if r2.returncode != 0:
        raise RuntimeError(f"RRA Pass 2 failed for {trial_id}: {r2.stderr}")

    # Resample Pass 2 Kinematics_q.sto onto uniform 200 Hz grid
    rq = read_sto(os.path.join(rra_work2, f"{trial_id}_RRA_Kinematics_q.sto"))
    t_unif = np.round(np.arange(RRA_TIME_RANGE[0], RRA_TIME_RANGE[1] + 1e-9, 0.005), 6)
    resamp = {'time': t_unif}
    for col in rq.columns:
        if col != 'time':
            resamp[col] = np.interp(t_unif, rq['time'].values, rq[col].values)
    rra_kin_fn = f"{trial_id}_RRA_Kinematics.mot"
    write_mot_from_df(os.path.join(tdir, rra_kin_fn), pd.DataFrame(resamp), title=f"{trial_id}_RRA_Kinematics")

    _retry_io(shutil.copy2, os.path.join(rra_work2, f"{trial_id}_RRA_Actuation_force.sto"), os.path.join(tdir, f"{trial_id}_RRA_Residuals.sto"))
    _retry_io(shutil.copy2, os.path.join(rra_work2, f"{trial_id}_RRA_avgResiduals.txt"), os.path.join(tdir, f"{trial_id}_RRA_avgResiduals.txt"))
    _retry_io(shutil.rmtree, rra_work1, ignore_errors=True)
    _retry_io(shutil.rmtree, rra_work2, ignore_errors=True)

    # 4. Inverse Dynamics (12.0-17.0s, lowpass=-1 so RRA impact compensation is preserved!)
    id_setup_fn = f"{trial_id}_ID_Setup.xml"
    id_sto_fn = f"{trial_id}_ID.sto"
    with open(os.path.join(tdir, id_setup_fn), 'w', encoding='utf-8') as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40500">
  <InverseDynamicsTool name="{trial_id}_ID">
    <results_directory>.</results_directory>
    <model_file>{rra_model_fn}</model_file>
    <time_range>{CORE_TIME_RANGE[0]} {CORE_TIME_RANGE[1]}</time_range>
    <forces_to_exclude>Muscles</forces_to_exclude>
    <external_loads_file>{ext_fn}</external_loads_file>
    <coordinates_file>{rra_kin_fn}</coordinates_file>
    <lowpass_cutoff_frequency_for_coordinates>-1</lowpass_cutoff_frequency_for_coordinates>
    <output_gen_force_file>{id_sto_fn}</output_gen_force_file>
  </InverseDynamicsTool>
</OpenSimDocument>""")
    r_id = subprocess.run([OPENSIM_CMD, "run-tool", id_setup_fn], capture_output=True, text=True, cwd=tdir, timeout=600)
    if r_id.returncode != 0:
        raise RuntimeError(f"ID failed for {trial_id}: {r_id.stderr}")

    # Raw IK ID for before/after RRA comparison
    id_raw_setup = f"{trial_id}_ID_IK_raw_Setup.xml"
    id_raw_sto = f"{trial_id}_ID_IK_raw.sto"
    with open(os.path.join(tdir, id_raw_setup), 'w', encoding='utf-8') as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40500">
  <InverseDynamicsTool name="{trial_id}_ID_IK_raw">
    <results_directory>.</results_directory>
    <model_file>{rel_scaled_osim}</model_file>
    <time_range>{CORE_TIME_RANGE[0]} {CORE_TIME_RANGE[1]}</time_range>
    <forces_to_exclude>Muscles</forces_to_exclude>
    <external_loads_file>{ext_fn}</external_loads_file>
    <coordinates_file>{ik_mot_fn}</coordinates_file>
    <lowpass_cutoff_frequency_for_coordinates>12.0</lowpass_cutoff_frequency_for_coordinates>
    <output_gen_force_file>{id_raw_sto}</output_gen_force_file>
  </InverseDynamicsTool>
</OpenSimDocument>""")
    r_id_raw = subprocess.run([OPENSIM_CMD, "run-tool", id_raw_setup], capture_output=True, text=True, cwd=tdir, timeout=600)
    if r_id_raw.returncode != 0:
        raise RuntimeError(f"ID_IK_raw failed for {trial_id}: {r_id_raw.stderr}")

    # 5. Static Optimization (12.0-17.0s, lowpass=-1, use_muscle_physiology=false, res_* opt=2.0)
    so_res_fn = f"{trial_id}_SO_Reserves.xml"
    res_lines = []
    for c in ['pelvis_tx', 'pelvis_ty', 'pelvis_tz']:
        res_lines.append(f'      <CoordinateActuator name="FX_{c}"><coordinate>{c}</coordinate><optimal_force>10</optimal_force><min_control>-10000</min_control><max_control>10000</max_control></CoordinateActuator>')
    for c in ['pelvis_tilt', 'pelvis_list', 'pelvis_rotation']:
        res_lines.append(f'      <CoordinateActuator name="MX_{c}"><coordinate>{c}</coordinate><optimal_force>10</optimal_force><min_control>-10000</min_control><max_control>10000</max_control></CoordinateActuator>')
    for c in ['lumbar_extension', 'lumbar_bending', 'lumbar_rotation',
              'arm_flex_r', 'arm_add_r', 'arm_rot_r', 'elbow_flex_r', 'pro_sup_r',
              'arm_flex_l', 'arm_add_l', 'arm_rot_l', 'elbow_flex_l', 'pro_sup_l']:
        res_lines.append(f'      <CoordinateActuator name="act_{c}"><coordinate>{c}</coordinate><optimal_force>100</optimal_force><min_control>-10000</min_control><max_control>10000</max_control></CoordinateActuator>')
    for c in LEG_12_COORDS:
        res_lines.append(f'      <CoordinateActuator name="res_{c}"><coordinate>{c}</coordinate><optimal_force>2</optimal_force><min_control>-10000</min_control><max_control>10000</max_control></CoordinateActuator>')
    with open(os.path.join(tdir, so_res_fn), 'w', encoding='utf-8') as f:
        f.write('<?xml version="1.0" encoding="UTF-8" ?><OpenSimDocument Version="40500">'
                '<ForceSet name="SO_Reserves"><objects>\n' + "\n".join(res_lines) +
                '\n</objects></ForceSet></OpenSimDocument>')

    so_setup_fn = f"{trial_id}_SO_Setup.xml"
    with open(os.path.join(tdir, so_setup_fn), 'w', encoding='utf-8') as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40500">
  <AnalyzeTool name="{trial_id}_SO">
    <model_file>{rra_model_fn}</model_file>
    <replace_force_set>false</replace_force_set>
    <force_set_files>{so_res_fn}</force_set_files>
    <results_directory>.</results_directory>
    <output_precision>8</output_precision>
    <initial_time>{CORE_TIME_RANGE[0]}</initial_time>
    <final_time>{CORE_TIME_RANGE[1]}</final_time>
    <solve_for_equilibrium_for_auxiliary_states>false</solve_for_equilibrium_for_auxiliary_states>
    <maximum_number_of_integrator_steps>20000</maximum_number_of_integrator_steps>
    <maximum_integrator_step_size>1</maximum_integrator_step_size>
    <minimum_integrator_step_size>1e-08</minimum_integrator_step_size>
    <integrator_error_tolerance>1e-05</integrator_error_tolerance>
    <AnalysisSet name="Analyses">
      <objects>
        <StaticOptimization name="StaticOptimization">
          <on>true</on>
          <start_time>{CORE_TIME_RANGE[0]}</start_time>
          <end_time>{CORE_TIME_RANGE[1]}</end_time>
          <step_interval>1</step_interval>
          <in_degrees>true</in_degrees>
          <use_model_force_set>true</use_model_force_set>
          <activation_exponent>2</activation_exponent>
          <use_muscle_physiology>false</use_muscle_physiology>
          <optimizer_convergence_criterion>0.0001</optimizer_convergence_criterion>
          <optimizer_max_iterations>500</optimizer_max_iterations>
        </StaticOptimization>
      </objects>
    </AnalysisSet>
    <external_loads_file>{ext_fn}</external_loads_file>
    <coordinates_file>{rra_kin_fn}</coordinates_file>
    <lowpass_cutoff_frequency_for_coordinates>-1</lowpass_cutoff_frequency_for_coordinates>
  </AnalyzeTool>
</OpenSimDocument>""")

    r_so = subprocess.run([OPENSIM_CMD, "run-tool", so_setup_fn], capture_output=True, text=True, cwd=tdir, timeout=900)
    if r_so.returncode != 0:
        raise RuntimeError(f"SO failed for {trial_id}: {r_so.stderr}")

    for old_suf, new_suf in [
        ("_SO_StaticOptimization_force.sto", "_SO_force.sto"),
        ("_SO_StaticOptimization_activation.sto", "_SO_activation.sto"),
        ("_SO_StaticOptimization_controls.xml", "_SO_controls.xml"),
    ]:
        src = os.path.join(tdir, f"{trial_id}{old_suf}")
        dst = os.path.join(tdir, f"{trial_id}{new_suf}")
        if os.path.exists(src):
            _retry_io(shutil.move, src, dst)

    so_fails = r_so.stdout.count("Optimizer failed") + r_so.stderr.count("Optimizer failed")
    with open(os.path.join(tdir, f"{trial_id}_SO.log"), 'w', encoding='utf-8') as f:
        f.write(r_so.stdout + "\n" + r_so.stderr)

    # Export clean 80-muscle CSVs, Major Muscle Group summed CSV, and classified 80-muscle CSV
    df_f = read_sto(os.path.join(tdir, f"{trial_id}_SO_force.sto"))
    df_a = read_sto(os.path.join(tdir, f"{trial_id}_SO_activation.sto"))
    df_f[['time'] + m80].to_csv(os.path.join(tdir, f"{trial_id}_MuscleForces_N.csv"), index=False)
    df_a[['time'] + m80].to_csv(os.path.join(tdir, f"{trial_id}_MuscleActivations.csv"), index=False)
    export_muscle_group_tables(df_f, tdir, trial_id)

    # 6. Knee & Ankle Joint Contact Forces (JointReaction Analysis)
    jrf_setup_fn = f"{trial_id}_JRF_Setup.xml"
    so_force_fn = f"{trial_id}_SO_force.sto"
    with open(os.path.join(tdir, jrf_setup_fn), 'w', encoding='utf-8') as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40600">
  <AnalyzeTool name="{trial_id}_JRF">
    <model_file>{rra_model_fn}</model_file>
    <replace_force_set>false</replace_force_set>
    <force_set_files>{so_res_fn}</force_set_files>
    <results_directory>.</results_directory>
    <output_precision>8</output_precision>
    <initial_time>{CORE_TIME_RANGE[0]}</initial_time>
    <final_time>{CORE_TIME_RANGE[1]}</final_time>
    <solve_for_equilibrium_for_auxiliary_states>false</solve_for_equilibrium_for_auxiliary_states>
    <maximum_number_of_integrator_steps>20000</maximum_number_of_integrator_steps>
    <maximum_integrator_step_size>1</maximum_integrator_step_size>
    <minimum_integrator_step_size>1e-08</minimum_integrator_step_size>
    <integrator_error_tolerance>1e-05</integrator_error_tolerance>
    <AnalysisSet name="Analyses">
      <objects>
        <JointReaction name="JointReaction">
          <on>true</on>
          <start_time>{CORE_TIME_RANGE[0]}</start_time>
          <end_time>{CORE_TIME_RANGE[1]}</end_time>
          <step_interval>1</step_interval>
          <in_degrees>true</in_degrees>
          <forces_file>{so_force_fn}</forces_file>
          <joint_names>walker_knee_r walker_knee_l ankle_r ankle_l</joint_names>
          <apply_on_bodies>child</apply_on_bodies>
          <express_in_frame>child</express_in_frame>
        </JointReaction>
      </objects>
    </AnalysisSet>
    <external_loads_file>{ext_fn}</external_loads_file>
    <coordinates_file>{rra_kin_fn}</coordinates_file>
    <lowpass_cutoff_frequency_for_coordinates>-1</lowpass_cutoff_frequency_for_coordinates>
  </AnalyzeTool>
</OpenSimDocument>""")

    r_jrf = subprocess.run([OPENSIM_CMD, "run-tool", jrf_setup_fn], capture_output=True, text=True, cwd=tdir, timeout=900)
    if r_jrf.returncode != 0:
        raise RuntimeError(f"JointReaction failed for {trial_id}: {r_jrf.stderr}")

    # Standardize JointReaction output filename
    jrf_src = os.path.join(tdir, f"{trial_id}_JRF_JointReaction_ReactionLoads.sto")
    jrf_dst = os.path.join(tdir, f"{trial_id}_JRF_ReactionLoads.sto")
    if os.path.exists(jrf_src):
        _retry_io(shutil.move, jrf_src, jrf_dst)

    df_jrf = read_sto(jrf_dst)
    # Build clean KneeAnkle_ContactForces.csv with 3D components + resultant in N and BW
    jcf_out = pd.DataFrame({'time': df_jrf['time']})
    jcf_peaks_bw = {}
    for jname, body_name in [('walker_knee_r', 'tibia_r'), ('walker_knee_l', 'tibia_l'),
                             ('ankle_r', 'talus_r'), ('ankle_l', 'talus_l')]:
        prefix = f"{jname}_on_{body_name}_in_{body_name}"
        if f"{prefix}_fx" not in df_jrf.columns:
            # Fallback match if OpenSim names the column slightly differently
            cands = [c[:-3] for c in df_jrf.columns if c.startswith(jname) and c.endswith('_fx')]
            if not cands:
                raise KeyError(f"Missing JointReaction columns for {jname} in {jrf_dst}: {list(df_jrf.columns)}")
            prefix = cands[0]
        fx = df_jrf[f"{prefix}_fx"].values
        fy = df_jrf[f"{prefix}_fy"].values
        fz = df_jrf[f"{prefix}_fz"].values
        fres = np.sqrt(fx**2 + fy**2 + fz**2)
        short = jname.replace('walker_', '')
        jcf_out[f"{short}_fx_N"] = fx
        jcf_out[f"{short}_fy_N"] = fy
        jcf_out[f"{short}_fz_N"] = fz
        jcf_out[f"{short}_resultant_N"] = fres
        jcf_out[f"{short}_axial_BW"] = np.abs(fy) / bw_N
        jcf_out[f"{short}_resultant_BW"] = fres / bw_N
        jcf_peaks_bw[short] = round(float(fres.max() / bw_N), 2)

    jcf_out.to_csv(os.path.join(tdir, f"{trial_id}_KneeAnkle_ContactForces.csv"), index=False)

    return {
        'trial_id': trial_id,
        'elapsed_s': round(time.time() - t_start, 1),
        'skipped_markers': skipped_markers,
        'so_frames': len(df_f),
        'so_fails': so_fails,
        'jcf_peaks_BW': jcf_peaks_bw,
    }
