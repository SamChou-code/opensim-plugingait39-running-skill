"""
Subject anthropometrics loader, static anatomical parameter estimator,
and OpenSim 4.6 ScaleTool + static IK verification.
"""

import os
import subprocess
import xml.etree.ElementTree as ET
import numpy as np
import openpyxl
import pandas as pd

from config import (
    OPENSIM_CMD,
    BASE_MODEL,
    BODY_MEASUREMENT_XLSX,
    PIG_MODEL_MARKER_TEMPLATE,
    BONY_IK_WEIGHTS,
)


def read_sto(path):
    """Read an OpenSim .sto or .mot table into a pandas DataFrame."""
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        if line.strip().lower() == 'endheader':
            return pd.read_csv(path, sep=r'\s+', skiprows=i + 1)
    raise ValueError(f"No endheader found in {path}")


def read_trc(path):
    """Read an OpenSim .trc file returning (time_s, marker_names, pts_m)."""
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        lines = f.readlines()
    names = [x for x in lines[3].strip().split('\t')[2:] if x]
    data = np.loadtxt(lines[6:])
    return data[:, 1], names, data[:, 2:].reshape(len(data), len(names), 3)


def load_subject_anthropometrics(subject_id, xlsx_path=BODY_MEASUREMENT_XLSX):
    """
    Read Height (m), Weight (kg), Leg Length (m) from Body_Measurement.xlsx.
    Maps S26 -> Sub26 automatically and validates physiological bounds.
    """
    sub_num = int(subject_id.upper().lstrip('S'))
    target_key = f"Sub{sub_num:02d}"
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb.active
    for r in range(2, ws.max_row + 1):
        key = ws.cell(r, 1).value
        if key is not None and str(key).strip().lower() == target_key.lower():
            h = float(ws.cell(r, 2).value)
            w = float(ws.cell(r, 3).value)
            ll_l = float(ws.cell(r, 4).value)
            ll_r = float(ws.cell(r, 5).value)
            ll = float(ws.cell(r, 6).value) if ws.cell(r, 6).value is not None else 0.5 * (ll_l + ll_r)
            if not (1.20 <= h <= 2.20):
                raise ValueError(f"{target_key} implausible height={h} m")
            if not (30.0 <= w <= 150.0):
                raise ValueError(f"{target_key} implausible weight={w} kg")
            return {'subject': subject_id, 'height_m': h, 'mass_kg': w, 'leg_length_m': ll}
    raise KeyError(f"Subject {target_key} not found in {xlsx_path}")


def estimate_static_anatomy(static_trc_path):
    """
    Estimate subject-specific tibial torsion, torso width scale, and symmetric leg scale
    directly from the clean middle window (0.5-3.0 s) of the static TRC file.
    """
    t, names, pts = read_trc(static_trc_path)
    idx = {m: i for i, m in enumerate(names)}
    mask = (t >= 0.5) & (t <= min(3.0, t[-1]))
    if mask.sum() < 10:
        mask = np.ones(len(t), dtype=bool)
    mean_pt = {m: np.nanmean(pts[mask, idx[m], :], axis=0) for m in names}

    # 1. Foot progression / tibial torsion in OpenSim horizontal (X_fwd, Z_right) plane
    v_l = mean_pt['LTOE'] - mean_pt['LHEE']
    v_r = mean_pt['RTOE'] - mean_pt['RHEE']
    tor_l_deg = float(np.clip(-np.degrees(np.arctan2(v_l[2], v_l[0])), 0.0, 25.0))
    tor_r_deg = float(np.clip(np.degrees(np.arctan2(v_r[2], v_r[0])), 0.0, 25.0))

    # 2. Shoulder width ratio -> torso Z scale (template acromial width = 0.340 m; S26 = 0.271 m -> 0.80)
    sho_width = float(np.linalg.norm(mean_pt['LSHO'] - mean_pt['RSHO']))
    torso_z = float(np.clip(sho_width / 0.339, 0.72, 1.15))

    # 3. Torso vertical height ratio -> torso X/Y scale
    pelv_mid = 0.25 * (mean_pt['LASI'] + mean_pt['RASI'] + mean_pt['LPSI'] + mean_pt['RPSI'])
    sho_mid = 0.5 * (mean_pt['LSHO'] + mean_pt['RSHO'])
    torso_h = float(sho_mid[1] - pelv_mid[1])
    torso_xy = float(np.clip(torso_h / 0.490, 0.80, 1.20))

    # 4. Symmetric leg scale from LASI-LANK & RASI-RANK vs Rajagopal generic ASI-ANK (~0.880 m)
    leg_l = float(np.linalg.norm(mean_pt['LASI'] - mean_pt['LANK']))
    leg_r = float(np.linalg.norm(mean_pt['RASI'] - mean_pt['RANK']))
    leg_scale = float(np.clip(0.5 * (leg_l + leg_r) / 0.882, 0.80, 1.25))
    # Preserve physiological femur:tibia proportion (0.95 : 1.05 relative to leg_scale)
    femur_scale = round(0.95 * leg_scale, 4)
    tibia_scale = round(1.05 * leg_scale, 4)

    return {
        'torsion_l_deg': round(tor_l_deg, 2),
        'torsion_r_deg': round(tor_r_deg, 2),
        'torso_xy': round(torso_xy, 4),
        'torso_z': round(torso_z, 4),
        'femur_scale': femur_scale,
        'tibia_scale': tibia_scale,
    }


def scale_subject_model(subject_id, static_trc_path, model_dir, anthropometrics):
    """Build PiG39 generic template, run ScaleTool, and verify static bony-landmark IK."""
    os.makedirs(model_dir, exist_ok=True)
    anat = estimate_static_anatomy(static_trc_path)
    t_st, _, _ = read_trc(static_trc_path)
    if t_st[-1] >= 3.0:
        t0, t1 = 0.5, 3.0
    elif t_st[-1] >= 0.8:
        t0, t1 = 0.2, float(t_st[-1] - 0.05)
    else:
        t0, t1 = float(t_st[0]), float(t_st[-1])

    gen_osim_fn = "RajagopalLaiUhlrich2023_PiG39.osim"
    gen_osim_path = os.path.join(model_dir, gen_osim_fn)

    tree = ET.parse(BASE_MODEL)
    root = tree.getroot()

    # Unlock subtalar inversion/eversion; keep mtp & wrist locked
    for c in root.findall('.//Coordinate'):
        if c.attrib.get('name') in ('subtalar_angle_l', 'subtalar_angle_r'):
            lk = c.find('locked')
            if lk is not None:
                lk.text = 'false'

    # Apply anatomical tibial torsion on ankle tibia_offset frames
    for j in root.findall('.//JointSet/objects/*'):
        if j.attrib.get('name') == 'ankle_l':
            for fr in j.findall('.//PhysicalOffsetFrame'):
                if fr.attrib.get('name') == 'tibia_l_offset':
                    fr.find('orientation').text = f"0 {np.radians(anat['torsion_l_deg']):.6f} 0"
        elif j.attrib.get('name') == 'ankle_r':
            for fr in j.findall('.//PhysicalOffsetFrame'):
                if fr.attrib.get('name') == 'tibia_r_offset':
                    fr.find('orientation').text = f"0 {np.radians(-anat['torsion_r_deg']):.6f} 0"

    # Replace MarkerSet with 39 PiG markers (fixed=false)
    mset = root.find('.//MarkerSet/objects')
    for ch in list(mset):
        mset.remove(ch)
    for mname, (body, loc) in PIG_MODEL_MARKER_TEMPLATE.items():
        m = ET.SubElement(mset, 'Marker', {'name': mname})
        ET.SubElement(m, 'socket_parent_frame').text = f'/bodyset/{body}'
        ET.SubElement(m, 'location').text = f'{loc[0]:.6f} {loc[1]:.6f} {loc[2]:.6f}'
        ET.SubElement(m, 'fixed').text = 'false'
    tree.write(gen_osim_path, encoding='utf-8', xml_declaration=True)

    rel_static_trc = os.path.relpath(static_trc_path, model_dir).replace('\\', '/')
    mass_kg = anthropometrics['mass_kg']
    height_mm = anthropometrics['height_m'] * 1000.0
    f_sc = anat['femur_scale']
    t_sc = anat['tibia_scale']
    txy, tz = anat['torso_xy'], anat['torso_z']

    scale_setup_fn = f"{subject_id}_Scale_Setup.xml"
    scaled_osim_fn = f"{subject_id}_Scaled.osim"
    scale_xml = f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40500">
  <ScaleTool name="{subject_id}">
    <mass>{mass_kg:.4f}</mass>
    <height>{height_mm:.1f}</height>
    <age>-1</age>
    <GenericModelMaker>
      <model_file>{gen_osim_fn}</model_file>
      <marker_set_file>Unassigned</marker_set_file>
    </GenericModelMaker>
    <ModelScaler>
      <apply>true</apply>
      <scaling_order>measurements manualScale</scaling_order>
      <MeasurementSet>
        <objects>
          <Measurement name="pelvis_width">
            <apply>true</apply>
            <MarkerPairSet><objects><MarkerPair><markers>LASI RASI</markers></MarkerPair></objects></MarkerPairSet>
            <BodyScaleSet><objects><BodyScale name="pelvis"><axes>Z</axes></BodyScale></objects></BodyScaleSet>
          </Measurement>
          <Measurement name="pelvis_depth">
            <apply>true</apply>
            <MarkerPairSet><objects>
              <MarkerPair><markers>LASI LPSI</markers></MarkerPair>
              <MarkerPair><markers>RASI RPSI</markers></MarkerPair>
            </objects></MarkerPairSet>
            <BodyScaleSet><objects><BodyScale name="pelvis"><axes>X Y</axes></BodyScale></objects></BodyScaleSet>
          </Measurement>
          <Measurement name="foot_sym">
            <apply>true</apply>
            <MarkerPairSet><objects>
              <MarkerPair><markers>LHEE LTOE</markers></MarkerPair>
              <MarkerPair><markers>RHEE RTOE</markers></MarkerPair>
            </objects></MarkerPairSet>
            <BodyScaleSet><objects>
              <BodyScale name="talus_l"><axes>X Y Z</axes></BodyScale>
              <BodyScale name="calcn_l"><axes>X Y Z</axes></BodyScale>
              <BodyScale name="toes_l"><axes>X Y Z</axes></BodyScale>
              <BodyScale name="talus_r"><axes>X Y Z</axes></BodyScale>
              <BodyScale name="calcn_r"><axes>X Y Z</axes></BodyScale>
              <BodyScale name="toes_r"><axes>X Y Z</axes></BodyScale>
            </objects></BodyScaleSet>
          </Measurement>
          <Measurement name="forearm_sym">
            <apply>true</apply>
            <MarkerPairSet><objects>
              <MarkerPair><markers>LELB LWRA</markers></MarkerPair>
              <MarkerPair><markers>RELB RWRA</markers></MarkerPair>
            </objects></MarkerPairSet>
            <BodyScaleSet><objects>
              <BodyScale name="ulna_l"><axes>X Y Z</axes></BodyScale>
              <BodyScale name="radius_l"><axes>X Y Z</axes></BodyScale>
              <BodyScale name="hand_l"><axes>X Y Z</axes></BodyScale>
              <BodyScale name="ulna_r"><axes>X Y Z</axes></BodyScale>
              <BodyScale name="radius_r"><axes>X Y Z</axes></BodyScale>
              <BodyScale name="hand_r"><axes>X Y Z</axes></BodyScale>
            </objects></BodyScaleSet>
          </Measurement>
        </objects>
      </MeasurementSet>
      <ScaleSet>
        <objects>
          <Scale name="femur_l"><scales>{f_sc} {f_sc} {f_sc}</scales><segment>femur_l</segment><apply>true</apply></Scale>
          <Scale name="femur_r"><scales>{f_sc} {f_sc} {f_sc}</scales><segment>femur_r</segment><apply>true</apply></Scale>
          <Scale name="patella_l"><scales>{f_sc} {f_sc} {f_sc}</scales><segment>patella_l</segment><apply>true</apply></Scale>
          <Scale name="patella_r"><scales>{f_sc} {f_sc} {f_sc}</scales><segment>patella_r</segment><apply>true</apply></Scale>
          <Scale name="tibia_l"><scales>{t_sc} {t_sc} {t_sc}</scales><segment>tibia_l</segment><apply>true</apply></Scale>
          <Scale name="tibia_r"><scales>{t_sc} {t_sc} {t_sc}</scales><segment>tibia_r</segment><apply>true</apply></Scale>
          <Scale name="torso"><scales>{txy} {txy} {tz}</scales><segment>torso</segment><apply>true</apply></Scale>
          <Scale name="humerus_l"><scales>0.98 0.98 0.98</scales><segment>humerus_l</segment><apply>true</apply></Scale>
          <Scale name="humerus_r"><scales>0.98 0.98 0.98</scales><segment>humerus_r</segment><apply>true</apply></Scale>
        </objects>
      </ScaleSet>
      <marker_file>{rel_static_trc}</marker_file>
      <time_range>{t0:.4f} {t1:.4f}</time_range>
      <preserve_mass_distribution>true</preserve_mass_distribution>
      <output_scale_file>{subject_id}_ScaleSet.xml</output_scale_file>
    </ModelScaler>
    <MarkerPlacer>
      <apply>true</apply>
      <IKTaskSet>
        <objects>
          <IKMarkerTask name="LASI"><apply>true</apply><weight>10</weight></IKMarkerTask>
          <IKMarkerTask name="RASI"><apply>true</apply><weight>10</weight></IKMarkerTask>
          <IKMarkerTask name="LPSI"><apply>true</apply><weight>10</weight></IKMarkerTask>
          <IKMarkerTask name="RPSI"><apply>true</apply><weight>10</weight></IKMarkerTask>
          <IKMarkerTask name="C7"><apply>true</apply><weight>5</weight></IKMarkerTask>
          <IKMarkerTask name="CLAV"><apply>true</apply><weight>5</weight></IKMarkerTask>
          <IKMarkerTask name="STRN"><apply>true</apply><weight>3</weight></IKMarkerTask>
          <IKMarkerTask name="T10"><apply>true</apply><weight>3</weight></IKMarkerTask>
          <IKMarkerTask name="RBAK"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="LSHO"><apply>true</apply><weight>5</weight></IKMarkerTask>
          <IKMarkerTask name="RSHO"><apply>true</apply><weight>5</weight></IKMarkerTask>
          <IKMarkerTask name="LUPA"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="LELB"><apply>true</apply><weight>8</weight></IKMarkerTask>
          <IKMarkerTask name="LFRM"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="LWRA"><apply>true</apply><weight>8</weight></IKMarkerTask>
          <IKMarkerTask name="LWRB"><apply>true</apply><weight>5</weight></IKMarkerTask>
          <IKMarkerTask name="LFIN"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="RUPA"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="RELB"><apply>true</apply><weight>8</weight></IKMarkerTask>
          <IKMarkerTask name="RFRM"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="RWRA"><apply>true</apply><weight>8</weight></IKMarkerTask>
          <IKMarkerTask name="RWRB"><apply>true</apply><weight>5</weight></IKMarkerTask>
          <IKMarkerTask name="RFIN"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="LTHI"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="LKNE"><apply>true</apply><weight>6</weight></IKMarkerTask>
          <IKMarkerTask name="LTIB"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="LANK"><apply>true</apply><weight>10</weight></IKMarkerTask>
          <IKMarkerTask name="LHEE"><apply>true</apply><weight>10</weight></IKMarkerTask>
          <IKMarkerTask name="LTOE"><apply>true</apply><weight>10</weight></IKMarkerTask>
          <IKMarkerTask name="RTHI"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="RKNE"><apply>true</apply><weight>6</weight></IKMarkerTask>
          <IKMarkerTask name="RTIB"><apply>true</apply><weight>1</weight></IKMarkerTask>
          <IKMarkerTask name="RANK"><apply>true</apply><weight>10</weight></IKMarkerTask>
          <IKMarkerTask name="RHEE"><apply>true</apply><weight>10</weight></IKMarkerTask>
          <IKMarkerTask name="RTOE"><apply>true</apply><weight>10</weight></IKMarkerTask>
          <IKCoordinateTask name="knee_angle_l"><apply>true</apply><weight>1.0</weight><value_type>manual_value</value_type><value>0.0</value></IKCoordinateTask>
          <IKCoordinateTask name="knee_angle_r"><apply>true</apply><weight>1.0</weight><value_type>manual_value</value_type><value>0.0</value></IKCoordinateTask>
          <IKCoordinateTask name="hip_rotation_l"><apply>true</apply><weight>20.0</weight><value_type>manual_value</value_type><value>0.0</value></IKCoordinateTask>
          <IKCoordinateTask name="hip_rotation_r"><apply>true</apply><weight>20.0</weight><value_type>manual_value</value_type><value>0.0</value></IKCoordinateTask>
          <IKCoordinateTask name="pelvis_list"><apply>true</apply><weight>10.0</weight><value_type>manual_value</value_type><value>0.0</value></IKCoordinateTask>
          <IKCoordinateTask name="pelvis_tilt"><apply>true</apply><weight>2.0</weight><value_type>manual_value</value_type><value>0.0</value></IKCoordinateTask>
        </objects>
      </IKTaskSet>
      <marker_file>{rel_static_trc}</marker_file>
      <coordinate_file>Unassigned</coordinate_file>
      <time_range>{t0:.4f} {t1:.4f}</time_range>
      <output_motion_file>{subject_id}_Static_Pose.mot</output_motion_file>
      <output_model_file>{scaled_osim_fn}</output_model_file>
      <output_marker_file>{subject_id}_Scaled_Markers.xml</output_marker_file>
      <max_marker_movement>-1</max_marker_movement>
    </MarkerPlacer>
  </ScaleTool>
</OpenSimDocument>
"""
    with open(os.path.join(model_dir, scale_setup_fn), 'w', encoding='utf-8') as f:
        f.write(scale_xml)
    r_sc = subprocess.run([OPENSIM_CMD, "run-tool", scale_setup_fn], capture_output=True, text=True, cwd=model_dir, timeout=180)
    if r_sc.returncode != 0:
        raise RuntimeError(f"ScaleTool failed for {subject_id}: {r_sc.stderr}")

    # Static bony-landmark IK verification
    st_ik_fn = f"{subject_id}_Static_IK_Check_Setup.xml"
    tasks_xml = "\n".join(
        f'          <IKMarkerTask name="{m}"><apply>true</apply><weight>{w}</weight></IKMarkerTask>'
        for m, w in BONY_IK_WEIGHTS.items()
    )
    with open(os.path.join(model_dir, st_ik_fn), 'w', encoding='utf-8') as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8" ?>
<OpenSimDocument Version="40500">
  <InverseKinematicsTool name="{subject_id}_Static_IK_Check">
    <model_file>{scaled_osim_fn}</model_file>
    <IKTaskSet><objects>
{tasks_xml}
    </objects></IKTaskSet>
    <marker_file>{rel_static_trc}</marker_file>
    <time_range>{t0:.4f} {t1:.4f}</time_range>
    <output_motion_file>{subject_id}_Static_IK_Check.mot</output_motion_file>
    <report_errors>true</report_errors>
    <report_marker_locations>false</report_marker_locations>
  </InverseKinematicsTool>
</OpenSimDocument>""")
    r_ik = subprocess.run([OPENSIM_CMD, "run-tool", st_ik_fn], capture_output=True, text=True, cwd=model_dir, timeout=180)
    if r_ik.returncode != 0:
        raise RuntimeError(f"Static IK check failed for {subject_id}: {r_ik.stderr}")

    err_sto = os.path.join(model_dir, f"{subject_id}_Static_IK_Check_ik_marker_errors.sto")
    if not os.path.exists(err_sto):
        err_sto = os.path.join(model_dir, "_ik_marker_errors.sto")
    df_e = read_sto(err_sto)

    scaled_osim_path = os.path.join(model_dir, scaled_osim_fn)
    stree = ET.parse(scaled_osim_path)
    sroot = stree.getroot()
    f_iso_scale = 1.0
    if float(mass_kg) > 85.0:
        # Handsfield et al. (2014) / Rajagopal (2016) mass-proportional physiological strength scaling
        f_iso_scale = float(mass_kg) / 75.337
        for el in sroot.findall('.//ForceSet/objects/*'):
            if 'Muscle' in el.tag:
                fnode = el.find('max_isometric_force')
                if fnode is not None and fnode.text is not None:
                    fnode.text = f"{float(fnode.text) * f_iso_scale:.6f}"
        stree.write(scaled_osim_path, encoding='utf-8', xml_declaration=True)
        print(f"[{subject_id}] Heavy-subject muscle max_isometric_force scaled by {f_iso_scale:.3f}x (M={mass_kg} kg).", flush=True)

    total_mass = sum(float(b.find('mass').text) for b in sroot.findall('.//BodySet/objects/Body'))
    n_musc = len([el for el in sroot.findall('.//ForceSet/objects/*') if 'Muscle' in el.tag])

    return {
        'scaled_osim_path': scaled_osim_path,
        'total_mass_kg': round(total_mass, 4),
        'n_muscles': n_musc,
        'f_iso_scale': round(f_iso_scale, 4),
        'static_rms_mm': round(float(df_e['marker_error_RMS'].mean() * 1000.0), 2),
        'static_max_mm': round(float(df_e['marker_error_max'].max() * 1000.0), 2),
        'anatomy': anat,
    }
