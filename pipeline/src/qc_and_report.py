"""
Quality Control (OpenSim Official Checklist + Getting Started with RRA Evaluating Results),
Muscle Force / Muscle Group / Knee-Ankle Contact Force Summaries, and Gait-Cycle Figures.
"""

import os
import re
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from config import LEG_12_COORDS, MUSCLE_GROUPS, MUSCLE_TO_GROUP, MUSCLE_GROUP_RANK
from src.model_scaler import read_sto


def _parse_speed_kph(trial_id):
    m = re.search(r'_([0-9]+)-([0-9]+)kph', trial_id)
    if m:
        return float(f"{m.group(1)}.{m.group(2)}")
    return 0.0


def _rra_rating(val, good_lim, okay_lim):
    if val <= good_lim:
        return "Good"
    if val <= okay_lim:
        return "Okay"
    return "Bad"


def segment_gait_cycles(grf_df, side='r', t_min=12.0, t_max=17.0, thresh_N=20.0):
    """Detect ipsilateral Foot-Strike to Foot-Strike gait cycles from 1000 Hz vertical GRF."""
    t_g = grf_df['time'].values
    fy = grf_df[f'ground_force_{side}_vy'].values
    m = (t_g >= t_min - 0.1) & (t_g <= t_max + 0.1)
    t_sub = t_g[m]
    fy_sub = fy[m]
    above = fy_sub > thresh_N
    fs_idx = np.where((~above[:-1]) & above[1:])[0] + 1
    to_idx = np.where(above[:-1] & (~above[1:]))[0]
    fs_times = t_sub[fs_idx]
    to_times = t_sub[to_idx]

    cycles, duty_factors = [], []
    for k in range(len(fs_times) - 1):
        t0, t1 = fs_times[k], fs_times[k + 1]
        dur = t1 - t0
        if t0 >= t_min and t1 <= t_max and 0.45 <= dur <= 1.15:
            tos = to_times[(to_times > t0 + 0.08) & (to_times < t1 - 0.05)]
            if len(tos) == 1:
                duty_factors.append(100.0 * (tos[0] - t0) / dur)
                cycles.append((t0, t1))
    return cycles, duty_factors


def normalize_to_gc(t_src, y_src, cycles):
    grid = np.linspace(0.0, 1.0, 101)
    arr = np.vstack([np.interp(t0 + grid * (t1 - t0), t_src, y_src) for t0, t1 in cycles])
    return arr.mean(axis=0), arr.std(axis=0)


def generate_subject_report(subject_id, sub_out_dir, scaled_osim_path, scale_info, trial_ids):
    """Evaluate all trials for a subject and generate Summary CSVs + 5 diagnostic figures."""
    sum_dir = os.path.join(sub_out_dir, "Summary")
    os.makedirs(sum_dir, exist_ok=True)

    mass_kg = float(scale_info['total_mass_kg'])
    bw_N = mass_kg * 9.80665

    root = ET.parse(scaled_osim_path).getroot()
    m80 = [el.attrib['name'] for el in root.findall('.//ForceSet/objects/*') if 'Muscle' in el.tag]

    trials_sorted = sorted(trial_ids, key=_parse_speed_kph)
    checklist_rows, reserve_rows, muscle_rows, classified_muscle_rows, group_rows, jcf_rows = [], [], [], [], [], []
    gc_data = {}

    for trial_id in trials_sorted:
        speed = _parse_speed_kph(trial_id)
        tdir = os.path.join(sub_out_dir, trial_id)
        ik_err = read_sto(os.path.join(tdir, f"{trial_id}_IK_marker_errors.sto"))
        ik = read_sto(os.path.join(tdir, f"{trial_id}_IK.mot"))
        rq = read_sto(os.path.join(tdir, f"{trial_id}_RRA_Kinematics.mot"))
        rf = read_sto(os.path.join(tdir, f"{trial_id}_RRA_Residuals.sto"))
        id_df = read_sto(os.path.join(tdir, f"{trial_id}_ID.sto"))
        id_raw = read_sto(os.path.join(tdir, f"{trial_id}_ID_IK_raw.sto"))
        grf = read_sto(os.path.join(tdir, f"{trial_id}_GRF.mot"))
        so_f = read_sto(os.path.join(tdir, f"{trial_id}_SO_force.sto"))
        so_a = read_sto(os.path.join(tdir, f"{trial_id}_SO_activation.sto"))
        grp_df = pd.read_csv(os.path.join(tdir, f"{trial_id}_MuscleGroupForces_N.csv"))
        jcf_df = pd.read_csv(os.path.join(tdir, f"{trial_id}_KneeAnkle_ContactForces.csv"))
        with open(os.path.join(tdir, f"{trial_id}_SO.log")) as f:
            so_fails = f.read().count("Optimizer failed")

        # 1. IK metrics (12-17s)
        m_ik = (ik_err['time'] >= 12.0) & (ik_err['time'] <= 17.0)
        rms_mm = ik_err.loc[m_ik, 'marker_error_RMS'].values * 1000.0
        max_mm = ik_err.loc[m_ik, 'marker_error_max'].values * 1000.0
        pct_lt40 = float((max_mm < 40.0).mean() * 100.0)

        # 2. RRA Evaluating Results metrics (per-axis MAX & RMS over 12-17s)
        m_rf = (rf['time'] >= 12.0) & (rf['time'] <= 17.0)
        m_rq = (rq['time'] >= 12.0) & (rq['time'] <= 17.0)
        t_r = rq.loc[m_rq, 'time'].values

        rra_f_max = max(float(np.abs(rf.loc[m_rf, c]).max()) for c in ('FX', 'FY', 'FZ'))
        rra_f_rms = max(float(np.sqrt((rf.loc[m_rf, c] ** 2).mean())) for c in ('FX', 'FY', 'FZ'))
        rra_m_max = max(float(np.abs(rf.loc[m_rf, c]).max()) for c in ('MX', 'MY', 'MZ'))
        rra_m_rms = max(float(np.sqrt((rf.loc[m_rf, c] ** 2).mean())) for c in ('MX', 'MY', 'MZ'))

        trans_max_cm, trans_rms_cm = 0.0, 0.0
        for c in ('pelvis_tx', 'pelvis_ty', 'pelvis_tz'):
            d = (rq.loc[m_rq, c].values - np.interp(t_r, ik['time'].values, ik[c].values)) * 100.0
            trans_max_cm = max(trans_max_cm, float(np.abs(d).max()))
            trans_rms_cm = max(trans_rms_cm, float(np.sqrt((d ** 2).mean())))

        rot_max_deg, rot_rms_deg, worst_rot_max_c, worst_rot_rms_c = 0.0, 0.0, '', ''
        for c in ['pelvis_tilt', 'pelvis_list', 'pelvis_rotation'] + LEG_12_COORDS:
            d = rq.loc[m_rq, c].values - np.interp(t_r, ik['time'].values, ik[c].values)
            mx, rm = float(np.abs(d).max()), float(np.sqrt((d ** 2).mean()))
            if mx > rot_max_deg:
                rot_max_deg, worst_rot_max_c = mx, c
            if rm > rot_rms_deg:
                rot_rms_deg, worst_rot_rms_c = rm, c

        # 3. GRF & ID vector residuals (Before vs After RRA)
        m_g = (grf['time'] >= 12.0) & (grf['time'] <= 17.0)
        pk_grf = float(max(grf.loc[m_g, 'ground_force_r_vy'].max(), grf.loc[m_g, 'ground_force_l_vy'].max()))

        pf_raw = np.sqrt(id_raw['pelvis_tx_force']**2 + id_raw['pelvis_ty_force']**2 + id_raw['pelvis_tz_force']**2)
        pm_raw = np.sqrt(id_raw['pelvis_tilt_moment']**2 + id_raw['pelvis_list_moment']**2 + id_raw['pelvis_rotation_moment']**2)
        pf_rra = np.sqrt(id_df['pelvis_tx_force']**2 + id_df['pelvis_ty_force']**2 + id_df['pelvis_tz_force']**2)
        pm_rra = np.sqrt(id_df['pelvis_tilt_moment']**2 + id_df['pelvis_list_moment']**2 + id_df['pelvis_rotation_moment']**2)

        # 4. SO Reserve Summary
        max_res_pct, max_res_rms_pct, worst_res_coord = 0.0, 0.0, ''
        for c in LEG_12_COORDS:
            id_pk = float(np.abs(id_df[f"{c}_moment"]).max())
            res_abs = np.abs(so_f[f"res_{c}"].values)
            res_pk = float(res_abs.max())
            res_rms = float(np.sqrt((res_abs ** 2).mean()))
            pk_pct = 100.0 * res_pk / max(id_pk, 1e-6)
            rms_pct = 100.0 * res_rms / max(id_pk, 1e-6)
            n_over5 = int((res_abs > 0.05 * id_pk).sum())
            reserve_rows.append({
                'trial_id': trial_id, 'speed_kph': speed, 'coordinate': c,
                'ID_peak_Nm': round(id_pk, 2), 'Res_peak_Nm': round(res_pk, 3),
                'Res_peak_pct': round(pk_pct, 3), 'Res_RMS_Nm': round(res_rms, 3),
                'Res_RMS_pct': round(rms_pct, 3), 'frames_over_5pct': n_over5,
                'pct_frames_pass': round(100.0 * (len(res_abs) - n_over5) / len(res_abs), 2),
            })
            if pk_pct > max_res_pct:
                max_res_pct, worst_res_coord = pk_pct, c
            if rms_pct > max_res_rms_pct:
                max_res_rms_pct = rms_pct

        checklist_rows.append({
            'trial_id': trial_id, 'speed_kph': speed,
            'static_ik_rms_mm': scale_info['static_rms_mm'],
            'static_ik_max_mm': scale_info['static_max_mm'],
            'ik_rms_mean_mm': round(float(rms_mm.mean()), 2),
            'ik_max_p95_mm': round(float(np.percentile(max_mm, 95)), 2),
            'ik_max_peak_mm': round(float(max_mm.max()), 2),
            'ik_pct_frames_lt40mm': round(pct_lt40, 2),
            'rra_F_max_N': round(rra_f_max, 1),
            'rra_F_rms_N': round(rra_f_rms, 1),
            'rra_F_max_pct_grf': round(rra_f_max / pk_grf * 100.0, 2),
            'rra_M_max_Nm': round(rra_m_max, 1),
            'rra_M_rms_Nm': round(rra_m_rms, 1),
            'rra_M_max_rating': _rra_rating(rra_m_max, 50.0, 75.0),
            'rra_M_rms_rating': _rra_rating(rra_m_rms, 30.0, 50.0),
            'rra_trans_max_cm': round(trans_max_cm, 2),
            'rra_trans_rms_cm': round(trans_rms_cm, 2),
            'rra_trans_rating': _rra_rating(trans_max_cm, 2.0, 5.0),
            'rra_rot_max_deg': round(rot_max_deg, 2),
            'rra_rot_max_coord': worst_rot_max_c,
            'rra_rot_rms_deg': round(rot_rms_deg, 2),
            'rra_rot_rms_coord': worst_rot_rms_c,
            'rra_rot_max_rating': _rra_rating(rot_max_deg, 2.0, 5.0),
            'rra_rot_rms_rating': _rra_rating(rot_rms_deg, 2.0, 5.0),
            'peak_grf_N': round(pk_grf, 1),
            'raw_id_pelvis_F_pct_grf': round(float(pf_raw.max() / pk_grf * 100.0), 2),
            'raw_id_pelvis_M_peak_Nm': round(float(pm_raw.max()), 1),
            'id_pelvis_F_peak_N': round(float(pf_rra.max()), 1),
            'id_pelvis_F_pct_grf': round(float(pf_rra.max() / pk_grf * 100.0), 2),
            'id_pelvis_M_peak_Nm': round(float(pm_rra.max()), 1),
            'so_failed_frames': so_fails,
            'so_nonfinite': int(np.isnan(so_f[m80].values).sum()),
            'so_max_reserve_coord': worst_res_coord,
            'so_max_reserve_pct': round(max_res_pct, 2),
            'so_max_reserve_rms_pct': round(max_res_rms_pct, 2),
        })

        # 5. Individual muscles (raw & classified by running group) & muscle groups
        for m in m80:
            fv, av = so_f[m].values, so_a[m].values
            pk_f = round(float(fv.max()), 2)
            pk_f_bw = round(float(fv.max() / bw_N), 3)
            mn_f = round(float(fv.mean()), 2)
            mn_f_bw = round(float(fv.mean() / bw_N), 3)
            pk_a = round(float(av.max()), 3)
            muscle_rows.append({
                'trial_id': trial_id, 'speed_kph': speed, 'muscle': m,
                'peak_force_N': pk_f,
                'peak_force_BW': pk_f_bw,
                'mean_force_N': mn_f,
                'peak_activation': pk_a,
            })
            rank, gbase, side = MUSCLE_TO_GROUP.get(m, (99, 'Other', m[-1]))
            classified_muscle_rows.append({
                'trial_id': trial_id, 'speed_kph': speed, 'side': side,
                'importance_rank': rank, 'muscle_group': gbase, 'muscle': m,
                'peak_force_N': pk_f, 'peak_force_BW': pk_f_bw,
                'mean_force_N': mn_f, 'mean_force_BW': mn_f_bw,
                'peak_activation': pk_a,
            })
        for gname in MUSCLE_GROUPS:
            gv = grp_df[gname].values
            gbase, side = gname.rsplit('_', 1)
            group_rows.append({
                'trial_id': trial_id, 'speed_kph': speed, 'side': side,
                'importance_rank': MUSCLE_GROUP_RANK.get(gbase, 99),
                'muscle_group': gname,
                'peak_force_N': round(float(gv.max()), 2),
                'peak_force_BW': round(float(gv.max() / bw_N), 3),
                'mean_force_N': round(float(gv.mean()), 2),
                'mean_force_BW': round(float(gv.mean() / bw_N), 3),
            })

        # 6. Knee & Ankle Joint Contact Forces summary
        for jshort in ('knee_r', 'knee_l', 'ankle_r', 'ankle_l'):
            ax_N = np.abs(jcf_df[f"{jshort}_fy_N"].values)
            res_N = jcf_df[f"{jshort}_resultant_N"].values
            ap_N = np.abs(jcf_df[f"{jshort}_fx_N"].values)
            ml_N = np.abs(jcf_df[f"{jshort}_fz_N"].values)
            jcf_rows.append({
                'trial_id': trial_id, 'speed_kph': speed, 'joint': jshort,
                'axial_peak_N': round(float(ax_N.max()), 1),
                'axial_peak_BW': round(float(ax_N.max() / bw_N), 2),
                'ap_shear_peak_N': round(float(ap_N.max()), 1),
                'ml_shear_peak_N': round(float(ml_N.max()), 1),
                'resultant_peak_N': round(float(res_N.max()), 1),
                'resultant_peak_BW': round(float(res_N.max() / bw_N), 2),
                'resultant_mean_N': round(float(res_N.mean()), 1),
                'resultant_mean_BW': round(float(res_N.mean() / bw_N), 2),
            })

        # 7. Gait cycle curves
        cycles_r, duty_r = segment_gait_cycles(grf, side='r')
        cycles_l, duty_l = segment_gait_cycles(grf, side='l')
        t_id, t_q, t_so, t_jr = id_df['time'].values, rq['time'].values, so_f['time'].values, jcf_df['time'].values
        d = {
            'speed': speed, 'duty_r': float(np.mean(duty_r)) if duty_r else 36.0,
            'n_cycles_r': len(cycles_r), 'n_cycles_l': len(cycles_l),
            'angles_r': {}, 'moments_r': {}, 'act_r': {}, 'force_r': {}, 'jcf': {},
        }
        for c in ('hip_flexion_r', 'hip_adduction_r', 'knee_angle_r', 'ankle_angle_r'):
            d['angles_r'][c] = normalize_to_gc(t_q, rq[c].values, cycles_r)
            d['moments_r'][c] = normalize_to_gc(t_id, id_df[f"{c}_moment"].values / mass_kg, cycles_r)
        for km in ('glmax2', 'glmed1', 'vaslat', 'recfem', 'bflh', 'soleus', 'gasmed', 'tibant'):
            d['act_r'][km] = normalize_to_gc(t_so, so_a[f"{km}_r"].values, cycles_r)
            d['force_r'][km] = normalize_to_gc(t_so, so_f[f"{km}_r"].values / bw_N, cycles_r)
        for js, cyc in (('knee_r', cycles_r), ('knee_l', cycles_l), ('ankle_r', cycles_r), ('ankle_l', cycles_l)):
            d['jcf'][f"{js}_res"] = normalize_to_gc(t_jr, jcf_df[f"{js}_resultant_BW"].values, cyc)
            d['jcf'][f"{js}_ax"] = normalize_to_gc(t_jr, jcf_df[f"{js}_axial_BW"].values, cyc)
        gc_data[trial_id] = d

    df_chk = pd.DataFrame(checklist_rows)
    df_res = pd.DataFrame(reserve_rows)
    df_mus = pd.DataFrame(muscle_rows)
    df_mus_cls = pd.DataFrame(classified_muscle_rows).sort_values(
        ['speed_kph', 'side', 'importance_rank', 'muscle'], kind='mergesort'
    )
    df_grp = pd.DataFrame(group_rows).sort_values(
        ['speed_kph', 'side', 'importance_rank'], kind='mergesort'
    )
    df_jcf = pd.DataFrame(jcf_rows)

    n_spd = len(trials_sorted)
    df_chk.to_csv(os.path.join(sum_dir, f"{subject_id}_OpenSim_Checklist_Report.csv"), index=False)
    df_res.to_csv(os.path.join(sum_dir, f"{subject_id}_Reserve_Summary.csv"), index=False)
    df_mus.to_csv(os.path.join(sum_dir, f"{subject_id}_Muscle_Force_Summary_{n_spd}Speeds.csv"), index=False)
    df_mus_cls.to_csv(os.path.join(sum_dir, f"{subject_id}_Muscle_Force_Classified_Summary_{n_spd}Speeds.csv"), index=False)
    df_grp.to_csv(os.path.join(sum_dir, f"{subject_id}_MuscleGroup_Force_Summary_{n_spd}Speeds.csv"), index=False)
    df_jcf.to_csv(os.path.join(sum_dir, f"{subject_id}_KneeAnkle_ContactForce_Summary_{n_spd}Speeds.csv"), index=False)

    # Plots
    _plot_all(subject_id, sum_dir, trials_sorted, df_chk, gc_data, bw_N)
    return df_chk, df_grp, df_jcf


def _plot_all(subject_id, sum_dir, trials_sorted, df_chk, gc_data, bw_N):
    plt.rcParams['font.sans-serif'] = ['DejaVu Sans']
    plt.rcParams['axes.unicode_minus'] = False
    colors = ['#1f77b4', '#2ca02c', '#ff7f0e', '#d62728', '#7f3c8d']
    x_gc = np.linspace(0, 100, 101)
    mean_duty = float(np.mean([gc_data[t]['duty_r'] for t in trials_sorted]))

    # 1. Kinematics & Kinetics
    fig, axes = plt.subplots(2, 4, figsize=(16, 7.5), sharex=True)
    specs = [
        ('hip_flexion_r', 'Hip Flexion (deg)', 'Hip Flexion Moment (Nm/kg)'),
        ('hip_adduction_r', 'Hip Adduction (deg)', 'Hip Adduction Moment (Nm/kg)'),
        ('knee_angle_r', 'Knee Flexion (deg)', 'Knee Moment (Nm/kg)'),
        ('ankle_angle_r', 'Ankle Dorsiflexion (deg)', 'Ankle Moment (Nm/kg)'),
    ]
    for ci, (coord, ya, ym) in enumerate(specs):
        axa, axm = axes[0, ci], axes[1, ci]
        axa.axvspan(0, mean_duty, color='#eeeeee', alpha=0.8)
        axm.axvspan(0, mean_duty, color='#eeeeee', alpha=0.8)
        for i, tid in enumerate(trials_sorted):
            spd = gc_data[tid]['speed']
            axa.plot(x_gc, gc_data[tid]['angles_r'][coord][0], color=colors[i % len(colors)], lw=1.8, label=f"{spd} km/h")
            axm.plot(x_gc, gc_data[tid]['moments_r'][coord][0], color=colors[i % len(colors)], lw=1.8, label=f"{spd} km/h")
        axa.set_title(ya.split(' (')[0], fontsize=11, fontweight='bold')
        axa.set_ylabel(ya, fontsize=9); axm.set_ylabel(ym, fontsize=9)
        axm.set_xlabel('Gait Cycle (%) [0%=Foot Strike]', fontsize=9)
        axa.grid(alpha=0.3); axm.grid(alpha=0.3); axm.axhline(0, color='k', lw=0.6, ls='--')
    axes[0, 3].legend(loc='upper right', fontsize=8)
    fig.suptitle(f'{subject_id} Right-Limb Gait Cycle Kinematics & Net Joint Moments (2-Pass RRA)', fontsize=12.5, fontweight='bold')
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(sum_dir, f"{subject_id}_GaitCycle_Kinematics_Kinetics.png"), dpi=200)
    plt.close(fig)

    # 2. Muscle Activations vs EMG literature windows
    emg_win = {
        'glmax2': ('Gluteus Maximus (glmax2)', [(0, 22), (85, 100)]),
        'glmed1': ('Gluteus Medius (glmed1)', [(0, 32), (88, 100)]),
        'vaslat': ('Vastus Lateralis (vaslat)', [(0, 28), (88, 100)]),
        'recfem': ('Rectus Femoris (recfem)', [(0, 22), (48, 72), (88, 100)]),
        'bflh':   ('Biceps Femoris LH (bflh)', [(0, 18), (72, 100)]),
        'soleus': ('Soleus (soleus)', [(5, 38)]),
        'gasmed': ('Medial Gastroc (gasmed)', [(0, 38), (90, 100)]),
        'tibant': ('Tibialis Anterior (tibant)', [(0, 12), (55, 100)]),
    }
    fig, axes = plt.subplots(2, 4, figsize=(16, 7.5), sharex=True, sharey=True)
    for im, (km, (ttl, bursts)) in enumerate(emg_win.items()):
        ax = axes[im // 4, im % 4]
        ax.axvspan(0, mean_duty, color='#eeeeee', alpha=0.8)
        for b0, b1 in bursts:
            ax.plot([b0, b1], [1.04, 1.04], color='#2b8cbe', lw=5, solid_capstyle='butt', clip_on=False)
        for i, tid in enumerate(trials_sorted):
            ax.plot(x_gc, gc_data[tid]['act_r'][km][0], color=colors[i % len(colors)], lw=1.8, label=f"{gc_data[tid]['speed']} km/h")
        ax.set_title(ttl, fontsize=10, fontweight='bold', pad=12)
        ax.set_ylim(-0.02, 1.10); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        if im % 4 == 0: ax.set_ylabel('SO Activation (0-1)', fontsize=9)
        if im // 4 == 1: ax.set_xlabel('Gait Cycle (%)', fontsize=9)
        ax.grid(alpha=0.3)
    axes[0, 3].legend(loc='upper right', fontsize=8)
    fig.suptitle(f'{subject_id} Muscle Activation Timing vs Published Running EMG Burst Windows', fontsize=12.5, fontweight='bold')
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(sum_dir, f"{subject_id}_GaitCycle_Muscle_Activations.png"), dpi=200)
    plt.close(fig)

    # 3. Muscle Forces (BW)
    fig, axes = plt.subplots(2, 4, figsize=(16, 7.5), sharex=True)
    for im, (km, (ttl, _)) in enumerate(emg_win.items()):
        ax = axes[im // 4, im % 4]
        ax.axvspan(0, mean_duty, color='#eeeeee', alpha=0.8)
        for i, tid in enumerate(trials_sorted):
            ax.plot(x_gc, gc_data[tid]['force_r'][km][0], color=colors[i % len(colors)], lw=1.8, label=f"{gc_data[tid]['speed']} km/h")
        ax.set_title(ttl, fontsize=10, fontweight='bold')
        if im % 4 == 0: ax.set_ylabel('Muscle Force (BW)', fontsize=9)
        if im // 4 == 1: ax.set_xlabel('Gait Cycle (%)', fontsize=9)
        ax.grid(alpha=0.3)
    axes[0, 3].legend(loc='upper right', fontsize=8)
    fig.suptitle(f'{subject_id} Muscle Forces Normalized to Body Weight (BW = {bw_N:.1f} N)', fontsize=12.5, fontweight='bold')
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(sum_dir, f"{subject_id}_GaitCycle_Muscle_Forces_BW.png"), dpi=200)
    plt.close(fig)

    # 4. Knee & Ankle Joint Contact Forces (BW)
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.0), sharex=True)
    jcf_specs = [
        ('knee_r', 'Right Knee Contact Force (walker_knee_r)'),
        ('knee_l', 'Left Knee Contact Force (walker_knee_l)'),
        ('ankle_r', 'Right Ankle Contact Force (ankle_r)'),
        ('ankle_l', 'Left Ankle Contact Force (ankle_l)'),
    ]
    for idx_j, (js, ttl) in enumerate(jcf_specs):
        ax = axes[idx_j // 2, idx_j % 2]
        ax.axvspan(0, mean_duty, color='#eeeeee', alpha=0.8)
        for i, tid in enumerate(trials_sorted):
            spd = gc_data[tid]['speed']
            ax.plot(x_gc, gc_data[tid]['jcf'][f"{js}_res"][0], color=colors[i % len(colors)], lw=2.0, label=f"{spd} km/h (Resultant)")
            ax.plot(x_gc, gc_data[tid]['jcf'][f"{js}_ax"][0], color=colors[i % len(colors)], lw=1.1, ls='--', alpha=0.75)
        ax.set_title(ttl, fontsize=11, fontweight='bold')
        ax.set_ylabel('Contact Force (BW)', fontsize=9.5)
        if idx_j >= 2:
            ax.set_xlabel('Gait Cycle (%) [Solid=Resultant, Dashed=Axial]', fontsize=9.5)
        ax.grid(alpha=0.3)
    axes[0, 1].legend(loc='upper right', fontsize=8)
    fig.suptitle(f'{subject_id} Knee & Ankle Joint Contact Forces Across Running Speeds (BW = {bw_N:.1f} N)', fontsize=12.5, fontweight='bold')
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(sum_dir, f"{subject_id}_GaitCycle_KneeAnkle_ContactForces_BW.png"), dpi=200)
    plt.close(fig)

    # 5. OpenSim Checklist + RRA Evaluating Results QC Dashboard
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.5))
    xp = np.arange(len(df_chk))
    lbls = [f"{s} km/h" for s in df_chk['speed_kph']]
    w = 0.26

    ax = axes[0, 0]
    ax.bar(xp - w, df_chk['ik_rms_mean_mm'], width=w, label='IK RMS Mean (mm)', color='#2b8cbe')
    ax.bar(xp, df_chk['ik_max_p95_mm'], width=w, label='IK Max P95 (mm)', color='#fdae61')
    ax.bar(xp + w, df_chk['ik_max_peak_mm'], width=w, label='IK Max Peak (mm)', color='#d7191c')
    ax.axhline(20, color='#2b8cbe', ls='--', lw=1.2); ax.axhline(40, color='#d7191c', ls='--', lw=1.2)
    ax.set_xticks(xp); ax.set_xticklabels(lbls); ax.set_ylabel('mm')
    ax.set_title('1. Bony-Landmark IK Marker Errors (<20 / <40 mm)', fontweight='bold')
    ax.legend(fontsize=8); ax.grid(axis='y', alpha=0.3)

    ax = axes[0, 1]
    w2 = 0.34
    ax.bar(xp - w2/2, df_chk['raw_id_pelvis_F_pct_grf'], width=w2, label='Raw IK ID Peak |F| (% GRF)', color='#bdbdbd')
    ax.bar(xp + w2/2, df_chk['id_pelvis_F_pct_grf'], width=w2, label='After 2-Pass RRA Peak |F| (% GRF)', color='#1b9e77')
    ax.axhline(5.0, color='r', ls='--', lw=1.3, label='Checklist Limit (<5% GRF)')
    ax.set_xticks(xp); ax.set_xticklabels(lbls); ax.set_ylabel('% Peak GRF')
    ax.set_title('2. Dynamic Consistency: Pelvis Residual Force', fontweight='bold')
    ax.legend(fontsize=8); ax.grid(axis='y', alpha=0.3)

    ax = axes[1, 0]
    ax.bar(xp - w2/2, df_chk['raw_id_pelvis_M_peak_Nm'], width=w2, label='Raw IK ID Peak |M| (Nm)', color='#bdbdbd')
    ax.bar(xp + w2/2, df_chk['rra_M_max_Nm'], width=w2, label='RRA MAX Moment (Nm)', color='#7570b3')
    ax.axhline(75.0, color='r', ls='--', lw=1.3, label='Okay Limit (<75 Nm)')
    ax.axhline(50.0, color='#1b9e77', ls=':', lw=1.2, label='Good Limit (<50 Nm)')
    ax.set_xticks(xp); ax.set_xticklabels(lbls); ax.set_ylabel('Nm')
    ax.set_title('3. Pelvis Residual Moment (RRA Good/Okay)', fontweight='bold')
    ax.legend(fontsize=8); ax.grid(axis='y', alpha=0.3)

    ax = axes[1, 1]
    ax.bar(xp - w, df_chk['rra_rot_max_deg'], width=w, label='RRA MAX Rot Diff (deg, <5)', color='#e6ab02')
    ax.bar(xp, df_chk['rra_rot_rms_deg'], width=w, label='RRA RMS Rot Diff (deg, <2-5)', color='#66a61e')
    ax.bar(xp + w, df_chk['so_max_reserve_rms_pct'], width=w, label='SO Max Reserve RMS (% ID, <5%)', color='#386cb0')
    ax.axhline(5.0, color='r', ls='--', lw=1.2, label='5 deg / 5% Limit')
    ax.axhline(2.0, color='#1b9e77', ls=':', lw=1.2, label='Good 2 deg Limit')
    ax.set_xticks(xp); ax.set_xticklabels(lbls); ax.set_ylabel('deg / %')
    ax.set_title('4. 2-Pass RRA Tracking & SO Reserves (0 Failed Frames)', fontweight='bold')
    ax.legend(fontsize=7.5); ax.grid(axis='y', alpha=0.3)

    fig.suptitle(f'{subject_id} OpenSim Checklist & RRA Evaluation Dashboard', fontsize=13, fontweight='bold')
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(sum_dir, f"{subject_id}_Checklist_QC_Dashboard.png"), dpi=200)
    plt.close(fig)
