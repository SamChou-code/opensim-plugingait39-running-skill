"""
CLI entry point to run the full OpenSim 4.6 running pipeline for one subject
(all speeds or a single specified trial).
"""

import argparse
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

PKG_ROOT = os.path.dirname(os.path.abspath(__file__))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from config import DATA_ROOT, RESULTS_ROOT
from src.c3d_converter import (
    extract_fp8_origin_mm,
    convert_static_c3d_to_trc,
    convert_dynamic_c3d,
)
from src.model_scaler import load_subject_anthropometrics, scale_subject_model
from src.opensim_pipeline import run_trial_pipeline
from src.qc_and_report import generate_subject_report


def run_subject(subject_id, data_root=DATA_ROOT, results_root=RESULTS_ROOT,
                only_trial=None, max_workers=5, skip_report=False):
    t_total = time.time()
    c3d_dir = os.path.join(data_root, subject_id)
    sub_out_dir = os.path.join(results_root, subject_id)
    model_dir = os.path.join(sub_out_dir, "Model")
    os.makedirs(sub_out_dir, exist_ok=True)

    anthro = load_subject_anthropometrics(subject_id)
    print(f"[{subject_id}] Anthropometrics: H={anthro['height_m']} m, M={anthro['mass_kg']} kg, Leg={anthro['leg_length_m']} m")

    c3d_files = sorted(f for f in os.listdir(c3d_dir) if f.lower().endswith('.c3d'))
    static_c3ds = [f for f in c3d_files if 'static' in f.lower()]
    dyn_c3ds = [f for f in c3d_files if 'static' not in f.lower()]
    if not static_c3ds:
        raise FileNotFoundError(f"No static C3D found in {c3d_dir}")
    if only_trial:
        dyn_c3ds = [f for f in dyn_c3ds if os.path.splitext(f)[0] == only_trial]
        if not dyn_c3ds:
            raise FileNotFoundError(f"Trial {only_trial} not found in {c3d_dir}")

    origin_mm = extract_fp8_origin_mm(os.path.join(c3d_dir, dyn_c3ds[0]))
    static_trc = os.path.join(sub_out_dir, f"{subject_id}_Static.trc")
    convert_static_c3d_to_trc(os.path.join(c3d_dir, static_c3ds[0]), static_trc, origin_mm)

    scale_info = scale_subject_model(subject_id, static_trc, model_dir, anthro)
    print(f"[{subject_id}] Scaled model ready: mass={scale_info['total_mass_kg']} kg, muscles={scale_info['n_muscles']}, "
          f"static_IK=(RMS={scale_info['static_rms_mm']} mm, MAX={scale_info['static_max_mm']} mm), anatomy={scale_info['anatomy']}")

    trial_ids = [os.path.splitext(f)[0] for f in dyn_c3ds]

    def _run_one(fn):
        tid = os.path.splitext(fn)[0]
        tdir = os.path.join(sub_out_dir, tid)
        os.makedirs(tdir, exist_ok=True)
        conv_info = convert_dynamic_c3d(
            os.path.join(c3d_dir, fn),
            os.path.join(tdir, f"{tid}.trc"),
            os.path.join(tdir, f"{tid}_GRF.mot"),
            origin_mm,
        )
        res = run_trial_pipeline(
            tid, tdir, scale_info['scaled_osim_path'],
            anthro['mass_kg'], conv_info['missing_bony_pct']
        )
        res['conv'] = conv_info
        return res

    trial_results = []
    with ThreadPoolExecutor(max_workers=min(max_workers, len(dyn_c3ds))) as ex:
        futs = {ex.submit(_run_one, fn): fn for fn in dyn_c3ds}
        for fut in as_completed(futs):
            r = fut.result()
            trial_results.append(r)
            print(f"  DONE {r['trial_id']} ({r['elapsed_s']}s) | fails={r['so_fails']} | "
                  f"JRF peaks(BW)={r['jcf_peaks_BW']} | skipped_markers={r['skipped_markers']}")

    if not skip_report and len(trial_ids) >= 2:
        df_chk, df_grp, df_jcf = generate_subject_report(
            subject_id, sub_out_dir, scale_info['scaled_osim_path'], scale_info, trial_ids
        )
        print(f"\n[{subject_id}] Summary saved to {os.path.join(sub_out_dir, 'Summary')}")
        print(df_chk[['trial_id', 'ik_rms_mean_mm', 'ik_max_peak_mm', 'rra_F_max_N', 'rra_F_rms_N',
                      'rra_M_max_Nm', 'rra_M_rms_Nm', 'rra_trans_max_cm', 'rra_rot_max_deg',
                      'rra_rot_rms_deg', 'so_failed_frames', 'so_max_reserve_pct']].to_string(index=False))

    print(f"\n[{subject_id}] ALL DONE in {time.time() - t_total:.1f}s")
    return trial_results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Run OpenSim 4.6 Running Pipeline for one subject.")
    parser.add_argument('--subject', required=True, help="Subject ID, e.g. S26")
    parser.add_argument('--trial', default=None, help="Optional single trial ID, e.g. S26_15-1kph")
    parser.add_argument('--workers', type=int, default=5, help="Parallel trials per subject")
    parser.add_argument('--skip-report', action='store_true')
    args = parser.parse_args()
    run_subject(args.subject, only_trial=args.trial, max_workers=args.workers, skip_report=args.skip_report)
