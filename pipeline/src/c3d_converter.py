"""
C3D binary parser, marker quality auditor, Vicon-to-OpenSim coordinate alignment,
and Force Plate #8 (Type 2) GRF/COP/free-torque extractor.
"""

import os
import struct
import numpy as np
from scipy.signal import butter, filtfilt

from config import (
    PIG_39_MARKERS,
    BONY_IK_WEIGHTS,
    FORCE_PLATE_INDEX,
    CALIBRATED_FP8_CORNERS_MM,
    GRF_CUTOFF_HZ,
    FZ_STANCE_THRESH_N,
    MIN_STANCE_MS,
    COP_EDGE_FY_N,
)


def read_c3d(path):
    """Parse a float32 C3D file (points + analog channels + FORCE_PLATFORM parameters)."""
    with open(path, 'rb') as f:
        data = f.read()
    param_block = data[0]
    if data[1] != 0x50:
        raise ValueError(f"Not a valid C3D file: {path}")
    pstart = (param_block - 1) * 512
    proc_type = data[pstart + 3]
    endian = '<' if proc_type in (84, 85) else '>'

    n_points = struct.unpack_from(endian + 'H', data, 2)[0]
    analog_per_frame = struct.unpack_from(endian + 'H', data, 4)[0]
    first_frame = struct.unpack_from(endian + 'H', data, 6)[0]
    last_frame = struct.unpack_from(endian + 'H', data, 8)[0]
    scale_factor = struct.unpack_from(endian + 'f', data, 12)[0]
    data_start_block = struct.unpack_from(endian + 'H', data, 16)[0]
    frame_rate = struct.unpack_from(endian + 'f', data, 20)[0]

    n_param_blocks = data[pstart + 2]
    pos = pstart + 4
    groups, params = {}, {}
    while pos < pstart + n_param_blocks * 512:
        name_len = struct.unpack_from('b', data, pos)[0]
        gid = struct.unpack_from('b', data, pos + 1)[0]
        if name_len == 0 or gid == 0:
            break
        nlen = abs(name_len)
        name = data[pos + 2:pos + 2 + nlen].decode('latin1').strip()
        next_off = struct.unpack_from(endian + 'h', data, pos + 2 + nlen)[0]
        next_pos = pos + 2 + nlen + next_off if next_off != 0 else pstart + n_param_blocks * 512
        if gid < 0:
            groups[-gid] = name
        else:
            p = pos + 4 + nlen
            dtype = struct.unpack_from('b', data, p)[0]
            ndims = data[p + 1]
            dims = list(data[p + 2:p + 2 + ndims])
            p += 2 + ndims
            total = 1
            for d in dims:
                total *= d
            if ndims == 0:
                total = 1
            val = None
            if dtype == -1:
                raw = data[p:p + total]
                if len(dims) == 2:
                    slen, cnt = dims
                    val = [raw[i * slen:(i + 1) * slen].decode('latin1').strip() for i in range(cnt)]
                else:
                    val = raw.decode('latin1').strip()
            elif dtype == 1:
                val = list(struct.unpack_from(f'{total}b', data, p))
            elif dtype == 2:
                val = list(struct.unpack_from(f'{endian}{total}h', data, p))
            elif dtype == 4:
                val = list(struct.unpack_from(f'{endian}{total}f', data, p))
            if dims and len(dims) > 1 and dtype != -1:
                val = np.array(val).reshape(dims[::-1])
            params[(groups.get(gid, str(gid)), name)] = val
        if next_off == 0:
            break
        pos = next_pos

    nframes = params.get(('POINT', 'FRAMES'), [last_frame - first_frame + 1])[0]
    if nframes < 0:
        nframes = nframes & 0xFFFF
    if ('POINT', 'LONG_FRAMES') in params:
        nframes = int(params[('POINT', 'LONG_FRAMES')][0])

    labels = list(params.get(('POINT', 'LABELS'), []))
    for k in range(2, 10):
        if ('POINT', f'LABELS{k}') in params:
            labels.extend(params[('POINT', f'LABELS{k}')])
    labels = labels[:n_points]

    if scale_factor >= 0:
        raise NotImplementedError(f"Integer C3D format not supported in {path}")

    dstart = (data_start_block - 1) * 512
    floats_per_frame = n_points * 4 + analog_per_frame
    arr = np.frombuffer(data, dtype=endian + 'f4', count=nframes * floats_per_frame, offset=dstart).reshape((nframes, floats_per_frame))
    pts_raw = arr[:, :n_points * 4].reshape((nframes, n_points, 4))
    pts = pts_raw[:, :, :3].copy()
    pts[pts_raw[:, :, 3] < 0] = np.nan

    analog_used = int(params.get(('ANALOG', 'USED'), [0])[0])
    analog = None
    analog_rate = 0.0
    if analog_per_frame > 0 and analog_used > 0:
        subframes = analog_per_frame // analog_used
        analog_rate = frame_rate * subframes
        a_raw = arr[:, n_points * 4:].reshape((nframes * subframes, analog_used))
        gen_scale = float(params.get(('ANALOG', 'GEN_SCALE'), [1.0])[0])
        scales = np.array(params.get(('ANALOG', 'SCALE'), [1.0] * analog_used)[:analog_used], dtype=float)
        offsets = np.array(params.get(('ANALOG', 'OFFSET'), [0.0] * analog_used)[:analog_used], dtype=float)
        analog = (a_raw - offsets) * scales * gen_scale

    return {
        'frame_rate': float(frame_rate),
        'analog_rate': float(analog_rate),
        'nframes': int(nframes),
        'first_frame': int(first_frame),
        'labels': labels,
        'points': pts,
        'analog': analog,
        'params': params,
    }


def vicon_to_opensim_pts(pts_mm, origin_mm):
    """
    Align Vicon lab frame (X_fwd, Y_left, Z_up) to OpenSim frame (X_fwd, Y_up, Z_right).
    det(R) = +1 (proper right-handed rotation), shifted so FP#8 center is at (0, 0, 0) m.
    """
    p = (pts_mm - origin_mm) / 1000.0
    out = np.empty_like(p)
    out[..., 0] = p[..., 0]
    out[..., 1] = p[..., 2]
    out[..., 2] = -p[..., 1]
    return out


def vicon_to_opensim_vec(vec):
    """Rotate 3D force/moment vector from Vicon (X_fwd, Y_left, Z_up) to OpenSim (X_fwd, Y_up, Z_right)."""
    out = np.empty_like(vec)
    out[..., 0] = vec[..., 0]
    out[..., 1] = vec[..., 2]
    out[..., 2] = -vec[..., 1]
    return out


def write_trc(path, time_s, marker_names, pts_m, rate):
    """Write an OpenSim-compatible .trc marker trajectory file (units: meters)."""
    nframes, nmarkers, _ = pts_m.shape
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(f"PathFileType\t4\t(X/Y/Z)\t{os.path.basename(path)}\n")
        f.write("DataRate\tCameraRate\tNumFrames\tNumMarkers\tUnits\tOrigDataRate\tOrigDataStartFrame\tOrigNumFrames\n")
        f.write(f"{rate:.4f}\t{rate:.4f}\t{nframes}\t{nmarkers}\tm\t{rate:.4f}\t1\t{nframes}\n")
        hdr1 = "Frame#\tTime\t" + "\t".join([f"{m}\t\t" for m in marker_names]) + "\n"
        hdr2 = "\t\t" + "\t".join([f"X{i+1}\tY{i+1}\tZ{i+1}" for i in range(nmarkers)]) + "\n"
        f.write(hdr1 + hdr2 + "\n")
        lines = []
        for i in range(nframes):
            vals = pts_m[i].reshape(-1)
            row = f"{i+1}\t{time_s[i]:.6f}\t" + "\t".join(f"{v:.6f}" if np.isfinite(v) else "" for v in vals)
            lines.append(row)
        f.write("\n".join(lines) + "\n")


def write_grf_mot(path, time_s, r_F, r_P, r_T, l_F, l_P, l_T):
    """Write an OpenSim ExternalLoads ground reaction force .mot file."""
    n = len(time_s)
    cols = [
        'time',
        'ground_force_r_vx', 'ground_force_r_vy', 'ground_force_r_vz',
        'ground_force_r_px', 'ground_force_r_py', 'ground_force_r_pz',
        'ground_force_l_vx', 'ground_force_l_vy', 'ground_force_l_vz',
        'ground_force_l_px', 'ground_force_l_py', 'ground_force_l_pz',
        'ground_torque_r_x', 'ground_torque_r_y', 'ground_torque_r_z',
        'ground_torque_l_x', 'ground_torque_l_y', 'ground_torque_l_z',
    ]
    mat = np.column_stack([time_s, r_F, r_P, l_F, l_P, r_T, l_T])
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(f"{os.path.basename(path)}\n")
        f.write("version=1\n")
        f.write(f"nRows={n}\n")
        f.write(f"nColumns={len(cols)}\n")
        f.write("inDegrees=yes\n")
        f.write("endheader\n")
        f.write("\t".join(cols) + "\n")
        lines = ["\t".join(f"{v:.6f}" for v in row) for row in mat]
        f.write("\n".join(lines) + "\n")


def audit_bony_markers(c3d_data, t_window=(10.0, 20.0)):
    """Check missing fraction of the 24 bony landmarks within the analysis window."""
    dm = {m: i for i, m in enumerate(c3d_data['labels'])}
    fs = c3d_data['frame_rate']
    i0 = max(0, int(round(t_window[0] * fs)))
    i1 = min(c3d_data['nframes'], int(round(t_window[1] * fs)))
    n_win = max(1, i1 - i0)
    missing_pct = {}
    for m in BONY_IK_WEIGHTS:
        if m not in dm:
            missing_pct[m] = 100.0
        else:
            xyz = c3d_data['points'][i0:i1, dm[m], :]
            bad = np.isnan(xyz[:, 0]) | (np.linalg.norm(xyz, axis=1) == 0)
            missing_pct[m] = 100.0 * float(bad.sum()) / n_win
    return missing_pct


def _select_treadmill_fp(dyn):
    """
    Validate Force Plate #8 CORNERS against actual runner position in Vicon lab frame.
    If FP#8 CORNERS are uncalibrated (>500 mm away from runner) and calibrated FP#9 exists
    with live analog signal (e.g., S14, S15), automatically switch to FP#9 (index 8).
    Otherwise fall back to CALIBRATED_FP8_CORNERS_MM on FP#8.
    """
    fp_used = int(dyn['params'][('FORCE_PLATFORM', 'USED')][0])
    c7 = np.array(dyn['params'][('FORCE_PLATFORM', 'CORNERS')][FORCE_PLATE_INDEX], dtype=float)
    center7 = c7.mean(axis=0)
    lbls = [l.strip() for l in dyn['labels']]
    if 'LASI' in lbls and 'RASI' in lbls:
        pts_asi = 0.5 * (dyn['points'][:, lbls.index('LASI'), :2] + dyn['points'][:, lbls.index('RASI'), :2])
        runner_xy = np.nanmedian(pts_asi, axis=0)
    else:
        runner_xy = np.nanmedian(dyn['points'][:, :, :2], axis=(0, 1))

    if not np.isfinite(runner_xy).all() or float(np.linalg.norm(center7[:2] - runner_xy)) <= 500.0:
        return FORCE_PLATE_INDEX, c7

    if fp_used >= 9 and dyn['analog'] is not None:
        c8 = np.array(dyn['params'][('FORCE_PLATFORM', 'CORNERS')][8], dtype=float)
        ch8 = [int(x) - 1 for x in dyn['params'][('FORCE_PLATFORM', 'CHANNEL')][8][:3]]
        if (float(np.linalg.norm(c8.mean(axis=0)[:2] - runner_xy)) <= 500.0
                and all(0 <= ci < dyn['analog'].shape[1] for ci in ch8)
                and float(np.abs(dyn['analog'][:, ch8]).max()) >= 50.0):
            print(f"  [WARN] Uncalibrated FP#8 CORNERS detected (center={np.round(center7,1)}, "
                  f"runner_xy={np.round(runner_xy,1)}); switching to calibrated FP#9 (index 8, ch 49-54).", flush=True)
            return 8, c8

    print(f"  [WARN] Uncalibrated FP#8 CORNERS detected (center={np.round(center7,1)}, "
          f"runner_xy={np.round(runner_xy,1)}); using CALIBRATED_FP8_CORNERS_MM.", flush=True)
    return FORCE_PLATE_INDEX, np.array(CALIBRATED_FP8_CORNERS_MM, dtype=float)


def extract_fp8_origin_mm(dyn_c3d_path):
    """Return the 3D center (mm) of the active treadmill force plate in lab coordinates."""
    dyn = read_c3d(dyn_c3d_path)
    _, fp_corners = _select_treadmill_fp(dyn)
    return fp_corners.mean(axis=0)


def convert_static_c3d_to_trc(static_c3d_path, out_trc_path, origin_mm):
    """Convert static C3D to OpenSim TRC (all 39 PiG markers, interpolated if minor gaps)."""
    st = read_c3d(static_c3d_path)
    sm = {m: i for i, m in enumerate(st['labels'])}
    pts = np.stack([
        st['points'][:, sm[m], :] if m in sm else np.full((st['nframes'], 3), np.nan)
        for m in PIG_39_MARKERS
    ], axis=1)
    for j in range(len(PIG_39_MARKERS)):
        for ax in range(3):
            col = pts[:, j, ax]
            bad = np.isnan(col) | (np.linalg.norm(pts[:, j, :], axis=1) == 0)
            if bad.any() and not bad.all():
                idx = np.arange(len(col))
                pts[:, j, ax] = np.interp(idx, idx[~bad], col[~bad])
    pts_os = vicon_to_opensim_pts(pts, origin_mm)
    for hee_name, toe_name in [('LHEE', 'LTOE'), ('RHEE', 'RTOE')]:
        ih, it = PIG_39_MARKERS.index(hee_name), PIG_39_MARKERS.index(toe_name)
        dx = float(np.nanmean(pts_os[:, it, 0] - pts_os[:, ih, 0]))
        if dx < 0.0:
            print(f"  [WARN] Swapped static markers {hee_name}/{toe_name} detected (dx={dx:.3f}m); auto-swapping.", flush=True)
            pts_os[:, [ih, it], :] = pts_os[:, [it, ih], :]
    if pts_os.shape[0] < 10:
        reps = int(np.ceil(10.0 / pts_os.shape[0]))
        pts_os = np.tile(pts_os, (reps, 1, 1))[:10]
    t_s = np.arange(pts_os.shape[0]) / st['frame_rate']
    write_trc(out_trc_path, t_s, PIG_39_MARKERS, pts_os, st['frame_rate'])
    return pts_os.shape[0]


def convert_dynamic_c3d(dyn_c3d_path, out_trc_path, out_grf_mot_path, origin_mm,
                        grf_cutoff_hz=GRF_CUTOFF_HZ, fz_thresh_N=FZ_STANCE_THRESH_N):
    """Convert dynamic running C3D to OpenSim TRC + Force Plate #8 GRF MOT."""
    dyn = read_c3d(dyn_c3d_path)
    missing_pct = audit_bony_markers(dyn)
    dm = {m: i for i, m in enumerate(dyn['labels'])}

    pts = np.stack([
        dyn['points'][:, dm[m], :] if m in dm else np.full((dyn['nframes'], 3), np.nan)
        for m in PIG_39_MARKERS
    ], axis=1)
    for j in range(len(PIG_39_MARKERS)):
        bad = np.isnan(pts[:, j, 0]) | (np.linalg.norm(pts[:, j, :], axis=1) == 0)
        if bad.any() and not bad.all():
            idx = np.arange(len(bad))
            for ax in range(3):
                pts[:, j, ax] = np.interp(idx, idx[~bad], pts[~bad, j, ax])

    pts_os = vicon_to_opensim_pts(pts, origin_mm)
    time_m = np.arange(dyn['nframes']) / dyn['frame_rate']
    write_trc(out_trc_path, time_m, PIG_39_MARKERS, pts_os, dyn['frame_rate'])

    # Treadmill force plate extraction (Type 2: FP#8 default, auto-switch to calibrated FP#9 if FP#8 uncalibrated)
    fp_used = int(dyn['params'][('FORCE_PLATFORM', 'USED')][0])
    if fp_used <= FORCE_PLATE_INDEX:
        raise RuntimeError(f"{dyn_c3d_path}: FORCE_PLATFORM USED={fp_used} < 8")
    fp_idx, corners = _select_treadmill_fp(dyn)
    center_mm = corners.mean(axis=0)
    ch = [int(c) - 1 for c in dyn['params'][('FORCE_PLATFORM', 'CHANNEL')][fp_idx]]
    F_fp = dyn['analog'][:, ch[:3]]
    if float(np.abs(F_fp).max()) < 50.0:
        raise RuntimeError(
            f"{dyn_c3d_path}: Force Plate #8 analog channels are empty/zero "
            f"(max={float(np.abs(F_fp).max()):.2f} N); cannot run dynamics without GRF."
        )
    M_fp = dyn['analog'][:, ch[3:6]]

    x_axis = corners[0] - corners[1]; x_axis /= np.linalg.norm(x_axis)
    y_axis = corners[0] - corners[3]; y_axis /= np.linalg.norm(y_axis)
    z_axis = np.cross(x_axis, y_axis); z_axis /= np.linalg.norm(z_axis)
    y_axis = np.cross(z_axis, x_axis)
    R = np.column_stack([x_axis, y_axis, z_axis])

    # Reaction force/moment on body in Vicon Lab frame (no flight-median subtraction)
    F_lab = F_fp @ R.T
    M_lab = (M_fp @ R.T) / 1000.0

    fs_a = dyn['analog_rate']
    time_a = np.arange(len(F_lab)) / fs_a
    b, a = butter(2, grf_cutoff_hz / (0.5 * fs_a), btype='low')
    F_filt = filtfilt(b, a, F_lab, axis=0)
    M_filt = filtfilt(b, a, M_lab, axis=0)

    center_os = vicon_to_opensim_pts(center_mm, origin_mm)
    F_os = vicon_to_opensim_vec(F_filt)
    M_os = vicon_to_opensim_vec(M_filt)

    in_stance = F_filt[:, 2] > fz_thresh_N
    padded = np.concatenate([[False], in_stance, [False]])
    starts = np.where((~padded[:-1]) & padded[1:])[0]
    ends = np.where(padded[:-1] & (~padded[1:]))[0]

    l_mid = 0.5 * (pts_os[:, PIG_39_MARKERS.index('LHEE'), :] + pts_os[:, PIG_39_MARKERS.index('LTOE'), :])
    r_mid = 0.5 * (pts_os[:, PIG_39_MARKERS.index('RHEE'), :] + pts_os[:, PIG_39_MARKERS.index('RTOE'), :])

    r_F = np.zeros((len(time_a), 3))
    r_P = np.zeros((len(time_a), 3))
    r_T = np.zeros((len(time_a), 3))
    l_F = np.zeros((len(time_a), 3))
    l_P = np.zeros((len(time_a), 3))
    l_T = np.zeros((len(time_a), 3))

    min_samples = int(round(MIN_STANCE_MS * fs_a / 1000.0))
    n_left, n_right = 0, 0
    for s, e in zip(starts, ends):
        if (e - s) < min_samples:
            continue
        sl = slice(s, e)
        Fy = F_os[sl, 1]
        px = center_os[0] + M_os[sl, 2] / np.maximum(Fy, COP_EDGE_FY_N)
        pz = center_os[2] - M_os[sl, 0] / np.maximum(Fy, COP_EDGE_FY_N)
        py = np.full_like(px, center_os[1])
        valid = Fy >= COP_EDGE_FY_N
        if valid.any():
            idx = np.arange(len(Fy))
            px = np.interp(idx, idx[valid], px[valid])
            pz = np.interp(idx, idx[valid], pz[valid])
        ty = M_os[sl, 1] - ((pz - center_os[2]) * F_os[sl, 0] - (px - center_os[0]) * F_os[sl, 2])
        ty[~valid] = 0.0

        mid_idx_m = min(int(round(((s + e) // 2) * dyn['frame_rate'] / fs_a)), dyn['nframes'] - 1)
        # In OpenSim coordinates, Y (index 1) is vertical upward!
        if l_mid[mid_idx_m, 1] < r_mid[mid_idx_m, 1]:
            l_F[sl] = F_os[sl]
            l_P[sl] = np.column_stack([px, py, pz])
            l_T[sl, 1] = ty
            n_left += 1
        else:
            r_F[sl] = F_os[sl]
            r_P[sl] = np.column_stack([px, py, pz])
            r_T[sl, 1] = ty
            n_right += 1

    write_grf_mot(out_grf_mot_path, time_a, r_F, r_P, r_T, l_F, l_P, l_T)
    return {
        'n_left': n_left,
        'n_right': n_right,
        'missing_bony_pct': missing_pct,
        'mean_Fz_N': float(F_lab[:, 2].mean()),
        'peak_Fy_N': float(max(r_F[:, 1].max(), l_F[:, 1].max())),
    }
