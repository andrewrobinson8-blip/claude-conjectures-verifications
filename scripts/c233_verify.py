from pathlib import Path
#!/usr/bin/env python3
"""
Independent Re-Measurement & Adversarial Red-Team Verification of Claude Conjecture #233:
"Magnetic fields from neuronal currents may directly shift MRI phase during human sleep slow waves"

Modules:
  1. First-Principles Biophysical & Electromagnetic Physics Audit
     - Exact Larmor conversion (TE=36 ms in ds005127; TE=14/34.13/54.26 ms in ds008792)
     - Forward Biot-Savart / cortical dipole-sheet neuronal Delta-Bz vs 3T confounders
     - Faraday induction in EEG leads from sub-10 um head micro-movements in 3T B0
     - Theoretical phase SNR & averaging math over 39 h / 64 h of NREM sleep
  2. Direct Raw-Data Re-Measurement & Adversarial Red-Teaming on OpenNeuro ds005127
     (sub-00086_ses-2_acq-20170208T2347 & sub-00078_ses-1_acq-20170307T2358)
     - Empirical phase noise, respiratory B0 shift, head-motion phase/magnitude coupling
     - Exact slice-timing verification from respiratory phase across 50 slices
     - Frontal EEG slow-wave (0.5-2 Hz) alignment to exact slice timestamps (R128 triggers)
     - Biot-Savart frontal dipole forward model (Bz sensed vs Bx/By unsensed)
     - Attack 1: Tissue-compartment specificity (Frontal GM vs WM vs CSF/ventricles vs high-gradB0 edges)
     - Attack 2: Sub-TR Lag / Causality Cross-Correlation (-18 s to +18 s) for Phase vs Magnitude
     - Attack 3: Confounder Mediation (6-DOF motion, global linear phase gradients g0/gx/gy/gz,
                 respiration, cardiac, EOG E1/E2, EMG, ECG)
     - Attack 4: Motion/Respiration Phase-vs-Magnitude Specificity Mimicry Test
  3. Direct Multi-Echo TE-Scaling & Button-Press Control on OpenNeuro ds008792
     (sub-001_ses-1_task-VOB_acq-ME: echo-1 14.0ms, echo-2 34.13ms, echo-3 54.26ms)
"""

import json
import math
import os
import sys
import numpy as np
import nibabel as nib
from scipy import signal, stats

DATA_DIR = str(Path(__file__).resolve().parent.parent / "data" / "c233")
sys.path.insert(0, f"{DATA_DIR}/code")
from jadz_io.read_data import read_data

GAMMA = 2.6752218744e8  # rad / (s * T), proton gyromagnetic ratio
MU0 = 4.0 * math.pi * 1e-7


# ==============================================================================
# MODULE 1: FIRST-PRINCIPLES BIOPHYSICAL & ELECTROMAGNETIC AUDIT
# ==============================================================================
def run_physics_audit():
    print("=" * 80)
    print("MODULE 1: FIRST-PRINCIPLES BIOPHYSICAL & ELECTROMAGNETIC PHYSICS AUDIT")
    print("=" * 80)

    te_sleep = 0.036  # ds005127 exact EchoTime from JSON
    k_sleep = GAMMA * te_sleep  # rad / T
    print(f"Proton gyromagnetic ratio gamma = {GAMMA:.6e} rad/(s*T) ({GAMMA/(2*math.pi)/1e6:.4f} MHz/T)")
    print(f"ds005127 TE = {te_sleep*1e3:.1f} ms -> gamma*TE = {k_sleep*1e-9*1e3:.4f} mrad/nT ({math.degrees(k_sleep*1e-9):.4f} deg/nT)")
    print(f"  => 1.0 mrad phase shift = {1e-3 / k_sleep * 1e9:.4f} nT ({1e-3 / k_sleep * 1e12:.1f} pT)")
    print(f"  => 0.1 mrad phase shift = {1e-4 / k_sleep * 1e9:.4f} nT ({1e-4 / k_sleep * 1e12:.1f} pT)")

    # Multi-echo ds008792
    tes_vob = [0.014, 0.03413, 0.05426]
    print("\nds008792 Multi-Echo VOB TEs:", [round(t*1e3, 2) for t in tes_vob], "ms")
    for i, te in enumerate(tes_vob, 1):
        print(f"  echo-{i} (TE={te*1e3:5.2f} ms): gamma*TE = {GAMMA*te*1e-6:.3f} mrad/nT (ratio to echo-1 = {te/tes_vob[0]:.3f})")

    # Neuronal Biot-Savart estimates
    print("\n--- Neuronal Magnetic Field Estimates (Human Sleep Slow Wave) ---")
    print("A. Equivalent frontal current dipole Q (Biot-Savart B = (mu0/4pi) * Q / r^2):")
    for Q_nAm in [50, 100, 300]:
        Q = Q_nAm * 1e-9
        vals = []
        for r_cm in [1.0, 2.0, 3.0, 5.0]:
            r = r_cm * 1e-2
            B_nT = (MU0 / (4 * math.pi)) * Q / (r ** 2) * 1e9
            phi_mrad = B_nT * 1e-9 * k_sleep * 1e3
            vals.append(f"r={r_cm:.0f}cm: {B_nT:.4f} nT ({phi_mrad:.3f} mrad)")
        print(f"  Q={Q_nAm:3d} nA*m -> " + " | ".join(vals))

    print("\nB. Cortical sulcus wall dipole sheet (Murakami & Okada ceiling q = 0.2-1.0 nA*m/mm^2):")
    # Boundary ribbon B ~ (mu0 * q / (2*pi)) * ln(L/d)
    for q_nAm_mm2 in [0.2, 0.5, 1.0]:
        q_Am = q_nAm_mm2 * 1e-9 / 1e-6  # A/m
        B_edge_nT = (MU0 * q_Am / (2 * math.pi)) * math.log(10.0 / 2.5) * 1e9
        phi_mrad = B_edge_nT * 1e-9 * k_sleep * 1e3
        print(f"  q={q_nAm_mm2:.1f} nA*m/mm^2 -> sulcal-edge B ~ {B_edge_nT:.4f} nT ({phi_mrad:.3f} mrad at TE=36ms)")

    print("\nC. Order-of-magnitude comparison with 3T MRI phase noise & confounders (TE=36ms):")
    # 1. Thermal phase noise
    for tsnr in [30, 50, 100]:
        sigma_phi_mrad = 1000.0 / tsnr
        sigma_B_nT = sigma_phi_mrad * 1e-3 / k_sleep * 1e9
        print(f"  Thermal phase noise (tSNR={tsnr:3d}): {sigma_phi_mrad:6.1f} mrad/TR = {sigma_B_nT:6.2f} nT/TR")
    # 2. Respiration B0 shift
    for df_hz in [1.0, 3.0, 5.0]:
        B_nT = df_hz / (GAMMA / (2 * math.pi)) * 1e9
        phi_mrad = 2 * math.pi * df_hz * te_sleep * 1e3
        print(f"  Respiration B0 shift ({df_hz:.0f} Hz): {phi_mrad:6.1f} mrad = {B_nT:6.1f} nT  ({B_nT/0.1:.0f}x a 0.1 nT neuronal signal)")
    # 3. Head micro-motion + Faraday induction in 3T EEG leads
    print("\nD. Faraday Induction + Static-B0-Gradient Phase Shift from Sub-100 um Head Micro-Movement at 3T:")
    B0 = 3.0
    A_loop = 0.01  # 100 cm^2 typical EEG wire loop area (10 cm x 10 cm)
    R_head = 0.08  # 8 cm pivot radius
    f_sw = 1.0     # 1 Hz slow-wave frequency
    for dx_um in [5, 10, 50, 100]:
        dx_m = dx_um * 1e-6
        dtheta = dx_m / R_head  # rad
        emf_uV = B0 * A_loop * (2 * math.pi * f_sw) * dtheta * 1e6
        # Static B0 gradient near frontal cortex/sinus: 10-50 Hz/cm = 1000-5000 Hz/m
        df_low = 1000.0 * dx_m
        df_high = 5000.0 * dx_m
        phi_low_mrad = 2 * math.pi * df_low * te_sleep * 1e3
        phi_high_mrad = 2 * math.pi * df_high * te_sleep * 1e3
        print(f"  Head motion dx={dx_um:3d} um (dtheta={math.degrees(dtheta):.4f} deg) at 1 Hz:"
              f" EEG Faraday EMF = {emf_uV:6.1f} uV | MRI dPhi (10-50 Hz/cm) = {phi_low_mrad:.2f}-{phi_high_mrad:.2f} mrad"
              f" ({phi_low_mrad/(k_sleep*1e-6):.2f}-{phi_high_mrad/(k_sleep*1e-6):.2f} nT)")

    # 4. Statistical power check for 39 h (46,800 TRs)
    print("\nE. Averaging / Statistical Power Check:")
    n_tr_39h = 39 * 3600 / 3.0  # 46,800 TRs
    n_vox_frontal = 2000  # ~2000 voxels in frontal cortex
    # Effective independent voxels (accounting for spatial smoothness ~3x3x3) ~ 200
    for n_indep_vox in [1, 100, 500]:
        sigma_single = 20.0  # mrad per voxel per TR (tSNR=50)
        se_mean = sigma_single / math.sqrt(n_tr_39h * n_indep_vox)
        print(f"  39h (N_TR={int(n_tr_39h)}, N_indep_vox={n_indep_vox:3d}, sigma=20 mrad): SE = {se_mean:.5f} mrad ({se_mean/(k_sleep*1e-6):.5f} nT)")


# ==============================================================================
# HELPERS FOR ds005127 LOADING
# ==============================================================================
def load_brainvision_eeg(rdir):
    vhdr_path = f"{rdir}/eeg.vhdr"
    vmrk_path = f"{rdir}/eeg.vmrk"
    dat_path = f"{rdir}/eeg.dat"

    ch_names = []
    n_ch = None
    n_pts = None
    dt_us = None
    orientation = "VECTORIZED"
    in_ch = False
    for line in open(vhdr_path):
        s = line.strip()
        if s.startswith("NumberOfChannels="):
            n_ch = int(s.split("=")[1])
        elif s.startswith("DataPoints="):
            n_pts = int(s.split("=")[1])
        elif s.startswith("SamplingInterval="):
            dt_us = float(s.split("=")[1])
        elif s.startswith("DataOrientation="):
            orientation = s.split("=")[1]
        elif s == "[Channel Infos]":
            in_ch = True
            continue
        elif s.startswith("[") and in_ch:
            in_ch = False
        elif in_ch and s.startswith("Ch"):
            ch_names.append(s.split("=")[1].split(",")[0])

    fs = 1e6 / dt_us
    raw = np.fromfile(dat_path, dtype="<f4")
    if orientation == "VECTORIZED":
        data = raw.reshape(n_ch, n_pts)
    else:
        data = raw.reshape(n_pts, n_ch).T

    # Parse R128 volume triggers and R-peaks
    r128_samples = []
    rpeak_samples = []
    for line in open(vmrk_path):
        s = line.strip()
        if s.startswith("Mk"):
            parts = s.split("=", 1)[1].split(",")
            if len(parts) >= 3:
                mtype, mdesc, pos = parts[0], parts[1], int(parts[2]) - 1  # 1-based -> 0-based
                if mtype == "Response" and mdesc == "R128":
                    r128_samples.append(pos)
                elif mtype == "Pulse Artifact" and mdesc == "R":
                    rpeak_samples.append(pos)

    return data, fs, ch_names, np.array(r128_samples), np.array(rpeak_samples)


def load_sleep_stages_per_tr(rdir, n_vols, tr=3.0):
    """Map 30-s AASM epochs (aligned via MRIon) to each MRI volume."""
    epochs = []
    for line in open(f"{rdir}/sleep_score.txt"):
        cols = line.split()
        if len(cols) < 4 or not cols[1].isdigit():
            continue
        c2, c3, mri_on = int(cols[1]), int(cols[2]), float(cols[3])
        if c2 == 6 and c3 == 0:
            st = "W"
        elif c2 == 4 and c3 == 0:
            st = "N1"
        elif c2 == 3 and c3 == 0:
            st = "N2"
        elif c2 in (1, 2) and c3 == 0:
            st = "N3"
        elif c2 == 4 and c3 == 1:
            st = "R"
        else:
            st = "U"
        epochs.append((st, mri_on))

    # Build MRI time intervals from epochs with mri_on > 0
    tr_stages = ["U"] * n_vols
    t_mri = 0.0
    started = False
    for st, mri_on in epochs:
        if mri_on <= 0 and not started:
            continue
        if mri_on > 0:
            started = True
            dur = 30.0 * mri_on
            t_end = t_mri + dur
            v0 = int(round(t_mri / tr))
            v1 = min(n_vols, int(round(t_end / tr)))
            for v in range(max(0, v0), v1):
                tr_stages[v] = st
            t_mri = t_end
        elif started:
            break
    return np.array(tr_stages)


def bandpass(x, fs, lo, hi, order=3):
    sos = signal.butter(order, [lo, hi], btype="bandpass", fs=fs, output="sos")
    return signal.sosfiltfilt(sos, x, axis=-1)


def biot_savart_dipole_field(coords_mm, r0_mm, q_vec):
    """
    Compute (Bx, By, Bz) in Tesla for a current dipole q_vec (A*m) at r0_mm,
    evaluated at voxel coordinates coords_mm (..., 3) in mm.
    """
    R_m = (coords_mm - r0_mm) * 1e-3  # meters
    r2 = np.sum(R_m ** 2, axis=-1, keepdims=True)
    # Regularize r < 10 mm to avoid singularity
    r_reg = np.sqrt(np.maximum(r2, 0.010 ** 2))
    # q x R
    q_cross_R = np.cross(q_vec, R_m)
    B = (MU0 / (4.0 * math.pi)) * q_cross_R / (r_reg ** 3)
    return B  # (..., 3) in Tesla


# ==============================================================================
# MODULE 2: DIRECT RAW-DATA RE-MEASUREMENT & RED-TEAMING ON ds005127
# ==============================================================================
def analyze_ds005127_run(run_name):
    print("\n" + "=" * 80)
    print(f"MODULE 2: REAL-DATA RE-MEASUREMENT & RED-TEAMING — {run_name}")
    print("=" * 80)
    rdir = f"{DATA_DIR}/{run_name}"

    # 1. Load complex MRI
    img = nib.load(f"{rdir}/bold_complex.nii.gz")
    Z = np.asarray(img.dataobj, dtype=np.complex64)  # (X, Y, Z, T)
    nx, ny, nz, nt = Z.shape
    tr = float(img.header.get_zooms()[3])
    te = 0.036
    try:
        raw_j = open(f"{rdir}/bold_complex.json").read().replace("\\", "/")
        te = float(json.loads(raw_j)["EchoTime"])
    except Exception:
        pass
    k_rad_per_nT = GAMMA * te * 1e-9  # rad/nT
    affine = img.affine
    print(f"MRI shape: {Z.shape}, TR={tr}s, TE={te*1e3:.1f}ms, slice_code={img.header['slice_code']}")

    # Compute mean complex image & temporal phase relative to mean (avoids spatial wrapping!)
    mag = np.abs(Z)
    mean_mag = np.mean(mag, axis=-1)
    # Normalize each voxel's complex mean phase out: dphi = angle(Z * conj(mean_Z))
    # First remove per-TR global complex phase offset only? NO, keep raw dphi first so we can measure global B0 too!
    mean_Z = np.mean(Z, axis=-1, keepdims=True)
    dphi = np.angle(Z * np.conj(mean_Z)).astype(np.float32)  # radians, centered near 0
    # Unwrap along time per voxel for voxels where respiration/drift causes wraps
    dphi = np.unwrap(dphi, axis=-1).astype(np.float32)
    # Relative magnitude change dM / M0
    dmag_rel = (mag - mean_mag[..., None]) / np.maximum(mean_mag[..., None], 1e-6)

    # Voxel world coordinates (RAS mm: X=Right, Y=Anterior, Z=Superior)
    ii, jj, kk = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    ijk = np.stack([ii, jj, kk, np.ones_like(ii)], axis=-1)  # (nx,ny,nz,4)
    xyz_mm = np.einsum("ab,...b->...a", affine, ijk)[..., :3].astype(np.float32)

    # Tissue / Compartment Masks from magnitude & static phase gradient
    # Brain mask via Otsu-like threshold on mean_mag
    p95 = np.percentile(mean_mag[mean_mag > 0], 95)
    brain_mask = mean_mag > (0.18 * p95)
    # Remove outer air, keep largest connected-ish core
    # Estimate tSNR and temporal phase std
    mag_detrend = signal.detrend(mag, axis=-1)
    tsnr = mean_mag / np.maximum(np.std(mag_detrend, axis=-1), 1e-6)
    phase_detrend = signal.detrend(dphi, axis=-1)
    phase_std_mrad = np.std(phase_detrend, axis=-1) * 1e3

    # Static spatial phase gradient |grad(phi_0)| from mean_Z (using complex neighbors to avoid wrap!)
    gx0 = np.zeros((nx, ny, nz), dtype=np.float32)
    gy0 = np.zeros((nx, ny, nz), dtype=np.float32)
    gz0 = np.zeros((nx, ny, nz), dtype=np.float32)
    mZ = mean_Z[..., 0]
    gx0[1:-1] = np.angle(mZ[2:] * np.conj(mZ[:-2])) / 2.0
    gy0[:, 1:-1] = np.angle(mZ[:, 2:] * np.conj(mZ[:, :-2])) / 2.0
    gz0[:, :, 1:-1] = np.angle(mZ[:, :, 2:] * np.conj(mZ[:, :, :-2])) / 2.0
    static_grad_phi = np.sqrt(gx0**2 + gy0**2 + gz0**2)  # rad/voxel

    # Define tissue masks using brain coordinates + intensity + static B0 gradient:
    # (a) Brain core (eroded by 2 voxels to avoid edges)
    from scipy.ndimage import binary_erosion, binary_dilation
    brain_eroded = binary_erosion(brain_mask, iterations=2)
    brain_rim = brain_mask & (~brain_eroded)
    # (b) High static B0 gradient (frontal sinus / air-tissue interfaces, top 15% of static_grad_phi inside brain)
    grad_thresh = np.percentile(static_grad_phi[brain_mask], 85)
    high_grad_mask = brain_mask & (static_grad_phi >= grad_thresh)
    # (c) Bright CSF / ventricles (T2*-weighted EPI at TE=36ms, FA=90: CSF has very high mean_mag! Top 10% inside central brain)
    mag_p90 = np.percentile(mean_mag[brain_eroded], 90)
    mag_p35 = np.percentile(mean_mag[brain_eroded], 35)
    mag_p70 = np.percentile(mean_mag[brain_eroded], 70)
    # Central box for ventricles (|X|<25, -35<Y<25, 0<Z<35 mm)
    bc = xyz_mm[brain_mask].mean(axis=0)
    xr = xyz_mm[..., 0] - bc[0]
    yr = xyz_mm[..., 1] - bc[1]
    zr = xyz_mm[..., 2] - bc[2]
    central_box = (np.abs(xr) < 25) & (yr > -35) & (yr < 25) & (zr > -10) & (zr < 30)
    csf_vent_mask = brain_eroded & central_box & (mean_mag >= np.percentile(mean_mag[brain_eroded & central_box], 80))
    wm_mask = binary_erosion(brain_mask, iterations=4) & (mean_mag < mag_p70) & (mean_mag > mag_p35) & (~csf_vent_mask) & (~high_grad_mask)
    frontal_gm_mask = brain_mask & (yr > 25.0) & (zr > -10.0) & (~binary_erosion(brain_mask, iterations=4)) & (~high_grad_mask)
    occip_gm_mask = brain_mask & (yr < -35.0) & (~binary_erosion(brain_mask, iterations=4)) & (~high_grad_mask)
    # (g) Outside-brain air background
    air_mask = ~binary_dilation(brain_mask, iterations=4)

    print(f"Voxel counts: Brain={brain_mask.sum()}, FrontalGM={frontal_gm_mask.sum()}, OccipGM={occip_gm_mask.sum()}, "
          f"DeepWM={wm_mask.sum()}, CSF/Vent={csf_vent_mask.sum()}, HighGradB0={high_grad_mask.sum()}, Rim={brain_rim.sum()}")
    print(f"Median tSNR: Brain={np.median(tsnr[brain_mask]):.1f}, FrontalGM={np.median(tsnr[frontal_gm_mask]):.1f}, "
          f"WM={np.median(tsnr[wm_mask]):.1f}, CSF={np.median(tsnr[csf_vent_mask]):.1f}")
    print(f"Median phase temporal std (mrad / nT): "
          f"Brain={np.median(phase_std_mrad[brain_mask]):.1f} mrad ({np.median(phase_std_mrad[brain_mask])/(k_rad_per_nT*1e3):.2f} nT) | "
          f"FrontalGM={np.median(phase_std_mrad[frontal_gm_mask]):.1f} mrad | "
          f"WM={np.median(phase_std_mrad[wm_mask]):.1f} mrad | "
          f"HighGradB0={np.median(phase_std_mrad[high_grad_mask]):.1f} mrad")

    # 2. Load EEG, sleep stages, motion, physio
    eeg, fs, ch_names, r128, rpeaks = load_brainvision_eeg(rdir)
    stages = load_sleep_stages_per_tr(rdir, nt, tr=tr)
    mot = np.loadtxt(f"{rdir}/motion.1D")  # (nt, 6)
    p_data, _ = read_data(f"{rdir}/physio.svd")
    pdict = p_data[0]
    resp_peaks = np.asarray(pdict["RESP_TIME"], dtype=float)
    resp_valleys = np.asarray(pdict["RESP_TIME_VALLEY"], dtype=float)
    card_peaks = np.asarray(pdict["CARD_TIME"], dtype=float)

    # Check alignment of R128 triggers
    r128_used = r128[:nt]
    tr_eeg_diffs = np.diff(r128_used) / fs
    print(f"EEG: {eeg.shape} at {fs:.1f} Hz | R128 triggers={len(r128)} (used {len(r128_used)}), "
          f"TR_eeg mean={tr_eeg_diffs.mean():.5f}s std={tr_eeg_diffs.std()*1e3:.3f}ms")
    stage_counts = {s: int(np.sum(stages == s)) for s in ["W", "N1", "N2", "N3", "R", "U"]}
    nrem_mask = (stages == "N2") | (stages == "N3")
    print(f"Sleep stages (TRs): {stage_counts} -> N2+N3 = {nrem_mask.sum()} TRs ({nrem_mask.sum()*tr/60:.2f} min)")

    # 3. Empirically verify slice timing using respiration!
    # Build continuous respiratory phase sin/cos at any MRI time t (seconds from first volume start)
    # Build piecewise linear respiratory phase (0 at valley, pi at peak)
    def eval_resp_signal(t_sec):
        # Simple cosine of respiratory phase interpolated between peaks
        idx = np.searchsorted(resp_peaks, t_sec) - 1
        idx = np.clip(idx, 0, len(resp_peaks) - 2)
        t0 = resp_peaks[idx]
        t1 = resp_peaks[idx + 1]
        frac = np.clip((t_sec - t0) / np.maximum(t1 - t0, 0.1), 0.0, 1.0)
        return np.cos(2.0 * math.pi * frac), np.sin(2.0 * math.pi * frac)

    # Test slice_code=5 (Siemens interleaved even: odd slices 1,3,5,...,49 then even 0,2,4,...,48)
    # vs sequential ascending (0,1,...,49) vs interleaved odd-first (0,2,...,48,1,3,...,49)
    slice_orders = {
        "alt_inc2_code5 (1,3..49,0,2..48)": np.concatenate([np.arange(1, nz, 2), np.arange(0, nz, 2)]),
        "alt_inc1 (0,2..48,1,3..49)": np.concatenate([np.arange(0, nz, 2), np.arange(1, nz, 2)]),
        "seq_asc (0,1..49)": np.arange(nz),
        "seq_desc (49..0)": np.arange(nz - 1, -1, -1),
    }
    # Per-slice brain-mean phase timecourse (high-pass > 0.03 Hz to remove slow scanner drift)
    slice_mean_phi = np.zeros((nz, nt), dtype=np.float64)
    slice_brain_cnt = np.zeros(nz, dtype=int)
    for z in range(nz):
        m = brain_mask[:, :, z]
        slice_brain_cnt[z] = m.sum()
        if m.sum() > 50:
            ts = np.mean(dphi[:, :, z, :][m], axis=0)
            slice_mean_phi[z] = signal.detrend(ts)
    valid_z = np.where(slice_brain_cnt > 200)[0]

    print("\n--- Empirical Slice-Timing Verification via Respiratory B0 Shift ---")
    best_order_name = None
    best_r2 = -1.0
    best_slice_times = None
    for oname, order in slice_orders.items():
        st = np.zeros(nz)
        for rank, z in enumerate(order):
            st[z] = rank * (tr / nz)
        r2s = []
        resp_amps_mrad = []
        for z in valid_z:
            t_z = np.arange(nt) * tr + st[z]
            c_r, s_r = eval_resp_signal(t_z)
            X = np.column_stack([c_r, s_r, np.ones(nt)])
            beta, _, _, _ = np.linalg.lstsq(X, slice_mean_phi[z], rcond=None)
            pred = X @ beta
            ss_res = np.sum((slice_mean_phi[z] - pred) ** 2)
            ss_tot = np.sum((slice_mean_phi[z] - slice_mean_phi[z].mean()) ** 2)
            r2s.append(1.0 - ss_res / max(ss_tot, 1e-12))
            resp_amps_mrad.append(math.hypot(beta[0], beta[1]) * 1e3)
        mean_r2 = float(np.mean(r2s))
        mean_amp = float(np.mean(resp_amps_mrad))
        print(f"  {oname:35s}: mean R^2 = {mean_r2:.4f}, mean resp B0 amplitude = {mean_amp:.2f} mrad ({mean_amp/(k_rad_per_nT*1e3):.2f} nT)")
        if mean_r2 > best_r2:
            best_r2 = mean_r2
            best_order_name = oname
            best_slice_times = st
    print(f"  => EMPIRICALLY CONFIRMED SLICE ORDER: {best_order_name} (R^2={best_r2:.4f})")

    # 4. Compute per-TR global linear phase field decomposition: phi(x,y,z,t) = g0 + gx*x + gy*y + gz*z + residual
    # (Remember Conjecture #233: "A much larger movement-like phase gradient tracked the waves"!)
    bm_idx = np.where(brain_mask)
    X_lin = np.column_stack([
        np.ones(len(bm_idx[0])),
        (xyz_mm[bm_idx][:, 0] - xyz_mm[bm_idx][:, 0].mean()) / 100.0,  # per 10 cm (m*10)
        (xyz_mm[bm_idx][:, 1] - xyz_mm[bm_idx][:, 1].mean()) / 100.0,
        (xyz_mm[bm_idx][:, 2] - xyz_mm[bm_idx][:, 2].mean()) / 100.0,
    ])  # (Nvox, 4)
    Phi_brain = dphi[bm_idx]  # (Nvox, nt)
    # Solve (X'X)^-1 X' Phi for all TRs at once
    pinv_X = np.linalg.pinv(X_lin)
    G_lin = pinv_X @ Phi_brain  # (4, nt): g0 (rad), gx, gy, gz (rad per 10 cm)
    # Also do per-TR magnitude linear gradient
    Mag_brain = dmag_rel[bm_idx]
    M_lin = pinv_X @ Mag_brain  # (4, nt)

    # 5. MOTION -> PHASE vs MAGNITUDE SPECIFICITY MIMICRY TEST (ATTACK 4)
    print("\n--- ATTACK 4: REAL MOTION & RESPIRATION -> PHASE vs MAGNITUDE SPECIFICITY ---")
    # Regress brain voxel phase (detrended) and magnitude (detrended) on 6-DOF motion!
    mot_dt = signal.detrend(mot, axis=0)
    mot_z = (mot_dt - mot_dt.mean(axis=0)) / np.maximum(mot_dt.std(axis=0), 1e-9)
    # Variance explained R^2 of global phase gradients vs global magnitude by 6-DOF motion
    for idx_g, gname in enumerate(["g0 (global B0)", "gx (L-R grad)", "gy (A-P grad)", "gz (I-S grad)"]):
        y_phi = signal.detrend(G_lin[idx_g])
        b_p, _, _, _ = np.linalg.lstsq(mot_z, y_phi, rcond=None)
        r2_p = 1.0 - np.var(y_phi - mot_z @ b_p) / max(np.var(y_phi), 1e-12)
        y_mag = signal.detrend(M_lin[idx_g])
        b_m, _, _, _ = np.linalg.lstsq(mot_z, y_mag, rcond=None)
        r2_m = 1.0 - np.var(y_mag - mot_z @ b_m) / max(np.var(y_mag), 1e-12)
        print(f"  {gname:16s}: R^2 explained by 6-DOF motion -> PHASE={r2_p:.4f} (std={np.std(y_phi)*1e3:.2f} mrad) | MAG={r2_m:.4f} (std={np.std(y_mag)*100:.3f}%)")

    # Also test: if we project voxelwise motion-predicted phase & magnitude onto a frontal dipole template,
    # what is the Phase vs Magnitude slope ratio?!
    # Build frontal dipole template (at anterior prefrontal cortex, e.g. x=0, y=+45, z=+15 mm)
    # Center of brain in world mm:
    bc = xyz_mm[bm_idx].mean(axis=0)
    r0_frontal = np.array([bc[0], np.percentile(xyz_mm[bm_idx][:, 1], 88), np.percentile(xyz_mm[bm_idx][:, 2], 62)])
    # Dipole oriented anterior-posterior / superior-inferior (typical frontal slow wave dipole perpendicular to frontal pole / ACC)
    # Try two canonical frontal dipole orientations: superior-inferior (0,0,1) and anterior-posterior (0,1,0) and medial-lateral (1,0,0)
    # Wait: for a dipole along Y (anterior-posterior) or X (L-R), Bz is nonzero! For a dipole purely along Z, Bz = 0 (since q x R has z-component q_x R_y - q_y R_x)!
    # A frontal cortical slow wave dipole points radial to frontal pole (~ +Y, anterior) or oblique (+Y, +Z):
    q_front = np.array([0.0, 100e-9, 0.0])  # 100 nA*m along A-P (gives dipole Bz pattern L-R antisymmetric!)
    B_front = biot_savart_dipole_field(xyz_mm, r0_frontal, q_front)  # (nx,ny,nz,3) in Tesla
    phi_pred_100nAm_Bz = B_front[..., 2] * GAMMA * te  # radians for 100 nA*m frontal dipole (sensed Bz)
    phi_pred_100nAm_Bx = B_front[..., 0] * GAMMA * te  # unsensed Bx
    phi_pred_100nAm_By = B_front[..., 1] * GAMMA * te  # unsensed By
    # Also test a L-R (tangential frontal wall) dipole q = (100 nA*m, 0, 0) -> Bz is A-P antisymmetric!
    q_front_LR = np.array([100e-9, 0.0, 0.0])
    B_front_LR = biot_savart_dipole_field(xyz_mm, r0_frontal, q_front_LR)
    phi_pred_LR_Bz = B_front_LR[..., 2] * GAMMA * te

    # Check spatial correlation between linear gradients (motion-like) and Biot-Savart templates!
    for tname, tpl in [("Frontal A-P dipole (Bz)", phi_pred_100nAm_Bz),
                       ("Frontal L-R dipole (Bz)", phi_pred_LR_Bz)]:
        v_tpl = tpl[bm_idx]
        b_lin, _, _, _ = np.linalg.lstsq(X_lin, v_tpl, rcond=None)
        r2_lin = 1.0 - np.var(v_tpl - X_lin @ b_lin) / np.var(v_tpl)
        print(f"  Spatial overlap of {tname} with pure linear phase gradient (g0,gx,gy,gz): R^2 = {r2_lin:.4f}")

    # 6. EXTRACT FRONTAL EEG SLOW WAVES (0.5-2.0 Hz) + NEGATIVE-CONTROL CHANNELS (EOG, ECG, EMG)
    ch_map = {name: i for i, name in enumerate(ch_names)}
    frontal_chs = [ch_map[c] for c in ["Fp1", "Fp2", "F3", "F4", "Fz", "AF3", "AF4", "F1", "F2", "Fpz"] if c in ch_map]
    mastoid_chs = [ch_map[c] for c in ["M1", "M2"] if c in ch_map]
    occip_chs = [ch_map[c] for c in ["POz", "PO3", "PO4", "PO7", "PO8", "P3", "P4", "Pz"] if c in ch_map]
    eog_chs = [ch_map[c] for c in ["E1", "E2"] if c in ch_map]
    ecg_ch = ch_map["ECG"]
    emg_ch = ch_map["EMG"]

    ref = np.mean(eeg[mastoid_chs], axis=0) if mastoid_chs else np.mean(eeg[:60], axis=0)
    eeg_front_raw = np.mean(eeg[frontal_chs], axis=0) - ref
    eeg_occip_raw = np.mean(eeg[occip_chs], axis=0) - ref
    eeg_eog_raw = eeg[eog_chs[0]] - eeg[eog_chs[1]] if len(eog_chs) == 2 else eeg[eog_chs[0]]
    eeg_ecg_raw = eeg[ecg_ch]
    eeg_emg_raw = eeg[emg_ch]

    # Bandpass 0.5-2.0 Hz (classic slow-wave band)
    sw_front = bandpass(eeg_front_raw, fs, 0.5, 2.0)
    sw_occip = bandpass(eeg_occip_raw, fs, 0.5, 2.0)
    sw_eog = bandpass(eeg_eog_raw, fs, 0.5, 2.0)
    sw_ecg = bandpass(eeg_ecg_raw, fs, 0.5, 2.0)
    sw_emg = bandpass(eeg_emg_raw, fs, 0.5, 2.0)
    # Slow-wave envelope / delta power (Hilbert amplitude)
    sw_front_env = np.abs(signal.hilbert(sw_front))

    # Check NREM vs Wake slow-wave amplitude!
    tr_mid_samples = np.clip((r128_used + int(1.5 * fs)).astype(int), 0, eeg.shape[1] - 1)
    # Compute per-TR RMS of frontal slow wave
    sw_rms_tr = np.array([np.sqrt(np.mean(sw_front[max(0, s):min(eeg.shape[1], s + int(tr*fs))]**2)) for s in r128_used])
    print(f"\n--- EEG Slow-Wave (0.5-2 Hz) Amplitude Verification ---")
    for st in ["W", "N1", "N2", "N3"]:
        m = (stages == st)
        if m.sum() > 0:
            print(f"  Stage {st:2s} ({m.sum():3d} TRs): frontal SW RMS = {np.mean(sw_rms_tr[m]):6.2f} uV (95th pct peak = {np.percentile(np.abs(sw_front[np.concatenate([np.arange(r128_used[i], min(eeg.shape[1], r128_used[i]+int(tr*fs))) for i in np.where(m)[0]])]), 95):.1f} uV)")

    # Helper: sample an EEG signal at exact slice times (z, t) with optional lag (seconds)
    def sample_eeg_slice_tr(sig_1d, lag_sec=0.0):
        # Returns (nz, nt) array of EEG value averaged over the 36 ms TE window [t_slice, t_slice + TE] + lag
        # (since MRI phase integrates Bz during [0, TE] after slice excitation!)
        out = np.zeros((nz, nt), dtype=np.float64)
        te_samps = max(1, int(round(te * fs)))
        for z in range(nz):
            s0 = np.round(r128_used + (best_slice_times[z] + lag_sec) * fs).astype(int)
            # Average over [s0, s0 + te_samps]
            acc = np.zeros(nt, dtype=np.float64)
            for k in range(te_samps):
                idx = np.clip(s0 + k, 0, len(sig_1d) - 1)
                acc += sig_1d[idx]
            out[z] = acc / te_samps
        return out

    # 7. ATTACK 3A: DOES FRONTAL EEG SLOW-WAVE CORRELATE WITH HEAD MOTION, RESPIRATION, EOG, OR LINEAR PHASE GRADIENTS?
    print("\n--- ATTACK 3: CONFOUNDER COUPLING WITH FRONTAL SLOW WAVES (NREM N2+N3 TRs) ---")
    # Sample EEG at volume mid-time and compare with 6-DOF motion, framewise displacement, respiration, EOG, global phase gradients
    nrem_idx = np.where(nrem_mask)[0]
    sw_slice_0 = sample_eeg_slice_tr(sw_front, lag_sec=0.0)  # (nz, nt)
    sw_vol_mean = np.mean(sw_slice_0[valid_z], axis=0)
    sw_rms_nrem = sw_rms_tr[nrem_idx]
    fd = np.sum(np.abs(np.diff(mot, axis=0, prepend=mot[:1])), axis=1)  # approx FD

    # Correlations of SW instantaneous value AND SW RMS envelope with motion & global phase gradients during NREM
    for label, x_vec in [("Frontal SW (instantaneous, uV)", sw_vol_mean[nrem_idx]),
                         ("Frontal SW RMS envelope (uV)", sw_rms_nrem)]:
        print(f"  Correlations with {label}:")
        for col in range(6):
            r, p = stats.pearsonr(x_vec, signal.detrend(mot[nrem_idx, col]))
            if abs(r) > 0.12 or col in (0, 3):
                print(f"    motion col-{col}: r={r:+.4f} (p={p:.3g})")
        r_fd, p_fd = stats.pearsonr(x_vec, fd[nrem_idx])
        print(f"    Framewise Disp (FD): r={r_fd:+.4f} (p={p_fd:.3g})")
        for idx_g, gname in enumerate(["g0 (global B0)", "gx (L-R grad)", "gy (A-P grad)", "gz (I-S grad)"]):
            r_g, p_g = stats.pearsonr(x_vec, signal.detrend(G_lin[idx_g, nrem_idx]))
            slope_g = np.cov(x_vec, signal.detrend(G_lin[idx_g, nrem_idx]))[0, 1] / max(np.var(x_vec), 1e-12)
            # Express slope per 100 uV slow wave in mrad
            print(f"    {gname:16s}: r={r_g:+.4f} (p={p_g:.3g}), slope = {slope_g*100*1e3:+.3f} mrad / 100 uV")

    # Correlation between Frontal SW and EOG / ECG / EMG at 250 Hz during NREM
    nrem_eeg_samples = np.concatenate([np.arange(r128_used[i], min(eeg.shape[1], r128_used[i] + int(tr*fs))) for i in nrem_idx])
    print("  250-Hz NREM correlation of Frontal SW (0.5-2 Hz) with non-frontal/artifact channels:")
    for cname, csig in [("Occipital (0.5-2Hz)", sw_occip), ("EOG E1-E2 (0.5-2Hz)", sw_eog),
                        ("ECG (0.5-2Hz)", sw_ecg), ("EMG (0.5-2Hz)", sw_emg)]:
        r_c, _ = stats.pearsonr(sw_front[nrem_eeg_samples], csig[nrem_eeg_samples])
        print(f"    {cname:22s}: r = {r_c:+.4f}")

    # 8. ATTACK 1 & 2: EXACT SLICE-TIMED VOXELWISE REGRESSION OF MRI PHASE & MAGNITUDE ON FRONTAL EEG SLOW WAVES!
    # Do BOTH:
    #  (A) Raw detrended phase (before removing global/linear gradients)
    #  (B) After removing per-TR global+linear phase gradients (g0, gx, gy, gz) + 6-DOF motion + respiration!
    # Measure:
    #  1. Compartment-specific phase shift (mrad per 100 uV, and RMS across voxels!) in FrontalGM, OccipGM, DeepWM, CSF/Vent, HighGradB0, Rim!
    #  2. Biot-Savart spatial regression slope (measured / predicted, where predicted = 100 nA*m per 100 uV frontal slow wave!)
    #  3. Sub-TR Lag Profile (-15 s to +15 s, step 0.5 s) for BOTH Phase and Magnitude!

    # Prepare cleaned phase & magnitude arrays (detrended + high-pass > 0.01 Hz) on NREM TRs
    # Remove respiration (2 harmonics cos/sin per slice) + 6-DOF motion + linear phase gradients for "CLEAN" version
    print("\n--- ATTACK 1: TISSUE-COMPARTMENT SPECIFICITY OF SLICE-TIMED SW-LOCKED PHASE SHIFT (NREM N2+N3) ---")
    # Compute voxelwise regression slope beta(x,y,z) = cov(dphi, sw_eeg_slice) / var(sw_eeg_slice) in mrad / 100 uV
    def compute_sw_voxel_maps(data_4d, sw_zt, tr_indices, remove_resp_mot=False, remove_lin_grad=False):
        """
        data_4d: (nx, ny, nz, nt)
        sw_zt: (nz, nt) EEG value at each (slice, TR)
        Returns beta_map (nx, ny, nz) in units of data per 100 uV, and t_map.
        """
        sub_t = tr_indices
        n_t = len(sub_t)
        beta_map = np.zeros((nx, ny, nz), dtype=np.float32)
        t_map = np.zeros((nx, ny, nz), dtype=np.float32)

        # Optional per-TR spatial linear detrend inside brain
        arr = data_4d[..., sub_t].copy()
        if remove_lin_grad:
            # Subtract per-TR linear fit inside brain mask
            Y_b = arr[bm_idx]  # (Nvox, n_t)
            coef = pinv_X @ Y_b
            arr[bm_idx] = Y_b - X_lin @ coef

        mot_sub = signal.detrend(mot[sub_t], axis=0)

        for z in range(nz):
            m = brain_mask[:, :, z]
            if m.sum() == 0:
                continue
            y = signal.detrend(arr[:, :, z, :][m], axis=-1)  # (nv, n_t)
            x = sw_zt[z, sub_t] - np.mean(sw_zt[z, sub_t])
            if remove_resp_mot:
                t_z = sub_t * tr + best_slice_times[z]
                cr1, sr1 = eval_resp_signal(t_z)
                cr2 = 2 * cr1**2 - 1
                sr2 = 2 * sr1 * cr1
                C = np.column_stack([np.ones(n_t), cr1, sr1, cr2, sr2, mot_sub])
                # Project out confounds from both y and x (Frisch-Waugh-Lovell)
                Q, _ = np.linalg.qr(C)
                y = y - (y @ Q) @ Q.T
                x = x - Q @ (Q.T @ x)
            denom = np.sum(x ** 2)
            if denom < 1e-12:
                continue
            b = (y @ x) / denom  # per uV
            resid = y - np.outer(b, x)
            df = max(n_t - (12 if remove_resp_mot else 2), 1)
            se = np.sqrt(np.sum(resid ** 2, axis=-1) / df / denom)
            beta_map[:, :, z][m] = b * 100.0  # per 100 uV
            t_map[:, :, z][m] = b / np.maximum(se, 1e-12)
        return beta_map, t_map

    for mode_name, rm_rm, rm_lg in [
        ("RAW (detrended only)", False, False),
        ("CLEAN (resp+6DOF motion regressed)", True, False),
        ("STRICT (resp+motion+linear phase grad removed)", True, True),
    ]:
        b_phi, t_phi = compute_sw_voxel_maps(dphi, sw_slice_0, nrem_idx, remove_resp_mot=rm_rm, remove_lin_grad=rm_lg)
        b_mag, t_mag = compute_sw_voxel_maps(dmag_rel, sw_slice_0, nrem_idx, remove_resp_mot=rm_rm, remove_lin_grad=rm_lg)
        print(f"\n  [{mode_name}]")
        for cname, cmask in [("Frontal GM", frontal_gm_mask), ("Occipital GM", occip_gm_mask),
                             ("Deep WM", wm_mask), ("CSF/Ventricles", csf_vent_mask),
                             ("High-gradB0/Sinus", high_grad_mask), ("Brain Rim", brain_rim)]:
            bp_mrad = b_phi[cmask] * 1e3
            tp = t_phi[cmask]
            bm_pct = b_mag[cmask] * 100.0
            tm = t_mag[cmask]
            # Report mean, RMS, and mean |t| (null for Gaussian t is sqrt(2/pi) = 0.7979)
            print(f"    {cname:18s}: PHASE mean={np.mean(bp_mrad):+6.2f} rms={np.sqrt(np.mean(bp_mrad**2)):6.2f} mrad/100uV, mean|t|={np.mean(np.abs(tp)):.3f} | "
                  f"MAG mean={np.mean(bm_pct):+5.2f}% rms={np.sqrt(np.mean(bm_pct**2)):5.2f}%, mean|t|={np.mean(np.abs(tm)):.3f}")

        # Spatial projection onto Biot-Savart frontal dipole templates (sensed Bz vs unsensed Bx, By)
        # Slope = cov(b_phi, tpl) / var(tpl) inside brain_mask (units: fraction of 100 nA*m dipole per 100 uV!)
        print("    Biot-Savart spatial projection slopes (fraction of 100 nA*m / 100 uV frontal dipole):")
        for tname, tpl in [
            ("Frontal A-P dipole Bz (SENSED)", phi_pred_100nAm_Bz),
            ("Frontal A-P dipole Bx (UNSENSED)", phi_pred_100nAm_Bx),
            ("Frontal A-P dipole By (UNSENSED)", phi_pred_100nAm_By),
            ("Frontal L-R dipole Bz (SENSED)", phi_pred_LR_Bz),
        ]:
            v_b = b_phi[bm_idx]
            v_m = b_mag[bm_idx]
            v_t = tpl[bm_idx]
            vt0 = v_t - v_t.mean()
            slope_p = np.dot(v_b - v_b.mean(), vt0) / max(np.dot(vt0, vt0), 1e-18)
            r_p = np.corrcoef(v_b, v_t)[0, 1]
            r_m = np.corrcoef(v_m, v_t)[0, 1]
            print(f"      {tname:34s}: PHASE slope={slope_p:+8.2f} (r={r_p:+.4f}) | MAG r={r_m:+.4f}")

    # 9. ATTACK 2: SUB-TR LAG / CAUSALITY CROSS-CORRELATION (-15 s to +15 s)
    print("\n--- ATTACK 2: LAG / CAUSALITY CROSS-CORRELATION (-15 s to +15 s, NREM N2+N3) ---")
    print("  Positive lag = MRI follows EEG slow wave (hemodynamic/CSF delay is +3 to +9 s; neuronal Bz MUST peak sharply at lag = 0 s!)")
    lags = np.array([-15, -12, -9, -6, -4, -2, -1, -0.5, 0.0, 0.5, 1, 2, 4, 6, 9, 12, 15], dtype=float)
    # Track: (a) Frontal GM mean phase & RMS |t|, (b) CSF/Ventricle mean phase & magnitude, (c) Global B0 g0 & linear grad, (d) Biot-Savart Bz slope
    print(f"  {'Lag(s)':>7s} | {'FrGM_Phi(mrad)':>14s} {'FrGM_|t|':>8s} | {'WM_|t|':>7s} | {'CSF_Phi':>8s} {'CSF_Mag%':>8s} | {'FrGM_Mag%':>9s} | {'BS_Bz_r':>8s}")
    lag_results = []
    for lag in lags:
        sw_l = sample_eeg_slice_tr(sw_front, lag_sec=-lag)  # lag > 0 means MRI at t vs EEG at t - lag (MRI follows EEG)
        bp, tp = compute_sw_voxel_maps(dphi, sw_l, nrem_idx, remove_resp_mot=True, remove_lin_grad=False)
        bm, tm = compute_sw_voxel_maps(dmag_rel, sw_l, nrem_idx, remove_resp_mot=True, remove_lin_grad=False)
        fr_phi = float(np.mean(bp[frontal_gm_mask]) * 1e3)
        fr_t = float(np.mean(np.abs(tp[frontal_gm_mask])))
        wm_t = float(np.mean(np.abs(tp[wm_mask])))
        csf_phi = float(np.mean(bp[csf_vent_mask]) * 1e3)
        csf_mag = float(np.mean(bm[csf_vent_mask]) * 100.0)
        fr_mag = float(np.mean(bm[frontal_gm_mask]) * 100.0)
        bs_r = float(np.corrcoef(bp[bm_idx], phi_pred_100nAm_Bz[bm_idx])[0, 1])
        print(f"  {lag:+7.1f} | {fr_phi:+14.3f} {fr_t:8.3f} | {wm_t:7.3f} | {csf_phi:+8.3f} {csf_mag:+8.3f} | {fr_mag:+9.3f} | {bs_r:+8.4f}")
        lag_results.append((lag, fr_phi, fr_t, wm_t, csf_phi, csf_mag, fr_mag, bs_r))

    # Also test SLOW-WAVE ENVELOPE (delta power, Fultz et al. 2019 hemodynamic/CSF coupling) across lags -15..+15 s!
    print("\n  Fultz et al. (2019) Slow-Wave ENVELOPE (0.5-2 Hz amplitude) Lag Profile (MRI follows SW envelope at lag > 0):")
    print(f"  {'Lag(s)':>7s} | {'FrGM_Mag%':>10s} {'CSF_Mag%':>10s} | {'FrGM_Phi(mrad)':>14s} {'CSF_Phi(mrad)':>13s} {'WM_Phi(mrad)':>12s}")
    for lag in [-12, -6, -3, 0, 3, 6, 9, 12, 15]:
        env_l = sample_eeg_slice_tr(sw_front_env, lag_sec=-lag)
        bp, _ = compute_sw_voxel_maps(dphi, env_l, nrem_idx, remove_resp_mot=True, remove_lin_grad=False)
        bm, _ = compute_sw_voxel_maps(dmag_rel, env_l, nrem_idx, remove_resp_mot=True, remove_lin_grad=False)
        print(f"  {lag:+7.1f} | {np.mean(bm[frontal_gm_mask])*100:+10.3f} {np.mean(bm[csf_vent_mask])*100:+10.3f} | "
              f"{np.mean(bp[frontal_gm_mask])*1e3:+14.3f} {np.mean(bp[csf_vent_mask])*1e3:+13.3f} {np.mean(bp[wm_mask])*1e3:+12.3f}")


# ==============================================================================
# MODULE 3: MULTI-ECHO TE-SCALING & BUTTON-PRESS CONTROL ON ds008792 (VOB TASK)
# ==============================================================================
def analyze_ds008792_vob_me():
    print("\n" + "=" * 80)
    print("MODULE 3: MULTI-ECHO TE-SCALING & TRIAL-TYPE CONTROL — ds008792 sub-001 VOB ME")
    print("=" * 80)
    vdir = f"{DATA_DIR}/ds008792_sub001_VOB_ME"
    if not os.path.exists(f"{vdir}/e1_phase.nii.gz"):
        print("ds008792 data not found, skipping.")
        return

    j1 = json.load(open(f"{vdir}/e1_phase.json"))
    j2 = json.load(open(f"{vdir}/e2_phase.json"))
    j3 = json.load(open(f"{vdir}/e3_phase.json"))
    tes = np.array([j1["EchoTime"], j2["EchoTime"], j3["EchoTime"]], dtype=float)
    tr = float(j2["RepetitionTime"])
    slice_timing = np.array(j2["SliceTiming"], dtype=float)
    print(f"ds008792 VOB ME: TR={tr}s, TEs={np.round(tes*1e3, 2)} ms, n_slices={len(slice_timing)}, MB={j2.get('MultibandAccelerationFactor')}")

    # Load events.tsv
    events = []
    with open(f"{vdir}/events.tsv") as f:
        hdr = f.readline().strip().split("\t")
        for line in f:
            cols = line.strip().split("\t")
            if len(cols) >= 4:
                rt = float(cols[4]) if cols[4] != "n/a" else np.nan
                events.append((float(cols[0]), cols[2], cols[3], rt))
    onsets_all = np.array([e[0] for e in events])
    types_all = np.array([e[1] for e in events])
    rts_target = np.array([e[3] for e in events if e[1] == "target" and not np.isnan(e[3])])
    print(f"Events: total={len(events)} | frequent(O)={(types_all=='frequent').sum()}, "
          f"target(X)={(types_all=='target').sum()} (RT mean={rts_target.mean():.3f}s, IQR={np.percentile(rts_target,[25,75]).round(3)}s), "
          f"distractor={(types_all=='distractor').sum()}")

    # Load echo-2 magnitude
    img_m2 = nib.load(f"{vdir}/e2_mag.nii.gz")
    mag2 = np.asarray(img_m2.dataobj, dtype=np.float32)
    nx, ny, nz, nt = mag2.shape
    mean_m2 = np.mean(mag2, axis=-1)
    p95 = np.percentile(mean_m2[mean_m2 > 0], 95)
    brain_mask = mean_m2 > (0.18 * p95)
    dmag2 = (mag2 - mean_m2[..., None]) / np.maximum(mean_m2[..., None], 1e-6)
    dmag2_dt = signal.detrend(dmag2, axis=-1).astype(np.float32)

    # World coordinates
    ii, jj, kk = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    ijk = np.stack([ii, jj, kk, np.ones_like(ii)], axis=-1)
    xyz_mm = np.einsum("ab,...b->...a", img_m2.affine, ijk)[..., :3].astype(np.float32)

    # Locate visually activated cortex using canonical BOLD HRF (peak ~4.5 s) convolved with all letter events
    def gamma_hrf(t):
        from scipy.stats import gamma as sp_gamma
        h = sp_gamma.pdf(t, 6.0, scale=1.0) - 0.1667 * sp_gamma.pdf(t, 16.0, scale=1.0)
        return h / max(np.max(h), 1e-9)

    t_hrf = np.arange(0, 24.0, 0.05)
    h_vec = gamma_hrf(t_hrf)
    t_fine = np.arange(0, nt * tr + 5.0, 0.05)
    stim_fine = np.zeros_like(t_fine)
    for ons in onsets_all:
        idx = int(round(ons / 0.05))
        if 0 <= idx < len(stim_fine):
            stim_fine[idx] = 1.0
    bold_fine = np.convolve(stim_fine, h_vec)[:len(t_fine)]

    bold_tmap = np.zeros((nx, ny, nz), dtype=np.float32)
    bold_bmap = np.zeros((nx, ny, nz), dtype=np.float32)
    for z in range(nz):
        m = brain_mask[:, :, z]
        if m.sum() == 0:
            continue
        t_z = np.arange(nt) * tr + slice_timing[z]
        reg = np.interp(t_z, t_fine, bold_fine)
        reg = signal.detrend(reg)
        reg -= reg.mean()
        denom = np.sum(reg ** 2)
        y = dmag2_dt[:, :, z, :][m]
        b = (y @ reg) / denom
        res = y - np.outer(b, reg)
        se = np.sqrt(np.sum(res ** 2, axis=-1) / (nt - 2) / denom)
        bold_bmap[:, :, z][m] = b
        bold_tmap[:, :, z][m] = b / np.maximum(se, 1e-12)

    # Visually activated cortex (posterior Y < -20 mm and bold_t > 4.0) vs non-activated WM/control
    vis_mask = brain_mask & (xyz_mm[..., 1] < -20.0) & (bold_tmap > 4.0)
    vis_strict = brain_mask & (xyz_mm[..., 1] < -20.0) & (bold_tmap > 6.0)
    from scipy.ndimage import binary_erosion
    ctrl_wm = binary_erosion(brain_mask, iterations=4) & (np.abs(bold_tmap) < 1.5)
    print(f"BOLD activation map: vis_mask (t>4, Y<-20) = {vis_mask.sum()} vox, vis_strict (t>6) = {vis_strict.sum()} vox, "
          f"max visual t = {bold_tmap[brain_mask & (xyz_mm[...,1]<-20)].max():.2f}, ctrl_wm = {ctrl_wm.sum()} vox")

    # Spatial gradients of BOLD beta map (for testing sulcal-wall / dipolar opposite-sign phase pattern!)
    gbx, gby, gbz = np.gradient(bold_bmap)

    # Load all 3 echoes of phase and convert to unwrapped temporal phase deviation (rad)
    dphis = []
    for ei, fn in enumerate(["e1_phase.nii.gz", "e2_phase.nii.gz", "e3_phase.nii.gz"]):
        im = nib.load(f"{vdir}/{fn}")
        raw_p = np.asarray(im.dataobj, dtype=np.float32)
        pmin, pmax = float(raw_p.min()), float(raw_p.max())
        # Map Siemens phase [0, 4096] or [-4096, 4096] to [-pi, pi]
        if pmin >= 0 and pmax > 100:
            phi = (raw_p / 4096.0) * 2.0 * math.pi - math.pi
        elif pmin < -100 and pmax > 100:
            phi = (raw_p / 4096.0) * math.pi
        else:
            phi = raw_p
        # Complex temporal demodulation inside brain only to save RAM/time
        # Compute temporal mean unit phasor
        z_c = np.exp(1j * phi).astype(np.complex64)
        mean_z = np.mean(z_c, axis=-1, keepdims=True)
        dp = np.angle(z_c * np.conj(mean_z)).astype(np.float32)
        dp = np.unwrap(dp, axis=-1).astype(np.float32)
        dp = signal.detrend(dp, axis=-1).astype(np.float32)
        # Also remove global per-TR mean phase drift inside brain? Keep BOTH raw and global-removed!
        bm_mean = np.mean(dp[brain_mask], axis=0)  # (nt,)
        dp_grem = dp - bm_mean[None, None, None, :]
        dphis.append((dp, dp_grem))
        print(f"  Echo-{ei+1} (TE={tes[ei]*1e3:5.2f}ms): raw range=[{pmin:.0f}, {pmax:.0f}], "
              f"brain phase std={np.median(np.std(dp[brain_mask], axis=-1))*1e3:.1f} mrad "
              f"(after global B0 removal: {np.median(np.std(dp_grem[brain_mask], axis=-1))*1e3:.1f} mrad)")

    # Event-locked peri-stimulus response in exact time windows using exact SliceTiming!
    # Windows (sec): pre [-0.8, 0.0], fast1 [0.1, 0.4], fast2 [0.1, 0.9], mid [1.0, 2.5], bold [3.0, 6.0]
    windows = [
        ("pre  [-0.8, 0.0]s", -0.8, 0.0),
        ("fast [ 0.1, 0.4]s",  0.1, 0.4),
        ("fast [ 0.1, 0.9]s",  0.1, 0.9),
        ("mid  [ 1.0, 2.5]s",  1.0, 2.5),
        ("BOLD [ 3.0, 6.0]s",  3.0, 6.0),
    ]

    def eval_window_responses(trial_onsets, label):
        print(f"\n--- Event-Locked Response: {label} (N_trials={len(trial_onsets)}) ---")
        # For each slice z, find which (volume t) falls into each window relative to ANY trial onset
        # Build FIR design matrix per slice z for all 5 windows simultaneously (accounts for overlapping trials!)
        # Actually build non-overlapping FIR bins: [-0.8,0], [0.1,0.4], [0.4,0.9], [1.0,2.5], [3.0,6.0], [6.0,9.0]
        # Wait: evaluate each window via exact deconvolution (FIR regression at 0.35s bins? Or direct indicator regression for each window + BOLD nuisance!)
        # Let's do clean 0.35 s FIR deconvolution from -1.05 s to +8.05 s (26 bins) per slice z!
        bin_edges = np.array([-1.0, -0.5, 0.0, 0.1, 0.4, 0.9, 1.5, 2.5, 3.5, 5.0, 6.5, 8.5])
        n_bins = len(bin_edges) - 1
        # Estimate voxelwise FIR beta for mag2 and for all 3 echoes of phase (global-removed AND raw)!
        mag_fir = np.zeros((nx, ny, nz, n_bins), dtype=np.float32)
        phi_fir = [np.zeros((nx, ny, nz, n_bins), dtype=np.float32) for _ in range(3)]
        phi_raw_fir = [np.zeros((nx, ny, nz, n_bins), dtype=np.float32) for _ in range(3)]

        for z in range(nz):
            m = brain_mask[:, :, z]
            if m.sum() == 0:
                continue
            t_z = np.arange(nt) * tr + slice_timing[z]  # (nt,)
            # Build FIR design matrix X_fir (nt, n_bins)
            X_fir = np.zeros((nt, n_bins), dtype=np.float64)
            for ons in trial_onsets:
                dt = t_z - ons
                for b in range(n_bins):
                    hit = (dt >= bin_edges[b]) & (dt < bin_edges[b + 1])
                    X_fir[hit, b] += 1.0
            # Add intercept
            X_full = np.column_stack([X_fir, np.ones(nt)])
            pinv_Xf = np.linalg.pinv(X_full)[:n_bins, :]  # (n_bins, nt)

            mag_fir[:, :, z, :][m] = (dmag2_dt[:, :, z, :][m] @ pinv_Xf.T).astype(np.float32)
            for ei in range(3):
                phi_fir[ei][:, :, z, :][m] = (dphis[ei][1][:, :, z, :][m] @ pinv_Xf.T).astype(np.float32)
                phi_raw_fir[ei][:, :, z, :][m] = (dphis[ei][0][:, :, z, :][m] @ pinv_Xf.T).astype(np.float32)

        # Print bin-by-bin summary in visual cortex (vis_mask) vs control WM + TE linear fit!
        print(f"  {'Bin (s)':>13s} | {'VisMag%':>8s} | {'VisPhi_e1':>9s} {'VisPhi_e2':>9s} {'VisPhi_e3':>9s} (mrad) | "
              f"{'TE_slope':>8s} {'TE_int':>7s} {'R2_TE':>6s} | {'WM_e2':>7s} | {'GradCorr_e1/e2/e3':>21s}")
        for b in range(n_bins):
            bname = f"[{bin_edges[b]:+4.1f},{bin_edges[b+1]:+4.1f}]"
            vmag = float(np.mean(mag_fir[vis_mask, b]) * 100.0)
            vphis = np.array([float(np.mean(phi_fir[ei][vis_mask, b]) * 1e3) for ei in range(3)])
            wm_e2 = float(np.mean(phi_fir[1][ctrl_wm, b]) * 1e3)
            # Linear fit vphis = a + slope * TE_ms (for TE in ms, slope in mrad/ms; true B0 requires a~0!)
            slope, intercept, r_val, _, _ = stats.linregress(tes * 1e3, vphis)
            # Spatial correlation of phase map inside visual cortex with BOLD spatial gradient (proxy for sulcal-wall opposite sign!)
            # Use gradient along B0 (Z) and A-P (Y)
            g_corrs = []
            for ei in range(3):
                p_v = phi_fir[ei][vis_mask, b]
                c_max = max(
                    abs(np.corrcoef(p_v, gbx[vis_mask])[0, 1]),
                    abs(np.corrcoef(p_v, gby[vis_mask])[0, 1]),
                    abs(np.corrcoef(p_v, gbz[vis_mask])[0, 1]),
                )
                g_corrs.append(c_max)
            print(f"  {bname:>13s} | {vmag:+8.3f} | {vphis[0]:+9.2f} {vphis[1]:+9.2f} {vphis[2]:+9.2f}        | "
                  f"{slope:+8.3f} {intercept:+7.2f} {r_val**2:6.3f} | {wm_e2:+7.2f} | {g_corrs[0]:.3f}/{g_corrs[1]:.3f}/{g_corrs[2]:.3f}")

        # Also check GLOBAL brain mean phase (before global removal) — checks whole-brain motion/B0 locked to button press!
        print("  Global brain-mean phase (mrad, raw before global removal) — tests button-press/stimulus-locked head/chest B0 shift:")
        for b in [0, 1, 3, 4, 8]:
            bname = f"[{bin_edges[b]:+4.1f},{bin_edges[b+1]:+4.1f}]"
            gphis = [float(np.mean(phi_raw_fir[ei][brain_mask, b]) * 1e3) for ei in range(3)]
            print(f"    {bname}: e1={gphis[0]:+6.2f}, e2={gphis[1]:+6.2f}, e3={gphis[2]:+6.2f} mrad")

    eval_window_responses(onsets_all, "ALL LETTERS (O + X + distractors)")
    eval_window_responses(onsets_all[types_all == "target"], "TARGET 'X' ONLY (MOTOR BUTTON PRESS @ 0.27-0.42 s!)")
    eval_window_responses(onsets_all[types_all == "frequent"], "FREQUENT 'O' ONLY (NO BUTTON PRESS!)")
    eval_window_responses(onsets_all[types_all == "distractor"], "DISTRACTOR ONLY (NO BUTTON PRESS!)")


if __name__ == "__main__":
    run_physics_audit()
    for run in [
        "sub-00086_ses-2_task-sleep_acq-20170208T2347",
        "sub-00078_ses-1_task-sleep_acq-20170307T2358",
    ]:
        analyze_ds005127_run(run)
    analyze_ds008792_vob_me()

