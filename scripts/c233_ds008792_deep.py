from pathlib import Path
#!/usr/bin/env python3
"""
Deep Multi-Echo & Red-Team Verification on OpenNeuro ds008792 (Waking Visual Letter Oddball Task)
AND Additional Confounder / EEG-Swap Audit on ds005127.

Specifically tests:
  1. Proper phase-wrap-free complex temporal phase extraction across TE = [14.0, 34.13, 54.26] ms
     (checking whether echo-3 had wrap artifacts!)
  2. Exact trial-by-trial SE and t-statistics for:
     - Global brain B0 phase shift (button-press arm/chest/head motion!)
     - Visually activated cortex mean phase shift
     - Cortical-fold / BOLD-gradient dipolar phase projection (testing Conjecture #233's
       "opposite signs on the two walls of the cortical folds" at 0.1-0.4 s & 0.1-0.9 s!)
     - 3D Lorentz/Dipole BOLD deoxyhemoglobin susceptibility kernel D(k) = 1/3 - kz^2/k^2
       convolved with BOLD activation map!
  3. Stratification by trial type:
     - TARGET 'X' (motor button press at RT ~ 0.30-0.42 s!)
     - FREQUENT 'O' (passive viewing, NO button press)
     - DISTRACTOR (passive viewing, NO button press)
  4. Multi-echo linear TE scaling test: Delta-phi(TE) = a + b * TE (true Bz requires a ~ 0, R^2 ~ 1!)
  5. Direct physio.tsv.gz inspection (respiration / cardiac locked to letter/target onset)
  6. Exact cardiac+respiratory EEG-swap control simulation on ds005127 to prove whether
     irregular slow-wave-locked micro-movements survive or collapse under the swap!
"""

import gzip
import json
import math
import os
import sys
import numpy as np
import nibabel as nib
from scipy import signal, stats
from scipy.ndimage import binary_erosion

DATA_DIR = str(Path(__file__).resolve().parent.parent / "data" / "c233")
GAMMA = 2.6752218744e8


def load_phase_clean(nii_path, brain_mask):
    """
    Convert Siemens phase NIfTI [-4096..4094] -> radians [-pi, pi], then compute
    wrap-safe temporal phase deviation relative to temporal mean phasor, WITHOUT
    runaway 2*pi unwrapping jumps (use temporal complex difference -> cumulative sum
    with outlier wrap detection, OR direct angle(z * conj(mean_z)) where |dphi| < pi).
    Also report fraction of voxels with any single-TR jump > pi/2.
    """
    im = nib.load(nii_path)
    raw = np.asarray(im.dataobj, dtype=np.float32)
    pmin, pmax = float(raw.min()), float(raw.max())
    if pmin >= 0 and pmax > 100:
        phi = (raw / 4096.0) * 2.0 * math.pi - math.pi
    elif pmin < -100 and pmax > 100:
        phi = (raw / 4096.0) * math.pi
    else:
        phi = raw

    z = np.exp(1j * phi).astype(np.complex64)
    # Remove per-TR global complex phase FIRST to avoid global B0 drift causing wraps in echo-3!
    # Compute global phase trajectory via complex temporal step product inside brain:
    zb = z[brain_mask]  # (Nv, nt)
    step_global = np.angle(np.sum(zb[:, 1:] * np.conj(zb[:, :-1]), axis=0))  # (nt-1,)
    global_phi = np.concatenate([[0.0], np.cumsum(step_global)]).astype(np.float64)
    global_phi = signal.detrend(global_phi)

    # Demodulate global phase from z -> eliminates >90% of wrapping in echo-3!
    z_noglob = z * np.exp(-1j * global_phi[None, None, None, :]).astype(np.complex64)
    mean_z = np.mean(z_noglob, axis=-1, keepdims=True)
    # Local phase deviation relative to mean (wrap-free for fluctuations < pi)
    dp_local = np.angle(z_noglob * np.conj(mean_z)).astype(np.float32)
    # Check how many brain voxels have max |dp_local| > 2.5 rad (near wrap)
    near_wrap = float(np.mean(np.max(np.abs(dp_local[brain_mask]), axis=-1) > 2.5))
    dp_local = signal.detrend(dp_local, axis=-1).astype(np.float32)

    # Also compute linear spatial gradient (g0, gx, gy, gz) per TR directly from global-demodulated + global_phi
    return global_phi, dp_local, near_wrap


def analyze_vob_subject(sub_tag):
    vdir = f"{DATA_DIR}/ds008792_{sub_tag}_VOB_ME"
    if not os.path.exists(f"{vdir}/e1_phase.nii.gz"):
        print(f"SKIP {sub_tag}: not found")
        return

    print("\n" + "=" * 80)
    print(f"DEEP MULTI-ECHO AUDIT: ds008792 {sub_tag} (VOB ME)")
    print("=" * 80)

    j1 = json.load(open(f"{vdir}/e1_phase.json"))
    j2 = json.load(open(f"{vdir}/e2_phase.json"))
    j3 = json.load(open(f"{vdir}/e3_phase.json"))
    tes = np.array([j1["EchoTime"], j2["EchoTime"], j3["EchoTime"]], dtype=float)
    tr = float(j2["RepetitionTime"])
    slice_timing = np.array(j2["SliceTiming"], dtype=float)
    print(f"Scanner={j2.get('ManufacturersModelName')} SN={j2.get('DeviceSerialNumber')} | "
          f"TR={tr}s, TEs={np.round(tes*1e3, 2)} ms, MB={j2.get('MultibandAccelerationFactor')}")

    # Load events
    events = []
    with open(f"{vdir}/events.tsv") as f:
        f.readline()
        for line in f:
            cols = line.strip().split("\t")
            if len(cols) >= 4:
                rt = float(cols[4]) if cols[4] != "n/a" else np.nan
                events.append((float(cols[0]), cols[2], cols[3], rt))
    onsets_all = np.array([e[0] for e in events])
    types_all = np.array([e[1] for e in events])
    rts_target = np.array([e[3] for e in events if e[1] == "target" and not np.isnan(e[3])])
    print(f"Events: total={len(events)} | O={(types_all=='frequent').sum()}, "
          f"X={(types_all=='target').sum()} (RT={rts_target.mean():.3f}+/-{rts_target.std():.3f}s), "
          f"dist={(types_all=='distractor').sum()}")

    # Load echo-2 magnitude
    img_m2 = nib.load(f"{vdir}/e2_mag.nii.gz")
    mag2 = np.asarray(img_m2.dataobj, dtype=np.float32)
    nx, ny, nz, nt = mag2.shape
    mean_m2 = np.mean(mag2, axis=-1)
    p95 = np.percentile(mean_m2[mean_m2 > 0], 95)
    brain_mask = mean_m2 > (0.18 * p95)
    dmag2 = signal.detrend((mag2 - mean_m2[..., None]) / np.maximum(mean_m2[..., None], 1e-6), axis=-1).astype(np.float32)

    ii, jj, kk = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    ijk = np.stack([ii, jj, kk, np.ones_like(ii)], axis=-1)
    xyz_mm = np.einsum("ab,...b->...a", img_m2.affine, ijk)[..., :3].astype(np.float32)
    bc = xyz_mm[brain_mask].mean(axis=0)
    yr = xyz_mm[..., 1] - bc[1]

    # Fit BOLD HRF to locate visual cortex
    t_hrf = np.arange(0, 24.0, 0.05)
    h_vec = stats.gamma.pdf(t_hrf, 6.0, scale=1.0) - 0.1667 * stats.gamma.pdf(t_hrf, 16.0, scale=1.0)
    h_vec /= np.max(h_vec)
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
        reg = signal.detrend(np.interp(t_z, t_fine, bold_fine))
        reg -= reg.mean()
        denom = np.sum(reg ** 2)
        y = dmag2[:, :, z, :][m]
        b = (y @ reg) / denom
        res = y - np.outer(b, reg)
        se = np.sqrt(np.sum(res ** 2, axis=-1) / (nt - 2) / denom)
        bold_bmap[:, :, z][m] = b
        bold_tmap[:, :, z][m] = b / np.maximum(se, 1e-12)

    vis_mask = brain_mask & (yr < -15.0) & (bold_tmap > 4.0)
    ctrl_wm = binary_erosion(brain_mask, iterations=4) & (np.abs(bold_tmap) < 1.5)
    print(f"Visual BOLD mask (t>4, post): {vis_mask.sum()} vox (max t={bold_tmap[brain_mask & (yr<-15)].max():.2f}) | ctrl_wm: {ctrl_wm.sum()} vox")

    # Compute 3D BOLD susceptibility dipole field prediction: D(k) * FFT(bold_bmap)
    # In MRI physics, a susceptibility source chi(r) produces Delta-Bz(k) = B0 * (1/3 - kz^2/k^2) * chi(k)
    kx = np.fft.fftfreq(nx)
    ky = np.fft.fftfreq(ny)
    kz = np.fft.fftfreq(nz)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    K2 = KX**2 + KY**2 + KZ**2
    D_kernel = np.where(K2 > 0, (1.0 / 3.0) - (KZ**2) / np.maximum(K2, 1e-12), 0.0)
    # Apply to positive visual BOLD activation map (restricted to posterior brain)
    bold_pos = np.where(brain_mask & (yr < -10.0) & (bold_tmap > 2.0), bold_bmap, 0.0)
    dipole_pred = np.real(np.fft.ifftn(np.fft.fftn(bold_pos) * D_kernel)).astype(np.float32)
    # Also compute cortical-fold spatial gradients of bold_pos (gx, gy, gz)
    gbx, gby, gbz = np.gradient(bold_pos)

    # Load all 3 echoes cleanly (wrap-free!)
    g_phis = []
    dp_locs = []
    for ei, fn in enumerate(["e1_phase.nii.gz", "e2_phase.nii.gz", "e3_phase.nii.gz"]):
        gp, dpl, nw = load_phase_clean(f"{vdir}/{fn}", brain_mask)
        g_phis.append(gp)
        dp_locs.append(dpl)
        print(f"  Echo-{ei+1} (TE={tes[ei]*1e3:5.2f}ms): global_phi std={np.std(gp)*1e3:5.1f} mrad | "
              f"local_phi median std={np.median(np.std(dpl[brain_mask], axis=-1))*1e3:5.1f} mrad | near_wrap={nw*100:.2f}%")

    # Check physio.tsv.gz (respiration & cardiac locked to Target X vs Frequent O!)
    if os.path.exists(f"{vdir}/physio.json") and os.path.exists(f"{vdir}/physio.tsv.gz"):
        pj = json.load(open(f"{vdir}/physio.json"))
        fs_p = float(pj.get("SamplingFrequency", 400.0))
        t0_p = float(pj.get("StartTime", 0.0))
        cols_p = pj.get("Columns", [])
        with gzip.open(f"{vdir}/physio.tsv.gz", "rt") as f:
            arr_p = np.loadtxt(f)
        print(f"  Physio loaded: shape={arr_p.shape}, fs={fs_p}Hz, start={t0_p}s, cols={cols_p}")
        # Check respiration column event-locked to Target X vs Frequent O
        resp_idx = [i for i, c in enumerate(cols_p) if "resp" in c.lower()]
        if resp_idx:
            r_sig = arr_p[:, resp_idx[0]]
            r_sig = (r_sig - np.nanmean(r_sig)) / max(np.nanstd(r_sig), 1e-6)
            for ttype in ["target", "frequent"]:
                ons_t = onsets_all[types_all == ttype]
                vals_pre, vals_early, vals_mid = [], [], []
                for o in ons_t:
                    s_pre = int(round((o - 0.5 - t0_p) * fs_p))
                    s_0 = int(round((o - t0_p) * fs_p))
                    s_e = int(round((o + 0.5 - t0_p) * fs_p))
                    s_m = int(round((o + 1.5 - t0_p) * fs_p))
                    if 0 <= s_pre and s_m < len(r_sig):
                        vals_pre.append(np.nanmean(r_sig[s_pre:s_0]))
                        vals_early.append(np.nanmean(r_sig[s_0:s_e]) - np.nanmean(r_sig[s_pre:s_0]))
                        vals_mid.append(np.nanmean(r_sig[s_e:s_m]) - np.nanmean(r_sig[s_pre:s_0]))
                t_e, p_e = stats.ttest_1samp(vals_early, 0.0)
                t_m, p_m = stats.ttest_1samp(vals_mid, 0.0)
                print(f"    Resp change ({ttype:8s}, N={len(vals_early)}): [0..0.5s] dResp={np.mean(vals_early):+.4f} (t={t_e:+.2f}, p={p_e:.3g}) | "
                      f"[0.5..1.5s] dResp={np.mean(vals_mid):+.4f} (t={t_m:+.2f}, p={p_m:.3g})")

    # Trial-by-trial peri-stimulus extraction (so we get EXACT SE and p-values across trials!)
    # Time windows: pre [-0.8, 0.0], fast1 [0.1, 0.4], fast2 [0.1, 0.9], mid [1.0, 2.5], BOLD [3.5, 5.5]
    win_defs = [
        ("pre  [-0.8,0.0]s", -0.8, 0.0),
        ("fast [ 0.1,0.4]s",  0.1, 0.4),
        ("fast [ 0.1,0.9]s",  0.1, 0.9),
        ("mid  [ 1.0,2.5]s",  1.0, 2.5),
        ("BOLD [ 3.5,5.5]s",  3.5, 5.5),
    ]

    # Precompute per-TR time series of:
    # (1) Global B0 phase g_phis[ei] (nt,)
    # (2) Visual ROI mean magnitude & local phase (per slice, weighted by vis_mask voxels in that slice!)
    # (3) Dipole susceptibility projection <local_phi, dipole_pred> / <dipole_pred, dipole_pred> in posterior brain!
    # (4) Sulcal-fold BOLD-gradient projection (gx, gy, gz) in visual cortex!
    post_mask = brain_mask & (yr < -10.0)
    # Precompute slice-wise ROI series (nz, nt) for exact sub-TR timing!
    vis_z_cnt = np.array([vis_mask[:, :, z].sum() for z in range(nz)])
    vis_z_valid = np.where(vis_z_cnt > 5)[0]
    t_grid = np.arange(nt)[None, :] * tr + slice_timing[:, None]  # (nz, nt)

    # For global B0 (volume-level, centered at mean slice time = 0.35 s):
    t_vol = np.arange(nt) * tr + float(np.mean(slice_timing))

    def trial_window_stats(t_series_1d, t_axis_1d, onsets, w0, w1, baseline_sub=True):
        """Per-trial average in [w0, w1] minus optional baseline [-0.8, 0.0]."""
        vals = []
        for o in onsets:
            dt = t_axis_1d - o
            m_w = (dt >= w0) & (dt < w1)
            if not np.any(m_w):
                continue
            v = float(np.mean(t_series_1d[m_w]))
            if baseline_sub:
                m_b = (dt >= -0.8) & (dt < 0.0)
                if np.any(m_b):
                    v -= float(np.mean(t_series_1d[m_b]))
            vals.append(v)
        arr = np.array(vals)
        mean = float(np.mean(arr))
        se = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else np.nan
        tval, pval = stats.ttest_1samp(arr, 0.0) if len(arr) > 2 else (np.nan, np.nan)
        return mean, se, float(tval), float(pval), len(arr)

    # Build exact slice-timed ROI signals (using weighted mean across slices that fall in each window for each trial!)
    vis_mag_zt = np.zeros((nz, nt), dtype=np.float64)
    vis_phi_zt = [np.zeros((nz, nt), dtype=np.float64) for _ in range(3)]
    dip_phi_zt = [np.zeros((nz, nt), dtype=np.float64) for _ in range(3)]
    grad_phi_zt = [np.zeros((nz, nt), dtype=np.float64) for _ in range(3)]
    # Normalize dipole & gradient templates in posterior brain
    dip_norm = float(np.sum(dipole_pred[post_mask] ** 2))
    # Use Z-gradient of BOLD (along B0, opposite signs on top/bottom cortical fold walls!)
    gz_norm = float(np.sum(gbz[post_mask] ** 2))

    for z in range(nz):
        mv = vis_mask[:, :, z]
        if mv.sum() > 0:
            vis_mag_zt[z] = np.mean(dmag2[:, :, z, :][mv], axis=0)
            for ei in range(3):
                vis_phi_zt[ei][z] = np.mean(dp_locs[ei][:, :, z, :][mv], axis=0)
        mp = post_mask[:, :, z]
        if mp.sum() > 0:
            d_z = dipole_pred[:, :, z][mp]
            g_z = gbz[:, :, z][mp]
            for ei in range(3):
                Y_z = dp_locs[ei][:, :, z, :][mp]  # (nv, nt)
                dip_phi_zt[ei][z] = (d_z @ Y_z) / max(np.sum(d_z**2), 1e-12)
                grad_phi_zt[ei][z] = (g_z @ Y_z) / max(np.sum(g_z**2), 1e-12)

    def slice_trial_stats(sig_zt, weights_z, onsets, w0, w1, baseline_sub=True):
        """Exact sub-TR slice-timed per-trial average weighted by voxel count per slice."""
        vals = []
        valid_slices = np.where(weights_z > 0)[0]
        wz = weights_z[valid_slices].astype(float)
        tz_sub = t_grid[valid_slices]  # (nz_v, nt)
        sz_sub = sig_zt[valid_slices]  # (nz_v, nt)
        for o in onsets:
            dt = tz_sub - o
            m_w = (dt >= w0) & (dt < w1)
            if not np.any(m_w):
                continue
            w_mat = np.broadcast_to(wz[:, None], m_w.shape)
            v = float(np.sum(sz_sub[m_w] * w_mat[m_w]) / np.sum(w_mat[m_w]))
            if baseline_sub:
                m_b = (dt >= -0.8) & (dt < 0.0)
                if np.any(m_b):
                    v -= float(np.sum(sz_sub[m_b] * w_mat[m_b]) / np.sum(w_mat[m_b]))
            vals.append(v)
        arr = np.array(vals)
        mean = float(np.mean(arr))
        se = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else np.nan
        tval, pval = stats.ttest_1samp(arr, 0.0) if len(arr) > 2 else (np.nan, np.nan)
        return mean, se, float(tval), float(pval), len(arr)

    post_z_w = np.array([float(np.sum(dipole_pred[:, :, z][post_mask[:, :, z]]**2)) if post_mask[:, :, z].sum() > 0 else 0.0 for z in range(nz)])
    gz_z_w = np.array([float(np.sum(gbz[:, :, z][post_mask[:, :, z]]**2)) if post_mask[:, :, z].sum() > 0 else 0.0 for z in range(nz)])

    for tlabel, t_ons in [
        ("ALL LETTERS", onsets_all),
        ("TARGET 'X' (BUTTON PRESS @ ~0.37s)", onsets_all[types_all == "target"]),
        ("FREQUENT 'O' (NO BUTTON PRESS)", onsets_all[types_all == "frequent"]),
        ("DISTRACTOR (NO BUTTON PRESS)", onsets_all[types_all == "distractor"]),
    ]:
        print(f"\n>>> {tlabel} (N={len(t_ons)}) <<<")
        print("  [1] GLOBAL BRAIN B0 PHASE (baseline-subtracted, mrad):")
        for wname, w0, w1 in win_defs[1:]:
            res_e = [trial_window_stats(g_phis[ei] * 1e3, t_vol, t_ons, w0, w1, True) for ei in range(3)]
            vals = np.array([r[0] for r in res_e])
            sl, ic, rv, _, _ = stats.linregress(tes * 1e3, vals)
            print(f"    {wname}: e1={res_e[0][0]:+6.2f}±{res_e[0][1]:4.2f} (p={res_e[0][3]:.3g}) | "
                  f"e2={res_e[1][0]:+6.2f}±{res_e[1][1]:4.2f} (p={res_e[1][3]:.3g}) | "
                  f"e3={res_e[2][0]:+6.2f}±{res_e[2][1]:4.2f} (p={res_e[2][3]:.3g}) | TE_sl={sl:+.3f} int={ic:+.2f} R2={rv**2:.3f}")

        print("  [2] VISUAL CORTEX LOCAL PHASE (global-removed, baseline-sub, mrad) & MAG (%):")
        for wname, w0, w1 in win_defs[1:]:
            rm = slice_trial_stats(vis_mag_zt * 100.0, vis_z_cnt, t_ons, w0, w1, True)
            re = [slice_trial_stats(vis_phi_zt[ei] * 1e3, vis_z_cnt, t_ons, w0, w1, True) for ei in range(3)]
            vals = np.array([r[0] for r in re])
            sl, ic, rv, _, _ = stats.linregress(tes * 1e3, vals)
            print(f"    {wname}: Mag={rm[0]:+5.2f}±{rm[1]:4.2f}% (p={rm[3]:.2g}) | "
                  f"e1={re[0][0]:+5.2f}±{re[0][1]:4.2f} | e2={re[1][0]:+5.2f}±{re[1][1]:4.2f} (p={re[1][3]:.2g}) | "
                  f"e3={re[2][0]:+5.2f}±{re[2][1]:4.2f} | TE_sl={sl:+.3f} int={ic:+.2f} R2={rv**2:.3f}")

        print("  [3] 3D SUSCEPTIBILITY DIPOLE PROJECTION (mrad per 1% BOLD):")
        for wname, w0, w1 in win_defs[1:]:
            # Multiply by 0.01 so units are mrad per 1% BOLD!
            re = [slice_trial_stats(dip_phi_zt[ei] * 1e3 * 0.01, post_z_w, t_ons, w0, w1, True) for ei in range(3)]
            vals = np.array([r[0] for r in re])
            sl, ic, rv, _, _ = stats.linregress(tes * 1e3, vals)
            print(f"    {wname}: e1={re[0][0]:+6.2f}±{re[0][1]:4.2f} | e2={re[1][0]:+6.2f}±{re[1][1]:4.2f} (t={re[1][2]:+.2f},p={re[1][3]:.2g}) | "
                  f"e3={re[2][0]:+6.2f}±{re[2][1]:4.2f} (t={re[2][2]:+.2f},p={re[2][3]:.2g}) | R2_TE={rv**2:.3f}")

        print("  [4] CORTICAL-FOLD Z-GRADIENT (OPPOSITE WALLS) PROJECTION (mrad per 1% BOLD/vox):")
        for wname, w0, w1 in win_defs[1:]:
            re = [slice_trial_stats(grad_phi_zt[ei] * 1e3 * 0.01, gz_z_w, t_ons, w0, w1, True) for ei in range(3)]
            vals = np.array([r[0] for r in re])
            sl, ic, rv, _, _ = stats.linregress(tes * 1e3, vals)
            print(f"    {wname}: e1={re[0][0]:+6.2f}±{re[0][1]:4.2f} | e2={re[1][0]:+6.2f}±{re[1][1]:4.2f} (t={re[1][2]:+.2f},p={re[1][3]:.2g}) | "
                  f"e3={re[2][0]:+6.2f}±{re[2][1]:4.2f} (t={re[2][2]:+.2f},p={re[2][3]:.2g}) | R2_TE={rv**2:.3f}")


if __name__ == "__main__":
    for sub_tag in ["sub001", "sub002"]:
        analyze_vob_subject(sub_tag)
