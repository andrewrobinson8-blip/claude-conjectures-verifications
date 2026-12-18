#!/usr/bin/env python3
"""
Decisive Follow-Up Verification for Conjecture #233:
"Magnetic fields from neuronal currents may directly shift MRI phase during human sleep slow waves"

Part 1 — Multi-Subject (N = 12, balanced across all 4 scanners A/B/C/O) Gold-Standard
         3-Echo TE-Scaling & Trial/ISI Stratification in Waking OpenNeuro ds008792 (task-VOB, acq-ME):
  - Pre-specified cohort (first 3 complete ses-1 ME_VOB subjects per scanner):
      Scanner A (Prisma):           sub-003, sub-004, sub-006
      Scanner B (Prisma):           sub-001, sub-005, sub-007
      Scanner C (MAGNETOM Cima.X):  sub-002, sub-010, sub-011
      Scanner O (MAGNETOM Vida):    sub-020, sub-026, sub-031
  - For every subject and all 3 echoes (TE = 14.00, 34.13/34.14, 54.26 ms; TR = 0.70 s):
      (a) Recompute trial-locked visual-cortex BOLD-responsive masks from echo-2 magnitude
      (b) Wrap-free complex global-demodulated phase extraction + near-wrap QC
      (c) Extract exact sub-TR slice-timed trial responses across 7 spatial metrics:
            1. Visual-cortex BOLD magnitude (% dM/M0, positive control)
            2. Global brain B0 phase (mrad)
            3. Visual-cortex local phase mean (mrad, global-demodulated)
            4. 3D Lorentz/Dipole BOLD susceptibility projection (mrad / 1% BOLD, positive control)
            5. Cortical-fold Z-gradient projection d(BOLD)/dz (mrad / 1% BOLD/vox)
            6. Cortical-fold Y-gradient (A-P) & X-gradient (L-R) projections
            7. Cross-validated Positive-vs-Negative BOLD-phase-slope voxel contrast (mrad)
            8. Split-half cross-validated Early [0.1,0.9]s Positive-vs-Negative voxel contrast (mrad)
      (d) Stratify by trial type & preceding ISI:
            - ALL letters (N = 200)
            - Motor TARGET 'X' (N = 30, button press RT ~ 0.35-0.55 s)
            - Passive FREQUENT 'O' (N = 140, no button press)
            - Passive DISTRACTOR (N = 30, no button press)
            - Passive 'O' SHORT preceding ISI (< 2.8 s) vs LONG preceding ISI (top quartile Q4)
            - Passive 'O' immediately following Target 'X' vs immediately following Passive 'O'
      (e) Event-locked respiration (physio.tsv.gz) for Target 'X' vs Passive 'O'
      (f) Gold-standard group-level (N = 12) 3-echo TE-scaling regression:
            Delta-phi(TE) = phi_0 + beta * TE
          with exact within-subject slopes/intercepts, t_11, Wilcoxon tests, 95% CIs,
          and group-mean TE linearity R^2 & zero-intercept checks.

Part 2 — Direct Quantification of OpenNeuro ds005127 Night-1 Withdrawals (sub-00040, sub-00067)
         vs All 13 Two-Night Sleepers:
  - Streams ALL 227 motion.1D and ALL 229 sleep_scoring_mr/*.txt across all 16 subjects,
    cross-referenced with exact S3 keys for func-complex and eeg_gac_cbc.
  - Compares framewise displacement (FD) RMS, median/P95 FD, high-motion TR fractions,
    6-DOF motion RMS, and aliased respiratory-band motion PSD during N2+N3 sleep.
  - Streams high-rate (1000 Hz) physio_prepro/*.svd respiratory bellows waveforms during N2+N3
    for ALL N2+N3 runs of sub-00040 and sub-00067 vs 5 two-night sleepers
    (sub-00003, sub-00006, sub-00060, sub-00078, sub-00086), quantifying unaliased
    respiratory-band (0.15-0.45 Hz) power, periodic-breathing/apnea-cycle (0.01-0.08 Hz)
    power, breath-to-breath interval (BBI) irregularity/pauses (>8 s, >10 s), and
    respiratory-to-head-motion coupling during N2+N3 sleep.

All downloaded caches are stored under data/c233_followup/ (bulky temporary NIfTIs & SVDs
are deleted immediately after compact .npz summary extraction).
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import gzip
import io
import json
import math
import os
from pathlib import Path
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import nibabel as nib
import numpy as np
from scipy import signal, stats

ROOT = Path(__file__).resolve().parent.parent
CACHE_DIR = ROOT / "data" / "c233_followup"
DS8792_CACHE = CACHE_DIR / "ds008792_cache"
DS8792_TMP = CACHE_DIR / "ds008792_tmp"
DS5127_META = CACHE_DIR / "ds005127_meta"
DS5127_PHYSIO_CACHE = CACHE_DIR / "ds005127_physio_cache"
DS5127_TMP = CACHE_DIR / "ds005127_tmp"
CODE_DIR = CACHE_DIR / "code"

S3_BASE = "https://s3.amazonaws.com/openneuro.org"
GAMMA = 2.6752218744e8  # rad / (s * T)
RAD_PER_MS_TO_NT = 1.0 / (GAMMA * 1e-9)  # 1 mrad/ms = 1 rad/s = 3.73801 nT

# Pre-specified balanced N = 12 cohort (first 3 complete ses-1 ME_VOB subjects per scanner)
DS8792_COHORT = [
    ("sub-003", "A"), ("sub-004", "A"), ("sub-006", "A"),
    ("sub-001", "B"), ("sub-005", "B"), ("sub-007", "B"),
    ("sub-002", "C"), ("sub-010", "C"), ("sub-011", "C"),
    ("sub-020", "O"), ("sub-026", "O"), ("sub-031", "O"),
]

# Two-night comparison sleepers for ds005127 1000 Hz physio_prepro respiratory analysis
DS5127_PHYSIO_TWO_NIGHT = ["sub-00003", "sub-00006", "sub-00060", "sub-00078", "sub-00086"]
DS5127_NIGHT1_WITHDRAWALS = ["sub-00040", "sub-00067"]


def download_file(url: str, dst: Path, retries: int = 4, timeout: int = 120) -> Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 0:
        return dst
    tmp = dst.with_suffix(dst.suffix + ".part")
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp, open(tmp, "wb") as f:
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    f.write(chunk)
            os.replace(tmp, dst)
            return dst
        except Exception as e:
            if tmp.exists():
                tmp.unlink()
            if attempt == retries - 1:
                raise RuntimeError(f"Failed to download {url}: {e}") from e
            time.sleep(2.0 * (attempt + 1))
    return dst


def list_all_s3(prefix: str):
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    out = []
    token = None
    while True:
        url = f"{S3_BASE}/?list-type=2&prefix={urllib.parse.quote(prefix, safe='/')}&max-keys=1000"
        if token:
            url += "&continuation-token=" + urllib.parse.quote(token, safe="")
        with urllib.request.urlopen(url, timeout=30) as resp:
            root = ET.fromstring(resp.read())
        for c in root.findall("s3:Contents", ns):
            out.append((c.find("s3:Key", ns).text, int(c.find("s3:Size", ns).text)))
        tr = root.find("s3:IsTruncated", ns)
        if tr is not None and tr.text == "true":
            token = root.find("s3:NextContinuationToken", ns).text
        else:
            break
    return out


# ==============================================================================
# PART 1: ds008792 MULTI-SUBJECT (N = 12) 3-ECHO TE-SCALING & STRATIFICATION
# ==============================================================================
def load_phase_clean(nii_path: Path, brain_mask: np.ndarray):
    """
    Wrap-safe complex phase extraction:
      1. Convert Siemens phase NIfTI [-4096..4094] or [0..4096] -> radians [-pi, pi]
      2. Compute global brain complex temporal step phase trajectory (global_phi, detrended)
      3. Demodulate global_phi from complex volume -> removes >90% of echo-3 wraps
      4. Compute local phase deviation relative to temporal mean phasor, detrended
    """
    im = nib.load(str(nii_path))
    raw = np.asarray(im.dataobj, dtype=np.float32)
    pmin, pmax = float(raw.min()), float(raw.max())
    if pmin >= 0 and pmax > 100:
        phi = (raw / 4096.0) * 2.0 * math.pi - math.pi
    elif pmin < -100 and pmax > 100:
        phi = (raw / 4096.0) * math.pi
    else:
        phi = raw

    z = np.exp(1j * phi).astype(np.complex64)
    zb = z[brain_mask]  # (Nv, nt)
    step_global = np.angle(np.sum(zb[:, 1:] * np.conj(zb[:, :-1]), axis=0))
    global_phi = np.concatenate([[0.0], np.cumsum(step_global)]).astype(np.float64)
    global_phi = signal.detrend(global_phi)

    z_noglob = z * np.exp(-1j * global_phi[None, None, None, :]).astype(np.complex64)
    mean_z = np.mean(z_noglob, axis=-1, keepdims=True)
    dp_local = np.angle(z_noglob * np.conj(mean_z)).astype(np.float32)
    near_wrap = float(np.mean(np.max(np.abs(dp_local[brain_mask]), axis=-1) > 2.5))
    dp_local = signal.detrend(dp_local, axis=-1).astype(np.float32)
    return global_phi, dp_local, near_wrap


def extract_ds008792_subject(sub_id: str, scanner: str, force: bool = False):
    """Download 3-echo phase + echo-2 mag + events + physio for one subject, extract summary cache, delete NIfTIs."""
    DS8792_CACHE.mkdir(parents=True, exist_ok=True)
    cache_json = DS8792_CACHE / f"{sub_id}_summary.json"
    if cache_json.exists() and not force:
        with open(cache_json) as f:
            return json.load(f)

    t0 = time.time()
    sdir = DS8792_TMP / sub_id
    sdir.mkdir(parents=True, exist_ok=True)
    prefix = f"{S3_BASE}/ds008792/{sub_id}/ses-1/func/{sub_id}_ses-1_task-VOB_acq-ME"

    files_to_fetch = {
        "e2_mag.nii.gz": f"{prefix}_echo-2_part-mag_bold.nii.gz",
        "e1_phase.nii.gz": f"{prefix}_echo-1_part-phase_bold.nii.gz",
        "e2_phase.nii.gz": f"{prefix}_echo-2_part-phase_bold.nii.gz",
        "e3_phase.nii.gz": f"{prefix}_echo-3_part-phase_bold.nii.gz",
        "e1_phase.json": f"{prefix}_echo-1_part-phase_bold.json",
        "e2_phase.json": f"{prefix}_echo-2_part-phase_bold.json",
        "e3_phase.json": f"{prefix}_echo-3_part-phase_bold.json",
        "events.tsv": f"{prefix}_events.tsv",
        "physio.json": f"{prefix}_physio.json",
        "physio.tsv.gz": f"{prefix}_physio.tsv.gz",
    }

    print(f"[{sub_id} | Sc {scanner}] Downloading 3-echo VOB ME files...", flush=True)
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(download_file, url, sdir / fn): fn for fn, url in files_to_fetch.items()}
        for fut in as_completed(futs):
            fut.result()
    dl_sec = time.time() - t0
    print(f"[{sub_id} | Sc {scanner}] Downloaded in {dl_sec:.1f}s. Processing...", flush=True)

    j1 = json.load(open(sdir / "e1_phase.json"))
    j2 = json.load(open(sdir / "e2_phase.json"))
    j3 = json.load(open(sdir / "e3_phase.json"))
    tes_ms = np.array([j1["EchoTime"], j2["EchoTime"], j3["EchoTime"]], dtype=float) * 1e3
    tr = float(j2["RepetitionTime"])
    slice_timing = np.array(j2["SliceTiming"], dtype=float)
    model_name = j2.get("ManufacturersModelName", "unknown")
    serial_num = str(j2.get("DeviceSerialNumber", "unknown"))

    # Parse events.tsv
    events = []
    with open(sdir / "events.tsv") as f:
        header = f.readline().strip().split("\t")
        for line in f:
            cols = line.strip().split("\t")
            if len(cols) >= 4:
                rt = float(cols[4]) if (len(cols) > 4 and cols[4] != "n/a") else np.nan
                events.append((float(cols[0]), cols[2], cols[3], rt))
    onsets_all = np.array([e[0] for e in events], dtype=float)
    types_all = np.array([e[1] for e in events])
    rts_all = np.array([e[3] for e in events], dtype=float)

    # Preceding ISI and preceding trial type for every trial k >= 1
    prev_isi = np.full(len(events), np.nan, dtype=float)
    prev_isi[1:] = np.diff(onsets_all)
    prev_type = np.array(["none"] + list(types_all[:-1]))

    isis = prev_isi[1:]
    rts_target = rts_all[(types_all == "target") & (~np.isnan(rts_all))]

    # Define passive 'O' ISI subsets (for trials with a preceding event)
    is_o = (types_all == "frequent") & (~np.isnan(prev_isi))
    o_isis = prev_isi[is_o]
    q25_o = float(np.percentile(o_isis, 25))
    q75_o = float(np.percentile(o_isis, 75))

    cond_indices = {
        "ALL": np.arange(len(events)),
        "TARGET_X": np.where(types_all == "target")[0],
        "PASSIVE_O": np.where(types_all == "frequent")[0],
        "DISTRACTOR": np.where(types_all == "distractor")[0],
        "O_SHORT_ISI": np.where(is_o & (prev_isi < 2.8))[0],
        "O_LONG_ISI": np.where(is_o & (prev_isi >= q75_o))[0],
        "O_Q1_ISI": np.where(is_o & (prev_isi <= q25_o))[0],
        "O_AFTER_X": np.where(is_o & (prev_type == "target"))[0],
        "O_AFTER_O": np.where(is_o & (prev_type == "frequent"))[0],
    }

    # Load echo-2 magnitude
    img_m2 = nib.load(str(sdir / "e2_mag.nii.gz"))
    mag2 = np.asarray(img_m2.dataobj, dtype=np.float32)
    nx, ny, nz, nt = mag2.shape
    mean_m2 = np.mean(mag2, axis=-1)
    p95 = float(np.percentile(mean_m2[mean_m2 > 0], 95))
    brain_mask = mean_m2 > (0.18 * p95)
    dmag2 = signal.detrend(
        (mag2 - mean_m2[..., None]) / np.maximum(mean_m2[..., None], 1e-6), axis=-1
    ).astype(np.float32)

    ii, jj, kk = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    ijk = np.stack([ii, jj, kk, np.ones_like(ii)], axis=-1)
    xyz_mm = np.einsum("ab,...b->...a", img_m2.affine, ijk)[..., :3].astype(np.float32)
    bc = xyz_mm[brain_mask].mean(axis=0)
    yr = xyz_mm[..., 1] - bc[1]

    # Fit canonical double-gamma BOLD HRF to locate visual cortex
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

    # Also build odd-trial and even-trial BOLD HRF regressors for unbiased 2-fold CV phase-polarity masks!
    stim_odd = np.zeros_like(t_fine)
    stim_even = np.zeros_like(t_fine)
    for k_ev, ons in enumerate(onsets_all):
        idx = int(round(ons / 0.05))
        if 0 <= idx < len(stim_fine):
            if k_ev % 2 == 0:
                stim_even[idx] = 1.0
            else:
                stim_odd[idx] = 1.0
    bold_odd_fine = np.convolve(stim_odd, h_vec)[:len(t_fine)]
    bold_even_fine = np.convolve(stim_even, h_vec)[:len(t_fine)]

    bold_tmap = np.zeros((nx, ny, nz), dtype=np.float32)
    bold_bmap = np.zeros((nx, ny, nz), dtype=np.float32)
    for z in range(nz):
        m = brain_mask[:, :, z]
        if not np.any(m):
            continue
        t_z = np.arange(nt) * tr + slice_timing[z]
        reg = signal.detrend(np.interp(t_z, t_fine, bold_fine))
        reg -= reg.mean()
        denom = float(np.sum(reg ** 2))
        y = dmag2[:, :, z, :][m]
        b = (y @ reg) / denom
        res = y - np.outer(b, reg)
        se = np.sqrt(np.sum(res ** 2, axis=-1) / (nt - 2) / denom)
        bold_bmap[:, :, z][m] = b
        bold_tmap[:, :, z][m] = b / np.maximum(se, 1e-12)

    vis_thresh = 4.0
    vis_mask = brain_mask & (yr < -15.0) & (bold_tmap > vis_thresh)
    if int(vis_mask.sum()) < 50:
        vis_thresh = 3.0
        vis_mask = brain_mask & (yr < -15.0) & (bold_tmap > vis_thresh)
    if int(vis_mask.sum()) < 50:
        vis_thresh = 2.0
        vis_mask = brain_mask & (yr < -15.0) & (bold_tmap > vis_thresh)
    post_mask = brain_mask & (yr < -10.0)
    vis_max_t = float(bold_tmap[brain_mask & (yr < -15.0)].max())

    # 3D Lorentz/Dipole susceptibility kernel D(k) = 1/3 - kz^2/k^2 applied to posterior BOLD map
    kx = np.fft.fftfreq(nx)
    ky = np.fft.fftfreq(ny)
    kz = np.fft.fftfreq(nz)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    K2 = KX ** 2 + KY ** 2 + KZ ** 2
    D_kernel = np.where(K2 > 0, (1.0 / 3.0) - (KZ ** 2) / np.maximum(K2, 1e-12), 0.0)
    bold_pos = np.where(post_mask & (bold_tmap > 2.0), bold_bmap, 0.0)
    dipole_pred = np.real(np.fft.ifftn(np.fft.fftn(bold_pos) * D_kernel)).astype(np.float32)
    gbx, gby, gbz = np.gradient(bold_pos)

    # Load all 3 echoes cleanly
    g_phis = []
    dp_locs = []
    near_wraps = []
    g_stds = []
    loc_med_stds = []
    for ei, fn in enumerate(["e1_phase.nii.gz", "e2_phase.nii.gz", "e3_phase.nii.gz"]):
        gp, dpl, nw = load_phase_clean(sdir / fn, brain_mask)
        g_phis.append(gp)
        dp_locs.append(dpl)
        near_wraps.append(nw)
        g_stds.append(float(np.std(gp) * 1e3))
        loc_med_stds.append(float(np.median(np.std(dpl[brain_mask], axis=-1)) * 1e3))

    # Build 2-fold CV BOLD-phase polarity masks inside vis_mask using echo-2 local phase
    # Fold 0: train on EVEN trials' HRF -> test on ODD trials; Fold 1: train on ODD -> test on EVEN
    vis_idx_3d = np.argwhere(vis_mask)  # (Nv_vis, 3)
    nv_vis = len(vis_idx_3d)
    vis_z_of_vox = vis_idx_3d[:, 2]
    # Extract voxelwise time series inside vis_mask: shape (Nv_vis, nt) for each echo & mag2
    vis_mag_vt = dmag2[vis_mask].astype(np.float64) * 100.0  # %
    vis_phi_vt = [dp_locs[ei][vis_mask].astype(np.float64) * 1e3 for ei in range(3)]  # mrad

    # Fit echo-2 local phase against bold_even_fine and bold_odd_fine per voxel
    phi_bold_b_even = np.zeros(nv_vis, dtype=np.float64)
    phi_bold_b_odd = np.zeros(nv_vis, dtype=np.float64)
    for z in np.unique(vis_z_of_vox):
        vz = (vis_z_of_vox == z)
        t_z = np.arange(nt) * tr + slice_timing[z]
        re = signal.detrend(np.interp(t_z, t_fine, bold_even_fine))
        ro = signal.detrend(np.interp(t_z, t_fine, bold_odd_fine))
        re -= re.mean()
        ro -= ro.mean()
        y_e2 = vis_phi_vt[1][vz]
        phi_bold_b_even[vz] = (y_e2 @ re) / max(float(np.sum(re ** 2)), 1e-12)
        phi_bold_b_odd[vz] = (y_e2 @ ro) / max(float(np.sum(ro ** 2)), 1e-12)

    # Precompute slice-timed ROI signals (nz, nt) for fast per-trial window extraction
    t_grid = np.arange(nt)[None, :] * tr + slice_timing[:, None]  # (nz, nt)
    t_vol = np.arange(nt) * tr + float(np.mean(slice_timing))

    vis_z_cnt = np.array([int(vis_mask[:, :, z].sum()) for z in range(nz)], dtype=float)
    vis_mag_zt = np.zeros((nz, nt), dtype=np.float64)
    vis_phi_zt = [np.zeros((nz, nt), dtype=np.float64) for _ in range(3)]
    dip_phi_zt = [np.zeros((nz, nt), dtype=np.float64) for _ in range(3)]
    gz_phi_zt = [np.zeros((nz, nt), dtype=np.float64) for _ in range(3)]
    gy_phi_zt = [np.zeros((nz, nt), dtype=np.float64) for _ in range(3)]
    gx_phi_zt = [np.zeros((nz, nt), dtype=np.float64) for _ in range(3)]

    dip_z_w = np.zeros(nz, dtype=float)
    gz_z_w = np.zeros(nz, dtype=float)
    gy_z_w = np.zeros(nz, dtype=float)
    gx_z_w = np.zeros(nz, dtype=float)

    for z in range(nz):
        mv = vis_mask[:, :, z]
        if mv.sum() > 0:
            vis_mag_zt[z] = np.mean(dmag2[:, :, z, :][mv], axis=0) * 100.0
            for ei in range(3):
                vis_phi_zt[ei][z] = np.mean(dp_locs[ei][:, :, z, :][mv], axis=0) * 1e3
        mp = post_mask[:, :, z]
        if mp.sum() > 0:
            d_z = dipole_pred[:, :, z][mp]
            gz_z = gbz[:, :, z][mp]
            gy_z = gby[:, :, z][mp]
            gx_z = gbx[:, :, z][mp]
            dip_z_w[z] = float(np.sum(d_z ** 2))
            gz_z_w[z] = float(np.sum(gz_z ** 2))
            gy_z_w[z] = float(np.sum(gy_z ** 2))
            gx_z_w[z] = float(np.sum(gx_z ** 2))
            for ei in range(3):
                Y_z = dp_locs[ei][:, :, z, :][mp]
                if dip_z_w[z] > 1e-12:
                    dip_phi_zt[ei][z] = (d_z @ Y_z) / dip_z_w[z] * 1e3 * 0.01  # mrad per 1% BOLD
                if gz_z_w[z] > 1e-12:
                    gz_phi_zt[ei][z] = (gz_z @ Y_z) / gz_z_w[z] * 1e3 * 0.01
                if gy_z_w[z] > 1e-12:
                    gy_phi_zt[ei][z] = (gy_z @ Y_z) / gy_z_w[z] * 1e3 * 0.01
                if gx_z_w[z] > 1e-12:
                    gx_phi_zt[ei][z] = (gx_z @ Y_z) / gx_z_w[z] * 1e3 * 0.01

    # Helper to compute per-trial array (len(onsets_all),) for any slice-timed (nz, nt) signal & window
    win_defs = {
        "pre": (-0.8, 0.0, False),
        "fast1": (0.1, 0.4, True),
        "fast2": (0.1, 0.9, True),
        "bold": (3.5, 5.5, True),
        "fast1_raw": (0.1, 0.4, False),
        "fast2_raw": (0.1, 0.9, False),
    }

    def per_trial_1d(ts_1d, t_axis, w0, w1, bsub):
        vals = np.full(len(onsets_all), np.nan, dtype=np.float64)
        for k, o in enumerate(onsets_all):
            dt = t_axis - o
            mw = (dt >= w0) & (dt < w1)
            if not np.any(mw):
                continue
            v = float(np.mean(ts_1d[mw]))
            if bsub:
                mb = (dt >= -0.8) & (dt < 0.0)
                if np.any(mb):
                    v -= float(np.mean(ts_1d[mb]))
                else:
                    continue
            vals[k] = v
        return vals

    def per_trial_slice(sig_zt, weights_z, w0, w1, bsub):
        vals = np.full(len(onsets_all), np.nan, dtype=np.float64)
        valid_s = np.where(weights_z > 0)[0]
        wz = weights_z[valid_s]
        tz_s = t_grid[valid_s]
        sz_s = sig_zt[valid_s]
        for k, o in enumerate(onsets_all):
            dt = tz_s - o
            mw = (dt >= w0) & (dt < w1)
            if not np.any(mw):
                continue
            wmat = np.broadcast_to(wz[:, None], mw.shape)
            v = float(np.sum(sz_s[mw] * wmat[mw]) / np.sum(wmat[mw]))
            if bsub:
                mb = (dt >= -0.8) & (dt < 0.0)
                if np.any(mb):
                    v -= float(np.sum(sz_s[mb] * wmat[mb]) / np.sum(wmat[mb]))
                else:
                    continue
            vals[k] = v
        return vals

    # Also compute voxelwise per-trial responses inside vis_mask for ALL trials, for 2-fold CV pos-vs-neg contrasts!
    # For each trial k and each slice z present in vis_mask, compute window mean for each echo -> map to voxels!
    uniq_vis_z = np.unique(vis_z_of_vox)
    # Build per-voxel trial matrices for fast1, fast2, bold (baseline-subtracted) & pre (raw): shape (3, nv_vis, n_trials)
    vox_trials = {}
    for wname in ["pre", "fast1", "fast2", "bold"]:
        w0, w1, bsub = win_defs[wname]
        arr_e = np.full((3, nv_vis, len(onsets_all)), np.nan, dtype=np.float32)
        for z in uniq_vis_z:
            vz = np.where(vis_z_of_vox == z)[0]
            tz = t_grid[z]
            for k, o in enumerate(onsets_all):
                dt = tz - o
                mw = (dt >= w0) & (dt < w1)
                if not np.any(mw):
                    continue
                if bsub:
                    mb = (dt >= -0.8) & (dt < 0.0)
                    if not np.any(mb):
                        continue
                    for ei in range(3):
                        arr_e[ei, vz, k] = np.mean(vis_phi_vt[ei][vz][:, mw], axis=1) - np.mean(
                            vis_phi_vt[ei][vz][:, mb], axis=1
                        )
                else:
                    for ei in range(3):
                        arr_e[ei, vz, k] = np.mean(vis_phi_vt[ei][vz][:, mw], axis=1)
        vox_trials[wname] = arr_e

    # Compute 2-fold CV BOLD-phase polarity contrast (pos minus neg) per trial:
    # For odd trials (k%2==1), use mask trained on EVEN HRF (phi_bold_b_even); for even trials, use ODD HRF!
    pos_even = phi_bold_b_even > np.median(phi_bold_b_even)
    neg_even = ~pos_even
    pos_odd = phi_bold_b_odd > np.median(phi_bold_b_odd)
    neg_odd = ~pos_odd

    bold_posneg_trials = {}
    for wname in ["pre", "fast1", "fast2", "bold"]:
        out_3 = np.full((3, len(onsets_all)), np.nan, dtype=np.float64)
        ae = vox_trials[wname]
        for ei in range(3):
            for k in range(len(onsets_all)):
                if k % 2 == 1:  # odd trial -> use even-trained BOLD polarity
                    p_m, n_m = pos_even, neg_even
                else:  # even trial -> use odd-trained BOLD polarity
                    p_m, n_m = pos_odd, neg_odd
                vp = ae[ei, p_m, k]
                vn = ae[ei, n_m, k]
                if np.any(~np.isnan(vp)) and np.any(~np.isnan(vn)):
                    out_3[ei, k] = float(np.nanmean(vp) - np.nanmean(vn))
        bold_posneg_trials[wname] = out_3

    # Compute split-half CV Early [0.1, 0.9]s voxelwise polarity contrast separately for each major condition!
    # Train on odd trials of that condition in echo-2 fast2 -> test on even trials across e1, e2, e3 (and swap!)
    early_cv_cond = {}
    for cname in ["ALL", "TARGET_X", "PASSIVE_O", "O_SHORT_ISI", "O_LONG_ISI"]:
        idx_c = cond_indices[cname]
        idx_a = idx_c[0::2]
        idx_b = idx_c[1::2]
        # Train polarity on fold A (echo-2 fast2), evaluate on fold B, and vice versa
        m_a = np.nanmean(vox_trials["fast2"][1][:, idx_a], axis=1)
        m_b = np.nanmean(vox_trials["fast2"][1][:, idx_b], axis=1)
        pa = m_a > np.nanmedian(m_a)
        na = ~pa
        pb = m_b > np.nanmedian(m_b)
        nb = ~pb
        early_cv_cond[cname] = {}
        for wname in ["fast1", "fast2", "bold"]:
            ae = vox_trials[wname]
            echo_means = []
            for ei in range(3):
                vals_b = np.nanmean(ae[ei][pa][:, idx_b], axis=0) - np.nanmean(ae[ei][na][:, idx_b], axis=0)
                vals_a = np.nanmean(ae[ei][pb][:, idx_a], axis=0) - np.nanmean(ae[ei][nb][:, idx_a], axis=0)
                both = np.concatenate([vals_a, vals_b])
                both = both[~np.isnan(both)]
                echo_means.append(float(np.mean(both)) if len(both) > 0 else float("nan"))
            early_cv_cond[cname][wname] = echo_means

    # Precompute all trial vectors for standard metrics
    trial_vecs = {}
    for wname, (w0, w1, bsub) in win_defs.items():
        trial_vecs[wname] = {
            "vis_mag": per_trial_slice(vis_mag_zt, vis_z_cnt, w0, w1, bsub),
            "global_phi": [per_trial_1d(g_phis[ei] * 1e3, t_vol, w0, w1, bsub) for ei in range(3)],
            "vis_local": [per_trial_slice(vis_phi_zt[ei], vis_z_cnt, w0, w1, bsub) for ei in range(3)],
            "dipole_3d": [per_trial_slice(dip_phi_zt[ei], dip_z_w, w0, w1, bsub) for ei in range(3)],
            "grad_z": [per_trial_slice(gz_phi_zt[ei], gz_z_w, w0, w1, bsub) for ei in range(3)],
            "grad_y": [per_trial_slice(gy_phi_zt[ei], gy_z_w, w0, w1, bsub) for ei in range(3)],
            "grad_x": [per_trial_slice(gx_phi_zt[ei], gx_z_w, w0, w1, bsub) for ei in range(3)],
        }
        if wname in bold_posneg_trials:
            trial_vecs[wname]["bold_pos_neg"] = [bold_posneg_trials[wname][ei] for ei in range(3)]

    # Summarize per condition x window x metric
    metrics_summary = {}
    for cname, idx in cond_indices.items():
        metrics_summary[cname] = {"n_trials": int(len(idx)), "windows": {}}
        for wname in win_defs:
            wdict = {}
            vm = trial_vecs[wname]["vis_mag"][idx]
            vm = vm[~np.isnan(vm)]
            wdict["vis_mag"] = float(np.mean(vm)) if len(vm) > 0 else float("nan")
            for mname in ["global_phi", "vis_local", "dipole_3d", "grad_z", "grad_y", "grad_x", "bold_pos_neg"]:
                if mname not in trial_vecs[wname]:
                    continue
                e_vals = []
                for ei in range(3):
                    arr = trial_vecs[wname][mname][ei][idx]
                    arr = arr[~np.isnan(arr)]
                    e_vals.append(float(np.mean(arr)) if len(arr) > 0 else float("nan"))
                wdict[mname] = e_vals
            if cname in early_cv_cond and wname in early_cv_cond[cname]:
                wdict["early_cv_pos_neg"] = early_cv_cond[cname][wname]
            metrics_summary[cname]["windows"][wname] = wdict

    # Trial-level ISI correlations on Passive 'O' (testing BOLD bleed-through directly!)
    idx_o_valid = np.where(is_o)[0]
    isi_o_vec = prev_isi[idx_o_valid]
    isi_corrs = {}
    for wname in ["pre", "fast2", "fast2_raw"]:
        # Correlation of preceding ISI with vis_mag, echo-2 dipole_3d, echo-2 bold_pos_neg, echo-2 vis_local
        c_dict = {}
        for label, vec in [
            ("vis_mag", trial_vecs[wname]["vis_mag"][idx_o_valid]),
            ("vis_local_e2", trial_vecs[wname]["vis_local"][1][idx_o_valid]),
            ("dipole_3d_e2", trial_vecs[wname]["dipole_3d"][1][idx_o_valid]),
            ("grad_z_e2", trial_vecs[wname]["grad_z"][1][idx_o_valid]),
        ]:
            ok = ~np.isnan(vec)
            if ok.sum() > 10:
                r, p = stats.pearsonr(isi_o_vec[ok], vec[ok])
                c_dict[label] = {"r": float(r), "p": float(p)}
        if wname in bold_posneg_trials:
            vec = bold_posneg_trials[wname][1][idx_o_valid]
            ok = ~np.isnan(vec)
            if ok.sum() > 10:
                r, p = stats.pearsonr(isi_o_vec[ok], vec[ok])
                c_dict["bold_pos_neg_e2"] = {"r": float(r), "p": float(p)}
        isi_corrs[wname] = c_dict

    # Event-locked respiration from physio.tsv.gz
    physio_res = {}
    try:
        pj = json.load(open(sdir / "physio.json"))
        fs_p = float(pj.get("SamplingFrequency", 5000.0))
        t0_p = float(pj.get("StartTime", 0.0))
        cols_p = pj.get("Columns", [])
        resp_idx = [i for i, c in enumerate(cols_p) if "resp" in c.lower()]
        if resp_idx:
            with gzip.open(sdir / "physio.tsv.gz", "rt") as f:
                arr_p = np.loadtxt(f, usecols=(resp_idx[0],))
            # Downsample by 20x if 5000 Hz -> 250 Hz for speed
            dec = max(1, int(round(fs_p / 250.0)))
            r_sig = arr_p[::dec].astype(np.float64)
            fs_eff = fs_p / dec
            r_sig = (r_sig - np.nanmean(r_sig)) / max(float(np.nanstd(r_sig)), 1e-6)
            for ttype in ["target", "frequent"]:
                ons_t = onsets_all[types_all == ttype]
                v_early, v_mid = [], []
                for o in ons_t:
                    s_pre = int(round((o - 0.5 - t0_p) * fs_eff))
                    s_0 = int(round((o - t0_p) * fs_eff))
                    s_e = int(round((o + 0.5 - t0_p) * fs_eff))
                    s_m = int(round((o + 1.5 - t0_p) * fs_eff))
                    if 0 <= s_pre and s_m < len(r_sig):
                        b0 = float(np.nanmean(r_sig[s_pre:s_0]))
                        v_early.append(float(np.nanmean(r_sig[s_0:s_e]) - b0))
                        v_mid.append(float(np.nanmean(r_sig[s_e:s_m]) - b0))
                physio_res[ttype] = {
                    "n": len(v_early),
                    "dResp_0_0p5": float(np.mean(v_early)) if v_early else float("nan"),
                    "dResp_0p5_1p5": float(np.mean(v_mid)) if v_mid else float("nan"),
                }
    except Exception as e:
        physio_res["error"] = str(e)

    summary = {
        "sub_id": sub_id,
        "scanner": scanner,
        "model": model_name,
        "serial": serial_num,
        "tr": tr,
        "tes_ms": tes_ms.tolist(),
        "shape": [int(nx), int(ny), int(nz), int(nt)],
        "n_events": len(events),
        "n_target": int((types_all == "target").sum()),
        "n_frequent": int((types_all == "frequent").sum()),
        "n_distractor": int((types_all == "distractor").sum()),
        "rt_target_mean": float(np.mean(rts_target)) if len(rts_target) else float("nan"),
        "rt_target_sd": float(np.std(rts_target, ddof=1)) if len(rts_target) > 1 else float("nan"),
        "isi_min": float(np.min(isis)),
        "isi_median": float(np.median(isis)),
        "isi_max": float(np.max(isis)),
        "isi_frac_lt_3p5": float(np.mean(isis < 3.5)),
        "isi_frac_lt_5p0": float(np.mean(isis < 5.0)),
        "o_isi_q25": q25_o,
        "o_isi_q75": q75_o,
        "vis_mask_thresh": vis_thresh,
        "vis_mask_vox": int(nv_vis),
        "vis_max_t": vis_max_t,
        "near_wrap_frac": near_wraps,
        "global_phi_std_mrad": g_stds,
        "local_phi_med_std_mrad": loc_med_stds,
        "metrics": metrics_summary,
        "isi_corrs": isi_corrs,
        "physio": physio_res,
    }

    with open(cache_json, "w") as f:
        json.dump(summary, f, indent=2)

    # Clean up bulky temporary NIfTIs & physio immediately to keep workspace lightweight
    for fn in files_to_fetch:
        p = sdir / fn
        if p.exists():
            p.unlink()
    try:
        sdir.rmdir()
    except OSError:
        pass

    tot_sec = time.time() - t0
    print(
        f"[{sub_id} | Sc {scanner}] Done in {tot_sec:.1f}s | vis_vox={nv_vis} (max_t={vis_max_t:.1f}) | "
        f"RT={summary['rt_target_mean']:.3f}s | wrap={[round(x*100,2) for x in near_wraps]}%",
        flush=True,
    )
    return summary


def group_1samp_stats(vals):
    arr = np.asarray(vals, dtype=float)
    arr = arr[~np.isnan(arr)]
    n = len(arr)
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if n > 1 else float("nan")
    se = sd / math.sqrt(n) if n > 1 else float("nan")
    t_val, p_t = stats.ttest_1samp(arr, 0.0) if n > 2 else (float("nan"), float("nan"))
    try:
        w_stat, p_w = stats.wilcoxon(arr)
    except Exception:
        w_stat, p_w = float("nan"), float("nan")
    t_crit = float(stats.t.ppf(0.975, df=n - 1)) if n > 1 else float("nan")
    ci_lo, ci_hi = mean - t_crit * se, mean + t_crit * se
    return {
        "n": n, "mean": mean, "sd": sd, "se": se,
        "ci_lo": ci_lo, "ci_hi": ci_hi,
        "t": float(t_val), "p_t": float(p_t),
        "p_w": float(p_w),
    }


def te_scaling_group_analysis(summaries, cond: str, win: str, metric: str):
    """
    Gold-standard group-level 3-echo TE-scaling analysis across N = 12 subjects:
      Delta-phi_i(TE_e) = a_i + b_i * TE_e
    Returns per-echo stats, within-subject slope b & intercept a stats (t_11, Wilcoxon),
    and group-mean TE regression (slope, intercept, R^2, zero-intercept ratio test).
    """
    n = len(summaries)
    Y = np.zeros((n, 3), dtype=float)
    TEs = np.zeros((n, 3), dtype=float)
    slopes = np.zeros(n, dtype=float)
    intercepts = np.zeros(n, dtype=float)
    r2_subs = np.zeros(n, dtype=float)
    for i, s in enumerate(summaries):
        te = np.asarray(s["tes_ms"], dtype=float)
        y = np.asarray(s["metrics"][cond]["windows"][win][metric], dtype=float)
        TEs[i] = te
        Y[i] = y
        res = stats.linregress(te, y)
        slopes[i] = res.slope
        intercepts[i] = res.intercept
        r2_subs[i] = res.rvalue ** 2

    mean_te = np.mean(TEs, axis=0)
    mean_y = np.mean(Y, axis=0)
    grp_reg = stats.linregress(mean_te, mean_y)

    # Zero-intercept constrained slope across group means: beta_0 = sum(TE*y) / sum(TE^2)
    beta_zero = float(np.sum(mean_te * mean_y) / np.sum(mean_te ** 2))
    ss_tot = float(np.sum((mean_y - np.mean(mean_y)) ** 2))
    ss_res_free = float(np.sum((mean_y - (grp_reg.intercept + grp_reg.slope * mean_te)) ** 2))
    ss_res_zero = float(np.sum((mean_y - beta_zero * mean_te) ** 2))
    r2_free = float(grp_reg.rvalue ** 2)
    r2_zero = 1.0 - ss_res_zero / max(ss_tot, 1e-18)

    # Also compute per-subject zero-intercept constrained slope & within-subject R2
    return {
        "Y": Y,
        "e1": group_1samp_stats(Y[:, 0]),
        "e2": group_1samp_stats(Y[:, 1]),
        "e3": group_1samp_stats(Y[:, 2]),
        "slope": group_1samp_stats(slopes),          # mrad/ms (= rad/s)
        "intercept": group_1samp_stats(intercepts),  # mrad at TE=0
        "sub_slopes": slopes,
        "sub_intercepts": intercepts,
        "sub_r2_median": float(np.median(r2_subs)),
        "grp_slope": float(grp_reg.slope),
        "grp_intercept": float(grp_reg.intercept),
        "grp_r2_free": r2_free,
        "grp_r2_zero": r2_zero,
        "grp_bz_nT": float(grp_reg.slope * RAD_PER_MS_TO_NT),
    }


def run_ds008792_followup(force: bool = False):
    print("\n" + "=" * 95)
    print("PART 1: MULTI-SUBJECT (N = 12, 4 SCANNERS) 3-ECHO TE-SCALING & STRATIFICATION IN ds008792")
    print("=" * 95)

    summaries = []
    for sub_id, sc in DS8792_COHORT:
        summaries.append(extract_ds008792_subject(sub_id, sc, force=force))

    # 1. Per-subject QC & Task Design Table
    print("\n--- 1.1 Per-Subject Acquisition, Visual BOLD Mask, RT & ISI Summary (N = 12) ---")
    print(f"{'Sub':8s} {'Sc':2s} {'Model':20s} {'VisVox':>6s} {'MaxT':>5s} {'RT(s)':>11s} "
          f"{'ISI med[min-max]':>18s} {'<3.5s':>6s} {'<5s':>5s} {'Wrap%(e1/e2/e3)':>17s}")
    for s in summaries:
        w = s["near_wrap_frac"]
        print(
            f"{s['sub_id']:8s} {s['scanner']:2s} {s['model'][:20]:20s} {s['vis_mask_vox']:6d} "
            f"{s['vis_max_t']:5.1f} {s['rt_target_mean']:.3f}±{s['rt_target_sd']:.3f} "
            f"{s['isi_median']:4.2f} [{s['isi_min']:4.2f}-{s['isi_max']:4.2f}] "
            f"{s['isi_frac_lt_3p5']*100:5.1f}% {s['isi_frac_lt_5p0']*100:4.0f}% "
            f"{w[0]*100:4.1f}/{w[1]*100:4.1f}/{w[2]*100:4.1f}%"
        )

    rts_m = [s["rt_target_mean"] for s in summaries]
    isis_med = [s["isi_median"] for s in summaries]
    isis_lt35 = [s["isi_frac_lt_3p5"] * 100 for s in summaries]
    isis_lt50 = [s["isi_frac_lt_5p0"] * 100 for s in summaries]
    print(f"GROUP (N=12): Target 'X' RT = {np.mean(rts_m):.3f} ± {np.std(rts_m, ddof=1):.3f} s "
          f"(range {np.min(rts_m):.3f}-{np.max(rts_m):.3f} s) | "
          f"Median ISI = {np.mean(isis_med):.3f} s | <3.5s = {np.mean(isis_lt35):.1f}% | <5.0s = {np.mean(isis_lt50):.1f}%")

    # 2. Positive Controls: Visual BOLD Magnitude & 3D BOLD Susceptibility Dipole at [3.5, 5.5] s
    print("\n--- 1.2 Pipeline Positive Controls: BOLD Peak [3.5, 5.5] s (N = 12) ---")
    for cond in ["ALL", "TARGET_X", "PASSIVE_O", "DISTRACTOR"]:
        mag_st = group_1samp_stats([s["metrics"][cond]["windows"]["bold"]["vis_mag"] for s in summaries])
        dip_st = te_scaling_group_analysis(summaries, cond, "bold", "dipole_3d")
        bpn_st = te_scaling_group_analysis(summaries, cond, "bold", "bold_pos_neg")
        print(
            f"  {cond:11s}: Mag = {mag_st['mean']:+.3f}±{mag_st['se']:.3f}% (t={mag_st['t']:+.2f}, p={mag_st['p_t']:.2e}) | "
            f"3D Dipole e1/e2/e3 = {dip_st['e1']['mean']:+.2f}/{dip_st['e2']['mean']:+.2f}/{dip_st['e3']['mean']:+.2f} "
            f"TE_sl={dip_st['slope']['mean']:+.4f}±{dip_st['slope']['se']:.4f} (t={dip_st['slope']['t']:+.2f}, p={dip_st['slope']['p_t']:.3g}, "
            f"int={dip_st['intercept']['mean']:+.2f} p={dip_st['intercept']['p_t']:.2g}, R2={dip_st['grp_r2_free']:.3f}) | "
            f"CV_BOLD_pos-neg e2={bpn_st['e2']['mean']:+.2f} (TE_sl={bpn_st['slope']['mean']:+.4f}, t={bpn_st['slope']['t']:+.2f}, p={bpn_st['slope']['p_t']:.3g})"
        )

    # 3. Gold-Standard 3-Echo TE-Scaling Results in Early Windows [0.1, 0.4] s and [0.1, 0.9] s
    print("\n--- 1.3 Gold-Standard 3-Echo TE-Scaling Across ALL Metrics & Trial Types (N = 12) ---")
    all_te_results = {}
    for win, wlabel in [("fast1", "[0.1, 0.4] s"), ("fast2", "[0.1, 0.9] s")]:
        print(f"\n=== WINDOW {wlabel} (Baseline-Subtracted vs [-0.8, 0.0] s) ===")
        for metric in ["global_phi", "vis_local", "grad_z", "grad_y", "grad_x", "dipole_3d", "bold_pos_neg", "early_cv_pos_neg"]:
            print(f"\n  Metric: {metric}")
            print(f"  {'Condition':12s} | {'e1 (14ms)':>13s} | {'e2 (34ms)':>13s} | {'e3 (54ms)':>13s} | "
                  f"{'TE Slope (mrad/ms)':>22s} {'p_t':>8s} {'p_W':>7s} | {'TE=0 Int':>13s} {'p_int':>7s} | {'R2_grp':>6s}")
            cond_list = ["ALL", "TARGET_X", "PASSIVE_O", "DISTRACTOR", "O_SHORT_ISI", "O_LONG_ISI", "O_AFTER_X", "O_AFTER_O"]
            if metric == "early_cv_pos_neg":
                cond_list = ["ALL", "TARGET_X", "PASSIVE_O", "O_SHORT_ISI", "O_LONG_ISI"]
            for cond in cond_list:
                r = te_scaling_group_analysis(summaries, cond, win, metric)
                all_te_results[(win, metric, cond)] = r
                print(
                    f"  {cond:12s} | {r['e1']['mean']:+6.2f}±{r['e1']['se']:5.2f} | "
                    f"{r['e2']['mean']:+6.2f}±{r['e2']['se']:5.2f} | "
                    f"{r['e3']['mean']:+6.2f}±{r['e3']['se']:5.2f} | "
                    f"{r['slope']['mean']:+7.4f}±{r['slope']['se']:6.4f} (t={r['slope']['t']:+5.2f}) "
                    f"{r['slope']['p_t']:8.3g} {r['slope']['p_w']:7.3g} | "
                    f"{r['intercept']['mean']:+6.2f}±{r['intercept']['se']:5.2f} {r['intercept']['p_t']:7.3g} | "
                    f"{r['grp_r2_free']:6.3f}"
                )

    # 4. Paired Comparisons Across N = 12 Subjects
    print("\n--- 1.4 Direct Paired Tests (N = 12): Target 'X' vs Passive 'O' & ISI Bleed-Through ---")
    pairs = [
        ("TARGET_X", "PASSIVE_O", "Target 'X' minus Passive 'O'"),
        ("O_SHORT_ISI", "O_LONG_ISI", "Passive 'O' Short ISI (<2.8s) minus Long ISI (Q4)"),
        ("O_AFTER_X", "O_AFTER_O", "Passive 'O' after 'X' minus Passive 'O' after 'O'"),
    ]
    for c1, c2, plabel in pairs:
        print(f"\n  >>> {plabel} <<<")
        for win, wlabel in [("fast1", "[0.1,0.4]s"), ("fast2", "[0.1,0.9]s"), ("pre", "pre[-0.8,0]s")]:
            vm_diff = [
                s["metrics"][c1]["windows"][win]["vis_mag"] - s["metrics"][c2]["windows"][win]["vis_mag"]
                for s in summaries
            ]
            st_vm = group_1samp_stats(vm_diff)
            print(f"    {wlabel:12s} vis_mag (%):    diff={st_vm['mean']:+.4f}±{st_vm['se']:.4f} (t={st_vm['t']:+.2f}, p_t={st_vm['p_t']:.3g}, p_W={st_vm['p_w']:.3g})")
            for metric in ["global_phi", "vis_local", "grad_z", "dipole_3d", "bold_pos_neg"]:
                # Compare echo-2 AND TE-slope directly!
                r1 = te_scaling_group_analysis(summaries, c1, win, metric)
                r2 = te_scaling_group_analysis(summaries, c2, win, metric)
                d_e2 = group_1samp_stats(r1["Y"][:, 1] - r2["Y"][:, 1])
                d_sl = group_1samp_stats(r1["sub_slopes"] - r2["sub_slopes"])
                print(
                    f"    {wlabel:12s} {metric:13s}: e2_diff={d_e2['mean']:+7.2f}±{d_e2['se']:5.2f} (t={d_e2['t']:+5.2f}, p={d_e2['p_t']:.3g}) | "
                    f"TE_sl_diff={d_sl['mean']:+.4f}±{d_sl['se']:.4f} (t={d_sl['t']:+5.2f}, p_t={d_sl['p_t']:.3g}, p_W={d_sl['p_w']:.3g})"
                )

    # 5. Per-Subject Breakdown of Key Fast [0.1, 0.4]s & [0.1, 0.9]s TE-Slopes (Target 'X' vs Passive 'O')
    print("\n--- 1.5 Per-Subject Key Metrics (TE-Slope in mrad/ms, Echo-2 in mrad) ---")
    print(f"{'Sub':8s} {'Sc':2s} | {'X_glob_sl':>9s} {'O_glob_sl':>9s} | {'X_vis_sl':>9s} {'O_vis_sl':>9s} | "
          f"{'X_gz_sl':>8s} {'O_gz_sl':>8s} | {'O_sh_mag':>8s} {'O_lg_mag':>8s} | {'O_sh_bpn2':>9s} {'O_lg_bpn2':>9s}")
    for i, s in enumerate(summaries):
        xg = te_scaling_group_analysis([s], "TARGET_X", "fast1", "global_phi")["slope"]["mean"]
        og = te_scaling_group_analysis([s], "PASSIVE_O", "fast1", "global_phi")["slope"]["mean"]
        xv = te_scaling_group_analysis([s], "TARGET_X", "fast1", "vis_local")["slope"]["mean"]
        ov = te_scaling_group_analysis([s], "PASSIVE_O", "fast1", "vis_local")["slope"]["mean"]
        xz = te_scaling_group_analysis([s], "TARGET_X", "fast2", "grad_z")["slope"]["mean"]
        oz = te_scaling_group_analysis([s], "PASSIVE_O", "fast2", "grad_z")["slope"]["mean"]
        m_sh = s["metrics"]["O_SHORT_ISI"]["windows"]["fast2"]["vis_mag"]
        m_lg = s["metrics"]["O_LONG_ISI"]["windows"]["fast2"]["vis_mag"]
        b_sh = s["metrics"]["O_SHORT_ISI"]["windows"]["fast2"]["bold_pos_neg"][1]
        b_lg = s["metrics"]["O_LONG_ISI"]["windows"]["fast2"]["bold_pos_neg"][1]
        print(
            f"{s['sub_id']:8s} {s['scanner']:2s} | {xg:+9.3f} {og:+9.3f} | {xv:+9.3f} {ov:+9.3f} | "
            f"{xz:+8.4f} {oz:+8.4f} | {m_sh:+8.3f} {m_lg:+8.3f} | {b_sh:+9.2f} {b_lg:+9.2f}"
        )

    # 6. Trial-level preceding-ISI correlation on Passive 'O' across N = 12 subjects
    print("\n--- 1.6 Group Summary of Trial-Level Preceding-ISI Correlations on Passive 'O' (N = 12) ---")
    for wname in ["pre", "fast2", "fast2_raw"]:
        for key in ["vis_mag", "vis_local_e2", "dipole_3d_e2", "grad_z_e2", "bold_pos_neg_e2"]:
            rs = [s["isi_corrs"][wname][key]["r"] for s in summaries if key in s["isi_corrs"].get(wname, {})]
            if rs:
                st = group_1samp_stats(rs)
                print(f"  {wname:9s} {key:15s}: mean r = {st['mean']:+.4f} ± {st['se']:.4f} (t={st['t']:+.2f}, p_t={st['p_t']:.3g}, p_W={st['p_w']:.3g})")

    # 7. Event-locked respiration (physio.tsv.gz) across N = 12 subjects
    print("\n--- 1.7 Event-Locked Respiration Change (physio.tsv.gz, z-scored bellows, N = 12) ---")
    for ttype in ["target", "frequent"]:
        v1 = [s["physio"][ttype]["dResp_0_0p5"] for s in summaries if ttype in s.get("physio", {})]
        v2 = [s["physio"][ttype]["dResp_0p5_1p5"] for s in summaries if ttype in s.get("physio", {})]
        s1 = group_1samp_stats(v1)
        s2 = group_1samp_stats(v2)
        print(
            f"  {ttype:9s} (N={s1['n']}): [0.0,0.5]s dResp={s1['mean']:+.4f}±{s1['se']:.4f} (t={s1['t']:+.2f}, p={s1['p_t']:.3g}) | "
            f"[0.5,1.5]s dResp={s2['mean']:+.4f}±{s2['se']:.4f} (t={s2['t']:+.2f}, p={s2['p_t']:.3g})"
        )
    # Paired Target vs Frequent respiration
    dt1 = [
        s["physio"]["target"]["dResp_0_0p5"] - s["physio"]["frequent"]["dResp_0_0p5"]
        for s in summaries if "target" in s.get("physio", {}) and "frequent" in s.get("physio", {})
    ]
    dt2 = [
        s["physio"]["target"]["dResp_0p5_1p5"] - s["physio"]["frequent"]["dResp_0p5_1p5"]
        for s in summaries if "target" in s.get("physio", {}) and "frequent" in s.get("physio", {})
    ]
    p1 = group_1samp_stats(dt1)
    p2 = group_1samp_stats(dt2)
    print(f"  Paired X-O: [0.0,0.5]s diff={p1['mean']:+.4f}±{p1['se']:.4f} (t={p1['t']:+.2f}, p={p1['p_t']:.3g}) | "
          f"[0.5,1.5]s diff={p2['mean']:+.4f}±{p2['se']:.4f} (t={p2['t']:+.2f}, p={p2['p_t']:.3g})")

    # Save complete ds008792 summary bundle
    with open(CACHE_DIR / "ds008792_group_summaries.json", "w") as f:
        json.dump(summaries, f, indent=2)
    return summaries


# ==============================================================================
# PART 2: ds005127 NIGHT-1 WITHDRAWALS (sub-00040, sub-00067) vs TWO-NIGHT SLEEPERS
# ==============================================================================
def ensure_jadz_io():
    (CODE_DIR / "jadz_io").mkdir(parents=True, exist_ok=True)
    (CODE_DIR / "jadz_lib").mkdir(parents=True, exist_ok=True)
    base = f"{S3_BASE}/ds005127/code/python"
    for pkg, files in [
        ("jadz_io", ["__init__.py", "read_data.py", "save_data.py", "std_data_fmt.py", "std_data_rev.py"]),
        ("jadz_lib", ["__init__.py", "error_message.py", "size_of.py", "systime.py", "type_of.py", "type_size.py"]),
    ]:
        for fn in files:
            download_file(f"{base}/{pkg}/{fn}", CODE_DIR / pkg / fn)
    if str(CODE_DIR) not in sys.path:
        sys.path.insert(0, str(CODE_DIR))


def parse_sleep_stages_per_tr(slp_path: Path, n_vols: int, tr: float = 3.0):
    epochs = []
    with open(slp_path) as f:
        for line in f:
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


def compute_fd_power(mot: np.ndarray):
    """
    AFNI 3dvolreg .1D columns: roll, pitch, yaw (degrees), dS, dL, dP (mm).
    Power et al. (2012) FD = sum(|d_trans_mm|) + 50mm * (pi/180) * sum(|d_rot_deg|).
    Also returns Euclidean 6-DOF derivative (with 50mm arc conversion for rotations).
    """
    dm = np.diff(mot, axis=0)
    rot_mm = dm[:, :3] * (50.0 * math.pi / 180.0)
    trans_mm = dm[:, 3:6]
    fd_l1 = np.sum(np.abs(rot_mm), axis=1) + np.sum(np.abs(trans_mm), axis=1)
    fd_l2 = np.sqrt(np.sum(rot_mm ** 2, axis=1) + np.sum(trans_mm ** 2, axis=1))
    # Pad first TR with 0 to align length nt
    return np.concatenate([[0.0], fd_l1]), np.concatenate([[0.0], fd_l2])


def extract_physio_run_n2n3(run_key: str, run_id: str, stages: np.ndarray, fd_l1: np.ndarray, force: bool = False):
    """Download one physio_prepro .svd, extract N2+N3 unaliased respiratory PSD & apnea/irregularity metrics, delete .svd."""
    DS5127_PHYSIO_CACHE.mkdir(parents=True, exist_ok=True)
    cjson = DS5127_PHYSIO_CACHE / f"{run_id}_resp.json"
    if cjson.exists() and not force:
        with open(cjson) as f:
            return json.load(f)

    ensure_jadz_io()
    from jadz_io.read_data import read_data

    tmp_svd = DS5127_TMP / f"{run_id}.svd"
    download_file(f"{S3_BASE}/{run_key}", tmp_svd, timeout=180)
    d, _ = read_data(str(tmp_svd))
    p = d[0]
    tmp_svd.unlink(missing_ok=True)

    t_arr = np.asarray(p["TIME"], dtype=np.float64)
    resp = np.asarray(p["RESPIRATION"], dtype=np.float64).ravel()
    resp_peaks = np.asarray(p["RESP_TIME"], dtype=np.float64).ravel()
    resp_amp = np.asarray(p["RESP_AMP"], dtype=np.float64).ravel()
    q_score = float(np.asarray(p["RESP_QUALITY_SCORE"]).ravel()[0])
    snr_est = float(np.asarray(p["RESP_SNR_ESTIMATE"]).ravel()[0])

    dt = float(np.median(np.diff(t_arr)))
    fs = 1.0 / dt

    # Build N2+N3 sample mask from stages (TR = 3.0 s, MRI t=0 at t_arr==0)
    n_vols = len(stages)
    nrem_tr = (stages == "N2") | (stages == "N3")
    # Map each sample in t_arr to its TR index
    tr_idx = np.floor(t_arr / 3.0).astype(int)
    in_nrem = (tr_idx >= 0) & (tr_idx < n_vols)
    in_nrem[in_nrem] = nrem_tr[tr_idx[in_nrem]]

    # Decimate to 20 Hz for clean Welch PSD (Nyquist = 10 Hz, covers all resp harmonics)
    dec = max(1, int(round(fs / 20.0)))
    t_20 = t_arr[::dec]
    r_20 = resp[::dec]
    m_20 = in_nrem[::dec]
    fs_20 = fs / dec

    r_nrem = r_20[m_20]
    # Remove NaNs/Infs and detrend
    r_nrem = r_nrem[np.isfinite(r_nrem)]
    r_nrem_dt = signal.detrend(r_nrem)
    r_std = float(np.std(r_nrem_dt))
    r_z = r_nrem_dt / max(r_std, 1e-6)

    # Welch PSD on raw detrended bellows (units^2/Hz) AND z-scored bellows (fractional power)
    nperseg = min(len(r_nrem_dt), int(round(120.0 * fs_20)))  # 120-s window -> 0.0083 Hz freq resolution!
    freqs, psd_raw = signal.welch(r_nrem_dt, fs=fs_20, nperseg=nperseg)
    _, psd_norm = signal.welch(r_z, fs=fs_20, nperseg=nperseg)

    def band_power(f_arr, p_arr, f0, f1):
        m = (f_arr >= f0) & (f_arr <= f1)
        if m.sum() < 2:
            return 0.0
        return float(np.trapezoid(p_arr[m], f_arr[m]))

    p_resp_raw = band_power(freqs, psd_raw, 0.15, 0.45)      # normal respiratory band (9-27 bpm)
    p_resp_broad = band_power(freqs, psd_raw, 0.10, 0.50)    # broad respiratory band
    p_apnea_raw = band_power(freqs, psd_raw, 0.01, 0.08)     # periodic breathing / apnea-cycle (12.5-100 s)
    p_tot_raw = band_power(freqs, psd_raw, 0.01, 1.00)

    p_resp_frac = band_power(freqs, psd_norm, 0.15, 0.45) / max(band_power(freqs, psd_norm, 0.01, 1.00), 1e-12)
    p_apnea_frac = band_power(freqs, psd_norm, 0.01, 0.08) / max(band_power(freqs, psd_norm, 0.01, 1.00), 1e-12)

    # Breath-to-breath intervals (BBI) strictly inside N2+N3
    pk_tr = np.floor(resp_peaks / 3.0).astype(int)
    pk_ok = (pk_tr >= 0) & (pk_tr < n_vols)
    pk_ok[pk_ok] = nrem_tr[pk_tr[pk_ok]]
    # Only keep consecutive peaks where both are inside N2+N3 and belong to contiguous N2+N3 (gap < 30 s)
    bbis = []
    amps_nrem = []
    for k in range(len(resp_peaks)):
        if pk_ok[k] and k < len(resp_amp):
            amps_nrem.append(float(resp_amp[k]))
        if k > 0 and pk_ok[k] and pk_ok[k - 1]:
            gap = float(resp_peaks[k] - resp_peaks[k - 1])
            # Check that all TRs between the two peaks are N2+N3 (avoid bridging across wake gaps!)
            t_a, t_b = int(pk_tr[k - 1]), int(pk_tr[k])
            if np.all(nrem_tr[t_a:t_b + 1]) and gap > 0.5:
                bbis.append(gap)
    bbis = np.asarray(bbis, dtype=float)
    amps_nrem = np.asarray(amps_nrem, dtype=float)

    # Per-TR respiratory amplitude envelope vs FD correlation during N2+N3
    # Compute bellows std inside each 3-s TR
    resp_tr_std = np.full(n_vols, np.nan, dtype=float)
    for v in range(n_vols):
        if nrem_tr[v]:
            mv = (t_20 >= v * 3.0) & (t_20 < (v + 1) * 3.0)
            if mv.sum() >= 10:
                resp_tr_std[v] = float(np.std(r_20[mv]))
    valid_corr = nrem_tr & np.isfinite(resp_tr_std) & np.isfinite(fd_l1)
    if valid_corr.sum() > 15:
        r_resp_fd, p_resp_fd = stats.spearmanr(resp_tr_std[valid_corr], fd_l1[valid_corr])
    else:
        r_resp_fd, p_resp_fd = float("nan"), float("nan")

    out = {
        "run_id": run_id,
        "nrem_trs": int(nrem_tr.sum()),
        "nrem_sec": float(nrem_tr.sum() * 3.0),
        "resp_quality_score": q_score,
        "resp_snr_est": snr_est,
        "resp_rms_raw": r_std,
        "p_resp_015_045_raw": p_resp_raw,
        "p_resp_010_050_raw": p_resp_broad,
        "p_apnea_001_008_raw": p_apnea_raw,
        "p_tot_001_100_raw": p_tot_raw,
        "p_resp_frac": float(p_resp_frac),
        "p_apnea_frac": float(p_apnea_frac),
        "apnea_to_resp_ratio": float(p_apnea_raw / max(p_resp_raw, 1e-12)),
        "n_breaths_nrem": int(len(bbis)),
        "bbi_median_s": float(np.median(bbis)) if len(bbis) else float("nan"),
        "bbi_mean_s": float(np.mean(bbis)) if len(bbis) else float("nan"),
        "bbi_sd_s": float(np.std(bbis, ddof=1)) if len(bbis) > 1 else float("nan"),
        "bbi_cv": float(np.std(bbis, ddof=1) / np.mean(bbis)) if len(bbis) > 1 else float("nan"),
        "bbi_max_s": float(np.max(bbis)) if len(bbis) else float("nan"),
        "frac_bbi_gt_8s": float(np.mean(bbis > 8.0)) if len(bbis) else float("nan"),
        "frac_bbi_gt_10s": float(np.mean(bbis > 10.0)) if len(bbis) else float("nan"),
        "time_frac_bbi_gt_8s": float(np.sum(bbis[bbis > 8.0]) / np.sum(bbis)) if len(bbis) else float("nan"),
        "time_frac_bbi_gt_10s": float(np.sum(bbis[bbis > 10.0]) / np.sum(bbis)) if len(bbis) else float("nan"),
        "resp_amp_mean": float(np.mean(amps_nrem)) if len(amps_nrem) else float("nan"),
        "resp_amp_cv": float(np.std(amps_nrem, ddof=1) / max(np.mean(amps_nrem), 1e-12)) if len(amps_nrem) > 1 else float("nan"),
        "spearman_respStd_vs_FD": float(r_resp_fd),
        "spearman_respStd_vs_FD_p": float(p_resp_fd),
    }
    with open(cjson, "w") as f:
        json.dump(out, f, indent=2)
    return out


def run_ds005127_followup(force: bool = False):
    print("\n" + "=" * 95)
    print("PART 2: DIRECT QUANTIFICATION OF ds005127 NIGHT-1 WITHDRAWALS (sub-00040, sub-00067) vs TWO-NIGHT SLEEPERS")
    print("=" * 95)

    DS5127_META.mkdir(parents=True, exist_ok=True)
    # Download participants.tsv
    ptsv = download_file(f"{S3_BASE}/ds005127/participants.tsv", DS5127_META / "participants.tsv")
    part_info = {}
    with open(ptsv) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            part_info[row["participant_id"]] = row

    # List S3 keys for motionpars, sleep_scoring_mr, physio_prepro, func-complex, eeg_gac_cbc
    print("Listing ds005127 S3 keys...", flush=True)
    mot_keys = [k for k, _ in list_all_s3("ds005127/derivatives/afni_proc_motionpars/") if k.endswith(".1D")]
    slp_keys = [k for k, _ in list_all_s3("ds005127/derivatives/sleep_scoring_mr/") if k.endswith(".txt")]
    phy_keys = [(k, sz) for k, sz in list_all_s3("ds005127/derivatives/physio_prepro/") if k.endswith(".svd")]
    eeg_keys = [k for k, _ in list_all_s3("ds005127/derivatives/eeg_gac_cbc/") if k.endswith(".vhdr")]

    def run_id_from_key(k: str) -> str:
        base = os.path.basename(k)
        for ext in [".1D", ".txt", ".svd", "_eeg.vhdr", ".vhdr"]:
            if base.endswith(ext):
                return base[:-len(ext)]
        return base

    mot_map = {run_id_from_key(k): k for k in mot_keys}
    slp_map = {run_id_from_key(k): k for k in slp_keys}
    phy_map = {run_id_from_key(k): (k, sz) for k, sz in phy_keys}
    eeg_set = {run_id_from_key(k) for k in eeg_keys}

    # Check which subjects have ses-1 / ses-2 in func-complex
    fc_runs = set()
    for sub in sorted(part_info):
        for k, _ in list_all_s3(f"ds005127/{sub}/"):
            if "/func-complex/" in k and "task-sleep" in k and k.endswith("_bold.nii.gz"):
                rid = os.path.basename(k).replace("_bold.nii.gz", "")
                fc_runs.add(rid)

    print(f"Found {len(mot_map)} motion.1D, {len(slp_map)} sleep_score.txt, {len(phy_map)} physio.svd, "
          f"{len(eeg_set)} eeg_gac_cbc, {len(fc_runs)} func-complex runs.", flush=True)

    # Download all motion.1D and sleep_scoring_mr/*.txt in parallel (only ~10 MB total!)
    dl_tasks = []
    for rid, k in mot_map.items():
        dl_tasks.append((f"{S3_BASE}/{k}", DS5127_META / "motion" / f"{rid}.1D"))
    for rid, k in slp_map.items():
        dl_tasks.append((f"{S3_BASE}/{k}", DS5127_META / "sleep" / f"{rid}.txt"))

    print(f"Syncing {len(dl_tasks)} compact motion/sleep files across all 16 subjects...", flush=True)
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = [ex.submit(download_file, u, d) for u, d in dl_tasks]
        for fut in as_completed(futs):
            fut.result()

    # Aggregate per-subject N2+N3 motion statistics across all 16 subjects
    sub_stats = {}
    physio_candidates = {}  # sub -> list of (nrem_trs, rid, phy_key, phy_mb, stages, fd_l1)

    for sub in sorted(part_info):
        rids = sorted([r for r in mot_map if r.startswith(sub + "_")])
        sessions = sorted(set(r.split("_")[1] for r in rids))
        fc_sessions = sorted(set(r.split("_")[1] for r in fc_runs if r.startswith(sub + "_")))

        all_fd_nrem = []
        all_fd2_nrem = []
        all_fd_all = []
        all_mot_rms_nrem = []
        hf_motion_psd_runs = []  # weighted by nrem_trs
        hf_motion_weights = []
        nrem_trs_total = 0
        nrem_trs_matched = 0
        n3_trs_total = 0
        all_trs_total = 0
        wake_trs_total = 0
        n_runs_scored = 0
        physio_candidates[sub] = []

        for rid in rids:
            mot = np.loadtxt(DS5127_META / "motion" / f"{rid}.1D")
            if mot.ndim == 1:
                mot = mot[None, :]
            nt = mot.shape[0]
            all_trs_total += nt
            fd_l1, fd_l2 = compute_fd_power(mot)
            all_fd_all.append(fd_l1[1:])

            if rid not in slp_map:
                continue
            n_runs_scored += 1
            stages = parse_sleep_stages_per_tr(DS5127_META / "sleep" / f"{rid}.txt", nt, tr=3.0)
            nrem = (stages == "N2") | (stages == "N3")
            n3 = (stages == "N3")
            wake = (stages == "W")
            nrem_cnt = int(nrem.sum())
            nrem_trs_total += nrem_cnt
            n3_trs_total += int(n3.sum())
            wake_trs_total += int(wake.sum())
            if rid in fc_runs and rid in eeg_set:
                nrem_trs_matched += nrem_cnt

            if nrem_cnt >= 10:
                # Exclude index 0 where FD is padded to 0
                nrem_fd_mask = nrem.copy()
                nrem_fd_mask[0] = False
                all_fd_nrem.append(fd_l1[nrem_fd_mask])
                all_fd2_nrem.append(fd_l2[nrem_fd_mask])

                # Detrended 6-DOF displacement RMS during N2+N3 (rotations scaled by 50mm arc)
                mot_mm = mot.copy()
                mot_mm[:, :3] *= (50.0 * math.pi / 180.0)
                mot_nrem = signal.detrend(mot_mm[nrem], axis=0)
                disp_norm = np.sqrt(np.sum(mot_nrem ** 2, axis=1))
                all_mot_rms_nrem.append(disp_norm)

                # Aliased respiratory-band motion PSD (0.05-0.1667 Hz at TR=3s) on contiguous N2+N3
                if nrem_cnt >= 32:
                    fs_tr = 1.0 / 3.0
                    nper = min(nrem_cnt, 64)
                    # Sum PSD across 6 motion axes (in mm^2/Hz)
                    p_hf_sum = 0.0
                    for ax in range(6):
                        f_ax, p_ax = signal.welch(mot_nrem[:, ax], fs=fs_tr, nperseg=nper)
                        m_hf = (f_ax >= 0.05) & (f_ax <= 0.1667)
                        p_hf_sum += float(np.trapezoid(p_ax[m_hf], f_ax[m_hf]))
                    hf_motion_psd_runs.append(p_hf_sum)
                    hf_motion_weights.append(nrem_cnt)

                if rid in phy_map:
                    pk, psz = phy_map[rid]
                    physio_candidates[sub].append((nrem_cnt, rid, pk, psz / 1e6, stages, fd_l1))

        fd_nrem = np.concatenate(all_fd_nrem) if all_fd_nrem else np.array([])
        fd2_nrem = np.concatenate(all_fd2_nrem) if all_fd2_nrem else np.array([])
        fd_all = np.concatenate(all_fd_all) if all_fd_all else np.array([])
        disp_nrem = np.concatenate(all_mot_rms_nrem) if all_mot_rms_nrem else np.array([])
        hf_psd = (
            float(np.average(hf_motion_psd_runs, weights=hf_motion_weights))
            if hf_motion_psd_runs else float("nan")
        )

        group_tag = (
            "EXCL_N1" if sub == "sub-00002"
            else ("NIGHT1_WD" if len(sessions) == 1 else ("2N_1FC" if len(fc_sessions) == 1 else "2NIGHT"))
        )
        sub_stats[sub] = {
            "sub_id": sub,
            "sex": part_info[sub]["sex"],
            "age": float(part_info[sub]["age"]),
            "group": group_tag,
            "n_nights": len(sessions),
            "n_fc_nights": len(fc_sessions),
            "n_runs_mot": len(rids),
            "n_runs_scored": n_runs_scored,
            "nrem_h_all": nrem_trs_total * 3.0 / 3600.0,
            "nrem_h_matched": nrem_trs_matched * 3.0 / 3600.0,
            "n3_h_all": n3_trs_total * 3.0 / 3600.0,
            "nrem_trs": nrem_trs_total,
            "fd_rms_nrem": float(np.sqrt(np.mean(fd_nrem ** 2))) if len(fd_nrem) else float("nan"),
            "fd_l2_rms_nrem": float(np.sqrt(np.mean(fd2_nrem ** 2))) if len(fd2_nrem) else float("nan"),
            "fd_mean_nrem": float(np.mean(fd_nrem)) if len(fd_nrem) else float("nan"),
            "fd_med_nrem": float(np.median(fd_nrem)) if len(fd_nrem) else float("nan"),
            "fd_p95_nrem": float(np.percentile(fd_nrem, 95)) if len(fd_nrem) else float("nan"),
            "fd_gt02_pct": float(np.mean(fd_nrem > 0.2) * 100.0) if len(fd_nrem) else float("nan"),
            "fd_gt05_pct": float(np.mean(fd_nrem > 0.5) * 100.0) if len(fd_nrem) else float("nan"),
            "disp_rms_nrem": float(np.sqrt(np.mean(disp_nrem ** 2))) if len(disp_nrem) else float("nan"),
            "hf_mot_pow_nrem": hf_psd,
            "fd_rms_all": float(np.sqrt(np.mean(fd_all ** 2))) if len(fd_all) else float("nan"),
        }

    # Print full 16-subject motion table sorted by FD RMS during N2+N3
    print("\n--- 2.1 ALL 16 Subjects in ds005127: N2+N3 Sleep Head-Motion & Aliased Resp-Motion Power ---")
    print(
        f"{'Sub':10s} {'Grp':9s} {'Sex':3s} {'Ngt':3s} {'N23_m(h)':>8s} {'N3(h)':>5s} | "
        f"{'FD_RMS':>7s} {'FD_med':>7s} {'FD_P95':>7s} {'>0.2mm':>7s} {'>0.5mm':>7s} | "
        f"{'6DOF_RMS':>8s} {'HF_MotP':>8s} {'FD_All':>7s}"
    )
    ordered = sorted(sub_stats.values(), key=lambda x: (-1 if np.isnan(x["fd_rms_nrem"]) else x["fd_rms_nrem"]), reverse=True)
    for st in ordered:
        print(
            f"{st['sub_id']:10s} {st['group']:9s} {st['sex']:3s} {st['n_nights']:3d} "
            f"{st['nrem_h_matched']:8.2f} {st['n3_h_all']:5.2f} | "
            f"{st['fd_rms_nrem']:7.4f} {st['fd_med_nrem']:7.4f} {st['fd_p95_nrem']:7.4f} "
            f"{st['fd_gt02_pct']:6.1f}% {st['fd_gt05_pct']:6.1f}% | "
            f"{st['disp_rms_nrem']:8.4f} {st['hf_mot_pow_nrem']:8.4f} {st['fd_rms_all']:7.4f}"
        )

    # Group comparison: Night-1 withdrawals (sub-00040, sub-00067) vs all 13 two-night sleepers
    two_night = [v for v in sub_stats.values() if v["n_nights"] == 2]
    n1_wd = [sub_stats["sub-00040"], sub_stats["sub-00067"]]
    print("\n--- 2.2 Night-1 Withdrawals (sub-00040, sub-00067) vs 13 Two-Night Sleepers (N2+N3 Motion) ---")
    for key, label in [
        ("fd_rms_nrem", "FD RMS (mm)"),
        ("fd_med_nrem", "Median FD (mm)"),
        ("fd_p95_nrem", "P95 FD (mm)"),
        ("fd_gt02_pct", "% TRs FD > 0.2 mm"),
        ("fd_gt05_pct", "% TRs FD > 0.5 mm"),
        ("disp_rms_nrem", "6-DOF Disp RMS (mm)"),
        ("hf_mot_pow_nrem", "Aliased Resp-Band Mot Power (0.05-0.167 Hz, mm^2)"),
    ]:
        tn_vals = np.array([v[key] for v in two_night], dtype=float)
        v40 = sub_stats["sub-00040"][key]
        v67 = sub_stats["sub-00067"][key]
        med_tn = float(np.median(tn_vals))
        mean_tn = float(np.mean(tn_vals))
        sd_tn = float(np.std(tn_vals, ddof=1))
        rank40 = int(np.sum(tn_vals > v40) + 1)  # 1 = highest among 13+1
        rank67 = int(np.sum(tn_vals > v67) + 1)
        u_stat, p_u = stats.mannwhitneyu([v40, v67], tn_vals, alternative="two-sided")
        print(
            f"  {label:50s}: 2N med={med_tn:.4f} (mean={mean_tn:.4f}±{sd_tn:.4f}) | "
            f"sub-00040={v40:.4f} ({v40/med_tn:.2f}x med, rank {rank40}/14) | "
            f"sub-00067={v67:.4f} ({v67/med_tn:.2f}x med, rank {rank67}/14) | MW p={p_u:.3g}"
        )

    # 2.3 Direct 1000 Hz Respiratory Belt Analysis (physio_prepro/*.svd) during N2+N3
    print("\n--- 2.3 Direct 1000 Hz Respiratory Belt Analysis During N2+N3 Sleep (physio_prepro/*.svd) ---")
    target_subs = DS5127_NIGHT1_WITHDRAWALS + DS5127_PHYSIO_TWO_NIGHT
    physio_by_sub = {}
    for sub in target_subs:
        cands = sorted(physio_candidates[sub], key=lambda x: x[0], reverse=True)
        # For Night-1 withdrawals: analyze ALL runs with >= 10 N2+N3 TRs;
        # For 2-night comparison sleepers: analyze top 4 longest N2+N3 runs (spanning ~1.5-2.5 h of N2+N3 each!)
        chosen = cands if sub in DS5127_NIGHT1_WITHDRAWALS else cands[:4]
        print(f"  [{sub}] Analyzing {len(chosen)} N2+N3 physio_prepro runs ({sum(c[0] for c in chosen)*3/60:.1f} min N2+N3)...", flush=True)
        run_outs = []
        for nrem_cnt, rid, pk, pmb, stages, fd_l1 in chosen:
            run_outs.append(extract_physio_run_n2n3(pk, rid, stages, fd_l1, force=force))
        # Aggregate weighted by nrem_trs (or breaths)
        w_tr = np.array([r["nrem_trs"] for r in run_outs], dtype=float)
        w_br = np.array([max(r["n_breaths_nrem"], 1) for r in run_outs], dtype=float)
        agg = {
            "sub_id": sub,
            "group": sub_stats[sub]["group"],
            "n_runs": len(run_outs),
            "nrem_min": float(np.sum(w_tr) * 3.0 / 60.0),
            "n_breaths": int(np.sum([r["n_breaths_nrem"] for r in run_outs])),
            "resp_rms_raw": float(np.average([r["resp_rms_raw"] for r in run_outs], weights=w_tr)),
            "p_resp_015_045_raw": float(np.average([r["p_resp_015_045_raw"] for r in run_outs], weights=w_tr)),
            "p_apnea_001_008_raw": float(np.average([r["p_apnea_001_008_raw"] for r in run_outs], weights=w_tr)),
            "p_resp_frac": float(np.average([r["p_resp_frac"] for r in run_outs], weights=w_tr)),
            "p_apnea_frac": float(np.average([r["p_apnea_frac"] for r in run_outs], weights=w_tr)),
            "apnea_to_resp_ratio": float(np.average([r["apnea_to_resp_ratio"] for r in run_outs], weights=w_tr)),
            "bbi_median_s": float(np.average([r["bbi_median_s"] for r in run_outs], weights=w_br)),
            "bbi_cv": float(np.average([r["bbi_cv"] for r in run_outs], weights=w_br)),
            "bbi_max_s": float(np.max([r["bbi_max_s"] for r in run_outs])),
            "frac_bbi_gt_8s": float(np.average([r["frac_bbi_gt_8s"] for r in run_outs], weights=w_br)) * 100.0,
            "frac_bbi_gt_10s": float(np.average([r["frac_bbi_gt_10s"] for r in run_outs], weights=w_br)) * 100.0,
            "time_frac_bbi_gt_8s": float(np.average([r["time_frac_bbi_gt_8s"] for r in run_outs], weights=w_tr)) * 100.0,
            "resp_amp_cv": float(np.average([r["resp_amp_cv"] for r in run_outs], weights=w_br)),
            "resp_quality_score": float(np.average([r["resp_quality_score"] for r in run_outs], weights=w_tr)),
            "spearman_respStd_vs_FD": float(np.nanmean([r["spearman_respStd_vs_FD"] for r in run_outs])),
            "runs": run_outs,
        }
        physio_by_sub[sub] = agg

    print(
        f"\n{'Sub':10s} {'Grp':9s} {'Runs':>4s} {'N23m':>6s} | {'RespPow':>8s} {'ApnPow':>8s} {'Apn/Rsp':>7s} "
        f"{'RspFr%':>6s} {'ApnFr%':>6s} | {'BBI_med':>7s} {'BBI_CV':>6s} {'MaxBBI':>6s} {'>8s%':>6s} {'>10s%':>6s} "
        f"{'AmpCV':>6s} {'Qual':>5s} {'r(R,FD)':>7s}"
    )
    for sub in target_subs:
        a = physio_by_sub[sub]
        print(
            f"{a['sub_id']:10s} {a['group']:9s} {a['n_runs']:4d} {a['nrem_min']:6.1f} | "
            f"{a['p_resp_015_045_raw']:8.2f} {a['p_apnea_001_008_raw']:8.2f} {a['apnea_to_resp_ratio']:7.3f} "
            f"{a['p_resp_frac']*100:5.1f}% {a['p_apnea_frac']*100:5.1f}% | "
            f"{a['bbi_median_s']:6.2f}s {a['bbi_cv']:6.3f} {a['bbi_max_s']:5.1f}s "
            f"{a['frac_bbi_gt_8s']:5.2f}% {a['frac_bbi_gt_10s']:5.2f}% "
            f"{a['resp_amp_cv']:6.3f} {a['resp_quality_score']:5.2f} {a['spearman_respStd_vs_FD']:+7.3f}"
        )

    out_bundle = {"motion_all16": sub_stats, "physio_subset": physio_by_sub}
    with open(CACHE_DIR / "ds005127_followup_summary.json", "w") as f:
        json.dump(out_bundle, f, indent=2)
    return out_bundle


def main():
    parser = argparse.ArgumentParser(description="Conjecture #233 Decisive Open Follow-Up Analysis")
    parser.add_argument("--part", choices=["all", "ds008792", "ds005127"], default="all")
    parser.add_argument("--force", action="store_true", help="Recompute cached summaries")
    args = parser.parse_args()

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    if args.part in ("all", "ds005127"):
        run_ds005127_followup(force=args.force)
    if args.part in ("all", "ds008792"):
        run_ds008792_followup(force=args.force)


if __name__ == "__main__":
    main()
