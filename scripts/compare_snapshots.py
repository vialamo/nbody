#!/usr/bin/env python3
"""
compare_snapshots-v2.py — Multi-snapshot timeline divergence analyzer, plotter,
and single-snapshot HDF5 inspector.

Modes:
  1. Folder Timeline Mode (default when two directories are passed without --snap):
     Scans all common snapshot_NNNN.hdf5 files across two simulation folders
     (continuing seamlessly even after star formation causes /Gas and /Stars
     array dimensions to differ), separates Morton-sort array-index swaps from
     true 3D physical divergence, identifies key divergence milestones and the
     3D spatial hotspot where the runs first split, and saves a 4-panel plot.

  2. Single-Snapshot Mode (when two .hdf5 files are passed, or --snap N is set):
     Performs a deep attribute + dataset inspection of a single pair of
     snapshots, handling t > 0 evolved snapshots and SHAPE_MISMATCH gracefully.

Usage:
    # Full simulation timeline analysis + 4-panel plot:
    python3 compare_snapshots-v2.py run_dir_a/ run_dir_b/
    python3 compare_snapshots-v2.py run_dir_a/ run_dir_b/ -o divergence.png --csv timeline.csv

    # Deep inspection of a single snapshot index (e.g. right at the detected onset):
    python3 compare_snapshots-v2.py run_dir_a/ run_dir_b/ --snap 51
    python3 compare_snapshots-v2.py snap_a.hdf5 snap_b.hdf5
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import h5py
import numpy as np

try:
    from scipy.spatial import cKDTree  # type: ignore

    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False


SNAPSHOT_REGEX = re.compile(r"^snapshot_(\d+)\.hdf5$")

POSITION_AXIS_MAP = {
    "position_x": 0,
    "position_y": 1,
    "position_z": 2,
}

IC_PRIMARY_FIELDS = {
    "position_x",
    "position_y",
    "position_z",
    "velocity_x",
    "velocity_y",
    "velocity_z",
    "mass",
    "internal_energy",
    "metal_fraction",
    "metal_frac",
}

INIT_DERIVED_FIELDS = {
    "acceleration_x",
    "acceleration_y",
    "acceleration_z",
    "density",
    "smoothing_length",
    "pressure",
    "entropy",
    "total_energy",
    "temperature",
    "grad_p",
    "condition_number",
    "n_enc",
}

HPC_RUNTIME_CONFIG_KEYS = {
    "num_threads",
    "use_gpu",
    "glass_folder_path",
    "cooling_table_path",
}


# ==============================================================================
# Common HDF5 & Periodic Geometry Helpers
# ==============================================================================


def normalize_attr_value(val: Any) -> Any:
    if isinstance(val, np.ndarray) and val.ndim == 0:
        val = val.item()
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace").rstrip("\x00")
    if isinstance(val, str):
        return val.rstrip("\x00")
    if isinstance(val, (np.integer,)):
        return int(val)
    if isinstance(val, (np.floating,)):
        return float(val)
    if isinstance(val, (np.bool_,)):
        return bool(val)
    return val


def get_attr_float(grp: h5py.Group, key: str, default: float = 0.0) -> float:
    if key not in grp.attrs:
        return default
    return float(normalize_attr_value(grp.attrs[key]))


def extract_domain_box(h5file: h5py.File) -> Optional[Tuple[float, float, float]]:
    if "Config" not in h5file:
        return None
    cfg = h5file["Config"].attrs
    fallback = float(normalize_attr_value(cfg.get("domain_size", 0.0)))
    lx = float(normalize_attr_value(cfg.get("domain_size_x", fallback)))
    ly = float(normalize_attr_value(cfg.get("domain_size_y", fallback)))
    lz = float(normalize_attr_value(cfg.get("domain_size_z", fallback)))
    if lx > 0.0 and ly > 0.0 and lz > 0.0:
        return (lx, ly, lz)
    return None


def wrap_into_box(coords: np.ndarray, box: Tuple[float, float, float]) -> np.ndarray:
    box_arr = np.asarray(box, dtype=np.float64)
    wrapped = np.mod(coords, box_arr)
    for ax in range(3):
        wrapped[wrapped[:, ax] >= box_arr[ax], ax] = 0.0
    return wrapped


def periodic_delta_vec(
    pts_a: np.ndarray,
    pts_b: np.ndarray,
    domain_box: Optional[Tuple[float, float, float]],
) -> np.ndarray:
    diff = pts_a - pts_b
    if domain_box is not None:
        for ax in range(3):
            L = domain_box[ax]
            if L > 0.0:
                diff[:, ax] -= L * np.round(diff[:, ax] / L)
    return diff


def safe_rel_diff(val_a: float, val_b: float, floor: float = 1e-300) -> float:
    if not (math.isfinite(val_a) and math.isfinite(val_b)):
        return float("nan")
    diff = abs(val_a - val_b)
    if diff == 0.0:
        return 0.0
    denom = max(0.5 * (abs(val_a) + abs(val_b)), floor)
    return diff / denom


def deposit_cic_3d(
    coords: np.ndarray,
    weights: np.ndarray,
    domain_box: Tuple[float, float, float],
    grid_size: int,
) -> np.ndarray:
    """
    Fast vectorized 3D periodic Cloud-in-Cell (CIC) deposition onto a G^3 mesh.
    Completely invariant to particle array ordering and particle count changes.
    """
    g = int(grid_size)
    g3 = g * g * g
    if coords.shape[0] == 0:
        return np.zeros((g, g, g), dtype=np.float64)

    box_arr = np.asarray(domain_box, dtype=np.float64)
    scaled = np.mod(coords, box_arr) * (g / box_arr)
    scaled = np.where(scaled >= g, 0.0, scaled)

    i0 = np.floor(scaled).astype(np.int64)
    frac = scaled - i0
    i0 %= g
    i1 = (i0 + 1) % g

    fx, fy, fz = frac[:, 0], frac[:, 1], frac[:, 2]
    tx, ty, tz = 1.0 - fx, 1.0 - fy, 1.0 - fz

    ix0, iy0, iz0 = i0[:, 0], i0[:, 1], i0[:, 2]
    ix1, iy1, iz1 = i1[:, 0], i1[:, 1], i1[:, 2]

    g2 = g * g
    mesh_flat = np.zeros(g3, dtype=np.float64)

    corners = (
        (ix0 * g2 + iy0 * g + iz0, tx * ty * tz),
        (ix1 * g2 + iy0 * g + iz0, fx * ty * tz),
        (ix0 * g2 + iy1 * g + iz0, tx * fy * tz),
        (ix1 * g2 + iy1 * g + iz0, fx * fy * tz),
        (ix0 * g2 + iy0 * g + iz1, tx * ty * fz),
        (ix1 * g2 + iy0 * g + iz1, fx * ty * fz),
        (ix0 * g2 + iy1 * g + iz1, tx * fy * fz),
        (ix1 * g2 + iy1 * g + iz1, fx * fy * fz),
    )
    for flat_idx, w_corner in corners:
        mesh_flat += np.bincount(flat_idx, weights=weights * w_corner, minlength=g3)

    cell_vol = (domain_box[0] * domain_box[1] * domain_box[2]) / float(g3)
    return (mesh_flat / cell_vol).reshape((g, g, g))


def field_rel_l2(field_a: np.ndarray, field_b: np.ndarray) -> float:
    diff_norm = float(np.linalg.norm(field_a - field_b))
    if diff_norm == 0.0:
        return 0.0
    norm_a = float(np.linalg.norm(field_a))
    norm_b = float(np.linalg.norm(field_b))
    denom = max(0.5 * (norm_a + norm_b), 1e-300)
    return diff_norm / denom


def field_pearson_corr(field_a: np.ndarray, field_b: np.ndarray) -> float:
    a_centered = field_a.ravel() - np.mean(field_a)
    b_centered = field_b.ravel() - np.mean(field_b)
    denom = float(np.linalg.norm(a_centered) * np.linalg.norm(b_centered))
    if denom <= 0.0:
        return 1.0
    return float(np.clip(np.dot(a_centered, b_centered) / denom, -1.0, 1.0))


# ==============================================================================
# Order- & Count-Invariant 3D Spatial Nearest-Neighbor Matching
# ==============================================================================


@dataclass
class SpatialMatchStats:
    rms_dr: float = float("nan")
    p99_dr: float = float("nan")
    max_dr: float = float("nan")
    rms_dv: float = float("nan")
    max_dv: float = float("nan")
    hotspot_pos: Optional[Tuple[float, float, float]] = None


def compute_spatial_match(
    pts_a: np.ndarray,
    pts_b: np.ndarray,
    vel_a: Optional[np.ndarray],
    vel_b: Optional[np.ndarray],
    domain_box: Optional[Tuple[float, float, float]],
    max_samples: int = 200000,
) -> SpatialMatchStats:
    """
    Matches 3D particle clouds across Run A and Run B even after Morton sorting
    swaps indices or star formation changes total particle counts (N_A != N_B).
    """
    na, nb = pts_a.shape[0], pts_b.shape[0]
    if na == 0 or nb == 0:
        return SpatialMatchStats()

    if domain_box is not None:
        pa = wrap_into_box(pts_a, domain_box)
        pb = wrap_into_box(pts_b, domain_box)
    else:
        pa, pb = pts_a, pts_b

    if max_samples > 0 and na > max_samples:
        step_a = max(1, na // max_samples)
        qa = pa[::step_a]
        qva = vel_a[::step_a] if vel_a is not None else None
    else:
        qa = pa
        qva = vel_a

    if max_samples > 0 and nb > max_samples:
        step_b = max(1, nb // max_samples)
        qb = pb[::step_b]
    else:
        qb = pb

    if HAS_SCIPY:
        box_arg = np.asarray(domain_box, dtype=np.float64) if domain_box is not None else None
        tree_b = cKDTree(pb, boxsize=box_arg)
        dists_ab, idx_ab = tree_b.query(qa, k=1, workers=-1)

        if na != nb:
            tree_a = cKDTree(pa, boxsize=box_arg)
            dists_ba, _ = tree_a.query(qb, k=1, workers=-1)
            all_dists = np.concatenate([dists_ab, dists_ba])
        else:
            all_dists = dists_ab

        worst_q = int(np.argmax(dists_ab))
        hotspot = (float(qa[worst_q, 0]), float(qa[worst_q, 1]), float(qa[worst_q, 2]))

        rms_dv = float("nan")
        max_dv = float("nan")
        if qva is not None and vel_b is not None:
            dv = qva - vel_b[idx_ab]
            dv_mag = np.linalg.norm(dv, axis=1)
            rms_dv = float(np.sqrt(np.mean(dv_mag * dv_mag)))
            max_dv = float(np.max(dv_mag))

        return SpatialMatchStats(
            rms_dr=float(np.sqrt(np.mean(all_dists * all_dists))),
            p99_dr=float(np.percentile(all_dists, 99.0)),
            max_dr=float(np.max(all_dists)),
            rms_dv=rms_dv,
            max_dv=max_dv,
            hotspot_pos=hotspot,
        )

    if na == nb:
        order_a = np.lexsort((pa[:, 2], pa[:, 1], pa[:, 0]))
        order_b = np.lexsort((pb[:, 2], pb[:, 1], pb[:, 0]))
        inv_a = np.empty_like(order_a)
        inv_a[order_a] = np.arange(na)
        perm = order_b[inv_a]
        dxyz = periodic_delta_vec(pa, pb[perm], domain_box)
        dists = np.linalg.norm(dxyz, axis=1)
        worst_i = int(np.argmax(dists))
        hotspot = (float(pa[worst_i, 0]), float(pa[worst_i, 1]), float(pa[worst_i, 2]))
        rms_dv = float("nan")
        max_dv = float("nan")
        if vel_a is not None and vel_b is not None:
            dv_mag = np.linalg.norm(vel_a - vel_b[perm], axis=1)
            rms_dv = float(np.sqrt(np.mean(dv_mag * dv_mag)))
            max_dv = float(np.max(dv_mag))
        return SpatialMatchStats(
            rms_dr=float(np.sqrt(np.mean(dists * dists))),
            p99_dr=float(np.percentile(dists, 99.0)),
            max_dr=float(np.max(dists)),
            rms_dv=rms_dv,
            max_dv=max_dv,
            hotspot_pos=hotspot,
        )

    return SpatialMatchStats()


# ==============================================================================
# Folder Timeline Scanner, Milestone Detector & 4-Panel Plotter
# ==============================================================================


@dataclass
class SnapshotMetrics:
    snap_idx: int
    time: float
    a: float
    z: float
    softening: float
    morton_cell: float
    box_scale: float

    dt_macro_a: float
    dt_macro_b: float
    dt_hydro_a: float
    dt_hydro_b: float

    n_dm_a: int
    n_dm_b: int
    n_gas_a: int
    n_gas_b: int
    n_stars_a: int
    n_stars_b: int
    dims_match: bool

    dm_idx_pos_rms: float = float("nan")
    dm_idx_pos_max: float = float("nan")
    dm_idx_vel_rms: float = float("nan")
    gas_idx_pos_rms: float = float("nan")
    gas_idx_pos_max: float = float("nan")
    gas_idx_vel_rms: float = float("nan")

    dm_nn: SpatialMatchStats = field(default_factory=SpatialMatchStats)
    gas_nn: SpatialMatchStats = field(default_factory=SpatialMatchStats)
    stars_nn: SpatialMatchStats = field(default_factory=SpatialMatchStats)

    dm_cic_l2: float = 0.0
    gas_cic_l2: float = 0.0
    gas_eth_cic_l2: float = 0.0
    matter_cic_l2: float = 0.0
    matter_cic_corr: float = 1.0
    cic_hotspot_pos: Optional[Tuple[float, float, float]] = None

    m_baryon_total: float = 1.0
    m_gas_particle: float = 0.0
    m_star_a: float = 0.0
    m_star_b: float = 0.0
    ke_tot_a: float = 0.0
    ke_tot_b: float = 0.0
    eth_tot_a: float = 0.0
    eth_tot_b: float = 0.0
    gas_temp_mean_a: float = 0.0
    gas_temp_mean_b: float = 0.0
    gas_temp_p999_a: float = 0.0
    gas_temp_p999_b: float = 0.0
    gas_temp_max_a: float = 0.0
    gas_temp_max_b: float = 0.0
    gas_rho_max_a: float = 0.0
    gas_rho_max_b: float = 0.0

    sn_energy_a: float = 0.0
    sn_energy_b: float = 0.0
    rad_energy_a: float = 0.0
    rad_energy_b: float = 0.0
    grav_work_a: float = 0.0
    grav_work_b: float = 0.0
    def_switch_a: float = 0.0
    def_switch_b: float = 0.0

    ke_rel: float = 0.0
    eth_rel: float = 0.0
    temp_p999_rel: float = 0.0
    rad_rel: float = 0.0
    sn_rel: float = 0.0
    star_mass_rel: float = 0.0
    dt_macro_rel: float = 0.0
    macro_summary_rel: float = 0.0

    status_tag: str = "LOCKED"


def discover_snapshots(folder: Path) -> Dict[int, Path]:
    snaps: Dict[int, Path] = {}
    for entry in os.listdir(folder):
        m = SNAPSHOT_REGEX.match(entry)
        if m:
            snaps[int(m.group(1))] = folder / entry
    return dict(sorted(snaps.items()))


def load_species_kinematics(
    h5f: h5py.File, group_name: str
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    if group_name not in h5f:
        return (
            np.empty((0, 3), dtype=np.float64),
            np.empty((0, 3), dtype=np.float64),
            np.empty((0,), dtype=np.float64),
        )
    grp = h5f[group_name]
    if "position_x" not in grp or grp["position_x"].shape[0] == 0:
        return (
            np.empty((0, 3), dtype=np.float64),
            np.empty((0, 3), dtype=np.float64),
            np.empty((0,), dtype=np.float64),
        )
    pos = np.column_stack(
        [grp["position_x"][()], grp["position_y"][()], grp["position_z"][()]]
    ).astype(np.float64, copy=False)
    vel = np.column_stack(
        [grp["velocity_x"][()], grp["velocity_y"][()], grp["velocity_z"][()]]
    ).astype(np.float64, copy=False)
    mass = grp["mass"][()].astype(np.float64, copy=False)
    return pos, vel, mass


def analyze_snapshot_pair_metrics(
    snap_idx: int,
    path_a: Path,
    path_b: Path,
    grid_size: int,
    max_kdtree_samples: int,
    local_tol: float,
    div_tol: float,
) -> SnapshotMetrics:
    with h5py.File(path_a, "r") as fa, h5py.File(path_b, "r") as fb:
        domain_box = extract_domain_box(fa) or (1.0, 1.0, 1.0)
        expanding = True
        if "Config" in fa and "expanding_universe" in fa["Config"].attrs:
            expanding = bool(normalize_attr_value(fa["Config"].attrs["expanding_universe"]))

        hdr_a, hdr_b = fa["Header"], fb["Header"]
        a_val = get_attr_float(hdr_a, "scale_factor", 1.0)
        t_val = get_attr_float(hdr_a, "simulation_time", 0.0)
        z_val = (1.0 / a_val - 1.0) if (expanding and a_val > 0.0) else 0.0
        softening = get_attr_float(hdr_a, "softening_length", 1e-3)
        morton_cell = min(domain_box) / 2097152.0  # 21-bit quantization in lbvh.cpp

        dt_macro_a = get_attr_float(hdr_a, "dt_macro", 0.0)
        dt_macro_b = get_attr_float(hdr_b, "dt_macro", 0.0)
        dt_hydro_a = get_attr_float(hdr_a, "dt_hydro", 0.0)
        dt_hydro_b = get_attr_float(hdr_b, "dt_hydro", 0.0)

        dm_pos_a, dm_vel_a, dm_m_a = load_species_kinematics(fa, "DM")
        dm_pos_b, dm_vel_b, dm_m_b = load_species_kinematics(fb, "DM")

        gas_pos_a, gas_vel_a, gas_m_a = load_species_kinematics(fa, "Gas")
        gas_pos_b, gas_vel_b, gas_m_b = load_species_kinematics(fb, "Gas")

        st_pos_a, st_vel_a, st_m_a = load_species_kinematics(fa, "Stars")
        st_pos_b, st_vel_b, st_m_b = load_species_kinematics(fb, "Stars")

        n_dm_a, n_dm_b = dm_pos_a.shape[0], dm_pos_b.shape[0]
        n_gas_a, n_gas_b = gas_pos_a.shape[0], gas_pos_b.shape[0]
        n_st_a, n_st_b = st_pos_a.shape[0], st_pos_b.shape[0]
        dims_match = (n_dm_a == n_dm_b) and (n_gas_a == n_gas_b) and (n_st_a == n_st_b)

        m = SnapshotMetrics(
            snap_idx=snap_idx,
            time=t_val,
            a=a_val,
            z=z_val,
            softening=softening,
            morton_cell=morton_cell,
            box_scale=min(domain_box),
            dt_macro_a=dt_macro_a,
            dt_macro_b=dt_macro_b,
            dt_hydro_a=dt_hydro_a,
            dt_hydro_b=dt_hydro_b,
            n_dm_a=n_dm_a,
            n_dm_b=n_dm_b,
            n_gas_a=n_gas_a,
            n_gas_b=n_gas_b,
            n_stars_a=n_st_a,
            n_stars_b=n_st_b,
            dims_match=dims_match,
        )

        # 1. Raw index-wise position/velocity errors (when species counts match)
        dr_dm_idx: Optional[np.ndarray] = None
        if n_dm_a == n_dm_b and n_dm_a > 0:
            dpos = periodic_delta_vec(dm_pos_a, dm_pos_b, domain_box)
            dr_dm_idx = np.linalg.norm(dpos, axis=1)
            dv_idx = np.linalg.norm(dm_vel_a - dm_vel_b, axis=1)
            m.dm_idx_pos_rms = float(np.sqrt(np.mean(dr_dm_idx * dr_dm_idx)))
            m.dm_idx_pos_max = float(np.max(dr_dm_idx))
            m.dm_idx_vel_rms = float(np.sqrt(np.mean(dv_idx * dv_idx)))

        dr_gas_idx: Optional[np.ndarray] = None
        if n_gas_a == n_gas_b and n_gas_a > 0:
            dpos = periodic_delta_vec(gas_pos_a, gas_pos_b, domain_box)
            dr_gas_idx = np.linalg.norm(dpos, axis=1)
            dv_idx = np.linalg.norm(gas_vel_a - gas_vel_b, axis=1)
            m.gas_idx_pos_rms = float(np.sqrt(np.mean(dr_gas_idx * dr_gas_idx)))
            m.gas_idx_pos_max = float(np.max(dr_gas_idx))
            m.gas_idx_vel_rms = float(np.sqrt(np.mean(dv_idx * dv_idx)))

        # 2. 3D Nearest-Neighbor matching (fast-path when max displacement < 0.25 Morton cell)
        if dr_dm_idx is not None and m.dm_idx_pos_max <= 0.25 * morton_cell:
            worst_i = int(np.argmax(dr_dm_idx)) if m.dm_idx_pos_max > 0.0 else 0
            m.dm_nn = SpatialMatchStats(
                rms_dr=m.dm_idx_pos_rms,
                p99_dr=float(np.percentile(dr_dm_idx, 99.0)),
                max_dr=m.dm_idx_pos_max,
                rms_dv=m.dm_idx_vel_rms,
                max_dv=m.dm_idx_vel_rms,
                hotspot_pos=(
                    float(dm_pos_a[worst_i, 0]),
                    float(dm_pos_a[worst_i, 1]),
                    float(dm_pos_a[worst_i, 2]),
                ),
            )
        else:
            m.dm_nn = compute_spatial_match(
                dm_pos_a, dm_pos_b, dm_vel_a, dm_vel_b, domain_box, max_kdtree_samples
            )

        if dr_gas_idx is not None and m.gas_idx_pos_max <= 0.25 * morton_cell:
            worst_i = int(np.argmax(dr_gas_idx)) if m.gas_idx_pos_max > 0.0 else 0
            m.gas_nn = SpatialMatchStats(
                rms_dr=m.gas_idx_pos_rms,
                p99_dr=float(np.percentile(dr_gas_idx, 99.0)),
                max_dr=m.gas_idx_pos_max,
                rms_dv=m.gas_idx_vel_rms,
                max_dv=m.gas_idx_vel_rms,
                hotspot_pos=(
                    float(gas_pos_a[worst_i, 0]),
                    float(gas_pos_a[worst_i, 1]),
                    float(gas_pos_a[worst_i, 2]),
                ),
            )
        else:
            m.gas_nn = compute_spatial_match(
                gas_pos_a, gas_pos_b, gas_vel_a, gas_vel_b, domain_box, max_kdtree_samples
            )

        if n_st_a > 0 and n_st_b > 0:
            m.stars_nn = compute_spatial_match(
                st_pos_a, st_pos_b, st_vel_a, st_vel_b, domain_box, max_kdtree_samples
            )

        # 3. Gas thermodynamics & energy integrals
        gas_u_a = (
            fa["Gas"]["internal_energy"][()].astype(np.float64, copy=False)
            if ("Gas" in fa and "internal_energy" in fa["Gas"] and n_gas_a > 0)
            else np.zeros((0,), dtype=np.float64)
        )
        gas_u_b = (
            fb["Gas"]["internal_energy"][()].astype(np.float64, copy=False)
            if ("Gas" in fb and "internal_energy" in fb["Gas"] and n_gas_b > 0)
            else np.zeros((0,), dtype=np.float64)
        )

        if "Gas" in fa and n_gas_a > 0:
            ga = fa["Gas"]
            if "temperature" in ga:
                ta = ga["temperature"][()].astype(np.float64, copy=False)
                m.gas_temp_mean_a = float(np.mean(ta))
                m.gas_temp_p999_a = float(np.percentile(ta, 99.9))
                m.gas_temp_max_a = float(np.max(ta))
            if "density" in ga:
                ra = ga["density"][()].astype(np.float64, copy=False)
                m.gas_rho_max_a = float(np.max(ra))

        if "Gas" in fb and n_gas_b > 0:
            gb = fb["Gas"]
            if "temperature" in gb:
                tb = gb["temperature"][()].astype(np.float64, copy=False)
                m.gas_temp_mean_b = float(np.mean(tb))
                m.gas_temp_p999_b = float(np.percentile(tb, 99.9))
                m.gas_temp_max_b = float(np.max(tb))
            if "density" in gb:
                rb = gb["density"][()].astype(np.float64, copy=False)
                m.gas_rho_max_b = float(np.max(rb))

        # 4. 3D Eulerian CIC gridded fields (completely immune to sorting & N changes)
        dm_grid_a = deposit_cic_3d(dm_pos_a, dm_m_a, domain_box, grid_size)
        dm_grid_b = deposit_cic_3d(dm_pos_b, dm_m_b, domain_box, grid_size)
        gas_grid_a = deposit_cic_3d(gas_pos_a, gas_m_a, domain_box, grid_size)
        gas_grid_b = deposit_cic_3d(gas_pos_b, gas_m_b, domain_box, grid_size)
        st_grid_a = deposit_cic_3d(st_pos_a, st_m_a, domain_box, grid_size)
        st_grid_b = deposit_cic_3d(st_pos_b, st_m_b, domain_box, grid_size)

        eth_grid_a = deposit_cic_3d(gas_pos_a, gas_m_a * gas_u_a, domain_box, grid_size)
        eth_grid_b = deposit_cic_3d(gas_pos_b, gas_m_b * gas_u_b, domain_box, grid_size)

        tot_grid_a = dm_grid_a + gas_grid_a + st_grid_a
        tot_grid_b = dm_grid_b + gas_grid_b + st_grid_b

        m.dm_cic_l2 = field_rel_l2(dm_grid_a, dm_grid_b)
        m.gas_cic_l2 = field_rel_l2(gas_grid_a, gas_grid_b)
        m.gas_eth_cic_l2 = field_rel_l2(eth_grid_a, eth_grid_b)
        m.matter_cic_l2 = field_rel_l2(tot_grid_a, tot_grid_b)
        m.matter_cic_corr = field_pearson_corr(tot_grid_a, tot_grid_b)

        grid_diff = np.abs(gas_grid_a - gas_grid_b) + np.abs(dm_grid_a - dm_grid_b)
        if float(np.max(grid_diff)) > 0.0:
            ci, cj, ck = np.unravel_index(int(np.argmax(grid_diff)), grid_diff.shape)
            m.cic_hotspot_pos = (
                (ci + 0.5) * domain_box[0] / grid_size,
                (cj + 0.5) * domain_box[1] / grid_size,
                (ck + 0.5) * domain_box[2] / grid_size,
            )

        # 5. Global conserved & cumulative energy budgets
        def species_ke(vel: np.ndarray, mass: np.ndarray) -> float:
            if vel.shape[0] == 0:
                return 0.0
            v2 = np.sum(vel * vel, axis=1)
            return float(0.5 * np.sum(mass * v2))

        m.ke_tot_a = (
            species_ke(dm_vel_a, dm_m_a)
            + species_ke(gas_vel_a, gas_m_a)
            + species_ke(st_vel_a, st_m_a)
        )
        m.ke_tot_b = (
            species_ke(dm_vel_b, dm_m_b)
            + species_ke(gas_vel_b, gas_m_b)
            + species_ke(st_vel_b, st_m_b)
        )
        m.eth_tot_a = float(np.sum(gas_m_a * gas_u_a)) if n_gas_a > 0 else 0.0
        m.eth_tot_b = float(np.sum(gas_m_b * gas_u_b)) if n_gas_b > 0 else 0.0
        m.m_star_a = float(np.sum(st_m_a)) if n_st_a > 0 else 0.0
        m.m_star_b = float(np.sum(st_m_b)) if n_st_b > 0 else 0.0
        m.m_baryon_total = max(float(np.sum(gas_m_a)) + m.m_star_a, 1e-30)
        m.m_gas_particle = float(np.median(gas_m_a)) if n_gas_a > 0 else 1e-10

        if "Gas" in fa and "Gas" in fb:
            m.sn_energy_a = get_attr_float(fa["Gas"], "cumulative_sn_feedback_energy")
            m.sn_energy_b = get_attr_float(fb["Gas"], "cumulative_sn_feedback_energy")
            m.rad_energy_a = get_attr_float(fa["Gas"], "cumulative_radiated_energy")
            m.rad_energy_b = get_attr_float(fb["Gas"], "cumulative_radiated_energy")
            m.def_switch_a = get_attr_float(fa["Gas"], "cumulative_def_switch_energy")
            m.def_switch_b = get_attr_float(fb["Gas"], "cumulative_def_switch_energy")

        for sname in ("DM", "Gas", "Stars"):
            if sname in fa:
                m.grav_work_a += get_attr_float(fa[sname], "cumulative_gravitational_work")
            if sname in fb:
                m.grav_work_b += get_attr_float(fb[sname], "cumulative_gravitational_work")

        m.ke_rel = safe_rel_diff(m.ke_tot_a, m.ke_tot_b, floor=1e-20)
        m.eth_rel = safe_rel_diff(m.eth_tot_a, m.eth_tot_b, floor=1e-20)
        m.temp_p999_rel = safe_rel_diff(m.gas_temp_p999_a, m.gas_temp_p999_b, floor=1.0)
        m.rad_rel = safe_rel_diff(
            m.rad_energy_a, m.rad_energy_b, floor=max(1e-12 * m.eth_tot_a, 1e-25)
        )
        m.sn_rel = safe_rel_diff(
            m.sn_energy_a, m.sn_energy_b, floor=max(1e-12 * m.eth_tot_a, 1e-25)
        )
        m.star_mass_rel = safe_rel_diff(
            m.m_star_a, m.m_star_b, floor=max(5.0 * m.m_gas_particle, 1e-25)
        )
        m.dt_macro_rel = safe_rel_diff(m.dt_macro_a, m.dt_macro_b, floor=1e-30)

        m.macro_summary_rel = max(
            m.matter_cic_l2,
            m.gas_cic_l2,
            m.gas_eth_cic_l2,
            m.ke_rel,
            m.eth_rel,
            m.temp_p999_rel,
        )

        is_index_swapped = False
        if dims_match:
            if (
                math.isfinite(m.gas_idx_pos_max)
                and math.isfinite(m.gas_nn.max_dr)
                and m.gas_idx_pos_max > max(10.0 * m.gas_nn.max_dr, 2.0 * morton_cell)
            ):
                is_index_swapped = True
            if (
                math.isfinite(m.dm_idx_pos_max)
                and math.isfinite(m.dm_nn.max_dr)
                and m.dm_idx_pos_max > max(10.0 * m.dm_nn.max_dr, 2.0 * morton_cell)
            ):
                is_index_swapped = True

        max_nn_p99 = max(
            m.dm_nn.p99_dr if math.isfinite(m.dm_nn.p99_dr) else 0.0,
            m.gas_nn.p99_dr if math.isfinite(m.gas_nn.p99_dr) else 0.0,
        )
        max_nn_max = max(
            m.dm_nn.max_dr if math.isfinite(m.dm_nn.max_dr) else 0.0,
            m.gas_nn.max_dr if math.isfinite(m.gas_nn.max_dr) else 0.0,
        )

        if m.macro_summary_rel >= div_tol:
            m.status_tag = "DIVERGED"
        elif not dims_match:
            m.status_tag = "COUNT_SPLIT"
        elif max_nn_max >= local_tol * max(softening, 1e-12):
            m.status_tag = "HALO_SPLIT"
        elif is_index_swapped:
            m.status_tag = "INDEX_SWAP"
        elif max_nn_p99 > 1e-11 or m.macro_summary_rel > 1e-9:
            m.status_tag = "DRIFTING"
        else:
            m.status_tag = "LOCKED"

        return m


@dataclass
class DivergenceMilestones:
    first_stars: Optional[SnapshotMetrics] = None
    first_sn: Optional[SnapshotMetrics] = None
    first_index_swap: Optional[SnapshotMetrics] = None
    first_dim_mismatch: Optional[SnapshotMetrics] = None
    first_local_halo_split: Optional[SnapshotMetrics] = None
    first_macro_divergence: Optional[SnapshotMetrics] = None
    steepest_jump_prev: Optional[SnapshotMetrics] = None
    steepest_jump_curr: Optional[SnapshotMetrics] = None
    steepest_jump_decades: float = 0.0
    growth_classification: str = ""
    lyapunov_efold_time: Optional[float] = None


def identify_milestones(
    timeline: List[SnapshotMetrics],
    local_tol: float,
    div_tol: float,
) -> DivergenceMilestones:
    ms = DivergenceMilestones()
    if not timeline:
        return ms

    for m in timeline:
        if ms.first_stars is None and (m.n_stars_a > 0 or m.n_stars_b > 0):
            ms.first_stars = m
        if ms.first_sn is None and (m.sn_energy_a > 0.0 or m.sn_energy_b > 0.0):
            ms.first_sn = m
        if ms.first_index_swap is None and m.dims_match:
            gas_swap = (
                math.isfinite(m.gas_idx_pos_max)
                and math.isfinite(m.gas_nn.max_dr)
                and m.gas_idx_pos_max > max(10.0 * m.gas_nn.max_dr, 2.0 * m.morton_cell)
            )
            dm_swap = (
                math.isfinite(m.dm_idx_pos_max)
                and math.isfinite(m.dm_nn.max_dr)
                and m.dm_idx_pos_max > max(10.0 * m.dm_nn.max_dr, 2.0 * m.morton_cell)
            )
            if gas_swap or dm_swap:
                ms.first_index_swap = m

        if ms.first_dim_mismatch is None and not m.dims_match:
            ms.first_dim_mismatch = m

        max_nn = max(
            m.dm_nn.max_dr if math.isfinite(m.dm_nn.max_dr) else 0.0,
            m.gas_nn.max_dr if math.isfinite(m.gas_nn.max_dr) else 0.0,
        )
        if ms.first_local_halo_split is None and max_nn >= local_tol * max(m.softening, 1e-12):
            ms.first_local_halo_split = m

        if ms.first_macro_divergence is None and m.macro_summary_rel >= div_tol:
            ms.first_macro_divergence = m

    def phys_err(m: SnapshotMetrics) -> float:
        inv_box = 1.0 / max(m.box_scale, 1e-30)
        vals = [m.matter_cic_l2, m.gas_cic_l2, m.gas_eth_cic_l2]
        if math.isfinite(m.gas_nn.rms_dr):
            vals.append(m.gas_nn.rms_dr * inv_box)
        if math.isfinite(m.dm_nn.rms_dr):
            vals.append(m.dm_nn.rms_dr * inv_box)
        return max(max(vals), 1e-17)

    log_errs = [math.log10(phys_err(m)) for m in timeline]
    times = [m.time for m in timeline]

    for k in range(1, len(timeline)):
        if log_errs[k - 1] < -1.5:
            dlog = log_errs[k] - log_errs[k - 1]
            if dlog > ms.steepest_jump_decades:
                ms.steepest_jump_decades = dlog
                ms.steepest_jump_prev = timeline[k - 1]
                ms.steepest_jump_curr = timeline[k]

    growth_pts = [
        (times[k], log_errs[k] * math.log(10.0))
        for k in range(len(timeline))
        if -14.5 <= log_errs[k] <= -1.5
    ]
    if len(growth_pts) >= 3:
        t_arr = np.array([p[0] for p in growth_pts])
        ln_arr = np.array([p[1] for p in growth_pts])
        dt_span = float(t_arr[-1] - t_arr[0])
        if dt_span > 0.0:
            slope = float(np.polyfit(t_arr, ln_arr, 1)[0])
            if slope > 0.0:
                ms.lyapunov_efold_time = 1.0 / slope

    total_decades = max(log_errs) - min(log_errs)
    if total_decades < 3.0:
        ms.growth_classification = (
            "Negligible drift — runs remain tightly locked across all snapshots."
        )
    elif ms.steepest_jump_decades >= 4.0 and ms.steepest_jump_decades > 0.55 * total_decades:
        ms.growth_classification = (
            f"ABRUPT CLIFF (+{ms.steepest_jump_decades:.1f} decades in one interval): "
            "points to a discrete threshold flip or multi-threaded race condition "
            "between those two snapshots."
        )
    else:
        efold_note = (
            f" (effective Lyapunov e-folding time ~ {ms.lyapunov_efold_time:.4g} code time)"
            if ms.lyapunov_efold_time is not None
            else ""
        )
        ms.growth_classification = (
            f"SMOOTH EXPONENTIAL AMPLIFICATION{efold_note}: "
            "machine-precision (~1e-16) OpenMP atomic rounding grew steadily inside "
            "virialized halo cores until crossing subgrid SF/SN/timestep thresholds."
        )

    return ms


def plot_divergence_report(
    timeline: List[SnapshotMetrics],
    ms: DivergenceMilestones,
    dir_a: Path,
    dir_b: Path,
    output_path: Path,
    local_tol: float,
    div_tol: float,
    show_plot: bool,
) -> None:
    import matplotlib

    if not show_plot and not os.environ.get("DISPLAY"):
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = np.array([m.a for m in timeline], dtype=np.float64)
    use_scale_factor = bool(np.max(x) - np.min(x) > 1e-9)
    if not use_scale_factor:
        x = np.array([m.time for m in timeline], dtype=np.float64)
    if np.max(x) - np.min(x) <= 1e-15:
        x = np.array([float(m.snap_idx) for m in timeline], dtype=np.float64)
        x_label = "Snapshot Index"
    else:
        x_label = "Scale Factor a" if use_scale_factor else "Simulation Time (code units)"

    floor = 1e-17
    clamp = lambda arr: np.where(np.isfinite(arr), np.maximum(arr, floor), np.nan)

    fig, axes = plt.subplots(2, 2, figsize=(15.5, 10.5), sharex=True)
    ax_traj, ax_cic = axes[0, 0], axes[0, 1]
    ax_budg, ax_phys = axes[1, 0], axes[1, 1]

    # ------------------------------------------------------------------
    # Panel A: 3D Matched Trajectory Drift vs. Raw Index-Wise Error
    # ------------------------------------------------------------------
    dm_nn_rms = clamp(np.array([m.dm_nn.rms_dr for m in timeline]))
    gas_nn_rms = clamp(np.array([m.gas_nn.rms_dr for m in timeline]))
    gas_nn_max = clamp(np.array([m.gas_nn.max_dr for m in timeline]))
    dm_idx_rms = clamp(np.array([m.dm_idx_pos_rms for m in timeline]))
    gas_idx_rms = clamp(np.array([m.gas_idx_pos_rms for m in timeline]))
    soft_thresh = np.array([local_tol * m.softening for m in timeline])
    morton_line = np.array([m.morton_cell for m in timeline])

    ax_traj.semilogy(x, dm_nn_rms, color="#1f77b4", lw=2.0, label="DM 3D-matched RMS |dr|")
    ax_traj.semilogy(x, gas_nn_rms, color="#d62728", lw=2.0, label="Gas 3D-matched RMS |dr|")
    ax_traj.semilogy(
        x, gas_nn_max, color="#ff7f0e", lw=1.3, alpha=0.85, label="Gas 3D-matched MAX |dr|"
    )
    ax_traj.semilogy(
        x, dm_idx_rms, color="#1f77b4", lw=1.2, ls="--", alpha=0.6, label="DM raw index RMS |dx|"
    )
    ax_traj.semilogy(
        x,
        gas_idx_rms,
        color="#d62728",
        lw=1.2,
        ls="--",
        alpha=0.6,
        label="Gas raw index RMS |dx|",
    )
    ax_traj.semilogy(
        x,
        soft_thresh,
        color="#444444",
        lw=1.1,
        ls=":",
        label=f"{local_tol:g} x softening (halo split)",
    )
    ax_traj.semilogy(
        x,
        morton_line,
        color="#888888",
        lw=1.0,
        ls="-.",
        alpha=0.8,
        label="21-bit Morton cell (L / 2^21)",
    )
    ax_traj.set_title("A. Particle Spatial Drift (3D Matched vs. Raw Array Index)", fontweight="bold")
    ax_traj.set_ylabel("Position Difference [code length]")
    ax_traj.grid(True, which="both", alpha=0.25)
    ax_traj.legend(loc="lower right", fontsize=8, framealpha=0.9)

    # ------------------------------------------------------------------
    # Panel B: Order- & Count-Invariant 3D CIC Field Relative L2 Error
    # ------------------------------------------------------------------
    ax_cic.semilogy(
        x,
        clamp(np.array([m.matter_cic_l2 for m in timeline])),
        color="#111111",
        lw=2.2,
        label="Total Matter 3D CIC rho L2",
    )
    ax_cic.semilogy(
        x,
        clamp(np.array([m.dm_cic_l2 for m in timeline])),
        color="#1f77b4",
        lw=1.8,
        label="DM 3D CIC rho L2",
    )
    ax_cic.semilogy(
        x,
        clamp(np.array([m.gas_cic_l2 for m in timeline])),
        color="#2ca02c",
        lw=1.8,
        label="Gas 3D CIC rho L2",
    )
    ax_cic.semilogy(
        x,
        clamp(np.array([m.gas_eth_cic_l2 for m in timeline])),
        color="#d62728",
        lw=1.8,
        label="Gas Thermal Energy 3D CIC L2",
    )
    ax_cic.semilogy(
        x,
        clamp(np.array([1.0 - m.matter_cic_corr for m in timeline])),
        color="#9467bd",
        lw=1.4,
        ls="--",
        label="1 - Pearson Corr(Matter 3D)",
    )
    ax_cic.axhline(
        div_tol,
        color="#b22222",
        lw=1.2,
        ls=":",
        label=f"Macro divergence tol ({100.0 * div_tol:g}%)",
    )
    ax_cic.set_title(
        "B. Eulerian 3D Mesh Relative Differences (Immune to Reordering & N*)",
        fontweight="bold",
    )
    ax_cic.set_ylabel("Relative L2 Difference")
    ax_cic.grid(True, which="both", alpha=0.25)
    ax_cic.legend(loc="lower right", fontsize=8, framealpha=0.9)

    # ------------------------------------------------------------------
    # Panel C: Global Conserved Budgets & Macroscopic Observables
    # ------------------------------------------------------------------
    ax_budg.semilogy(
        x,
        clamp(np.array([m.ke_rel for m in timeline])),
        color="#1f77b4",
        lw=1.9,
        label="Total Kinetic Energy",
    )
    ax_budg.semilogy(
        x,
        clamp(np.array([m.eth_rel for m in timeline])),
        color="#d62728",
        lw=1.9,
        label="Total Gas Thermal Energy",
    )
    ax_budg.semilogy(
        x,
        clamp(np.array([m.temp_p999_rel for m in timeline])),
        color="#ff7f0e",
        lw=1.7,
        label="Gas P99.9 Temperature",
    )
    ax_budg.semilogy(
        x,
        clamp(np.array([m.rad_rel for m in timeline])),
        color="#2ca02c",
        lw=1.6,
        label="Cumulative Radiated Energy",
    )
    ax_budg.semilogy(
        x,
        clamp(np.array([m.sn_rel for m in timeline])),
        color="#9467bd",
        lw=1.6,
        label="Cumulative SN Feedback Energy",
    )
    ax_budg.semilogy(
        x,
        clamp(np.array([m.star_mass_rel for m in timeline])),
        color="#8c564b",
        lw=1.6,
        ls="--",
        label="Total Stellar Mass (floored)",
    )
    ax_budg.semilogy(
        x,
        clamp(np.array([m.dt_macro_rel for m in timeline])),
        color="#7f7f7f",
        lw=1.2,
        ls=":",
        label="Macro Timestep dt_macro",
    )
    ax_budg.axhline(div_tol, color="#b22222", lw=1.2, ls=":")
    ax_budg.set_title("C. Global Energy Budgets & Observable Relative Differences", fontweight="bold")
    ax_budg.set_xlabel(x_label)
    ax_budg.set_ylabel("Relative Difference |A - B| / Mean")
    ax_budg.grid(True, which="both", alpha=0.25)
    ax_budg.legend(loc="lower right", fontsize=8, framealpha=0.9)

    # ------------------------------------------------------------------
    # Panel D: Direct Physical Overlay (Run A solid vs. Run B dashed)
    # ------------------------------------------------------------------
    n_st_a = np.array([m.n_stars_a for m in timeline], dtype=np.float64)
    n_st_b = np.array([m.n_stars_b for m in timeline], dtype=np.float64)
    has_any_stars = bool(np.max(n_st_a) > 0 or np.max(n_st_b) > 0)

    if has_any_stars:
        ax_phys.plot(x, n_st_a, color="#1f77b4", lw=2.1, label="Stars N* (Run A)")
        ax_phys.plot(x, n_st_b, color="#aec7e8", lw=2.1, ls="--", label="Stars N* (Run B)")
        ax_phys.fill_between(
            x, n_st_a, n_st_b, color="#1f77b4", alpha=0.18, label="|N*_A - N*_B| gap"
        )
        ax_phys.set_ylabel("Star Particle Count N*", color="#1f77b4")
    else:
        rho_max_a = np.maximum(np.array([m.gas_rho_max_a for m in timeline]), 1e-30)
        rho_max_b = np.maximum(np.array([m.gas_rho_max_b for m in timeline]), 1e-30)
        ax_phys.semilogy(x, rho_max_a, color="#1f77b4", lw=2.1, label="Max Gas rho (Run A)")
        ax_phys.semilogy(
            x, rho_max_b, color="#aec7e8", lw=2.1, ls="--", label="Max Gas rho (Run B)"
        )
        ax_phys.set_ylabel("Max Gas Density [code]", color="#1f77b4")

    ax_phys.tick_params(axis="y", labelcolor="#1f77b4")
    ax_phys.set_xlabel(x_label)
    ax_phys.set_title("D. Physical History Overlay (Run A Solid vs. Run B Dashed)", fontweight="bold")
    ax_phys.grid(True, which="both", alpha=0.25)

    ax_temp = ax_phys.twinx()
    t999_a = np.array([m.gas_temp_p999_a for m in timeline], dtype=np.float64)
    t999_b = np.array([m.gas_temp_p999_b for m in timeline], dtype=np.float64)
    if np.max(t999_a) > 0.0 and np.max(t999_b) > 0.0:
        ax_temp.semilogy(
            x, np.maximum(t999_a, 1.0), color="#d62728", lw=1.8, label="Gas T_99.9% (Run A)"
        )
        ax_temp.semilogy(
            x,
            np.maximum(t999_b, 1.0),
            color="#ff9896",
            lw=1.8,
            ls="--",
            label="Gas T_99.9% (Run B)",
        )
        ax_temp.set_ylabel("Gas 99.9th-Percentile Temp [K]", color="#d62728")
        ax_temp.tick_params(axis="y", labelcolor="#d62728")

    lines_1, labels_1 = ax_phys.get_legend_handles_labels()
    lines_2, labels_2 = ax_temp.get_legend_handles_labels()
    ax_phys.legend(
        lines_1 + lines_2, labels_1 + labels_2, loc="upper left", fontsize=8, framealpha=0.9
    )

    # ------------------------------------------------------------------
    # Vertical Milestone Markers Across All 4 Panels
    # ------------------------------------------------------------------
    def x_of(m_obj: SnapshotMetrics) -> float:
        if x_label == "Snapshot Index":
            return float(m_obj.snap_idx)
        return m_obj.a if use_scale_factor else m_obj.time

    markers: List[Tuple[float, str, str]] = []
    if ms.first_stars is not None:
        markers.append((x_of(ms.first_stars), f"1st Star (#{ms.first_stars.snap_idx})", "#6c757d"))
    if ms.first_index_swap is not None:
        markers.append(
            (x_of(ms.first_index_swap), f"Index Swap (#{ms.first_index_swap.snap_idx})", "#ff7f0e")
        )
    if ms.first_local_halo_split is not None:
        markers.append(
            (
                x_of(ms.first_local_halo_split),
                f"Halo Split (#{ms.first_local_halo_split.snap_idx})",
                "#9467bd",
            )
        )
    if ms.first_dim_mismatch is not None:
        markers.append(
            (
                x_of(ms.first_dim_mismatch),
                f"Dim Split (#{ms.first_dim_mismatch.snap_idx})",
                "#e377c2",
            )
        )
    if ms.first_macro_divergence is not None:
        markers.append(
            (
                x_of(ms.first_macro_divergence),
                f"Macro Div (#{ms.first_macro_divergence.snap_idx})",
                "#b22222",
            )
        )

    for ax in (ax_traj, ax_cic, ax_budg, ax_phys):
        for xv, _, col in markers:
            ax.axvline(xv, color=col, lw=1.25, ls="--", alpha=0.72)

    for idx_m, (xv, lbl, col) in enumerate(markers):
        target_ax = ax_traj if (idx_m % 2 == 0) else ax_cic
        y_frac = 0.94 - 0.08 * ((idx_m // 2) % 3)
        target_ax.annotate(
            lbl,
            xy=(xv, y_frac),
            xycoords=("data", "axes fraction"),
            xytext=(4, 0),
            textcoords="offset points",
            fontsize=8,
            fontweight="bold",
            color=col,
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, alpha=0.85, lw=0.8),
        )

    if use_scale_factor and np.min(x) > 0.0:
        for top_ax in (ax_traj, ax_cic):
            sec = top_ax.twiny()
            sec.set_xlim(top_ax.get_xlim())
            candidate_z = [49, 20, 10, 5, 3, 2, 1, 0.5, 0.2, 0.0]
            a_min, a_max = float(np.min(x)), float(np.max(x))
            valid_z = [z for z in candidate_z if a_min <= 1.0 / (1.0 + z) <= a_max]
            if valid_z:
                sec.set_xticks([1.0 / (1.0 + z) for z in valid_z])
                sec.set_xticklabels([f"z={z:g}" for z in valid_z], fontsize=8)

    onset_summary = (
        f"Macro Divergence: snap #{ms.first_macro_divergence.snap_idx} "
        f"(a={ms.first_macro_divergence.a:.4f}, z={ms.first_macro_divergence.z:.2f})"
        if ms.first_macro_divergence is not None
        else "No Macro Divergence (> tol) reached"
    )
    fig.suptitle(
        f"Run Divergence Timeline: {dir_a.name}  vs.  {dir_b.name}\n{onset_summary}",
        fontsize=12,
        fontweight="bold",
        y=0.995,
    )

    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.965))
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=180)
    if show_plot:
        plt.show()
    plt.close(fig)


def write_timeline_csv(timeline: List[SnapshotMetrics], csv_path: Path) -> None:
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    headers = [
        "snap_idx",
        "simulation_time",
        "scale_factor",
        "redshift",
        "status",
        "dims_match",
        "n_gas_a",
        "n_gas_b",
        "n_stars_a",
        "n_stars_b",
        "dm_idx_pos_rms",
        "gas_idx_pos_rms",
        "dm_nn_pos_rms",
        "dm_nn_pos_max",
        "gas_nn_pos_rms",
        "gas_nn_pos_max",
        "matter_cic_l2",
        "dm_cic_l2",
        "gas_cic_l2",
        "gas_eth_cic_l2",
        "matter_cic_corr",
        "ke_rel",
        "eth_rel",
        "temp_p999_rel",
        "rad_rel",
        "sn_rel",
        "star_mass_rel",
        "macro_summary_rel",
    ]
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(headers)
        for m in timeline:
            writer.writerow(
                [
                    m.snap_idx,
                    f"{m.time:.10g}",
                    f"{m.a:.10g}",
                    f"{m.z:.6g}",
                    m.status_tag,
                    int(m.dims_match),
                    m.n_gas_a,
                    m.n_gas_b,
                    m.n_stars_a,
                    m.n_stars_b,
                    f"{m.dm_idx_pos_rms:.6e}",
                    f"{m.gas_idx_pos_rms:.6e}",
                    f"{m.dm_nn.rms_dr:.6e}",
                    f"{m.dm_nn.max_dr:.6e}",
                    f"{m.gas_nn.rms_dr:.6e}",
                    f"{m.gas_nn.max_dr:.6e}",
                    f"{m.matter_cic_l2:.6e}",
                    f"{m.dm_cic_l2:.6e}",
                    f"{m.gas_cic_l2:.6e}",
                    f"{m.gas_eth_cic_l2:.6e}",
                    f"{m.matter_cic_corr:.10f}",
                    f"{m.ke_rel:.6e}",
                    f"{m.eth_rel:.6e}",
                    f"{m.temp_p999_rel:.6e}",
                    f"{m.rad_rel:.6e}",
                    f"{m.sn_rel:.6e}",
                    f"{m.star_mass_rel:.6e}",
                    f"{m.macro_summary_rel:.6e}",
                ]
            )


def format_pos(pos: Optional[Tuple[float, float, float]]) -> str:
    if pos is None:
        return "n/a"
    return f"({pos[0]:.4f}, {pos[1]:.4f}, {pos[2]:.4f})"


def run_folder_timeline_analysis(
    dir_a: Path,
    dir_b: Path,
    output_png: Path,
    csv_path: Optional[Path],
    grid_size: int,
    local_tol: float,
    div_tol: float,
    stride: int,
    min_snap: Optional[int],
    max_snap: Optional[int],
    max_kdtree_samples: int,
    show_plot: bool,
) -> int:
    snaps_a = discover_snapshots(dir_a)
    snaps_b = discover_snapshots(dir_b)

    only_a = sorted(set(snaps_a.keys()) - set(snaps_b.keys()))
    only_b = sorted(set(snaps_b.keys()) - set(snaps_a.keys()))
    common_ids = sorted(set(snaps_a.keys()) & set(snaps_b.keys()))

    if min_snap is not None:
        common_ids = [s for s in common_ids if s >= min_snap]
    if max_snap is not None:
        common_ids = [s for s in common_ids if s <= max_snap]
    if stride > 1:
        common_ids = common_ids[::stride]

    if not common_ids:
        raise RuntimeError(
            f"No matching snapshot_NNNN.hdf5 files found between '{dir_a}' and '{dir_b}'."
        )

    print("=" * 102)
    print(" MULTI-SNAPSHOT DIVERGENCE TIMELINE ANALYZER")
    print("=" * 102)
    print(f"Run Folder A : {dir_a} ({len(snaps_a)} snapshots)")
    print(f"Run Folder B : {dir_b} ({len(snaps_b)} snapshots)")
    if only_a:
        print(
            f"[!] Snapshots only in A ({len(only_a)}): "
            f"{only_a[:10]}{'...' if len(only_a) > 10 else ''}"
        )
    if only_b:
        print(
            f"[!] Snapshots only in B ({len(only_b)}): "
            f"{only_b[:10]}{'...' if len(only_b) > 10 else ''}"
        )
    print(
        f"Analyzing    : {len(common_ids)} common snapshots "
        f"[#{common_ids[0]:04d} .. #{common_ids[-1]:04d}] | "
        f"3D CIC grid={grid_size}^3 | local_tol={local_tol:g}*eps | div_tol={100.0 * div_tol:g}%"
    )
    if not HAS_SCIPY:
        print(
            "[WARN] scipy not installed; install scipy for symmetric cKDTree matching after N* splits."
        )

    print("-" * 102)
    print(
        f"{'Snap':>5s} | {'a':>8s} | {'z':>6s} | {'N_star (A/B)':>14s} | "
        f"{'Gas idx RMS':>11s} | {'Gas NN RMS':>11s} | {'Gas NN MAX':>11s} | "
        f"{'CIC Gas L2':>10s} | {'Macro Rel':>10s} | {'Status':<11s}"
    )
    print("-" * 102)

    timeline: List[SnapshotMetrics] = []
    for s_idx in common_ids:
        m = analyze_snapshot_pair_metrics(
            snap_idx=s_idx,
            path_a=snaps_a[s_idx],
            path_b=snaps_b[s_idx],
            grid_size=grid_size,
            max_kdtree_samples=max_kdtree_samples,
            local_tol=local_tol,
            div_tol=div_tol,
        )
        timeline.append(m)

        idx_str = f"{m.gas_idx_pos_rms:.2e}" if math.isfinite(m.gas_idx_pos_rms) else "DIM_DIFF"
        nn_rms_str = f"{m.gas_nn.rms_dr:.2e}" if math.isfinite(m.gas_nn.rms_dr) else "n/a"
        nn_max_str = f"{m.gas_nn.max_dr:.2e}" if math.isfinite(m.gas_nn.max_dr) else "n/a"
        star_str = f"{m.n_stars_a}/{m.n_stars_b}"

        print(
            f"{m.snap_idx:5d} | {m.a:8.5f} | {m.z:6.2f} | {star_str:>14s} | "
            f"{idx_str:>11s} | {nn_rms_str:>11s} | {nn_max_str:>11s} | "
            f"{m.gas_cic_l2:10.2e} | {m.macro_summary_rel:10.2e} | {m.status_tag:<11s}"
        )

    ms = identify_milestones(timeline, local_tol=local_tol, div_tol=div_tol)

    print("\n" + "=" * 102)
    print(" DIVERGENCE MILESTONES & ROOT-CAUSE SUMMARY")
    print("=" * 102)

    def fmt_ms(label: str, m_obj: Optional[SnapshotMetrics], extra: str = "") -> None:
        if m_obj is None:
            print(f"  * {label:34s}: Not reached")
        else:
            suffix = f" — {extra}" if extra else ""
            print(
                f"  * {label:34s}: snapshot_{m_obj.snap_idx:04d} "
                f"(a={m_obj.a:.5f}, z={m_obj.z:.2f}, t={m_obj.time:.6g}){suffix}"
            )

    fmt_ms(
        "1. First Star Formation",
        ms.first_stars,
        f"N*={ms.first_stars.n_stars_a}/{ms.first_stars.n_stars_b}" if ms.first_stars else "",
    )
    fmt_ms(
        "2. First SN Feedback Burst",
        ms.first_sn,
        f"E_sn={ms.first_sn.sn_energy_a:.3e}" if ms.first_sn else "",
    )
    fmt_ms(
        "3. First Morton/Index Swap",
        ms.first_index_swap,
        "array indices permuted, 3D particles still matched" if ms.first_index_swap else "",
    )
    fmt_ms(
        "4. First Halo Orbit Split",
        ms.first_local_halo_split,
        (
            f"max |dr_NN| >= {local_tol:g}*eps @ box pos "
            f"{format_pos(ms.first_local_halo_split.gas_nn.hotspot_pos or ms.first_local_halo_split.dm_nn.hotspot_pos)}"
        )
        if ms.first_local_halo_split
        else "",
    )
    fmt_ms(
        "5. First Dimension/Count Split",
        ms.first_dim_mismatch,
        (
            f"Gas {ms.first_dim_mismatch.n_gas_a} vs {ms.first_dim_mismatch.n_gas_b}, "
            f"Stars {ms.first_dim_mismatch.n_stars_a} vs {ms.first_dim_mismatch.n_stars_b}"
        )
        if ms.first_dim_mismatch
        else "",
    )
    fmt_ms(
        "6. True Macroscopic Divergence",
        ms.first_macro_divergence,
        (
            f"global error={100.0 * ms.first_macro_divergence.macro_summary_rel:.2f}% "
            f"@ CIC hotspot {format_pos(ms.first_macro_divergence.cic_hotspot_pos)}"
        )
        if ms.first_macro_divergence
        else "",
    )

    if ms.steepest_jump_prev is not None and ms.steepest_jump_curr is not None:
        p0, p1 = ms.steepest_jump_prev, ms.steepest_jump_curr
        print(
            f"  * {'7. Steepest Amplification Step':34s}: "
            f"snapshot_{p0.snap_idx:04d} -> snapshot_{p1.snap_idx:04d} "
            f"(a={p0.a:.5f} -> {p1.a:.5f}, +{ms.steepest_jump_decades:.2f} decades)"
        )

    print(f"\n  Growth Pattern Verdict:\n    {ms.growth_classification}")

    onset = ms.first_macro_divergence or ms.first_local_halo_split or ms.first_dim_mismatch
    if onset is not None:
        drivers = {
            "Gas Thermal 3D CIC": onset.gas_eth_cic_l2,
            "Gas Density 3D CIC": onset.gas_cic_l2,
            "DM Density 3D CIC": onset.dm_cic_l2,
            "Gas P99.9 Temp": onset.temp_p999_rel,
            "SN Feedback Budget": onset.sn_rel,
            "Radiated Cooling Budget": onset.rad_rel,
        }
        top_driver, top_val = max(
            drivers.items(), key=lambda kv: kv[1] if math.isfinite(kv[1]) else -1.0
        )
        print(
            f"    Leading physical discrepancy at onset (snapshot_{onset.snap_idx:04d}): "
            f"{top_driver} (rel={top_val:.3e})."
        )
        prev_idx = common_ids[max(0, common_ids.index(onset.snap_idx) - 1)]
        print(
            f"    Tip: Inspect the exact transition with:\n"
            f"         python3 {Path(sys.argv[0]).name} {dir_a} {dir_b} --snap {prev_idx}\n"
            f"         python3 {Path(sys.argv[0]).name} {dir_a} {dir_b} --snap {onset.snap_idx}"
        )

    plot_divergence_report(
        timeline=timeline,
        ms=ms,
        dir_a=dir_a,
        dir_b=dir_b,
        output_path=output_png,
        local_tol=local_tol,
        div_tol=div_tol,
        show_plot=show_plot,
    )
    print(f"\n  [SAVED] 4-panel divergence plot -> {output_png}")

    if csv_path is not None:
        write_timeline_csv(timeline, csv_path)
        print(f"  [SAVED] Timeline metrics CSV    -> {csv_path}")

    return 1 if (ms.first_macro_divergence is not None) else 0


# ==============================================================================
# Single-Snapshot Deep Inspector (Upgraded for t > 0 & SHAPE_MISMATCH)
# ==============================================================================


@dataclass
class DatasetDiff:
    path: str
    group: str
    name: str
    status: str  # BIT_IDENTICAL, WITHIN_TOL, DIFFERS, SHAPE_MISMATCH, NON_FINITE
    shape_a: Tuple[int, ...]
    shape_b: Tuple[int, ...]
    dtype_a: str
    dtype_b: str
    n_elements: int = 0
    n_nonzero_diff: int = 0
    n_exceed_tol: int = 0
    max_abs: float = 0.0
    rms_abs: float = 0.0
    max_rel: float = 0.0
    worst_index: Optional[Tuple[int, ...]] = None
    worst_val_a: float = 0.0
    worst_val_b: float = 0.0
    moment_rel_diff: float = 0.0
    used_periodic_wrap: bool = False
    note: str = ""


@dataclass
class AttrDiff:
    group: str
    name: str
    status: str
    val_a: Any
    val_b: Any
    abs_diff: Optional[float] = None
    rel_diff: Optional[float] = None


def resolve_snapshot_path(raw_path: str, snap_index: int) -> Path:
    p = Path(raw_path)
    if p.is_dir():
        candidate = p / f"snapshot_{snap_index:04d}.hdf5"
        if not candidate.exists():
            raise FileNotFoundError(
                f"Directory '{p}' does not contain '{candidate.name}'."
            )
        return candidate
    if not p.exists():
        raise FileNotFoundError(f"Snapshot file '{p}' not found.")
    return p


def compare_attributes(
    group_name: str,
    attrs_a: h5py.AttributeManager,
    attrs_b: h5py.AttributeManager,
    rtol: float,
    atol: float,
) -> List[AttrDiff]:
    results: List[AttrDiff] = []
    keys = sorted(set(attrs_a.keys()) | set(attrs_b.keys()))
    for k in keys:
        if k not in attrs_a:
            results.append(
                AttrDiff(group_name, k, "MISSING_A", None, normalize_attr_value(attrs_b[k]))
            )
            continue
        if k not in attrs_b:
            results.append(
                AttrDiff(group_name, k, "MISSING_B", normalize_attr_value(attrs_a[k]), None)
            )
            continue

        va = normalize_attr_value(attrs_a[k])
        vb = normalize_attr_value(attrs_b[k])

        if isinstance(va, (int, float)) and isinstance(vb, (int, float)) and not isinstance(
            va, bool
        ):
            if va == vb and type(va) is type(vb):
                results.append(AttrDiff(group_name, k, "BIT_IDENTICAL", va, vb, 0.0, 0.0))
            elif isinstance(va, int) and isinstance(vb, int):
                diff = abs(va - vb)
                status = "BIT_IDENTICAL" if diff == 0 else "DIFFERS"
                results.append(AttrDiff(group_name, k, status, va, vb, float(diff), None))
            else:
                fa, fb = float(va), float(vb)
                adiff = abs(fa - fb)
                denom = max(abs(fa), abs(fb), 1e-300)
                rdiff = adiff / denom if (fa != 0.0 or fb != 0.0) else 0.0
                if fa == fb:
                    status = "BIT_IDENTICAL"
                elif adiff <= atol + rtol * max(abs(fa), abs(fb)):
                    status = "WITHIN_TOL"
                else:
                    status = "DIFFERS"
                results.append(AttrDiff(group_name, k, status, va, vb, adiff, rdiff))
        else:
            status = "BIT_IDENTICAL" if va == vb else "DIFFERS"
            results.append(AttrDiff(group_name, k, status, va, vb))
    return results


def compare_dataset(
    group_name: str,
    dset_name: str,
    ds_a: h5py.Dataset,
    ds_b: h5py.Dataset,
    domain_box: Optional[Tuple[float, float, float]],
    periodic: bool,
    rtol: float,
    atol: float,
) -> DatasetDiff:
    path = f"/{group_name}/{dset_name}"
    shape_a, shape_b = ds_a.shape, ds_b.shape
    dtype_a, dtype_b = str(ds_a.dtype), str(ds_b.dtype)

    arr_a = ds_a[()]
    arr_b = ds_b[()]
    fa = arr_a.astype(np.float64, copy=False)
    fb = arr_b.astype(np.float64, copy=False)

    bad_a = int(np.count_nonzero(~np.isfinite(fa)))
    bad_b = int(np.count_nonzero(~np.isfinite(fb)))
    if bad_a > 0 or bad_b > 0:
        return DatasetDiff(
            path=path,
            group=group_name,
            name=dset_name,
            status="NON_FINITE",
            shape_a=shape_a,
            shape_b=shape_b,
            dtype_a=dtype_a,
            dtype_b=dtype_b,
            n_elements=int(arr_a.size),
            note=f"Non-finite values (NaN/Inf): A={bad_a}, B={bad_b}",
        )

    moment_rel = 0.0
    if fa.size > 0 and fb.size > 0:
        scale_floor = max(
            float(np.sqrt(0.5 * (np.mean(fa * fa) + np.mean(fb * fb)))), 1e-300
        )
        moments_a = np.array([np.mean(fa), np.std(fa), np.min(fa), np.max(fa)])
        moments_b = np.array([np.mean(fb), np.std(fb), np.min(fb), np.max(fb)])
        m_denom = np.maximum(np.maximum(np.abs(moments_a), np.abs(moments_b)), scale_floor)
        moment_rel = float(np.max(np.abs(moments_a - moments_b) / m_denom))

    if shape_a != shape_b:
        return DatasetDiff(
            path=path,
            group=group_name,
            name=dset_name,
            status="SHAPE_MISMATCH",
            shape_a=shape_a,
            shape_b=shape_b,
            dtype_a=dtype_a,
            dtype_b=dtype_b,
            moment_rel_diff=moment_rel,
            note=f"Shape {shape_a} vs {shape_b} (distribution moment_rel={moment_rel:.3e})",
        )

    n_elem = int(arr_a.size)
    if n_elem == 0:
        return DatasetDiff(
            path=path,
            group=group_name,
            name=dset_name,
            status="BIT_IDENTICAL",
            shape_a=shape_a,
            shape_b=shape_b,
            dtype_a=dtype_a,
            dtype_b=dtype_b,
            n_elements=0,
            note="empty dataset",
        )

    if np.array_equal(arr_a, arr_b):
        return DatasetDiff(
            path=path,
            group=group_name,
            name=dset_name,
            status="BIT_IDENTICAL",
            shape_a=shape_a,
            shape_b=shape_b,
            dtype_a=dtype_a,
            dtype_b=dtype_b,
            n_elements=n_elem,
        )

    raw_diff = fa - fb
    raw_max_abs = float(np.max(np.abs(raw_diff)))

    used_wrap = False
    diff = raw_diff
    if periodic and domain_box is not None and dset_name in POSITION_AXIS_MAP:
        axis_len = domain_box[POSITION_AXIS_MAP[dset_name]]
        if axis_len > 0.0:
            wrapped = raw_diff - axis_len * np.round(raw_diff / axis_len)
            if float(np.max(np.abs(wrapped))) < raw_max_abs:
                used_wrap = True
            diff = wrapped

    abs_diff = np.abs(diff)
    max_abs = float(np.max(abs_diff))
    rms_abs = float(np.sqrt(np.mean(diff * diff)))

    scale_floor = max(float(np.sqrt(np.mean(0.5 * (fa * fa + fb * fb)))), 1e-300)
    denom = np.maximum(np.maximum(np.abs(fa), np.abs(fb)), scale_floor * 1e-12)
    max_rel = float(np.max(abs_diff / denom))

    tol_bound = atol + rtol * np.maximum(np.abs(fa), np.abs(fb))
    exceed_mask = abs_diff > tol_bound
    n_exceed = int(np.count_nonzero(exceed_mask))
    n_nonzero = int(np.count_nonzero(abs_diff > 0.0))

    flat_worst = int(np.argmax(abs_diff))
    worst_idx = tuple(int(x) for x in np.unravel_index(flat_worst, fa.shape))

    return DatasetDiff(
        path=path,
        group=group_name,
        name=dset_name,
        status="WITHIN_TOL" if n_exceed == 0 else "DIFFERS",
        shape_a=shape_a,
        shape_b=shape_b,
        dtype_a=dtype_a,
        dtype_b=dtype_b,
        n_elements=n_elem,
        n_nonzero_diff=n_nonzero,
        n_exceed_tol=n_exceed,
        max_abs=max_abs,
        rms_abs=rms_abs,
        max_rel=max_rel,
        worst_index=worst_idx,
        worst_val_a=float(fa[worst_idx]),
        worst_val_b=float(fb[worst_idx]),
        moment_rel_diff=moment_rel,
        used_periodic_wrap=used_wrap,
    )


def print_section(title: str) -> None:
    print(f"\n{'=' * 78}")
    print(f" {title}")
    print(f"{'=' * 78}")


def run_single_snapshot_comparison(
    path_a: Path,
    path_b: Path,
    rtol: float,
    atol: float,
    check_reorder: bool,
    verbose: bool,
) -> int:
    print(f"Snapshot A : {path_a}")
    print(f"Snapshot B : {path_b}")
    print(f"Tolerances : rtol={rtol:.1e}, atol={atol:.1e}")

    with h5py.File(path_a, "r") as fa, h5py.File(path_b, "r") as fb:
        groups_a = set(fa.keys())
        groups_b = set(fb.keys())
        only_a = sorted(groups_a - groups_b)
        only_b = sorted(groups_b - groups_a)
        common_groups = sorted(groups_a & groups_b)

        domain_a = extract_domain_box(fa)
        domain_b = extract_domain_box(fb)
        domain_box = domain_a if (domain_a == domain_b) else None
        periodic = domain_box is not None

        sim_time_a = (
            get_attr_float(fa["Header"], "simulation_time", 0.0) if "Header" in fa else 0.0
        )
        is_initial_snap = sim_time_a == 0.0

        print_section("1. GROUP & SCHEMA OVERVIEW")
        if only_a or only_b:
            if only_a:
                print(f"  [!] Groups ONLY in A: {only_a}")
            if only_b:
                print(f"  [!] Groups ONLY in B: {only_b}")
        else:
            print(f"  [OK] Matching top-level groups: {common_groups}")
        if domain_box is not None:
            print(f"  [OK] Domain box: ({domain_box[0]:g}, {domain_box[1]:g}, {domain_box[2]:g})")

        print_section("2. HEADER, CONFIG & ENERGY BUDGET ATTRIBUTES")
        all_attr_diffs: List[AttrDiff] = []
        ordered_attr_groups = [
            g for g in ("Header", "Config", "Units", "DM", "Gas", "Stars") if g in common_groups
        ] + [
            g
            for g in common_groups
            if g not in {"Header", "Config", "Units", "DM", "Gas", "Stars"}
        ]
        for gname in ordered_attr_groups:
            all_attr_diffs.extend(
                compare_attributes(gname, fa[gname].attrs, fb[gname].attrs, rtol, atol)
            )

        n_attr_bit = sum(1 for a in all_attr_diffs if a.status == "BIT_IDENTICAL")
        n_attr_tol = sum(1 for a in all_attr_diffs if a.status == "WITHIN_TOL")
        n_attr_bad = sum(
            1 for a in all_attr_diffs if a.status not in ("BIT_IDENTICAL", "WITHIN_TOL")
        )

        if "Config" in common_groups and "seed" in fa["Config"].attrs:
            sa = normalize_attr_value(fa["Config"].attrs["seed"])
            sb = normalize_attr_value(fb["Config"].attrs.get("seed", "<missing>"))
            print(
                f"  [{'OK' if sa == sb else 'MISMATCH'}] /Config/seed            : A={sa} | B={sb}"
            )
        if "Header" in common_groups and "simulation_time" in fa["Header"].attrs:
            ta = normalize_attr_value(fa["Header"].attrs["simulation_time"])
            tb = normalize_attr_value(fb["Header"].attrs.get("simulation_time", np.nan))
            aa = normalize_attr_value(fa["Header"].attrs.get("scale_factor", np.nan))
            ab = normalize_attr_value(fb["Header"].attrs.get("scale_factor", np.nan))
            print(
                f"  [INFO] /Header/simulation_time : A={ta:.10g} (a={aa:.10g}) | "
                f"B={tb:.10g} (a={ab:.10g})"
            )

        print(
            f"  Summary: {len(all_attr_diffs)} attributes checked -> "
            f"{n_attr_bit} bit-identical, {n_attr_tol} within tol, {n_attr_bad} differing."
        )
        for a in all_attr_diffs:
            if a.status == "BIT_IDENTICAL" and not verbose:
                continue
            note = (
                "  (runtime/path setting)"
                if (
                    a.group == "Config"
                    and a.name in HPC_RUNTIME_CONFIG_KEYS
                    and a.status == "DIFFERS"
                )
                else ""
            )
            if a.abs_diff is not None and a.rel_diff is not None:
                print(
                    f"    [{a.status:12s}] /{a.group}/{a.name}: "
                    f"A={a.val_a!r} | B={a.val_b!r} "
                    f"(abs={a.abs_diff:.3e}, rel={a.rel_diff:.3e}){note}"
                )
            else:
                print(
                    f"    [{a.status:12s}] /{a.group}/{a.name}: A={a.val_a!r} | B={a.val_b!r}{note}"
                )

        print_section("3. PARTICLE DATASET COMPARISON")
        all_dset_diffs: List[DatasetDiff] = []
        species_groups = [
            g for g in ("DM", "Gas", "Stars") if g in common_groups
        ] + [
            g
            for g in common_groups
            if g not in {"Header", "Config", "Units", "DM", "Gas", "Stars"}
        ]

        for gname in species_groups:
            ga, gb = fa[gname], fb[gname]
            dsets_a = {k for k, v in ga.items() if isinstance(v, h5py.Dataset)}
            dsets_b = {k for k, v in gb.items() if isinstance(v, h5py.Dataset)}
            if not dsets_a and not dsets_b:
                continue

            print(f"\n  --- Species /{gname} ---")
            group_diffs: List[DatasetDiff] = []
            for dname in sorted(dsets_a & dsets_b):
                dd = compare_dataset(
                    gname, dname, ga[dname], gb[dname], domain_box, periodic, rtol, atol
                )
                group_diffs.append(dd)
                all_dset_diffs.append(dd)

                if dd.status == "BIT_IDENTICAL" and not verbose:
                    continue
                if dd.status in ("SHAPE_MISMATCH", "NON_FINITE"):
                    print(f"    [{dd.status:14s}] {dd.name:20s} : {dd.note}")
                elif dd.status == "BIT_IDENTICAL":
                    print(
                        f"    [{dd.status:14s}] {dd.name:20s} : shape={dd.shape_a} (exact match)"
                    )
                else:
                    wrap_tag = " [periodic-wrapped]" if dd.used_periodic_wrap else ""
                    frac_bad = (
                        100.0 * dd.n_exceed_tol / dd.n_elements if dd.n_elements > 0 else 0.0
                    )
                    print(
                        f"    [{dd.status:14s}] {dd.name:20s} : "
                        f"max_abs={dd.max_abs:.3e}, rms={dd.rms_abs:.3e}, "
                        f"max_rel={dd.max_rel:.3e}, moment_rel={dd.moment_rel_diff:.3e} | "
                        f"exceed_tol={dd.n_exceed_tol}/{dd.n_elements} ({frac_bad:.2f}%){wrap_tag}"
                    )
                    if dd.status == "DIFFERS" and dd.worst_index is not None:
                        print(
                            f"                       worst @ idx={dd.worst_index}: "
                            f"A={dd.worst_val_a:.16g} vs B={dd.worst_val_b:.16g}"
                        )

            n_bit_g = sum(1 for d in group_diffs if d.status == "BIT_IDENTICAL")
            n_tol_g = sum(1 for d in group_diffs if d.status == "WITHIN_TOL")
            n_bad_g = sum(
                1 for d in group_diffs if d.status not in ("BIT_IDENTICAL", "WITHIN_TOL")
            )
            print(
                f"    /{gname} summary: {n_bit_g} bit-identical, "
                f"{n_tol_g} within tol, {n_bad_g} differing."
            )

            need_spatial = check_reorder and any(
                d.name in POSITION_AXIS_MAP and d.status in ("DIFFERS", "SHAPE_MISMATCH")
                for d in group_diffs
            )
            if need_spatial:
                pos_a, vel_a, mass_a = load_species_kinematics(fa, gname)
                pos_b, vel_b, mass_b = load_species_kinematics(fb, gname)
                sm = compute_spatial_match(pos_a, pos_b, vel_a, vel_b, domain_box)
                cic_err = (
                    field_rel_l2(
                        deposit_cic_3d(pos_a, mass_a, domain_box, 32),
                        deposit_cic_3d(pos_b, mass_b, domain_box, 32),
                    )
                    if domain_box is not None
                    else float("nan")
                )
                print(
                    f"    [3D SPATIAL CHECK] N=({pos_a.shape[0]} vs {pos_b.shape[0]}): "
                    f"matched rms |dr|={sm.rms_dr:.3e}, p99 |dr|={sm.p99_dr:.3e}, "
                    f"max |dr|={sm.max_dr:.3e} @ {format_pos(sm.hotspot_pos)} | "
                    f"32^3 CIC rho L2={cic_err:.3e}"
                )

        print_section("4. DIAGNOSTIC VERDICT")
        physics_cfg_diffs = [
            a
            for a in all_attr_diffs
            if a.group == "Config"
            and a.name not in HPC_RUNTIME_CONFIG_KEYS
            and a.status not in ("BIT_IDENTICAL", "WITHIN_TOL")
        ]
        non_finite_dsets = [d for d in all_dset_diffs if d.status == "NON_FINITE"]
        shape_dsets = [d for d in all_dset_diffs if d.status == "SHAPE_MISMATCH"]
        bad_dsets = [
            d for d in all_dset_diffs if d.status not in ("BIT_IDENTICAL", "WITHIN_TOL")
        ]

        if non_finite_dsets:
            print("  [FAIL] Non-finite (NaN/Inf) values detected.")
            return 2
        if physics_cfg_diffs:
            print(
                "  [FAIL] Physics /Config attributes differ: "
                + ", ".join(f"{a.name} ({a.val_a!r} vs {a.val_b!r})" for a in physics_cfg_diffs)
            )
            return 2
        if not bad_dsets and not only_a and not only_b:
            print("  [PASS] All particle datasets and attributes match within tolerance.")
            return 0

        if is_initial_snap:
            ic_primary_bad = [d for d in bad_dsets if d.name in IC_PRIMARY_FIELDS]
            derived_bad = [d for d in bad_dsets if d.name in INIT_DERIVED_FIELDS]
            if not ic_primary_bad and derived_bad:
                print(
                    "  [INFO] t=0 primary IC fields (positions, velocities, masses, u) MATCH,"
                )
                print("         while derived force/hydro fields exceed tolerance:")
                print("         " + ", ".join(d.path for d in derived_bad))
                return 1
            print("  [FAIL] t=0 primary IC fields differ beyond tolerance.")
            return 1

        max_moment_rel = max((d.moment_rel_diff for d in all_dset_diffs), default=0.0)
        if shape_dsets or only_a or only_b:
            print(
                f"  [EVOLVED SPLIT] Particle counts differ at t={sim_time_a:.6g} "
                "(different cumulative star-formation draws)."
            )
            print(
                f"  -> Global distribution moment max_rel = {max_moment_rel:.3e}. "
                "Check [3D SPATIAL CHECK] above (or run folder timeline mode) to see "
                "whether 3D halo structures still align."
            )
            return 1

        max_rel_all = max((d.max_rel for d in bad_dsets), default=0.0)
        if max_rel_all < 1e-6 and max_moment_rel < 1e-8:
            print(
                f"  [EVOLVED — TIGHT AGREEMENT] Snapshot at t={sim_time_a:.6g} exceeds strict "
                f"machine-epsilon tolerance, but matches physically (max_rel={max_rel_all:.3e}, "
                f"moment_rel={max_moment_rel:.3e})."
            )
            return 0

        print(
            f"  [EVOLVED — DIVERGED] Snapshot at t={sim_time_a:.6g} differs beyond tolerance "
            f"(max_rel={max_rel_all:.3e}, moment_rel={max_moment_rel:.3e})."
        )
        return 1


# ==============================================================================
# CLI Entry Point
# ==============================================================================


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Compare two simulation folders across time (with 4-panel divergence "
            "plotting & milestone detection) or inspect a single pair of HDF5 snapshots."
        )
    )
    parser.add_argument(
        "path_a",
        help="First simulation run directory OR first snapshot .hdf5 file.",
    )
    parser.add_argument(
        "path_b",
        help="Second simulation run directory OR second snapshot .hdf5 file.",
    )
    parser.add_argument(
        "-s",
        "--snap",
        type=int,
        default=None,
        help="Inspect a single snapshot index (e.g. --snap 34) instead of scanning the full folder timeline.",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="divergence_report.png",
        help="Output PNG path for folder timeline mode (default: divergence_report.png).",
    )
    parser.add_argument(
        "--csv",
        default=None,
        help="Optional output CSV path for per-snapshot timeline metrics.",
    )
    parser.add_argument(
        "--grid-size",
        type=int,
        default=32,
        help="3D periodic CIC mesh resolution per axis for order/count-invariant comparison (default: 32).",
    )
    parser.add_argument(
        "--local-tol",
        type=float,
        default=0.1,
        help="Halo orbit split threshold as a multiple of softening_length (default: 0.1).",
    )
    parser.add_argument(
        "--div-tol",
        type=float,
        default=1e-2,
        help="Macroscopic relative difference threshold defining global divergence (default: 1e-2 = 1%%).",
    )
    parser.add_argument(
        "--stride",
        type=int,
        default=1,
        help="Snapshot stride when scanning large folders (default: 1 = every snapshot).",
    )
    parser.add_argument("--min-snap", type=int, default=None, help="Minimum snapshot index to scan.")
    parser.add_argument("--max-snap", type=int, default=None, help="Maximum snapshot index to scan.")
    parser.add_argument(
        "--max-kdtree-samples",
        type=int,
        default=200000,
        help="Max query particles per species for cKDTree matching (default: 200000; 0 = unlimited).",
    )
    parser.add_argument(
        "--show",
        action="store_true",
        help="Display the matplotlib figure interactively in addition to saving PNG.",
    )
    parser.add_argument("--rtol", type=float, default=1e-12, help="Single-snapshot relative tolerance.")
    parser.add_argument("--atol", type=float, default=1e-14, help="Single-snapshot absolute tolerance.")
    parser.add_argument(
        "--no-reorder-check",
        action="store_true",
        help="Skip 3D spatial matching in single-snapshot mode.",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Verbose single-snapshot output.")
    return parser.parse_args(argv)


def main(argv: Optional[List[str]] = None) -> int:
    args = parse_args(argv)
    try:
        pa, pb = Path(args.path_a), Path(args.path_b)
        if pa.is_dir() and pb.is_dir() and args.snap is None:
            return run_folder_timeline_analysis(
                dir_a=pa,
                dir_b=pb,
                output_png=Path(args.output),
                csv_path=Path(args.csv) if args.csv else None,
                grid_size=max(4, args.grid_size),
                local_tol=args.local_tol,
                div_tol=args.div_tol,
                stride=max(1, args.stride),
                min_snap=args.min_snap,
                max_snap=args.max_snap,
                max_kdtree_samples=args.max_kdtree_samples,
                show_plot=args.show,
            )

        snap_idx = args.snap if args.snap is not None else 0
        file_a = resolve_snapshot_path(args.path_a, snap_idx)
        file_b = resolve_snapshot_path(args.path_b, snap_idx)
        return run_single_snapshot_comparison(
            path_a=file_a,
            path_b=file_b,
            rtol=args.rtol,
            atol=args.atol,
            check_reorder=not args.no_reorder_check,
            verbose=args.verbose,
        )
    except Exception as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
