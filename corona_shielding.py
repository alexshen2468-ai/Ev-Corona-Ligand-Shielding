from __future__ import annotations

import math
from typing import Tuple

import numpy as np
from scipy.spatial import cKDTree


def analytical_alf(f_nominal: float, s_ligand_nm2: float, s_corona_nm2: float = 12.0) -> float:
    if f_nominal < 0.0:
        raise ValueError("f_nominal must be non-negative.")
    ratio = math.sqrt(s_ligand_nm2 / s_corona_nm2)
    return math.exp(-f_nominal * ((1.0 + ratio) ** 2))


def critical_coverage(target_alf: float, s_ligand_nm2: float, s_corona_nm2: float = 12.0) -> float:
    if not (0.0 < target_alf < 1.0):
        raise ValueError("target_alf must lie strictly between 0 and 1.")
    ratio = math.sqrt(s_ligand_nm2 / s_corona_nm2)
    return -math.log(target_alf) / ((1.0 + ratio) ** 2)


def sample_uniform_sphere(n_points: int, rng: np.random.Generator) -> np.ndarray:
    if n_points == 0:
        return np.empty((0, 3), dtype=float)
    phi = rng.uniform(0.0, 2.0 * math.pi, size=n_points)
    z = rng.uniform(-1.0, 1.0, size=n_points)
    r_xy = np.sqrt(np.clip(1.0 - z * z, 0.0, 1.0))
    return np.column_stack((r_xy * np.cos(phi), r_xy * np.sin(phi), z))


def cap_half_angle_rad(area_nm2: float, diameter_nm: float) -> float:
    radius_nm = 0.5 * diameter_nm
    sphere_area = 4.0 * math.pi * (radius_nm ** 2)
    cos_theta = max(-1.0, min(1.0, 1.0 - (2.0 * area_nm2) / sphere_area))
    return math.acos(cos_theta)


def simulate_binary_alf(
    diameter_nm: float,
    ligand_density_per_100nm2: float,
    f_nominal: float,
    s_ligand_nm2: float,
    s_corona_nm2: float = 12.0,
    n_replicates: int = 15,
    seed: int = 20260614,
) -> Tuple[float, float]:
    radius_nm = 0.5 * diameter_nm
    area_nm2 = 4.0 * math.pi * (radius_nm ** 2)
    n_ligands = int(round(ligand_density_per_100nm2 * area_nm2 / 100.0))
    n_corona = int(round(f_nominal * area_nm2 / s_corona_nm2))

    if n_ligands == 0:
        return float("nan"), float("nan")
    if n_corona == 0:
        return 1.0, 0.0

    th_lig = cap_half_angle_rad(s_ligand_nm2, diameter_nm)
    th_cor = cap_half_angle_rad(s_corona_nm2, diameter_nm)
    chord_cutoff = 2.0 * math.sin(0.5 * (th_lig + th_cor))

    rng = np.random.default_rng(seed)
    alf_samples = np.empty(n_replicates, dtype=float)

    for idx in range(n_replicates):
        lig_pts = sample_uniform_sphere(n_ligands, rng)
        cor_pts = sample_uniform_sphere(n_corona, rng)
        tree = cKDTree(cor_pts)
        neighbors = tree.query_ball_point(lig_pts, r=chord_cutoff)
        unshielded = sum(1 for nbrs in neighbors if len(nbrs) == 0)
        alf_samples[idx] = unshielded / n_ligands

    mean_val = float(np.mean(alf_samples))
    std_val = float(np.std(alf_samples, ddof=1)) if n_replicates > 1 else 0.0
    return mean_val, std_val