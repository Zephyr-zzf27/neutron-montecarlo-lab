"""Neutron transport physics kernel: analog & implicit-capture particle tracking.

Implements:
  - Exact free-flight sampling s = -ln(xi) / Sigma_t across CSG interfaces
  - Isotropic AND exact CM-isotropic elastic scattering kinematics (E[mu_L] = 2 / (3A))
  - Analog Monte Carlo AND Variance-Reduced Implicit Capture (Survival Biasing) +
    Russian Roulette
  - Unbiased Collision, Track-Length, and Analog/Absorption estimators
  - Spatial mesh flux & fission rate tallies + optional particle track recording

References:
  - Lux & Koblinger, Monte Carlo Particle Transport Methods (CRC, 1991)
  - OpenMC Documentation: Physics & Tallies Methodology
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Tuple
import math
import numpy as np

from .geometry import BUMP, Geometry
from .materials import Material


def sample_isotropic_direction(rng: np.random.Generator) -> np.ndarray:
    """Sample a unit direction vector uniformly on the unit sphere S^2."""
    mu = 2.0 * rng.random() - 1.0
    phi = 2.0 * math.pi * rng.random()
    sin_t = math.sqrt(max(1.0 - mu * mu, 0.0))
    return np.array([sin_t * math.cos(phi), sin_t * math.sin(phi), mu], dtype=np.float64)


def sample_scattering_cosine(mass_number: float, rng: np.random.Generator, anisotropic: bool) -> float:
    """Sample laboratory scattering cosine mu_L.

    When anisotropic=True, uses exact Center-of-Mass (CM) isotropic elastic
    scattering kinematics for target mass number A:
        mu_L = (1 + A * mu_c) / sqrt(1 + 2 * A * mu_c + A^2),  mu_c ~ U(-1, 1)
    whose exact analytical expectation is E[mu_L] = 2 / (3 * A) for all A >= 1.
    """
    mu_c = 2.0 * rng.random() - 1.0
    if not anisotropic:
        return mu_c
    A = max(float(mass_number), 1.0)
    denom = math.sqrt(max(1.0 + 2.0 * A * mu_c + A * A, 1e-18))
    return float(np.clip((1.0 + A * mu_c) / denom, -1.0, 1.0))


def rotate_direction(direction: np.ndarray, mu: float, phi: float) -> np.ndarray:
    """Rotate unit vector `direction` by polar cosine `mu` and azimuth `phi`."""
    u, v, w = float(direction[0]), float(direction[1]), float(direction[2])
    sin_t = math.sqrt(max(1.0 - mu * mu, 0.0))
    cos_p = math.cos(phi)
    sin_p = math.sin(phi)

    if abs(w) > 0.999999:
        u_new = sin_t * cos_p
        v_new = sin_t * sin_p
        w_new = mu if w >= 0.0 else -mu
    else:
        s = math.sqrt(max(1.0 - w * w, 1e-18))
        u_new = mu * u + (sin_t / s) * (u * w * cos_p - v * sin_p)
        v_new = mu * v + (sin_t / s) * (v * w * cos_p + u * sin_p)
        w_new = mu * w - sin_t * s * cos_p

    norm = math.sqrt(u_new * u_new + v_new * v_new + w_new * w_new)
    if norm > 0.0:
        inv = 1.0 / norm
        return np.array([u_new * inv, v_new * inv, w_new * inv], dtype=np.float64)
    return np.array([0.0, 0.0, 1.0], dtype=np.float64)


@dataclass
class TrackSegment:
    """Single straight-line flight segment for visualization & diagnostics."""

    x0: float
    y0: float
    x1: float
    y1: float
    group: int
    event: str  # "scatter", "fission", "capture", "leak", "reflect", "cross", "roulette"
    weight: float = 1.0


@dataclass
class CycleTallies:
    """Aggregated Monte Carlo tallies for one transport batch / criticality cycle."""

    n_histories: int
    collision_prod: float = 0.0
    track_length_prod: float = 0.0
    analog_prod: float = 0.0
    absorption_rate: float = 0.0
    leakage_rate: float = 0.0
    transmission_rate: float = 0.0
    total_collisions: int = 0
    fast_track_length: float = 0.0
    thermal_track_length: float = 0.0
    flux_mesh: Optional[np.ndarray] = None     # shape (n_groups, n_mesh_bins)
    fission_mesh: Optional[np.ndarray] = None  # shape (n_mesh_bins,)
    fission_bank_pos: List[np.ndarray] = field(default_factory=list)
    fission_bank_grp: List[int] = field(default_factory=list)
    tracks: List[TrackSegment] = field(default_factory=list)

    @property
    def k_collision(self) -> float:
        return self.collision_prod / max(self.n_histories, 1)

    @property
    def k_track_length(self) -> float:
        return self.track_length_prod / max(self.n_histories, 1)

    @property
    def k_analog(self) -> float:
        return self.analog_prod / max(self.n_histories, 1)


class TransportEngine:
    """History-based Monte Carlo neutron transport tracker."""

    def __init__(
        self,
        geometry: Geometry,
        *,
        implicit_capture: bool = True,
        anisotropic: bool = True,
        weight_cutoff: float = 0.25,
        survival_weight: float = 1.0,
        max_steps_per_history: int = 5000,
    ) -> None:
        self.geometry = geometry
        self.implicit_capture = bool(implicit_capture)
        self.anisotropic = bool(anisotropic)
        self.weight_cutoff = float(weight_cutoff)
        self.survival_weight = float(survival_weight)
        self.max_steps_per_history = int(max_steps_per_history)

    def transport_batch(
        self,
        source_positions: np.ndarray,
        source_groups: np.ndarray,
        rng: np.random.Generator,
        *,
        source_directions: Optional[np.ndarray] = None,
        k_eff_est: float = 1.0,
        bank_fissions: bool = False,
        tally_mesh: bool = False,
        record_tracks: bool = False,
        max_tracks_recorded: int = 3000,
        return_per_history_scores: bool = False,
    ) -> Tuple[CycleTallies, Optional[Tuple[np.ndarray, np.ndarray]]]:
        """Transport a batch of source neutrons to termination.

        Returns:
            (tallies, optional (per_history_col, per_history_tl))
        """
        n_hist = int(source_positions.shape[0])
        geom = self.geometry
        n_groups = geom.n_groups

        tallies = CycleTallies(n_histories=n_hist)
        if tally_mesh:
            tallies.flux_mesh = np.zeros((n_groups, geom.n_mesh_bins), dtype=np.float64)
            tallies.fission_mesh = np.zeros(geom.n_mesh_bins, dtype=np.float64)

        per_hist_col = np.zeros(n_hist, dtype=np.float64) if return_per_history_scores else None
        per_hist_tl = np.zeros(n_hist, dtype=np.float64) if return_per_history_scores else None

        inv_k = 1.0 / max(k_eff_est, 1e-6)
        implicit = self.implicit_capture
        aniso = self.anisotropic
        w_cut = self.weight_cutoff
        w_surv = self.survival_weight
        max_steps = self.max_steps_per_history

        pos = np.empty(3, dtype=np.float64)
        pos_mid = np.empty(3, dtype=np.float64)
        direction = np.empty(3, dtype=np.float64)

        for i in range(n_hist):
            px = float(source_positions[i, 0])
            py = float(source_positions[i, 1])
            pz = float(source_positions[i, 2])
            grp = int(source_groups[i])
            if source_directions is not None:
                ux = float(source_directions[i, 0])
                uy = float(source_directions[i, 1])
                uz = float(source_directions[i, 2])
                norm = math.sqrt(ux * ux + uy * uy + uz * uz)
                if norm > 0.0:
                    inv_n = 1.0 / norm
                    ux *= inv_n
                    uy *= inv_n
                    uz *= inv_n
            else:
                mu0 = 2.0 * rng.random() - 1.0
                phi0 = 2.0 * math.pi * rng.random()
                st0 = math.sqrt(max(1.0 - mu0 * mu0, 0.0))
                ux = st0 * math.cos(phi0)
                uy = st0 * math.sin(phi0)
                uz = mu0

            wgt = 1.0
            h_col = 0.0
            h_tl = 0.0
            steps = 0

            while steps < max_steps:
                steps += 1
                pos[0], pos[1], pos[2] = px, py, pz
                mat = geom.material_at(pos)
                if mat is None:
                    tallies.leakage_rate += wgt
                    break

                st = float(mat.sigma_t[grp])
                xi = rng.random()
                if xi < 1e-16:
                    xi = 1e-16
                s_coll = -math.log(xi) / st
                direction[0], direction[1], direction[2] = ux, uy, uz
                hit = geom.distance_to_boundary(pos, direction)

                if s_coll < hit.distance:
                    # Particle collides inside current region
                    x0, y0 = px, py
                    dist = s_coll
                    if tally_mesh:
                        pos_mid[0] = px + 0.5 * dist * ux
                        pos_mid[1] = py + 0.5 * dist * uy
                        pos_mid[2] = pz + 0.5 * dist * uz
                    px += dist * ux
                    py += dist * uy
                    pz += dist * uz

                    # Track-length tallies
                    nu_sf = float(mat.nu_sigma_f[grp])
                    sf = float(mat.sigma_f[grp])
                    sa = float(mat.sigma_a[grp])
                    ss_tot = float(mat.sigma_s[grp])

                    tl_add = wgt * dist * nu_sf
                    tallies.track_length_prod += tl_add
                    h_tl += tl_add
                    if grp == 0:
                        tallies.fast_track_length += wgt * dist
                    else:
                        tallies.thermal_track_length += wgt * dist

                    if tally_mesh:
                        m_idx = geom.mesh_index(pos_mid)
                        tallies.flux_mesh[grp, m_idx] += wgt * dist
                        if sf > 0.0:
                            tallies.fission_mesh[m_idx] += wgt * dist * sf

                    # Collision estimator (unbiased in both analog and implicit-capture modes)
                    tallies.total_collisions += 1
                    col_add = wgt * (nu_sf / st)
                    tallies.collision_prod += col_add
                    h_col += col_add

                    event_label = "scatter"

                    if implicit:
                        # Implicit Capture (Survival Biasing) + Russian Roulette
                        tallies.absorption_rate += wgt * (sa / st)
                        tallies.analog_prod += col_add

                        if bank_fissions and nu_sf > 0.0:
                            expected_n = wgt * (nu_sf / st) * inv_k
                            n_new = int(math.floor(expected_n + rng.random()))
                            for _ in range(n_new):
                                tallies.fission_bank_pos.append(np.array([px, py, pz], dtype=np.float64))
                                tallies.fission_bank_grp.append(mat.sample_fission_group(rng))
                            if n_new > 0:
                                event_label = "fission"

                        # Reduce weight by scattering survival probability
                        p_scatter = ss_tot / st
                        wgt *= p_scatter

                        if record_tracks and len(tallies.tracks) < max_tracks_recorded:
                            tallies.tracks.append(
                                TrackSegment(x0, y0, px, py, grp, event_label, wgt)
                            )

                        if wgt <= 0.0:
                            break

                        # Russian Roulette when weight falls below cutoff
                        if wgt < w_cut:
                            p_survive = wgt / w_surv
                            if rng.random() < p_survive:
                                wgt = w_surv
                            else:
                                break

                        # Forced scattering kinematics
                        grp = mat.sample_scatter_group(grp, rng)
                        mu_l = sample_scattering_cosine(mat.mass_number, rng, aniso)
                        phi = 2.0 * math.pi * rng.random()
                        direction[0], direction[1], direction[2] = ux, uy, uz
                        d_new = rotate_direction(direction, mu_l, phi)
                        ux, uy, uz = float(d_new[0]), float(d_new[1]), float(d_new[2])

                    else:
                        # Pure Analog Monte Carlo
                        p_scatter = ss_tot / st
                        if rng.random() < p_scatter:
                            if record_tracks and len(tallies.tracks) < max_tracks_recorded:
                                tallies.tracks.append(
                                    TrackSegment(x0, y0, px, py, grp, "scatter", wgt)
                                )
                            grp = mat.sample_scatter_group(grp, rng)
                            mu_l = sample_scattering_cosine(mat.mass_number, rng, aniso)
                            phi = 2.0 * math.pi * rng.random()
                            direction[0], direction[1], direction[2] = ux, uy, uz
                            d_new = rotate_direction(direction, mu_l, phi)
                            ux, uy, uz = float(d_new[0]), float(d_new[1]), float(d_new[2])
                        else:
                            # Absorbed: either fission or radiative capture
                            tallies.absorption_rate += wgt
                            p_fiss = (sf / sa) if sa > 0.0 else 0.0
                            if rng.random() < p_fiss:
                                nu_g = float(mat.nu[grp])
                                tallies.analog_prod += wgt * nu_g
                                if bank_fissions:
                                    expected_n = wgt * nu_g * inv_k
                                    n_new = int(math.floor(expected_n + rng.random()))
                                    for _ in range(n_new):
                                        tallies.fission_bank_pos.append(np.array([px, py, pz], dtype=np.float64))
                                        tallies.fission_bank_grp.append(mat.sample_fission_group(rng))
                                event_label = "fission"
                            else:
                                event_label = "capture"

                            if record_tracks and len(tallies.tracks) < max_tracks_recorded:
                                tallies.tracks.append(
                                    TrackSegment(x0, y0, px, py, grp, event_label, wgt)
                                )
                            break
                else:
                    # Particle reaches material interface or outer boundary
                    x0, y0 = px, py
                    dist = hit.distance
                    if dist > 0.0:
                        if tally_mesh:
                            pos_mid[0] = px + 0.5 * dist * ux
                            pos_mid[1] = py + 0.5 * dist * uy
                            pos_mid[2] = pz + 0.5 * dist * uz
                        nu_sf = float(mat.nu_sigma_f[grp])
                        sf = float(mat.sigma_f[grp])

                        tl_add = wgt * dist * nu_sf
                        tallies.track_length_prod += tl_add
                        h_tl += tl_add
                        if grp == 0:
                            tallies.fast_track_length += wgt * dist
                        else:
                            tallies.thermal_track_length += wgt * dist

                        if tally_mesh:
                            m_idx = geom.mesh_index(pos_mid)
                            tallies.flux_mesh[grp, m_idx] += wgt * dist
                            if sf > 0.0:
                                tallies.fission_mesh[m_idx] += wgt * dist * sf

                    if hit.bc_type == "vacuum":
                        px += dist * ux
                        py += dist * uy
                        pz += dist * uz
                        tallies.leakage_rate += wgt
                        if hit.normal[0] > 0.5:
                            tallies.transmission_rate += wgt
                        if record_tracks and len(tallies.tracks) < max_tracks_recorded:
                            tallies.tracks.append(
                                TrackSegment(x0, y0, px, py, grp, "leak", wgt)
                            )
                        break
                    elif hit.bc_type == "reflective":
                        nx_n, ny_n, nz_n = hit.normal
                        px += dist * ux - BUMP * nx_n
                        py += dist * uy - BUMP * ny_n
                        pz += dist * uz - BUMP * nz_n
                        dot_dn = ux * nx_n + uy * ny_n + uz * nz_n
                        ux -= 2.0 * dot_dn * nx_n
                        uy -= 2.0 * dot_dn * ny_n
                        uz -= 2.0 * dot_dn * nz_n
                        norm = math.sqrt(ux * ux + uy * uy + uz * uz)
                        if norm > 0.0:
                            inv_n = 1.0 / norm
                            ux *= inv_n
                            uy *= inv_n
                            uz *= inv_n
                        if record_tracks and len(tallies.tracks) < max_tracks_recorded:
                            tallies.tracks.append(
                                TrackSegment(x0, y0, px, py, grp, "reflect", wgt)
                            )
                    else:
                        # Cross interior material surface
                        step_d = dist + BUMP
                        px += step_d * ux
                        py += step_d * uy
                        pz += step_d * uz
                        if record_tracks and len(tallies.tracks) < max_tracks_recorded:
                            tallies.tracks.append(
                                TrackSegment(x0, y0, px, py, grp, "cross", wgt)
                            )

            if return_per_history_scores:
                per_hist_col[i] = h_col
                per_hist_tl[i] = h_tl

        if return_per_history_scores:
            return tallies, (per_hist_col, per_hist_tl)
        return tallies, None
