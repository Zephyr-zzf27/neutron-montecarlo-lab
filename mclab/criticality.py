"""Power-iteration k-eigenvalue Monte Carlo criticality solver & diagnostics.

Implements OpenMC-inspired criticality cycle iteration:
  - Configurable particles/cycle, inactive (source convergence) & active cycles
  - Collision, Track-Length, Analog, and Minimum-Variance Combined k_eff estimators
  - Shannon Entropy H_src = -sum_j p_j log2(p_j) for fission source convergence
  - Active-cycle spatial mesh flux & fission-rate tallies with uncertainties
  - Wall-clock timing and Monte Carlo Figure of Merit FOM = 1 / (R^2 * T)

References:
  - Brown, F. B., "On the Use of Shannon Entropy of the Fission Distribution for
    Assessing Convergence of Monte Carlo Criticality Calculations", PHYSOR 2006
  - Romano, P. K. et al., "OpenMC: A state-of-the-art Monte Carlo code for research
    and development", Annals of Nuclear Energy 82 (2015) 90-97
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Sequence, Tuple
import math
import time
import numpy as np

from .geometry import Geometry
from .transport import TrackSegment, TransportEngine


def compute_shannon_entropy(positions: np.ndarray, geometry: Geometry) -> float:
    """Compute Shannon entropy H_src = -sum_j p_j log2(p_j) of fission bank sites."""
    n = int(positions.shape[0])
    if n == 0:
        return 0.0
    counts = np.zeros(geometry.n_mesh_bins, dtype=np.float64)
    for i in range(n):
        counts[geometry.mesh_index(positions[i])] += 1.0
    probs = counts[counts > 0.0] / float(n)
    return float(-np.sum(probs * np.log2(probs)))


def combine_estimators(k_col: np.ndarray, k_tl: np.ndarray) -> Tuple[float, float]:
    """Compute minimum-variance linear combination of collision & track-length k_eff.

    Uses the 2x2 sample covariance matrix C of the active-cycle realizations:
        w = C^{-1} 1 / (1^T C^{-1} 1),   k_comb = w^T mu,   var(k_comb) = 1 / (N * 1^T C^{-1} 1)
    Falls back cleanly to equal-weight average if covariance is near-singular.
    """
    n = len(k_col)
    if n < 2:
        val = 0.5 * (float(k_col[0]) + float(k_tl[0])) if n == 1 else 0.0
        return val, 0.0

    mu_c = float(np.mean(k_col))
    mu_t = float(np.mean(k_tl))
    cov = np.cov(np.vstack([k_col, k_tl]), ddof=1)
    v_c = float(cov[0, 0])
    v_t = float(cov[1, 1])
    v_ct = float(cov[0, 1])
    denom = v_c + v_t - 2.0 * v_ct

    if denom <= 1e-14 or (v_c * v_t - v_ct * v_ct) <= 1e-18:
        avg_series = 0.5 * (k_col + k_tl)
        mean = float(np.mean(avg_series))
        std_err = float(np.std(avg_series, ddof=1) / math.sqrt(n))
        return mean, std_err

    # Clamp weights slightly inside [0, 1] for stability on short runs
    w_c = float(np.clip((v_t - v_ct) / denom, 0.0, 1.0))
    w_t = 1.0 - w_c
    mean = w_c * mu_c + w_t * mu_t
    var_single = max(w_c * w_c * v_c + w_t * w_t * v_t + 2.0 * w_c * w_t * v_ct, 0.0)
    std_err = math.sqrt(var_single / n)
    return mean, std_err


@dataclass
class CriticalityResult:
    """Complete output of a power-iteration Monte Carlo criticality calculation."""

    n_particles: int
    n_inactive: int
    n_active: int
    implicit_capture: bool
    k_col_history: np.ndarray        # length n_inactive + n_active
    k_tl_history: np.ndarray
    k_analog_history: np.ndarray
    shannon_entropy: np.ndarray      # length n_inactive + n_active
    running_k_mean: np.ndarray       # length n_active (cumulative mean over active cycles)
    running_k_std: np.ndarray        # length n_active (cumulative std error over active cycles)
    k_col_mean: float
    k_col_std: float
    k_tl_mean: float
    k_tl_std: float
    k_analog_mean: float
    k_analog_std: float
    k_comb_mean: float
    k_comb_std: float
    leakage_fraction: float
    fast_to_thermal_ratio: float
    flux_mesh: np.ndarray            # shape (n_groups, *mesh_shape)
    fission_mesh: np.ndarray         # shape (*mesh_shape)
    elapsed_seconds: float
    figure_of_merit: float
    tracks: List[TrackSegment]

    @property
    def total_cycles(self) -> int:
        return self.n_inactive + self.n_active

    @property
    def relative_error(self) -> float:
        return self.k_comb_std / max(self.k_comb_mean, 1e-12)


class CriticalitySolver:
    """OpenMC-style power-iteration k-eigenvalue solver."""

    def __init__(
        self,
        geometry: Geometry,
        *,
        n_particles: int = 1000,
        n_inactive: int = 20,
        n_active: int = 50,
        implicit_capture: bool = True,
        anisotropic: bool = True,
        weight_cutoff: float = 0.25,
        survival_weight: float = 1.0,
        seed: int = 42,
    ) -> None:
        if n_particles < 10:
            raise ValueError("n_particles must be >= 10.")
        if n_inactive < 0 or n_active < 1:
            raise ValueError("Require n_inactive >= 0 and n_active >= 1.")

        self.geometry = geometry
        self.n_particles = int(n_particles)
        self.n_inactive = int(n_inactive)
        self.n_active = int(n_active)
        self.implicit_capture = bool(implicit_capture)
        self.anisotropic = bool(anisotropic)
        self.seed = int(seed)

        self.engine = TransportEngine(
            geometry,
            implicit_capture=implicit_capture,
            anisotropic=anisotropic,
            weight_cutoff=weight_cutoff,
            survival_weight=survival_weight,
        )

    def run(
        self,
        *,
        initial_source: str = "uniform",
        point_source_coords: Optional[Sequence[float]] = None,
        record_final_cycle_tracks: bool = False,
        max_tracks_recorded: int = 1200,
    ) -> CriticalityResult:
        """Execute power iteration over inactive + active cycles."""
        t0 = time.perf_counter()
        rng = np.random.default_rng(self.seed)
        n_total = self.n_inactive + self.n_active
        geom = self.geometry

        # Initialize Cycle 0 fission source
        if initial_source == "point":
            src_pos = geom.sample_point_source(self.n_particles, point_source_coords)
        else:
            src_pos = geom.sample_uniform_fission_source(rng, self.n_particles)
        src_grp = np.zeros(self.n_particles, dtype=np.int64)  # Fission neutrons born fast (group 0)

        k_col_hist = np.zeros(n_total, dtype=np.float64)
        k_tl_hist = np.zeros(n_total, dtype=np.float64)
        k_ana_hist = np.zeros(n_total, dtype=np.float64)
        entropy_hist = np.zeros(n_total, dtype=np.float64)

        flux_accum = np.zeros((geom.n_groups, geom.n_mesh_bins), dtype=np.float64)
        fission_accum = np.zeros(geom.n_mesh_bins, dtype=np.float64)
        leakage_accum = 0.0
        fast_tl_accum = 0.0
        therm_tl_accum = 0.0
        recorded_tracks: List[TrackSegment] = []

        k_est = 1.0

        for cycle in range(n_total):
            is_active = cycle >= self.n_inactive
            want_tracks = record_final_cycle_tracks and (cycle == n_total - 1)

            # Shannon entropy of the source distribution entering this cycle
            entropy_hist[cycle] = compute_shannon_entropy(src_pos, geom)

            tallies, _ = self.engine.transport_batch(
                src_pos,
                src_grp,
                rng,
                k_eff_est=k_est,
                bank_fissions=True,
                tally_mesh=is_active,
                record_tracks=want_tracks,
                max_tracks_recorded=max_tracks_recorded,
            )

            k_col = tallies.k_collision
            k_tl = tallies.k_track_length
            k_ana = tallies.k_analog
            k_col_hist[cycle] = k_col
            k_tl_hist[cycle] = k_tl
            k_ana_hist[cycle] = k_ana

            # Update k_eff estimate for next generation fission bank normalization
            k_cycle = 0.5 * (k_col + k_tl)
            if k_cycle > 1e-4:
                k_est = k_cycle

            if is_active:
                if tallies.flux_mesh is not None:
                    flux_accum += tallies.flux_mesh / float(self.n_particles)
                if tallies.fission_mesh is not None:
                    fission_accum += tallies.fission_mesh / float(self.n_particles)
                leakage_accum += tallies.leakage_rate / float(self.n_particles)
                fast_tl_accum += tallies.fast_track_length
                therm_tl_accum += tallies.thermal_track_length

            if want_tracks:
                recorded_tracks = tallies.tracks

            # Resample next-generation fission source to fixed population size n_particles
            n_bank = len(tallies.fission_bank_pos)
            if n_bank > 0:
                bank_pos_arr = np.asarray(tallies.fission_bank_pos, dtype=np.float64)
                bank_grp_arr = np.asarray(tallies.fission_bank_grp, dtype=np.int64)
                idx = rng.integers(0, n_bank, size=self.n_particles)
                src_pos = bank_pos_arr[idx]
                src_grp = bank_grp_arr[idx]
            else:
                # Subcritical extinction guard: repopulate uniformly
                src_pos = geom.sample_uniform_fission_source(rng, self.n_particles)
                src_grp = np.zeros(self.n_particles, dtype=np.int64)

        elapsed = max(time.perf_counter() - t0, 1e-9)

        # Active-cycle statistics
        act_col = k_col_hist[self.n_inactive :]
        act_tl = k_tl_hist[self.n_inactive :]
        act_ana = k_ana_hist[self.n_inactive :]

        k_col_mean = float(np.mean(act_col))
        k_col_std = float(np.std(act_col, ddof=1) / math.sqrt(self.n_active)) if self.n_active > 1 else 0.0
        k_tl_mean = float(np.mean(act_tl))
        k_tl_std = float(np.std(act_tl, ddof=1) / math.sqrt(self.n_active)) if self.n_active > 1 else 0.0
        k_ana_mean = float(np.mean(act_ana))
        k_ana_std = float(np.std(act_ana, ddof=1) / math.sqrt(self.n_active)) if self.n_active > 1 else 0.0

        k_comb_mean, k_comb_std = combine_estimators(act_col, act_tl)

        # Cumulative running mean & standard error across active cycles
        running_mean = np.zeros(self.n_active, dtype=np.float64)
        running_std = np.zeros(self.n_active, dtype=np.float64)
        act_avg = 0.5 * (act_col + act_tl)
        for j in range(self.n_active):
            sub = act_avg[: j + 1]
            running_mean[j] = float(np.mean(sub))
            running_std[j] = float(np.std(sub, ddof=1) / math.sqrt(j + 1)) if j > 0 else 0.0

        rel_err = k_comb_std / max(k_comb_mean, 1e-12)
        fom = 1.0 / (rel_err * rel_err * elapsed) if rel_err > 0.0 else 0.0

        flux_mesh = (flux_accum / float(self.n_active)).reshape((geom.n_groups,) + geom.mesh_shape)
        fission_mesh = (fission_accum / float(self.n_active)).reshape(geom.mesh_shape)
        leakage_frac = leakage_accum / float(self.n_active)
        ft_ratio = (fast_tl_accum / therm_tl_accum) if therm_tl_accum > 1e-12 else float("inf")

        return CriticalityResult(
            n_particles=self.n_particles,
            n_inactive=self.n_inactive,
            n_active=self.n_active,
            implicit_capture=self.implicit_capture,
            k_col_history=k_col_hist,
            k_tl_history=k_tl_hist,
            k_analog_history=k_ana_hist,
            shannon_entropy=entropy_hist,
            running_k_mean=running_mean,
            running_k_std=running_std,
            k_col_mean=k_col_mean,
            k_col_std=k_col_std,
            k_tl_mean=k_tl_mean,
            k_tl_std=k_tl_std,
            k_analog_mean=k_ana_mean,
            k_analog_std=k_ana_std,
            k_comb_mean=k_comb_mean,
            k_comb_std=k_comb_std,
            leakage_fraction=leakage_frac,
            fast_to_thermal_ratio=ft_ratio,
            flux_mesh=flux_mesh,
            fission_mesh=fission_mesh,
            elapsed_seconds=elapsed,
            figure_of_merit=fom,
            tracks=recorded_tracks,
        )
