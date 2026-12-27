"""Analytical and exact integral-transport reference benchmarks for verification.

Provides high-precision analytical and Peierls integral-transport reference
solutions against which Monte Carlo transport & criticality results are validated:
  1. Infinite Homogeneous Medium k_inf (1-group & 2-group)
  2. Exact 1-Group Bare Slab Criticality via Peierls Integral Equation (CPM)
     and Classical Diffusion Theory (with Milne extrapolation 0.710446 / Sigma_t)
  3. Exact 1-Group Bare Sphere Criticality via Odd-Mode Peierls Integral Equation
  4. Pure-Absorber Slab Transmission (beer-lambert exp(-tau/mu), E_2(tau), 2*E_3(tau))
     and Uniform-Source First-Flight Escape Probability P_e = (1 - 2 E_3(tau)) / (2 tau)

References:
  - Case, de Hoffmann & Placzek, Introduction to the Theory of Neutron Diffusion (1953)
  - Sood, Forster & Parsons, Analytical Benchmark Test Set for Criticality Code
    Verification, LA-13511 (Los Alamos National Laboratory, 2003)
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
from scipy.optimize import brentq
from scipy.special import expn

from .materials import Material, MaterialLibrary


def peierls_slab_keff(material: Material, thickness: float, n_cells: int = 160) -> float:
    """Exact 1-group isotropic-scattering bare slab k_eff via Peierls integral equation.

    Solves phi(x) = (c * Sigma_t / 2) * int_0^L E_1(Sigma_t |x - x'|) phi(x') dx'
    using exact analytical cell-integrated E_2 kernel matrix K (singularity-free).
    """
    if material.n_groups != 1:
        raise ValueError("peierls_slab_keff requires a 1-group material.")
    st = float(material.sigma_t[0])
    ss = float(material.sigma_s[0])
    nu_sf = float(material.nu_sigma_f[0])
    if nu_sf <= 0.0:
        return 0.0

    tau_total = st * float(thickness)
    h = tau_total / n_cells
    # Cell center optical coordinates
    idx = np.arange(n_cells, dtype=np.float64)
    diff = np.abs(idx[:, None] - idx[None, :]) * h

    # Exact cell-averaged Peierls kernel K_ij
    u_lo = np.maximum(diff - 0.5 * h, 0.0)
    u_hi = diff + 0.5 * h
    K = 0.5 * (expn(2, u_lo) - expn(2, u_hi))
    # Exact diagonal: 1 - E_2(h / 2)
    diag_val = 1.0 - float(expn(2, 0.5 * h))
    np.fill_diagonal(K, diag_val)

    eigvals = np.linalg.eigvalsh(K)
    lam_max = float(eigvals[-1])
    denom = st - ss * lam_max
    if denom <= 0.0:
        return float("inf")
    return float((nu_sf * lam_max) / denom)


def peierls_slab_critical_thickness(material: Material, n_cells: int = 160) -> float:
    """Compute exact 1-group isotropic bare slab critical thickness L_c (k_eff = 1)."""
    if material.k_infinity() <= 1.0:
        raise ValueError("Material has k_inf <= 1.0; no finite critical thickness exists.")

    def residual(L: float) -> float:
        return peierls_slab_keff(material, L, n_cells=n_cells) - 1.0

    # Bracket root dynamically
    lo = 1e-4 / float(material.sigma_t[0])
    hi = 1.0 / float(material.sigma_t[0])
    while residual(hi) < 0.0:
        hi *= 2.0
        if hi > 1e5:
            raise RuntimeError("Failed to bracket critical slab thickness.")
    return float(brentq(residual, lo, hi, xtol=1e-7))


def diffusion_slab_keff(material: Material, thickness: float) -> float:
    """Classical 1-group diffusion theory k_eff for a bare slab with Milne extrapolation.

    B^2 = (pi / (L + 2 * d))^2,  D = 1 / (3 * Sigma_t),  d = 0.710446 / Sigma_t.
    """
    if material.n_groups != 1:
        raise ValueError("diffusion_slab_keff requires a 1-group material.")
    st = float(material.sigma_t[0])
    sa = float(material.sigma_a[0])
    nu_sf = float(material.nu_sigma_f[0])
    D = 1.0 / (3.0 * st)
    d_ext = 0.710446 / st
    B = math.pi / (float(thickness) + 2.0 * d_ext)
    return float(nu_sf / (sa + D * B * B))


def peierls_sphere_keff(material: Material, radius: float, n_cells: int = 140) -> float:
    """Exact 1-group isotropic bare sphere k_eff via odd-mode Peierls integral equation.

    For psi(r) = r * phi(r) on r in [0, R]:
        psi(r) = (c * Sigma_t / 2) * int_0^R [E_1(Sigma_t |r-r'|) - E_1(Sigma_t (r+r'))] psi(r') dr'
    """
    if material.n_groups != 1:
        raise ValueError("peierls_sphere_keff requires a 1-group material.")
    st = float(material.sigma_t[0])
    ss = float(material.sigma_s[0])
    nu_sf = float(material.nu_sigma_f[0])
    if nu_sf <= 0.0:
        return 0.0

    tau_R = st * float(radius)
    h = tau_R / n_cells
    r = (np.arange(n_cells, dtype=np.float64) + 0.5) * h

    diff = np.abs(r[:, None] - r[None, :])
    summ = r[:, None] + r[None, :]

    k_direct = 0.5 * (expn(2, np.maximum(diff - 0.5 * h, 0.0)) - expn(2, diff + 0.5 * h))
    np.fill_diagonal(k_direct, 1.0 - float(expn(2, 0.5 * h)))

    k_image = 0.5 * (expn(2, np.maximum(summ - 0.5 * h, 0.0)) - expn(2, summ + 0.5 * h))
    K = k_direct - k_image

    eigvals = np.linalg.eigvalsh(K)
    lam_max = float(eigvals[-1])
    denom = st - ss * lam_max
    if denom <= 0.0:
        return float("inf")
    return float((nu_sf * lam_max) / denom)


def peierls_sphere_critical_radius(material: Material, n_cells: int = 140) -> float:
    """Compute exact 1-group isotropic bare sphere critical radius R_c (k_eff = 1)."""
    if material.k_infinity() <= 1.0:
        raise ValueError("Material has k_inf <= 1.0; no finite critical radius exists.")

    def residual(R: float) -> float:
        return peierls_sphere_keff(material, R, n_cells=n_cells) - 1.0

    lo = 1e-4 / float(material.sigma_t[0])
    hi = 1.0 / float(material.sigma_t[0])
    while residual(hi) < 0.0:
        hi *= 2.0
        if hi > 1e5:
            raise RuntimeError("Failed to bracket critical sphere radius.")
    return float(brentq(residual, lo, hi, xtol=1e-7))


def pure_absorber_beam_transmission(sigma_a: float, thickness: float, mu0: float = 1.0) -> float:
    """Exact Beer-Lambert transmission probability exp(-Sigma_a * L / mu0)."""
    if mu0 <= 0.0:
        return 0.0
    return float(math.exp(-float(sigma_a) * float(thickness) / float(mu0)))


def pure_absorber_cosine_current_transmission(sigma_a: float, thickness: float) -> float:
    """Exact transmission for cosine-weighted isotropic surface current: T = 2 * E_3(tau)."""
    tau = float(sigma_a) * float(thickness)
    return float(2.0 * expn(3, tau))


def pure_absorber_slab_escape_probability(sigma_a: float, thickness: float) -> float:
    """Exact first-flight escape probability for uniform isotropic source in pure absorber slab.

    P_e(tau) = (1 - 2 * E_3(tau)) / (2 * tau),  tau = Sigma_a * L.
    """
    tau = float(sigma_a) * float(thickness)
    if tau <= 1e-12:
        return 1.0
    return float((1.0 - 2.0 * expn(3, tau)) / (2.0 * tau))


@dataclass(frozen=True)
class BenchmarkCase:
    """Reference benchmark specification with exact analytical k_eff."""

    name: str
    description: str
    material: Material
    dimension: float
    exact_keff: float
    diffusion_keff: float


class BenchmarkSuite:
    """Standard nuclear criticality verification problems."""

    @staticmethod
    def critical_bare_slab_1g(c_secondary: float = 1.40) -> BenchmarkCase:
        """1-group critical bare slab (isotropic scattering, Sigma_t = 1.0 cm^-1).

        Sets Sigma_s = 0.70, Sigma_a = 0.30, nu*Sigma_f = c_secondary - Sigma_s
        so c = (Sigma_s + nu*Sigma_f) / Sigma_t = c_secondary, and computes exact
        critical thickness L_c via the Peierls integral equation.
        """
        sigma_s = 0.70
        sigma_a = 0.30
        nu = 2.43
        nu_sf = c_secondary - sigma_s
        sigma_f = nu_sf / nu
        mat = MaterialLibrary.one_group(
            name=f"Benchmark 1G Slab (c={c_secondary:.2f})",
            sigma_s=sigma_s,
            sigma_a=sigma_a,
            sigma_f=sigma_f,
            nu=nu,
            code="BM_SLAB_1G",
        )
        L_crit = peierls_slab_critical_thickness(mat)
        k_diff = diffusion_slab_keff(mat, L_crit)
        return BenchmarkCase(
            name="1-Group Critical Bare Slab",
            description=f"Isotropic slab with c={c_secondary:.2f}, Sigma_t=1.0 cm^-1, L_c={L_crit:.5f} cm",
            material=mat,
            dimension=L_crit,
            exact_keff=1.0,
            diffusion_keff=k_diff,
        )

    @staticmethod
    def critical_bare_sphere_1g(c_secondary: float = 1.40) -> BenchmarkCase:
        """1-group critical bare sphere (isotropic scattering, Sigma_t = 1.0 cm^-1)."""
        sigma_s = 0.70
        sigma_a = 0.30
        nu = 2.43
        nu_sf = c_secondary - sigma_s
        sigma_f = nu_sf / nu
        mat = MaterialLibrary.one_group(
            name=f"Benchmark 1G Sphere (c={c_secondary:.2f})",
            sigma_s=sigma_s,
            sigma_a=sigma_a,
            sigma_f=sigma_f,
            nu=nu,
            code="BM_SPHERE_1G",
        )
        R_crit = peierls_sphere_critical_radius(mat)
        return BenchmarkCase(
            name="1-Group Critical Bare Sphere",
            description=f"Isotropic sphere with c={c_secondary:.2f}, Sigma_t=1.0 cm^-1, R_c={R_crit:.5f} cm",
            material=mat,
            dimension=R_crit,
            exact_keff=1.0,
            diffusion_keff=float("nan"),
        )
