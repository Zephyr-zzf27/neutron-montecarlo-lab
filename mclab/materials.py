"""Nuclear cross-section library for 1-group and 2-group Monte Carlo transport.

Provides physically grounded macroscopic cross-section data (cm^-1) for
Light-Water Reactor (PWR) materials:
  - Enriched UO2 fuel (2.0% - 5.0% U-235)
  - Light-water moderator (H2O, density-parameterized)
  - B4C control rod neutron absorber
  - Zircaloy-4 fuel cladding
  - Stainless steel 304 baffle / reflector
  - Analytical 1-group benchmark materials

References:
  - Duderstadt & Hamilton, Nuclear Reactor Analysis (Wiley, 1976)
  - Lewis & Miller, Computational Methods of Neutron Transport (ANS, 1993)
  - Lux & Koblinger, Monte Carlo Particle Transport Methods (CRC, 1991)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Tuple
import numpy as np


@dataclass(frozen=True)
class Material:
    """Multigroup macroscopic nuclear material definition.

    All macroscopic cross sections are in units of cm^-1.
    Group index 0 is Fast (or the sole group in 1-group mode);
    Group index 1 is Thermal in 2-group mode.
    """

    name: str
    code: str
    n_groups: int
    sigma_t: np.ndarray        # shape (G,) total macroscopic cross section
    sigma_a: np.ndarray        # shape (G,) absorption macroscopic cross section
    sigma_f: np.ndarray        # shape (G,) fission macroscopic cross section
    sigma_s_matrix: np.ndarray # shape (G, G) scattering matrix [g_from, g_to]
    nu: np.ndarray             # shape (G,) mean neutrons emitted per fission
    chi: np.ndarray            # shape (G,) fission emission spectrum (sums to 1)
    mass_number: float = 18.0  # effective scattering nuclide mass A (for mu_bar = 2/(3A))
    color_hex: str = "#38BDF8"

    def __post_init__(self) -> None:
        st = np.asarray(self.sigma_t, dtype=np.float64)
        sa = np.asarray(self.sigma_a, dtype=np.float64)
        sf = np.asarray(self.sigma_f, dtype=np.float64)
        ss = np.asarray(self.sigma_s_matrix, dtype=np.float64)
        nu = np.asarray(self.nu, dtype=np.float64)
        chi = np.asarray(self.chi, dtype=np.float64)

        if st.shape != (self.n_groups,):
            raise ValueError(f"sigma_t shape {st.shape} does not match n_groups={self.n_groups}")
        if ss.shape != (self.n_groups, self.n_groups):
            raise ValueError(f"sigma_s_matrix shape {ss.shape} must be ({self.n_groups}, {self.n_groups})")
        if np.any(st <= 0.0):
            raise ValueError("Total macroscopic cross section sigma_t must be strictly positive.")
        if np.any(sa < 0.0) or np.any(sf < 0.0) or np.any(ss < 0.0):
            raise ValueError("Macroscopic cross sections must be non-negative.")
        if np.any(sf > sa + 1e-12):
            raise ValueError("Fission cross section sigma_f cannot exceed absorption sigma_a.")

        sigma_s_total = ss.sum(axis=1)
        if not np.allclose(st, sa + sigma_s_total, rtol=1e-6, atol=1e-10):
            raise ValueError(
                f"Cross section consistency violated for {self.name}: "
                f"sigma_t={st} != sigma_a + sum(sigma_s)={sa + sigma_s_total}"
            )
        if np.any(sf > 0.0) and not np.isclose(chi.sum(), 1.0, atol=1e-9):
            raise ValueError(f"Fission spectrum chi must sum to 1.0, got {chi.sum()}")

        object.__setattr__(self, "sigma_t", st)
        object.__setattr__(self, "sigma_a", sa)
        object.__setattr__(self, "sigma_f", sf)
        object.__setattr__(self, "sigma_s_matrix", ss)
        object.__setattr__(self, "nu", nu)
        object.__setattr__(self, "chi", chi)

    @property
    def sigma_s(self) -> np.ndarray:
        """Total out-of-group + in-group scattering cross section per group."""
        return self.sigma_s_matrix.sum(axis=1)

    @property
    def nu_sigma_f(self) -> np.ndarray:
        """Fission neutron production cross section nu * Sigma_f."""
        return self.nu * self.sigma_f

    @property
    def is_fissile(self) -> bool:
        """True if this material has non-zero fission cross section in any group."""
        return bool(np.any(self.sigma_f > 0.0))

    @property
    def mean_scattering_cosine(self) -> float:
        """Average laboratory scattering cosine mu_bar_0 = 2 / (3 * A)."""
        return 2.0 / (3.0 * max(self.mass_number, 1.0))

    def k_infinity(self) -> float:
        """Exact analytical infinite-medium multiplication factor k_inf.

        For 1-group: k_inf = (nu * Sigma_f) / Sigma_a.
        For 2-group (no upscattering, Sigma_{2->1} = 0):
            phi_1 = chi_1 / (Sigma_{a,1} + Sigma_{1->2})
            phi_2 = (chi_2 + Sigma_{1->2} * phi_1) / Sigma_{a,2}
            k_inf = nu_1*Sigma_{f,1}*phi_1 + nu_2*Sigma_{f,2}*phi_2
        For general G-group: solves (diag(Sigma_a + sum_{g'!=g} Sigma_{g->g'}) - Sigma_s_offdiag^T) phi = chi.
        """
        if not self.is_fissile:
            return 0.0
        if self.n_groups == 1:
            return float((self.nu[0] * self.sigma_f[0]) / self.sigma_a[0])

        removal = np.diag(self.sigma_a + self.sigma_s) - self.sigma_s_matrix.T
        phi = np.linalg.solve(removal, self.chi)
        return float(np.dot(self.nu_sigma_f, phi))

    def sample_scatter_group(self, group: int, rng: np.random.Generator) -> int:
        """Sample outgoing energy group conditional on a scattering event."""
        if self.n_groups == 1:
            return 0
        row = self.sigma_s_matrix[group]
        total_s = row.sum()
        if total_s <= 0.0:
            return group
        probs = row / total_s
        u = rng.random()
        cdf = 0.0
        for g_out in range(self.n_groups):
            cdf += probs[g_out]
            if u <= cdf:
                return g_out
        return self.n_groups - 1

    def sample_fission_group(self, rng: np.random.Generator) -> int:
        """Sample newborn fission neutron energy group from spectrum chi."""
        if self.n_groups == 1:
            return 0
        u = rng.random()
        cdf = 0.0
        for g in range(self.n_groups):
            cdf += self.chi[g]
            if u <= cdf:
                return g
        return 0


class MaterialLibrary:
    """Factory for physically realistic PWR 2-group and analytical 1-group materials."""

    @staticmethod
    def one_group(
        name: str,
        sigma_s: float,
        sigma_a: float,
        sigma_f: float = 0.0,
        nu: float = 2.43,
        mass_number: float = 238.0,
        code: str = "M1G",
        color_hex: str = "#38BDF8",
    ) -> Material:
        """Create a 1-group nuclear material for analytical transport benchmarks."""
        sigma_t = sigma_s + sigma_a
        return Material(
            name=name,
            code=code,
            n_groups=1,
            sigma_t=np.array([sigma_t], dtype=np.float64),
            sigma_a=np.array([sigma_a], dtype=np.float64),
            sigma_f=np.array([sigma_f], dtype=np.float64),
            sigma_s_matrix=np.array([[sigma_s]], dtype=np.float64),
            nu=np.array([nu], dtype=np.float64),
            chi=np.array([1.0], dtype=np.float64),
            mass_number=mass_number,
            color_hex=color_hex,
        )

    @staticmethod
    def uo2_fuel(enrichment_pct: float = 3.5) -> Material:
        """2-group enriched UO2 PWR fuel pellet (rho = 10.3 g/cm^3, T_f = 900 K).

        Parameterizes U-235 enrichment continuously over [2.0%, 5.0%] wt%.
        At 3.5% enrichment:
          - Thermal eta = nu_2 * Sigma_f2 / Sigma_a2 ~ 1.87
          - Pin-cell k_inf (with operating H2O) ~ 1.32 - 1.36
        """
        e = float(np.clip(enrichment_pct, 0.711, 20.0))
        # Group 1 (Fast, E > 0.625 eV): U-238 resonance absorption + fast fission
        s11 = 0.3400
        s12 = 0.0020
        sa1 = 0.0255 + 0.0020 * e
        sf1 = 0.0052 + 0.00085 * e

        # Group 2 (Thermal, E <= 0.625 eV): U-235 fission/capture + U-238 capture
        s22 = 0.3800
        sf2 = 0.1075 * e
        sa2 = 0.1257 * e + 0.0496 * (1.0 - e / 100.0)

        ss = np.array([[s11, s12], [0.0, s22]], dtype=np.float64)
        sa = np.array([sa1, sa2], dtype=np.float64)
        sf = np.array([sf1, sf2], dtype=np.float64)
        st = sa + ss.sum(axis=1)
        return Material(
            name=f"UO2 Fuel ({e:.2f}% U-235)",
            code=f"UO2_{e:.1f}",
            n_groups=2,
            sigma_t=st,
            sigma_a=sa,
            sigma_f=sf,
            sigma_s_matrix=ss,
            nu=np.array([2.55, 2.43], dtype=np.float64),
            chi=np.array([1.0, 0.0], dtype=np.float64),
            mass_number=238.0,
            color_hex="#F59E0B",
        )

    @staticmethod
    def light_water(density_g_cm3: float = 0.72, boron_ppm: float = 0.0) -> Material:
        """2-group light-water (H2O) moderator at PWR operating conditions.

        Reference density 0.72 g/cm^3 corresponds to ~300 C, 15.5 MPa.
        Optional dissolved boric acid (ppm natural boron) adds thermal capture.
        """
        scale = max(float(density_g_cm3), 0.05) / 0.72
        # Strong slowing-down down-scattering Sigma_{1->2} from hydrogen collisions
        s11 = 0.2400 * scale
        s12 = 0.0480 * scale
        sa1 = (0.0005 + 1.2e-6 * boron_ppm) * scale

        s22 = 1.4800 * scale
        sa2 = (0.0155 + 2.6e-5 * boron_ppm) * scale

        ss = np.array([[s11, s12], [0.0, s22]], dtype=np.float64)
        sa = np.array([sa1, sa2], dtype=np.float64)
        sf = np.array([0.0, 0.0], dtype=np.float64)
        st = sa + ss.sum(axis=1)
        return Material(
            name=f"H2O Moderator ({density_g_cm3:.2f} g/cm3)",
            code="H2O",
            n_groups=2,
            sigma_t=st,
            sigma_a=sa,
            sigma_f=sf,
            sigma_s_matrix=ss,
            nu=np.array([0.0, 0.0], dtype=np.float64),
            chi=np.array([1.0, 0.0], dtype=np.float64),
            mass_number=1.8,  # forward-peaked hydrogen scattering (mu_bar_0 ~ 0.37)
            color_hex="#0EA5E9",
        )

    @staticmethod
    def b4c_absorber(insertion_fraction: float = 1.0) -> Material:
        """2-group Boron Carbide (B4C) control rod absorber.

        insertion_fraction in [0, 1] optionally homogenizes axial insertion
        (1.0 = fully inserted pure B4C; 0.0 = fully withdrawn water-filled guide tube).
        """
        frac = float(np.clip(insertion_fraction, 0.0, 1.0))
        if frac <= 1e-9:
            return MaterialLibrary.light_water()

        h2o = MaterialLibrary.light_water()
        s11 = (1.0 - frac) * h2o.sigma_s_matrix[0, 0] + frac * 0.2800
        s12 = (1.0 - frac) * h2o.sigma_s_matrix[0, 1] + frac * 0.0180
        sa1 = (1.0 - frac) * h2o.sigma_a[0] + frac * 0.2200

        s22 = (1.0 - frac) * h2o.sigma_s_matrix[1, 1] + frac * 0.2000
        sa2 = (1.0 - frac) * h2o.sigma_a[1] + frac * 11.5000

        ss = np.array([[s11, s12], [0.0, s22]], dtype=np.float64)
        sa = np.array([sa1, sa2], dtype=np.float64)
        sf = np.array([0.0, 0.0], dtype=np.float64)
        st = sa + ss.sum(axis=1)
        return Material(
            name=f"B4C Control Rod ({int(round(frac * 100))}%)",
            code="B4C",
            n_groups=2,
            sigma_t=st,
            sigma_a=sa,
            sigma_f=sf,
            sigma_s_matrix=ss,
            nu=np.array([0.0, 0.0], dtype=np.float64),
            chi=np.array([1.0, 0.0], dtype=np.float64),
            mass_number=11.0,
            color_hex="#EF4444",
        )

    @staticmethod
    def zircaloy4() -> Material:
        """2-group Zircaloy-4 fuel cladding (low thermal neutron capture)."""
        ss = np.array([[0.2700, 0.0010], [0.0, 0.2800]], dtype=np.float64)
        sa = np.array([0.0020, 0.0075], dtype=np.float64)
        sf = np.array([0.0, 0.0], dtype=np.float64)
        st = sa + ss.sum(axis=1)
        return Material(
            name="Zircaloy-4 Cladding",
            code="ZR4",
            n_groups=2,
            sigma_t=st,
            sigma_a=sa,
            sigma_f=sf,
            sigma_s_matrix=ss,
            nu=np.array([0.0, 0.0], dtype=np.float64),
            chi=np.array([1.0, 0.0], dtype=np.float64),
            mass_number=91.2,
            color_hex="#94A3B8",
        )

    @staticmethod
    def steel_reflector() -> Material:
        """2-group Stainless Steel 304 core baffle / reflector."""
        ss = np.array([[0.3500, 0.0050], [0.0, 0.8500]], dtype=np.float64)
        sa = np.array([0.0080, 0.2100], dtype=np.float64)
        sf = np.array([0.0, 0.0], dtype=np.float64)
        st = sa + ss.sum(axis=1)
        return Material(
            name="SS-304 Reflector",
            code="SS304",
            n_groups=2,
            sigma_t=st,
            sigma_a=sa,
            sigma_f=sf,
            sigma_s_matrix=ss,
            nu=np.array([0.0, 0.0], dtype=np.float64),
            chi=np.array([1.0, 0.0], dtype=np.float64),
            mass_number=55.8,
            color_hex="#64748B",
        )

    @staticmethod
    def pwr_homogenized_2g(enrichment_pct: float = 3.5) -> Tuple[Material, Material, Material]:
        """Convenience tuple returning (fuel, moderator, cladding) 2-group materials."""
        return (
            MaterialLibrary.uo2_fuel(enrichment_pct),
            MaterialLibrary.light_water(),
            MaterialLibrary.zircaloy4(),
        )
