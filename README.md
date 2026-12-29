# `neutron-montecarlo-lab`

**Pure-Python / NumPy Monte Carlo Neutron Transport & $k$-Eigenvalue Criticality Laboratory**

[![Tests](https://img.shields.io/badge/tests-19%20passed-1F6E5C?style=flat-square)](tests/test_mclab.py)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-123B5D?style=flat-square)](mclab/)
[![Interactive Lab](https://img.shields.io/badge/web%20lab-GitHub%20Pages-123B5D?style=flat-square)](https://zephyr-zzf27.github.io/neutron-montecarlo-lab/)
[![License: MIT](https://img.shields.io/badge/license-MIT-4B5563?style=flat-square)](LICENSE)

[Interactive 2D Lattice Lab](https://zephyr-zzf27.github.io/neutron-montecarlo-lab/?lang=en) · [中文说明 (README.zh-CN.md)](README.zh-CN.md) · [English Monographs (`notes/`)](notes/) · [中文专论 (`notes-zh/`)](notes-zh/) · [Portfolio](https://zephyr-zzf27.github.io/)

---

## Scope & Academic Grounding

`neutron-montecarlo-lab` (`mclab`) is a first-principles Monte Carlo neutron transport and $k$-eigenvalue criticality solver accompanied by an interactive 2D heterogeneous PWR pin-lattice web laboratory and eight mathematical monographs. Every stochastic estimator, geometric ray-intersection routine, variance-reduction kernel, and analytical benchmark is implemented explicitly in NumPy and SciPy without opaque solver wrappers.

The formulation follows four canonical nuclear transport references:

- **E. E. Lewis & W. F. Miller, Jr.** (*Computational Methods of Neutron Transport*, 1984) — integral and integro-differential Boltzmann transport, collision probability kernels, and criticality eigenvalue formulations.
- **I. Lux & L. Koblinger** (*Monte Carlo Particle Transport Methods*, 1991) — exponential free-flight sampling, collision and track-length estimators, survival biasing (implicit capture), Russian roulette, and Figure of Merit analysis.
- **A. Sood, R. A. Forster & D. K. Parsons** (*Analytical Benchmark Test Set for Criticality Code Verification*, Los Alamos Report LA-13511, 2003) — exact 1-group bare slab and bare sphere transport verification benchmarks.
- **P. K. Romano et al.** (*OpenMC: A State-of-the-Art Monte Carlo Code for Research and Development*, *Ann. Nucl. Energy* 82, 2015) — CSG lattice ray tracking, power-iteration criticality cycles, Shannon entropy source stationarity diagnostics, and spatial mesh tallies.

Authored by **Zefeng Zhang (张泽峰 · `Zephyr-zzf27`)**, B.Eng. candidate in **Nuclear Engineering and Nuclear Technology (2025 cohort)**, College of Nuclear Science and Technology, **Harbin Engineering University (哈尔滨工程大学)**.

---

## Curriculum Architecture (7-Repository Closed Loop)

`neutron-montecarlo-lab` is module **04** in a seven-repository nuclear engineering computational sequence spanning mathematical physics, evaluated nuclear data, deterministic neutronics, stochastic transport, thermal-hydraulics, radiation shielding, and multiphysics core control:

```text
01 mathematical-physics-map ──▶ 02 nuclear-physics-data ──▶ 03 reactor-physics-atlas
                                                                      │
                                                                      ▼
07 reactor-multiphysics-control ◀── 06 radiation-shielding-kit ◀── 05 pwr-thermohydraulics-sim ◀── 04 neutron-montecarlo-lab
```

| # | Repository | Role in Closed Loop |
| :---: | :--- | :--- |
| `01` | [`mathematical-physics-map`](https://github.com/Zephyr-zzf27/mathematical-physics-map) | Complex analysis, integral transforms, and mathematical physics PDEs supporting Monte Carlo quadrature and transport operators. |
| `02` | [`nuclear-physics-data`](https://github.com/Zephyr-zzf27/nuclear-physics-data) | AME2020 binding energies, Doppler-broadened cross-section resonances, and fission spectra feeding macroscopic cross-section libraries. |
| `03` | [`reactor-physics-atlas`](https://github.com/Zephyr-zzf27/reactor-physics-atlas) | Deterministic multi-group neutron diffusion, slowing-down theory, and criticality benchmarks generalized here to exact Boltzmann transport without Fick's law. |
| **`04`** | **`neutron-montecarlo-lab`** *(this repository)* | Exact CSG ray-traced Monte Carlo transport, LA-13511 criticality verification, implicit capture variance reduction, Shannon entropy diagnostics, and 2D pin-lattice power tallies. |
| `05` | [`pwr-thermohydraulics-sim`](https://github.com/Zephyr-zzf27/pwr-thermohydraulics-sim) | Downstream subchannel thermal-hydraulic solver consuming radial/axial fission power profiles ($F_Q$) to evaluate coolant enthalpy rise, fuel temperatures, and DNBR margins. |
| `06` | [`radiation-shielding-kit`](https://github.com/Zephyr-zzf27/radiation-shielding-kit) | Ex-core gamma/neutron attenuation, point-kernel buildup factors, and multilayer dose-rate shielding analysis extending deep-penetration transport. |
| `07` | [`reactor-multiphysics-control`](https://github.com/Zephyr-zzf27/reactor-multiphysics-control) | Coupled neutronics–thermal-hydraulics feedback, xenon spatial control, and closed-loop core power regulation completing the design cycle. |

---

## Core Architecture

### 1. Python / NumPy Transport Engine (`mclab/`)

- **Multigroup Cross-Section Library (`mclab/materials.py`)**: 1-group analytical and 2-group PWR macroscopic cross sections ($\Sigma_t, \Sigma_s, \Sigma_a, \Sigma_f, \nu, \chi, \Sigma_{1\to 2}$) for enriched $\text{UO}_2$ ($2.0\%\text{–}5.0\%$ $^{235}\text{U}$), density-parameterized $\text{H}_2\text{O}$ moderator, $\text{B}_4\text{C}$ control rods, Zircaloy-4 cladding, and SS-304 steel reflector.
- **Constructive Solid Geometry (`mclab/geometry.py`)**: Exact analytical ray-surface intersection (zero voxel stair-stepping) for 1D multilayer slabs, concentric bare/reflected spheres, and 2D heterogeneous $N\times N$ PWR pin lattices under vacuum or reflective boundary conditions.
- **Stochastic Transport Kernel (`mclab/transport.py`)**: Memoryless exponential free-flight $s = -\ln(\xi)/\Sigma_t$, center-of-mass isotropic elastic scattering kinematics ($\mathbb{E}[\mu_L] = 2/(3A)$), analog absorption vs. implicit capture ($w' = w\,\Sigma_s/\Sigma_t$) with unbiased Russian roulette, and simultaneous analog, collision, and track-length estimators.
- **Criticality & Source Diagnostics (`mclab/criticality.py`)**: Power-iteration $k$-eigenvalue solver separating inactive and active cycles, minimum-variance covariance-combined $k_{\text{comb}}$, Shannon source entropy $H_{\text{src}} = -\sum_j p_j \log_2 p_j$, Figure of Merit $\text{FOM} = 1/(R^2 T)$, and 2D spatial mesh flux/fission tallies.
- **Exact Integral-Transport Benchmarks (`mclab/benchmarks.py`)**: Singularity-free Peierls integral-equation collision-probability (CPM) solvers using SciPy $E_2 / E_3$ exponential integrals, Beer–Lambert beam transmission, and Placzek first-flight escape probability.

### 2. Interactive 2D PWR Lattice Web Laboratory (`docs/`)

- Real-time 3-group Monte Carlo simulation on a **7×7 heterogeneous PWR fuel assembly** ($p = 1.26\,\text{cm}$, $8.82 \times 8.82\,\text{cm}^2$) with direct click-to-toggle $\text{B}_4\text{C}$ control rods, adjustable $^{235}\text{U}$ enrichment, $\text{H}_2\text{O}$ density, implicit capture toggle, and boundary leakage control.
- Archival light-paper schematic canvas rendering fast, epithermal, and thermal neutron trajectories alongside an optional $21\times 21$ fission power density overlay and live $k_{\text{eff}} \pm \sigma$ and Shannon entropy $H_{\text{src}}$ convergence plots.
- Bundled offline **KaTeX + Marked** reader for all eight technical monographs, bilingual EN / 中文 switch, and light/dark archival themes.

---

## Verified LA-13511 & Transport Benchmarks

All five vector SVG figures in `assets/figures/` are generated directly from `mclab` simulation runs via `py -3.10 scripts/generate_figures.py` (no external plotting library):

| Benchmark Case | Reference / Exact Solution | `mclab` Monte Carlo Result | Verification |
| :--- | :--- | :--- | :--- |
| **LA-13511 1G Critical Bare Slab** ($c = 1.40$, $\Sigma_t = 1.0\,\text{cm}^{-1}$) | Exact Peierls $L_c = 1.4732\,\text{cm}$, $k_{\text{exact}} = 1.00000$ (Diffusion $k_{\text{diff}} = 1.0104$) | $k_{\text{comb}} = 1.00160 \pm 0.00221$ ($\text{FOM} = 6.52 \times 10^4\,\text{s}^{-1}$) | Pass ($0.72\sigma$) |
| **LA-13511 1G Critical Bare Sphere** ($c = 1.40$, $\Sigma_t = 1.0\,\text{cm}^{-1}$) | Exact Peierls $R_c = 1.9854\,\text{cm}$, $k_{\text{exact}} = 1.00000$ | Converges to $1.00000$ within $3\sigma$ (`tests/test_mclab.py`) | Pass ($< 3\sigma$) |
| **Implicit Capture + Russian Roulette** ($N = 8{,}000$, $w_{\text{cut}} = 0.20$) | Unbiased $\mathbb{E}[k_{\text{imp}}] = \mathbb{E}[k_{\text{ana}}]$, $\sigma \propto N^{-1/2}$ | **$2.25\times$ variance reduction** ($\text{FOM}: 7.82 \times 10^4 \to 1.04 \times 10^5\,\text{s}^{-1}$) | Pass (unbiased) |
| **Shannon Entropy Source Convergence** (7×7 PWR, corner start) | Theoretical ceiling $H_{\max} = \log_2(44) = 5.459\,\text{bits}$ | Converges from $H_0 = 0.000$ to $H_{\text{stat}} = 5.371 \pm 0.014\,\text{bits}$ | Pass (stationary) |
| **7×7 Heterogeneous PWR Assembly** (5 $\text{B}_4\text{C}$ rods, $21\times 21$ mesh) | Thermal flux depressions at absorber sites + pin peaking | $k_{\text{eff}} = 0.94116 \pm 0.00313$, $F_Q = 1.15$ | Pass |
| **Automated Physics Verification Suite** (`tests/test_mclab.py`) | 19 independent unit & transport tests | **19 / 19 passed** (`OK`) | Pass |

<p align="center">
  <img src="assets/figures/01-keff-convergence.svg" alt="Power-Iteration k_eff Convergence on LA-13511 Critical Bare Slab" width="49%" />
  <img src="assets/figures/02-shannon-entropy.svg" alt="Shannon Entropy Source Convergence on 7x7 PWR Assembly" width="49%" />
</p>
<p align="center">
  <img src="assets/figures/03-variance-reduction-fom.svg" alt="Analog vs Implicit Capture Variance Reduction and Figure of Merit" width="49%" />
  <img src="assets/figures/04-2d-pin-lattice-tracks.svg" alt="2D PWR Pin Lattice Monte Carlo Neutron Tracks" width="49%" />
</p>
<p align="center">
  <img src="assets/figures/05-flux-mesh-heatmap.svg" alt="2D Spatial Mesh Thermal Flux and Fission Power Density Heatmap" width="76%" />
</p>

---

## Quick Start

### 1. Run Verification Tests & Regenerate Figures

```bash
# Requires Python 3.10+ with numpy and scipy
python -m unittest discover -s tests -v
python scripts/generate_figures.py
```

### 2. Run a 2D Heterogeneous PWR Assembly Criticality Calculation

```python
from mclab import CriticalitySolver, MaterialLibrary, PinLatticeGeometry

assembly = PinLatticeGeometry(
    n_pins=7,
    pitch=1.26,
    fuel_radius=0.4096,
    clad_radius=0.4750,
    fuel_material=MaterialLibrary.uo2_fuel(enrichment_pct=3.5),
    moderator_material=MaterialLibrary.light_water(density_g_cm3=0.72),
    control_rod_positions=[(2, 2), (2, 4), (3, 3), (4, 2), (4, 4)],
    boundary_bc="reflective",
    mesh_subdivision=3,
)

result = CriticalitySolver(
    assembly,
    n_particles=1200,
    n_inactive=20,
    n_active=50,
    implicit_capture=True,
    anisotropic=True,
    seed=42,
).run()

print(f"k_eff (combined) = {result.k_comb_mean:.5f} +/- {result.k_comb_std:.5f}")
print(f"Shannon H_src    = {result.shannon_entropy[-1]:.3f} bits")
print(f"Figure of Merit  = {result.figure_of_merit:,.1f} s^-1")
```

### 3. Build the Offline Static Web Application

```bash
node build.mjs
```

---

## Technical Monographs (`notes/`)

| # | Monograph | Governing Equations & Topics |
| :---: | :--- | :--- |
| 01 | [Monte Carlo Foundations & Stochastic Transport](notes/01-monte-carlo-foundations.md) | Boltzmann transport equation, $s = -\ln\xi/\Sigma_t$, CLT, $\text{FOM} = 1/(R^2 T)$ |
| 02 | [Elastic Collision Kinematics & Slowing-Down](notes/02-collision-kinematics.md) | CM vs. Lab scattering, $\alpha = ((A-1)/(A+1))^2$, $\bar{\mu}_0 = 2/(3A)$, lethargy $\xi$ |
| 03 | [Criticality & Power Iteration ($k$-Eigenvalue)](notes/03-criticality-power-iteration.md) | Fission source iteration, inactive vs. active cycles, dominance ratio |
| 04 | [Shannon Entropy & Source Convergence](notes/04-shannon-entropy-diagnostics.md) | $H_{\text{src}} = -\sum_j p_j \log_2 p_j$, false-convergence detection |
| 05 | [Variance Reduction: Implicit Capture & Roulette](notes/05-variance-reduction.md) | Survival biasing $w' = w\Sigma_s/\Sigma_t$, unbiased Russian roulette |
| 06 | [CSG Ray-Tracing & Heterogeneous Pin Lattices](notes/06-ray-tracing-and-lattices.md) | Analytical ray–cylinder and ray–sphere intersections, $O(1)$ lattice marching |
| 07 | [Tallies, Estimators & Combined Statistics](notes/07-tallies-and-estimators.md) | Collision, track-length, minimum-variance combined $k_{\text{eff}}$, $F_Q$ |
| 08 | [Analytical Verification & OpenMC Methodology](notes/08-benchmarks-and-validation.md) | Peierls CPM integral transport benchmarks (LA-13511), transport vs. diffusion bias |

---

## Repository Layout

```text
neutron-montecarlo-lab/
├── mclab/                      # Pure-Python/NumPy Monte Carlo transport package
│   ├── materials.py            # 1G/2G macroscopic cross sections (UO2, H2O, B4C, Zr-4, SS-304)
│   ├── geometry.py             # Analytical CSG ray tracing (Slab, Sphere, 2D PWR Pin Lattice)
│   ├── transport.py            # Analog & Implicit Capture + Russian Roulette kernel
│   ├── criticality.py          # Power-iteration k-eigenvalue solver + Shannon entropy
│   └── benchmarks.py           # Exact Peierls integral-transport & attenuation benchmarks
├── tests/test_mclab.py         # 19 physics & statistical verification tests
├── scripts/generate_figures.py # Reproducible archival white-paper SVG generator
├── assets/figures/             # 5 vector SVG benchmark plots + JSON summary
├── notes/                      # 8 English technical nuclear transport monographs
├── notes-zh/                   # 8 Chinese technical monographs (full bilingual parity)
├── docs/                       # Offline static GitHub Pages interactive web app
└── build.mjs                   # Static bundler (KaTeX, Marked, monographs, figures)
```

---

## References

1. E. E. Lewis and W. F. Miller, Jr., *Computational Methods of Neutron Transport*, John Wiley & Sons, New York, 1984 (reprinted by American Nuclear Society, 1993).
2. I. Lux and L. Koblinger, *Monte Carlo Particle Transport Methods: Neutron and Photon Calculations*, CRC Press, Boca Raton, FL, 1991.
3. A. Sood, R. A. Forster, and D. K. Parsons, "Analytical Benchmark Test Set for Criticality Code Verification," *Progress in Nuclear Energy*, 42(1), 55–106, 2003 (Los Alamos National Laboratory Report LA-13511).
4. P. K. Romano, N. E. Horelik, B. R. Herman, A. G. Nelson, B. Forget, and K. Smith, "OpenMC: A State-of-the-Art Monte Carlo Code for Research and Development," *Annals of Nuclear Energy*, 82, 90–97, 2015.

---

## License & Author

Released under the [MIT License](LICENSE) © 2026 **Zefeng Zhang (张泽峰 · [`Zephyr-zzf27`](https://github.com/Zephyr-zzf27))**, College of Nuclear Science and Technology, Harbin Engineering University.
