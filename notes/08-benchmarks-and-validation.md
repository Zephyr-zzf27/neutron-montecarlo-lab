# 08 · Analytical Verification, Benchmarks & OpenMC Methodology

> *"A transport code without independent analytical verification is just a random number generator."*

## 1. Verification & Validation (V&V) Hierarchy in Nuclear Engineering

Nuclear reactor physics software must satisfy two distinct pillars before informing safety or design decisions:
- **Verification ("Solving the equations right")**: Demonstrating that numerical implementations converge to exact analytical or high-order deterministic transport solutions within expected statistical bounds ($|k_{\text{MC}} - k_{\text{ref}}| < 3\sigma$).
- **Validation ("Solving the right equations")**: Comparing simulated $k_{\text{eff}}$ and reaction rates against physical critical experiments (e.g., ICSBEP Handbook benchmarks such as Godiva, Jezebel, and Babcock & Wilcox LWR critical lattices).

`mclab/benchmarks.py` and `tests/test_mclab.py` implement a complete **automated analytical verification suite** inspired by Los Alamos Report **LA-13511** (*Analytical Benchmark Test Set for Criticality Code Verification*, Sood, Forster & Parsons, 2003).

---

## 2. Exact Integral Transport Reference: The Peierls Equation

For a 1-group, bare, isotropic-scattering homogeneous slab of width $L$ (optical thickness $\tau = \Sigma_t L$) with vacuum boundaries, integrating the angular Boltzmann equation along characteristics eliminates angle $\mu$ identically and yields the **Peierls integral transport equation**:

$$\phi(x) = \frac{\Sigma_s + \nu\Sigma_f / k_{\text{eff}}}{2}\int_0^L E_1\!\left(\Sigma_t |x - x'|\right)\phi(x')\,dx'$$

where $E_n(u) = \int_1^\infty \frac{e^{-u t}}{t^n}\,dt$ is the $n$-th exponential integral.

### Singularity-Free Collision Probability (CPM) Kernel

Although $E_1(u) \sim -\ln u$ has a logarithmic singularity at $u = 0$, integrating $\phi(x')$ over uniform sub-cells of optical width $h = \tau / M$ exploits the exact derivative identity $\frac{d}{du} E_2(u) = -E_1(u)$ ($E_2(0) = 1$):

$$K_{ii} = 1 - E_2\!\left(\frac{h}{2}\right), \qquad K_{ij} = \frac{1}{2}\Big[E_2\!\big(\Sigma_t|x_i - x_j| - \tfrac{h}{2}\big) - E_2\!\big(\Sigma_t|x_i - x_j| + \tfrac{h}{2}\big)\Big] \quad (i \ne j)$$

The largest eigenvalue $\lambda_{\max}(\mathbf{K})$ yields the exact 1-group transport multiplication factor to $10^{-6}$ precision:

$$k_{\text{eff}}^{\text{exact}} = \frac{\nu\Sigma_f\,\lambda_{\max}}{\Sigma_t - \Sigma_s\,\lambda_{\max}}$$

For a **bare sphere** of radius $R$, the transformation $\psi(r) = r\,\phi(r)$ gives the exact odd-mode kernel $E_1(\Sigma_t|r - r'|) - E_1(\Sigma_t(r + r'))$.

### Transport vs. Diffusion Theory Discrepancy

For the canonical Los Alamos $c = (\Sigma_s + \nu\Sigma_f)/\Sigma_t = 1.40$ bare slab ($\Sigma_t = 1.0\,\text{cm}^{-1}$, $\Sigma_s = 0.70\,\text{cm}^{-1}$, $\Sigma_a = 0.30\,\text{cm}^{-1}$, $\nu\Sigma_f = 0.70\,\text{cm}^{-1}$):
- **Exact Peierls Transport Critical Thickness**: $L_c = 1.4732\,\text{cm}$ ($a_c = 0.7366\,\text{mfp}$), $k_{\text{exact}} = 1.00000$.
- **Classical Diffusion Theory** ($B = \pi/(L_c + 2d)$, $D = 1/(3\Sigma_t)$, Milne extrapolation $d = 0.710446/\Sigma_t$): predicts $k_{\text{diff}} = 1.01041$ — a **$+1.04\%$ ($+1{,}041\,\text{pcm}$) systematic bias** because the slab is only $1.47$ mean free paths thick and strongly anisotropic boundary flux violates Fick's law.
- **`mclab` Monte Carlo (`CriticalitySolver`)**: reproduces $k_{\text{exact}} = 1.00000$ within $1\sigma$ ($k_{\text{comb}} = 1.00160 \pm 0.00221$, $0.72\sigma$).

---

## 3. Summary of Verified `mclab` Analytical Benchmarks

| Benchmark Problem | Exact Analytical / Peierls Formula | Verification Tolerance |
| :--- | :--- | :--- |
| Pure Absorber Beam Attenuation | $T(\tau, \mu_0) = e^{-\Sigma_a L / \mu_0}$ | Within $3\sigma$ ($N = 15{,}000$) |
| Placzek First-Flight Escape Prob. | $P_e(\tau) = \dfrac{1 - 2E_3(\tau)}{2\tau}$ | Within $3\sigma$ ($N = 15{,}000$) |
| 1-Group Infinite Medium | $k_\infty = \dfrac{\nu\Sigma_f}{\Sigma_a}$ | Within $3\sigma$ (zero leakage) |
| 2-Group Infinite Medium | $k_\infty = \dfrac{\nu_1\Sigma_{f1}}{\Sigma_{a1}+\Sigma_{1\to 2}} + \dfrac{\Sigma_{1\to 2}}{\Sigma_{a1}+\Sigma_{1\to 2}}\dfrac{\nu_2\Sigma_{f2}}{\Sigma_{a2}}$ | Within $3\sigma$ (zero leakage) |
| 1-Group Critical Bare Slab ($c = 1.40$) | $L_c = 1.4732\,\text{cm} \implies k_{\text{exact}} = 1.0000$ | Within $3\sigma$ ($\sim 150\,\text{pcm}$) |
| 1-Group Critical Bare Sphere ($c = 1.40$) | $R_c = 1.9854\,\text{cm} \implies k_{\text{exact}} = 1.0000$ | Within $3\sigma$ ($\sim 150\,\text{pcm}$) |
| CM-Isotropic Scattering ($^1\text{H}$, $^{12}\text{C}$) | $\mathbb{E}[\mu_L] = \dfrac{2}{3A}$ ($2/3$ and $1/18$) | Within $3.5\sigma$ ($N = 40{,}000$) |
| Implicit Capture vs. Analog | $\mathbb{E}[k_{\text{imp}}] = \mathbb{E}[k_{\text{ana}}]$, $\sigma_{\text{imp}} < \sigma_{\text{ana}}$ | Strict variance reduction verified |
| $\text{B}_4\text{C}$ Control Rod Worth | $\Delta\rho = \dfrac{k_{\text{rod}} - k_{\text{clean}}}{k_{\text{rod}}\,k_{\text{clean}}} < 0$ | $> 8\sigma$ negative reactivity worth |

---

## 4. Bridging to Production OpenMC & Marine/PWR Engineering at HEU

The architecture of **`neutron-montecarlo-lab`** mirrors the exact conceptual workflow of **OpenMC** (`Material` → `Geometry` CSG → `TransportEngine` → `CriticalitySolver` with Shannon Entropy and mesh tallies), stripping away C++/HDF5 black-box complexity so nuclear engineering students at **Harbin Engineering University (哈尔滨工程大学)** and worldwide can inspect every single equation from first principles.

Natural next steps when transitioning from `mclab` to full-scale OpenMC / RMC / MCNP research include:
1. Replacing 2-group cross sections with **continuous-energy ENDF/B-VIII.0 ACE/HDF5 libraries** including unresolved resonance probability tables and thermal $S(\alpha, \beta)$ scattering kernels for bound hydrogen in $\text{H}_2\text{O}$.
2. Coupling Monte Carlo power tallies to **subchannel thermal-hydraulics** (fuel Doppler feedback $T_f$ & moderator density feedback $\rho_{\text{H}_2\text{O}}(z)$) for compact marine PWR / SMR core design.
3. Adding **depletion / burnup solvers** (CRAM matrix exponential solving the Bateman nuclide transmutation equations) to track $^{135}\text{Xe}$ poisoning, $^{149}\text{Sm}$ buildup, and $^{239}\text{Pu}$ breeding over multi-year fuel cycles.
