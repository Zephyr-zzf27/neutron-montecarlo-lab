# 04 · Shannon Entropy & Fission Source Convergence Diagnostics

> *"A converged $k_{\text{eff}}$ can still hide a completely unconverged fission source distribution—Shannon Entropy catches what $k_{\text{eff}}$ alone cannot see."*

## 1. The False-Convergence Trap in Criticality Safety

In large or loosely coupled nuclear systems (e.g., spent fuel storage pools, long PWR fuel rods, or assemblies with strong $\text{B}_4\text{C}$ control rods), $k_{\text{eff}}$ is an integral variational functional (Rayleigh quotient) of the flux:

$$k_{\text{eff}}[\psi] = \frac{\langle \psi^\dagger, \mathcal{F}\psi \rangle}{\langle \psi^\dagger, \mathcal{L}\psi \rangle}$$

Because $k_{\text{eff}}$ is **stationary to first order** in spatial flux errors ($\delta k \sim O(\|\delta\psi\|^2)$), the cycle-by-cycle $k_{\text{eff}}$ trace often plateaus within 5–10 generations while the spatial fission source $S^{(m)}(\mathbf{r})$ is still slowly drifting across the reactor core! Starting active tallies during this spatial transient produces severely biased local pin-power peaking factors $F_Q$.

---

## 2. Information-Theoretic Shannon Entropy $H_{\text{src}}$

Introduced to nuclear criticality analysis by **Ueki & Brown (2003–2006)** and adopted as a core diagnostic in **OpenMC** and **MCNP**, the **Shannon Entropy** of the fission source superimposes a coarse spatial mesh of $M$ cells over all fissile regions. At cycle $m$, let $S_j^{(m)}$ be the number (or weight) of fission source sites located in mesh cell $j \in \{1, \dots, M\}$, and define the discrete empirical probability distribution:

$$p_j^{(m)} = \frac{S_j^{(m)}}{\sum_{i=1}^M S_i^{(m)}}, \qquad \sum_{j=1}^M p_j^{(m)} = 1$$

The Shannon Entropy (measured in **bits**) is:

$$H_{\text{src}}^{(m)} = -\sum_{\substack{j=1 \\ p_j^{(m)} > 0}}^{M} p_j^{(m)} \log_2 p_j^{(m)}$$

### Key Mathematical Properties

1. **Lower Bound (Point-Source Collapse)**: If all $N$ neutrons begin concentrated in a single fuel pin ($p_1 = 1$, $p_{j>1} = 0$), then
   $$H_{\text{src}} = -1 \cdot \log_2(1) = 0\,\text{bits}$$
2. **Upper Bound (Maximum Uniformity)**: Across $M_{\text{fiss}}$ fissile mesh bins, Jensen's inequality guarantees:
   $$0 \le H_{\text{src}}^{(m)} \le \log_2(M_{\text{fiss}})$$
   For our $7\times 7$ PWR assembly with $5$ inserted $\text{B}_4\text{C}$ control rods ($M_{\text{fiss}} = 49 - 5 = 44$ fuel pins), the theoretical ceiling is $\log_2(44) = 5.459\,\text{bits}$.
3. **Physical Asymptote**: Because $\text{B}_4\text{C}$ control rods depress local thermal flux in neighboring pins (and vacuum boundaries bow the flux into a cosine/Bessel shape), the true fundamental eigenmode $S_0(\mathbf{r})$ is non-uniform, so the stationary plateau satisfies $H_{\text{stat}} < \log_2(M_{\text{fiss}})$.

![Shannon Entropy H_src convergence from a single-pin point source vs uniform start](../assets/figures/02-shannon-entropy.svg)

---

## 3. Practical Convergence Criterion

Following **Brown (PHYSOR 2006)**, source stationarity is declared at cycle $m^*$ once $H_{\text{src}}^{(m)}$ enters and remains inside the $\pm 1\sigma$ statistical fluctuation band of the converged active cycles:

$$\left|H_{\text{src}}^{(m)} - \bar{H}_{\text{active}}\right| \le \sigma_{H,\text{active}}$$

### Mesh Granularity Guidelines

Choosing the entropy mesh size $M$ involves a classic bias–variance tradeoff:
- **Too coarse ($M \ll 10$)**: Masks fine-scale radial tilts or control-rod flux depressions.
- **Too fine ($M \gtrsim N / 20$)**: Sparse bins suffer finite-sample negative entropy bias (Miller–Madow correction: $\mathbb{E}[\hat{H}] \approx H - \frac{M - 1}{2N\ln 2}$).
- **Optimal rule of thumb**: Ensure an average of $\ge 15\text{--}25$ source neutrons per fissile entropy bin ($M_{\text{fiss}} \le N / 20$).

---

## 4. Point-Source Cold-Start Stress Test in `mclab`

In `mclab/criticality.py` (`compute_shannon_entropy`) and in the interactive Web Simulator's **"Single-Pin Point Source Entropy Test"** preset, all $N$ neutrons are intentionally spawned inside a single corner $\text{UO}_2$ fuel pin at $m = 0$ ($H_0 = 0.00\,\text{bits}$). Watching the chain reaction diffuse radially across the $7\times 7$ pin lattice while $H_{\text{src}}$ climbs logarithmically toward the stationary plateau makes fission-matrix eigenmode convergence immediately tangible!
