# 03 · Criticality & Power Iteration ($k$-Eigenvalue Method)

> *"In a self-sustaining chain reaction, the spatial distribution of fission sites is not given a priori—it is the fundamental eigenfunction of the fission operator."*

## 1. The $k$-Eigenvalue Operator Formulation

Writing the streaming-plus-collision-minus-scattering operator as $\mathcal{L}$ and the fission production operator as $\mathcal{F}$, the steady-state transport equation becomes the generalized eigenvalue problem:

$$\mathcal{L}\psi = \frac{1}{k}\mathcal{F}\psi \quad \Longleftrightarrow \quad S(\mathbf{r}) = \frac{1}{k}\int_V H(\mathbf{r} \leftarrow \mathbf{r}')\,S(\mathbf{r}')\,d\mathbf{r}'$$

where $S(\mathbf{r}) = \int_0^\infty \nu\Sigma_f(\mathbf{r}, E)\phi(\mathbf{r}, E)\,dE$ is the fission neutron source density and $H(\mathbf{r} \leftarrow \mathbf{r}')$ is the **fission Green's kernel**—the expected number of next-generation fission neutrons born per unit volume at $\mathbf{r}$ due to one fission neutron emitted at $\mathbf{r}'$.

By the **Krein–Rutman (Perron–Frobenius) theorem** for positive compact operators, there exists a unique largest real positive eigenvalue $k_0 = k_{\text{eff}} > |k_1| \ge |k_2| \ge \dots$ whose corresponding fundamental eigenmode $S_0(\mathbf{r}) \ge 0$ is everywhere non-negative.

---

## 2. Stochastic Power Iteration (Fission Source Iteration)

Monte Carlo codes such as **OpenMC**, **MCNP**, and **`mclab`** solve for $(k_0, S_0)$ using **stochastic power iteration** across discrete generations (cycles) $m = 0, 1, \dots, M_{\text{inact}} + M_{\text{act}} - 1$:

1. **Initialization ($m = 0$)**: Sample $N$ initial fission neutron positions $\{\mathbf{r}_i^{(0)}\}_{i=1}^N$ (uniformly over fuel pins or from a concentrated test source) and set $k^{(0)} = 1.0$.
2. **Transport & Fission Banking**: Track each neutron $i$ from birth to termination (leakage, capture, fission, or Russian roulette). At every collision in a fissile region, bank $n_{\text{bank}}$ daughter fission sites:
   $$n_{\text{bank}} = \left\lfloor \frac{w \cdot \nu_g \Sigma_{f,g} / \Sigma_{t,g}}{k^{(m)}} + \xi \right\rfloor, \qquad \xi \sim \mathcal{U}(0, 1)$$
   Because $\mathbb{E}[\lfloor E + \xi \rfloor] = E$, this stochastic rounding is strictly unbiased while keeping the total fission bank size fluctuating tightly around $N$.
3. **Eigenvalue Update**: Estimate cycle multiplication factor $k^{(m+1)}$ using collision, track-length, and analog estimators (Monograph 07).
4. **Source Resampling**: Resample exactly $N$ sites from the banked daughter fission sites to initialize generation $m + 1$ with constant population size $N$ (preventing exponential population explosion when $k_{\text{eff}} > 1$ or extinction when $k_{\text{eff}} < 1$).

![Power-iteration k_eff convergence on the 1-group critical bare slab benchmark](../assets/figures/01-keff-convergence.svg)

---

## 3. Dominance Ratio & Why Inactive Cycles Are Essential

Expanding an arbitrary initial fission source guess $S^{(0)}(\mathbf{r})$ in eigenmodes of $\mathcal{H}$:

$$S^{(0)}(\mathbf{r}) = c_0 S_0(\mathbf{r}) + c_1 S_1(\mathbf{r}) + c_2 S_2(\mathbf{r}) + \cdots$$

After $m$ exact power iterations, the normalized fission source evolves as:

$$S^{(m)}(\mathbf{r}) \propto S_0(\mathbf{r}) + \frac{c_1}{c_0}\left(\frac{k_1}{k_0}\right)^m S_1(\mathbf{r}) + \frac{c_2}{c_0}\left(\frac{k_2}{k_0}\right)^m S_2(\mathbf{r}) + \cdots$$

The rate of contamination decay is governed entirely by the **Dominance Ratio**:

$$\text{DR} = \frac{|k_1|}{k_0} \in [0, 1)$$

- **Small compact systems** (bare spheres, small assemblies): $\text{DR} \approx 0.3\text{--}0.6$ → higher harmonics decay in $5\text{--}15$ inactive cycles.
- **Large commercial PWR cores** (e.g., $3.66\,\text{m}$ tall, weakly coupled ends): $\text{DR} \approx 0.95\text{--}0.99$ → requires $50\text{--}200+$ inactive cycles before tallies become stationary!

If active tallies begin before $(k_1 / k_0)^m$ vanishes, both $k_{\text{eff}}$ and local pin power peaking factors suffer systematic **source convergence bias**. Therefore, `CriticalitySolver` discards the first $M_{\text{inact}}$ cycles and accumulates $k_{\text{eff}}$ and spatial flux/fission meshes exclusively over the $M_{\text{act}}$ active cycles.

---

## 4. Inter-Cycle Autocorrelation & Apparent vs. True Variance

Because generation $m + 1$'s source is directly drawn from generation $m$'s fission bank, successive active-cycle estimates $\{k^{(m)}\}$ exhibit positive lag-$\ell$ autocorrelation $\rho_\ell \propto \text{DR}^\ell$:

$$\operatorname{Var}_{\text{true}}(\bar{k}) = \frac{\sigma_k^2}{M_{\text{act}}}\left[1 + 2\sum_{\ell=1}^{M_{\text{act}}-1}\left(1 - \frac{\ell}{M_{\text{act}}}\right)\rho_\ell\right]$$

For large high-DR cores, naive cycle-to-cycle variance can underestimate the true standard error by $2\times\text{--}5\times$. Standard best practices (Ueki, Brown, and OpenMC documentation) include:
1. Choosing sufficiently large particle populations per cycle ($N \ge 1{,}000\text{--}10{,}000$) to suppress $O(1/N)$ fission-source bias.
2. Monitoring **Shannon Entropy $H_{\text{src}}$** (Monograph 04) to verify stationarity before starting active cycles.
3. Combining negatively/imperfectly correlated estimators (Collision + Track-Length) to minimize single-cycle variance.
