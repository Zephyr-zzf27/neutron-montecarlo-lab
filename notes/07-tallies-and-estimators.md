# 07 · Monte Carlo Tallies, Estimators & Combined Statistics

> *"Every straight flight segment and every nuclear collision carries independent statistical evidence about the neutron flux—combining them minimizes variance for free."*

## 1. The Three Canonical Flux & $k_{\text{eff}}$ Estimators

Let $V$ be a tally volume (either the entire core or a spatial mesh cell $j$) and $R_x = \int_V \Sigma_x(\mathbf{r})\,\phi(\mathbf{r})\,dV$ be a reaction rate of interest (such as fission neutron production $\nu\Sigma_f \phi$). Monte Carlo transport extracts $R_x$ via three mathematically equivalent—yet statistically distinct—estimators:

### 1.1 Analog (Absorption/Fission) Estimator

Scores **only** when a neutron undergoes a real fission reaction inside $V$:

$$\hat{k}_{\text{analog}} = \frac{1}{N} \sum_{i \in \text{fissions}} w_i\,\nu_{g_i}$$

- **Pros**: Zero arithmetic overhead per flight; intuitive physical meaning.
- **Cons**: Highest variance; scores zero for histories that scatter many times and leak, and unusable directly when absorption is suppressed by implicit capture.

### 1.2 Collision Estimator

Because the collision density is $\Psi(\mathbf{r}, E) = \Sigma_t(\mathbf{r}, E)\,\phi(\mathbf{r}, E)$, the scalar flux equals $\phi = \Psi / \Sigma_t$. Thus **every single collision** (whether scatter, capture, or fission!) contributes an unbiased score:

$$\hat{\phi}_{\text{col}} = \frac{1}{N V} \sum_{c \in V} \frac{w_c}{\Sigma_{t,g_c}}, \qquad \hat{k}_{\text{col}} = \frac{1}{N} \sum_{c} w_c\,\frac{\nu_{g_c}\Sigma_{f,g_c}}{\Sigma_{t,g_c}}$$

- **Pros**: Works seamlessly with Implicit Capture; lower variance than analog in optically thick regions.
- **Cons**: Still suffers zero scores in optically thin regions (e.g., thin fuel cladding or small mesh bins) where neutrons stream straight through without colliding!

### 1.3 Track-Length (Path-Length) Estimator

The scalar neutron flux $\phi(\mathbf{r})$ physically equals the **total neutron track length traversed per unit volume per unit time**! Therefore, **every flight segment of length $d_\ell$** inside volume $V$—even if no collision occurs—contributes:

$$\hat{\phi}_{\text{tl}} = \frac{1}{N V} \sum_{\ell \in V} w_\ell\,d_\ell, \qquad \hat{k}_{\text{tl}} = \frac{1}{N} \sum_{\ell} w_\ell\,d_\ell\,\nu_{g_\ell}\Sigma_{f,g_\ell}$$

- **Pros**: Unmatched performance in optically thin regions, small spatial mesh cells, and fine 2D pin-lattice tallies; strictly non-zero whenever a track passes through a voxel!
- **Cons**: In optically thick low-scattering media where paths terminate rapidly, track-length variance can slightly exceed collision variance.

![2D Spatial Mesh Thermal Flux and Fission Power Density Heatmap](../assets/figures/05-flux-mesh-heatmap.svg)

---

## 2. Minimum-Variance Combined $k_{\text{eff}}$ Estimator (Halperin / OpenMC)

Because $\hat{k}_{\text{col}}$ and $\hat{k}_{\text{tl}}$ are both unbiased estimators of the exact same eigenvalue $k_{\text{eff}}$ with sample correlation $\rho < 1$, any convex linear combination $\hat{k}_{\text{comb}} = w_c \hat{k}_{\text{col}} + w_t \hat{k}_{\text{tl}}$ ($w_c + w_t = 1$) is also strictly unbiased!

Let $\mathbf{C}$ be the $2\times 2$ active-cycle sample covariance matrix:

$$\mathbf{C} = \begin{pmatrix} s_c^2 & s_{ct} \\ s_{ct} & s_t^2 \end{pmatrix}$$

Minimizing $\mathbf{w}^T \mathbf{C} \mathbf{w}$ subject to $\mathbf{1}^T \mathbf{w} = 1$ via Lagrange multipliers yields the optimal weights and minimum-variance estimator implemented in `mclab/criticality.py` (`combine_estimators`):

$$w_c^* = \frac{s_t^2 - s_{ct}}{s_c^2 + s_t^2 - 2 s_{ct}}, \qquad w_t^* = 1 - w_c^*$$

$$\hat{k}_{\text{comb}} = w_c^*\,\bar{k}_{\text{col}} + w_t^*\,\bar{k}_{\text{tl}}, \qquad \sigma_{\text{comb}} = \sqrt{\frac{w_c^{*2} s_c^2 + w_t^{*2} s_t^2 + 2 w_c^* w_t^* s_{ct}}{M_{\text{act}}}}$$

This guaranteed inequality always holds asymptotically:

$$\sigma_{\text{comb}} \le \min(\sigma_{\text{col}}, \sigma_{\text{tl}})$$

---

## 3. Spatial Mesh Tallies & Power Peaking Factor $F_Q$

In core thermal-hydraulics and safety analysis, local hot-channel safety margins (DNBR & peak fuel centerline temperature) depend on the **radial pin power peaking factor**:

$$F_Q^{\text{2D}} = \frac{\max_{p \in \text{fuel}} P_p}{\frac{1}{N_{\text{fuel}}}\sum_{p \in \text{fuel}} P_p}, \qquad P_p = \int_{V_p} \left(\Sigma_{f,1}\phi_1 + \Sigma_{f,2}\phi_2\right)\,dV$$

In Figure 5 above, inserting five $\text{B}_4\text{C}$ control rods into the $7\times 7$ PWR assembly carves deep thermal flux wells ($\phi_2 \to 0$) around each rod, tilting power outward toward the unrodded peripheral $\text{UO}_2$ pins and raising $F_Q^{\text{2D}}$ well above $1.0$—the exact physical mechanism that drives control-rod banking schedules and burnable poison ($\text{Gd}_2\text{O}_3$ / $\text{ZrB}_2$) loading patterns in real PWR cores!
