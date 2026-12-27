# 05 · Variance Reduction: Implicit Capture & Russian Roulette

> *"Variance reduction never changes the expected physics—it sculpts the random walk so every CPU microsecond delivers maximum statistical information."*

## 1. The Limitation of Pure Analog Monte Carlo

In **Analog Monte Carlo**, every neutron carries unit weight $w = 1$ and experiences collisions exactly as in nature:
- Scatter with probability $p_s = \Sigma_s / \Sigma_t$
- Absorb (capture or fission) with probability $p_a = \Sigma_a / \Sigma_t$, immediately terminating the history!

While conceptually pure, analog tracking suffers high statistical variance whenever absorption probabilities are large (e.g., near $\text{B}_4\text{C}$ control rods or thermal fuel pellets) or when estimating deep-penetration shielding flux where only $1$ in $10^6$ analog neutrons reaches the detector. Each prematurely killed neutron leaves zero information along the remainder of its potential trajectory.

---

## 2. Implicit Capture (Survival Biasing)

**Implicit capture** replaces the stochastic binary absorption decision with its **exact analytical expectation**. Every neutron begins with statistical weight $w_0 = 1.0$. At every collision in energy group $g$:

1. **Deterministic Tally Deposit**: Score the exact expected absorption and fission production unconditionally:
   $$\Delta T_{\text{abs}} = w \frac{\Sigma_{a,g}}{\Sigma_{t,g}}, \qquad \Delta T_{\text{prod}} = w \frac{\nu_g \Sigma_{f,g}}{\Sigma_{t,g}}$$
2. **Weight Survival Reduction**: Rather than terminating the history, multiply the neutron's weight by the scattering survival probability and **force a scattering event**:
   $$w' = w \cdot \frac{\Sigma_{s,g}}{\Sigma_{t,g}} = w\left(1 - \frac{\Sigma_{a,g}}{\Sigma_{t,g}}\right)$$

### Proof of Unbiasedness

Consider the expected score from a particle entering a collision with weight $w$.
- In **Analog MC**, with probability $p_s = \Sigma_s/\Sigma_t$ the particle survives with weight $w$ and contributes future expected score $V_{\text{after}}$, and with probability $p_a = \Sigma_a/\Sigma_t$ it absorbs and scores $\nu\Sigma_f/\Sigma_a$ (on fission prob $\Sigma_f/\Sigma_a$), yielding total expected contribution:
  $$\mathbb{E}[S_{\text{analog}}] = w\left(\frac{\Sigma_a}{\Sigma_t}\cdot\frac{\Sigma_f}{\Sigma_a}\nu + \frac{\Sigma_s}{\Sigma_t} V_{\text{after}}\right) = w\frac{\nu\Sigma_f}{\Sigma_t} + \left(w\frac{\Sigma_s}{\Sigma_t}\right) V_{\text{after}}$$
- In **Implicit Capture**, the deterministic score is $w\frac{\nu\Sigma_f}{\Sigma_t}$ and the surviving particle continues with weight $w' = w\frac{\Sigma_s}{\Sigma_t}$, yielding the **exact same expectation** $\mathbb{E}[S_{\text{implicit}}] = \mathbb{E}[S_{\text{analog}}]$!

By the **Law of Total Variance** (Rao–Blackwell theorem), replacing a random discrete choice with its conditional expectation strictly reduces variance:

$$\operatorname{Var}(S_{\text{implicit}}) \le \operatorname{Var}(S_{\text{analog}})$$

![Analog vs Implicit Capture relative error scaling and Figure of Merit](../assets/figures/03-variance-reduction-fom.svg)

---

## 3. Russian Roulette: Unbiased History Termination

Without a termination mechanism, an implicitly captured neutron in an infinite or reflective medium would scatter forever as its weight decays geometrically ($w_k = \prod_{j=1}^k p_{s,j} \to 0$), wasting infinite CPU cycles on negligible weights $w \sim 10^{-12}$.

**Russian Roulette** provides an exact, **strictly unbiased** stopping rule! Whenever a particle's weight drops below a cutoff threshold $w_{\text{cut}}$ (default `0.25` in `mclab/transport.py`), we play a fair game against survival weight $w_{\text{surv}} > w_{\text{cut}}$ (default `1.0`):

$$p_{\text{surv}} = \frac{w}{w_{\text{surv}}} \in (0, 1)$$

Draw $\xi \sim \mathcal{U}(0, 1)$:
- If $\xi < p_{\text{surv}}$: the particle **survives** and its weight is restored to $w' = w_{\text{surv}}$.
- Otherwise: the particle is **terminated** ($w' = 0$).

Check the expected post-game weight:

$$\mathbb{E}[w'] = p_{\text{surv}} \cdot w_{\text{surv}} + (1 - p_{\text{surv}}) \cdot 0 = \frac{w}{w_{\text{surv}}} \cdot w_{\text{surv}} = w$$

Expected weight is preserved **identically**, keeping every tally and fission-bank score 100% unbiased while bounding average history length!

---

## 4. Beyond Implicit Capture: Weight Windows & Splitting

In deep-shielding problems (e.g., reactor pressure vessel ex-core neutron dosimetry), implicit capture alone is insufficient because geometric attenuation reduces flux by $10^8\times$. Production transport codes combine implicit capture with **Weight Windows** $[w_{\min}(\mathbf{r}, E), w_{\max}(\mathbf{r}, E)]$ generated from an adjoint deterministic solver (CADIS / FW-CADIS):
- **Particle Splitting ($w > w_{\max}$)**: Split one heavy particle into $m = \lceil w / w_{\text{target}} \rceil$ identical clones each carrying weight $w / m$, populating important detector regions.
- **Russian Roulette ($w < w_{\min}$)**: Cull unimportant low-weight particles heading away from the detector.

In `mclab`, toggling `implicit_capture=True/False` (both in Python and live in the Web App) lets you directly observe the variance reduction factor and Figure of Merit ($\text{FOM} = 1/(R^2 T)$) gain firsthand!
