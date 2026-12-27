# 02 · Elastic Collision Kinematics & Neutron Slowing-Down

> *"Why light water ($\text{H}_2\text{O}$) moderates fission neutrons in ~18 collisions while heavy $^{238}\text{U}$ requires more than 2,100."*

## 1. Center-of-Mass (CM) vs. Laboratory Frame

Consider a fast neutron of mass $m_n \approx 1\,\text{u}$ and laboratory velocity $\mathbf{v}_1$ (kinetic energy $E$) undergoing an **elastic billiard-ball collision** with a stationary target nucleus of atomic mass number $A = M / m_n$.

In the **Center-of-Mass (CM)** frame moving at $\mathbf{V}_{\text{CM}} = \frac{1}{A + 1}\mathbf{v}_1$:
- Incoming neutron CM speed: $v_{c,1} = \frac{A}{A + 1} v_1$
- Target nucleus CM speed: $V_{c,1} = \frac{1}{A + 1} v_1$

Because elastic scattering conserves both kinetic energy and momentum, the neutron's speed in the CM frame is unchanged ($v_{c,2} = v_{c,1}$), and for $s$-wave scattering below $\sim 1\,\text{MeV}$, the scattering angle $\theta_c$ in the CM frame is **isotropic**:

$$p(\mu_c) = \frac{1}{2}, \qquad \mu_c = \cos\theta_c \in [-1, 1]$$

---

## 2. Exact Energy Loss & Collision Parameter $\alpha$

Transforming the outgoing CM velocity back to the laboratory frame ($\mathbf{v}_2 = \mathbf{v}_{c,2} + \mathbf{V}_{\text{CM}}$) yields the exact post-collision energy ratio:

$$\frac{E'}{E} = \frac{A^2 + 2A\mu_c + 1}{(A + 1)^2} = \frac{(1 + \alpha) + (1 - \alpha)\mu_c}{2}$$

where the classical **collision parameter $\alpha$** is defined by:

$$\alpha = \left(\frac{A - 1}{A + 1}\right)^2$$

Thus, a single elastic collision scatters the neutron uniformly in energy across the interval $[\alpha E, E]$:
- For **Hydrogen ($A = 1$)**: $\alpha = 0$ — a head-on collision ($\mu_c = -1$) can transfer **100% of the neutron's kinetic energy** to the proton in a single bounce!
- For **Oxygen ($A = 16$)**: $\alpha = (15/17)^2 = 0.7785$ — maximum energy loss per collision is $22.1\%$.
- For **Uranium-238 ($A = 238$)**: $\alpha = (237/239)^2 = 0.9833$ — a neutron loses at most $1.67\%$ of its energy per elastic scatter!

---

## 3. Laboratory Scattering Angle & Forward Bias $\bar{\mu}_0 = \frac{2}{3A}$

Transforming the scattering cosine from the CM frame ($\mu_c$) to the laboratory frame ($\mu_L = \cos\theta_L$) gives the exact closed-form kinematic identity implemented in `mclab/transport.py`:

$$\mu_L = \frac{1 + A\mu_c}{\sqrt{1 + 2A\mu_c + A^2}}$$

Integrating against the isotropic CM distribution $p(\mu_c) = \frac{1}{2}$ yields the celebrated **average laboratory scattering cosine**:

$$\bar{\mu}_0 = \mathbb{E}[\mu_L] = \frac{1}{2}\int_{-1}^{1} \frac{1 + A\mu_c}{\sqrt{1 + 2A\mu_c + A^2}}\,d\mu_c = \frac{2}{3A}$$

Notice the remarkable physics for hydrogen ($A = 1$):
$$\mu_L = \sqrt{\frac{1 + \mu_c}{2}} \ge 0, \qquad \bar{\mu}_0 = \frac{2}{3}$$

A neutron scattering off a free proton **cannot backscatter ($\theta_L \le 90^\circ$)** in the laboratory frame! This strong forward scattering anisotropy increases the transport mean free path $\lambda_{\text{tr}} = \frac{1}{\Sigma_t - \bar{\mu}_0 \Sigma_s}$ in light-water reactors and must be faithfully captured in Monte Carlo transport—which `mclab` enforces via exact CM-isotropic kinematics rather than truncated $P_1$ approximations (which turn negative for $\bar{\mu}_0 > 1/3$).

---

## 4. Lethargy & Average Logarithmic Energy Decrement $\xi$

Defining **neutron lethargy** $u = \ln(E_0 / E)$ (with reference energy $E_0 = 2\,\text{MeV}$), the average lethargy gain per elastic collision is:

$$\xi = \mathbb{E}\left[\ln\frac{E}{E'}\right] = 1 + \frac{\alpha}{1 - \alpha}\ln\alpha = 1 - \frac{(A - 1)^2}{2A}\ln\left(\frac{A + 1}{A - 1}\right)$$

To thermalize a fission neutron from $E_0 = 2\,\text{MeV}$ to $E_{\text{th}} = 0.0253\,\text{eV}$ requires total lethargy gain $\Delta u = \ln(2\times 10^6 / 0.0253) \approx 18.2$, so the mean number of collisions to thermalize is $N_{\text{coll}} \approx \Delta u / \xi$:

| Nuclide / Moderator | Mass $A$ | $\alpha = \left(\frac{A-1}{A+1}\right)^2$ | $\bar{\mu}_0 = \frac{2}{3A}$ | $\xi$ | Collisions ($2\,\text{MeV} \to 0.025\,\text{eV}$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $^1\text{H}$ (Hydrogen) | 1 | $0.0000$ | $0.6667$ | $1.0000$ | $\approx 18$ |
| $^2\text{D}$ (Deuterium) | 2 | $0.1111$ | $0.3333$ | $0.7253$ | $\approx 25$ |
| $\text{H}_2\text{O}$ (Light Water) | $A_{\text{eff}} \approx 1.8$ | — | $\approx 0.37$ | $0.920$ | $\approx 20$ |
| $^{12}\text{C}$ (Graphite) | 12 | $0.7160$ | $0.0556$ | $0.1578$ | $\approx 115$ |
| $^{16}\text{O}$ (Oxygen) | 16 | $0.7785$ | $0.0417$ | $0.1200$ | $\approx 152$ |
| $^{238}\text{U}$ (Uranium) | 238 | $0.9833$ | $0.0028$ | $0.0084$ | $\approx 2{,}170$ |

---

## 5. 3D Rodrigues / Euler Direction Rotation

Once $(\mu_L, \phi)$ is sampled ($\phi = 2\pi\xi \in [0, 2\pi)$), the incoming unit direction $\boldsymbol{\Omega} = (u, v, w)$ is rotated to the outgoing unit direction $\boldsymbol{\Omega}' = (u', v', w')$:

$$\begin{aligned}
u' &= \mu_L u + \frac{\sqrt{1 - \mu_L^2}}{\sqrt{1 - w^2}}\left(u w \cos\phi - v \sin\phi\right) \\
v' &= \mu_L v + \frac{\sqrt{1 - \mu_L^2}}{\sqrt{1 - w^2}}\left(v w \cos\phi + u \sin\phi\right) \\
w' &= \mu_L w - \sqrt{1 - \mu_L^2}\sqrt{1 - w^2}\cos\phi
\end{aligned}$$

Near the polar singularity $|w| \to 1$, `mclab/transport.py` switches seamlessly to the exact polar branch:
$$u' = \sqrt{1 - \mu_L^2}\cos\phi, \qquad v' = \sqrt{1 - \mu_L^2}\sin\phi, \qquad w' = \operatorname{sgn}(w)\,\mu_L$$

preserving both $\|\boldsymbol{\Omega}'\|_2 = 1$ and $\boldsymbol{\Omega} \cdot \boldsymbol{\Omega}' = \mu_L$ to machine precision ($10^{-15}$), as explicitly verified in `tests/test_mclab.py`.
