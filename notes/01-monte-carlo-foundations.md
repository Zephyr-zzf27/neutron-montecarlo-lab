# 01 · Monte Carlo Foundations & Stochastic Transport

> *"Monte Carlo is not an approximation to the Boltzmann transport equation—it is a direct stochastic simulation of the underlying Markovian neutron life cycle."*

## 1. From the Linear Boltzmann Equation to Random Walks

In a multiplying nuclear medium, the steady-state angular neutron flux $\psi(\mathbf{r}, \boldsymbol{\Omega}, E)$ satisfies the linear Boltzmann transport equation:

$$\boldsymbol{\Omega} \cdot \nabla \psi(\mathbf{r}, \boldsymbol{\Omega}, E) + \Sigma_t(\mathbf{r}, E)\,\psi(\mathbf{r}, \boldsymbol{\Omega}, E) = \int_0^\infty dE' \int_{4\pi} d\boldsymbol{\Omega}'\,\Sigma_s(\mathbf{r}, \boldsymbol{\Omega}' \to \boldsymbol{\Omega}, E' \to E)\,\psi(\mathbf{r}, \boldsymbol{\Omega}', E') + \frac{\chi(E)}{4\pi k_{\text{eff}}} \int_0^\infty dE'\,\nu(E')\Sigma_f(\mathbf{r}, E')\,\phi(\mathbf{r}, E')$$

where $\phi(\mathbf{r}, E) = \int_{4\pi} \psi(\mathbf{r}, \boldsymbol{\Omega}, E)\,d\boldsymbol{\Omega}$ is the scalar flux, $\Sigma_t = \Sigma_a + \Sigma_s$ is the total macroscopic cross section ($\text{cm}^{-1}$), and $k_{\text{eff}}$ is the fundamental $k$-eigenvalue representing the ratio of neutrons produced in generation $m+1$ to those lost by absorption and leakage in generation $m$.

Deterministic solvers ($S_N$, $P_N$, diffusion) discretize space, angle, and energy into finite algebraic grids—introducing truncation error and ray effects. **Monte Carlo neutron transport**, pioneered by Ulam, von Neumann, and Metropolis at Los Alamos, instead simulates individual neutron histories by sampling exact continuous probability density functions (PDFs) along every flight path and nuclear collision.

---

## 2. Inverse Cumulative Distribution Function (CDF) Sampling

Let $X$ be a continuous random variable with PDF $f(x)$ on $[a, b]$ and CDF $F(x) = \int_a^x f(t)\,dt$. Because $F(X)$ is uniformly distributed on $[0, 1)$, drawing a pseudo-random number $\xi \sim \mathcal{U}(0, 1)$ and inverting

$$x = F^{-1}(\xi)$$

produces an exact sample from $f(x)$.

### 2.1 Exact Free-Flight Path Length Sampling

Consider a neutron streaming through a homogeneous region of total macroscopic cross section $\Sigma_t$ ($\text{cm}^{-1}$). The probability of interacting within differential distance $ds$ is $\Sigma_t\,ds$, yielding the exponential attenuation survival law $p_{\text{surv}}(s) = e^{-\Sigma_t s}$ and first-collision PDF:

$$f(s) = \Sigma_t e^{-\Sigma_t s}, \qquad s \in [0, \infty)$$

Integrating gives the CDF $F(s) = 1 - e^{-\Sigma_t s}$. Setting $1 - e^{-\Sigma_t s} = \xi'$ and noting that $\xi = 1 - \xi' \sim \mathcal{U}(0, 1)$ yields the universal Monte Carlo free-flight sampling law implemented in `mclab/transport.py`:

$$s = -\frac{\ln(\xi)}{\Sigma_t}$$

The expected distance to collision equals the **mean free path** $\lambda = \mathbb{E}[s] = 1/\Sigma_t$. Crucially, because the exponential distribution is **memoryless**:

$$\mathbb{P}(S > s_1 + s_2 \mid S > s_1) = \mathbb{P}(S > s_2)$$

whenever a streaming neutron crosses an internal material boundary (e.g., from a $\text{UO}_2$ fuel pellet into Zircaloy-4 cladding or $\text{H}_2\text{O}$ moderator) at distance $d_{\text{surf}} < s$, we simply advance the neutron onto the far side of the surface and re-sample a fresh path length $s' = -\ln(\xi')/\Sigma_{t,\text{new}}$ with **zero statistical bias**!

### 2.2 Isotropic Direction Sampling on $S^2$

A unit direction vector $\boldsymbol{\Omega} = (u, v, w)$ in spherical coordinates is parameterized by polar cosine $\mu = \cos\theta \in [-1, 1]$ and azimuthal angle $\phi \in [0, 2\pi)$. Because solid angle satisfies $d\boldsymbol{\Omega} = \sin\theta\,d\theta\,d\phi = -d\mu\,d\phi$, isotropic emission requires sampling **$\mu$ uniformly** (never $\theta$ uniformly!):

$$\mu = 2\xi_1 - 1, \qquad \phi = 2\pi\xi_2, \qquad \boldsymbol{\Omega} = \begin{pmatrix} \sqrt{1 - \mu^2}\cos\phi \\ \sqrt{1 - \mu^2}\sin\phi \\ \mu \end{pmatrix}$$

### 2.3 Uniform Sampling Inside Cylindrical Fuel Pins & Spheres

To avoid artificial radial clustering near $r = 0$, volume elements must be respected:
- **2D Disk / Cylindrical Pin** ($dA = 2\pi r\,dr$): $r = R\sqrt{\xi_1}$, $\theta = 2\pi\xi_2$.
- **3D Spherical Core** ($dV = 4\pi r^2\,dr$): $r = R\,\xi_1^{1/3}$ with isotropic $(\mu, \phi)$.

---

## 3. Central Limit Theorem & Figure of Merit (FOM)

Suppose $N$ independent neutron histories yield unbiased tally scores $x_1, x_2, \dots, x_N$ with true expectation $\mu = \mathbb{E}[X]$ and finite variance $\sigma^2 = \operatorname{Var}(X)$. The sample mean and sample variance are:

$$\bar{x}_N = \frac{1}{N}\sum_{i=1}^N x_i, \qquad s_N^2 = \frac{1}{N - 1}\sum_{i=1}^N (x_i - \bar{x}_N)^2$$

By the **Central Limit Theorem (CLT)**, as $N \to \infty$, the error $\bar{x}_N - \mu$ converges in distribution to $\mathcal{N}(0, \sigma^2 / N)$, giving the standard error of the mean and relative error:

$$\sigma_{\bar{x}} = \frac{s_N}{\sqrt{N}}, \qquad R = \frac{\sigma_{\bar{x}}}{\bar{x}_N} \propto \frac{1}{\sqrt{N}}$$

Reducing statistical uncertainty by a factor of $10$ therefore requires **$100\times$ more particle histories** unless variance-reduction techniques are applied. To fairly benchmark both statistical precision and computational cost across algorithms, reactor physicists evaluate the **Figure of Merit (FOM)**:

$$\text{FOM} = \frac{1}{R^2 \cdot T}$$

where $T$ is wall-clock runtime in seconds. Because $R^2 \propto 1/N$ and $T \propto N$, an unbiased, well-converged simulation exhibits an asymptotically constant $\text{FOM}$ independent of $N$—making it the gold-standard metric for comparing analog transport against implicit capture and Russian roulette (see Monograph 05).

---

## 4. Reference Implementation in `mclab`

| Concept | Module & Function | Physics Guarantee |
| :--- | :--- | :--- |
| Free-flight sampling | `mclab/transport.py` → `TransportEngine.transport_batch` | Exact $s = -\ln(\xi)/\Sigma_{t,g}$ with memoryless boundary reset |
| Isotropic 3D direction | `mclab/transport.py` → `sample_isotropic_direction` | Exact uniform measure on $S^2$ |
| Cylindrical / Spherical source | `mclab/geometry.py` → `sample_uniform_fission_source` | Exact area ($r = R\sqrt{\xi}$) & volume ($r = R\xi^{1/3}$) jacobians |
| FOM & CLT diagnostics | `mclab/criticality.py` → `CriticalitySolver.run` | Computes $\sigma_{\bar{k}}$, $R$, and $\text{FOM} = 1/(R^2 T)$ |
