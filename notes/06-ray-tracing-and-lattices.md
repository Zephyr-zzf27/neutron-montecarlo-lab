# 06 · Constructive Solid Geometry (CSG) Ray-Tracing & Pin Lattices

> *"Unlike voxel grids that stair-step curved fuel pins, Constructive Solid Geometry intersects every neutron trajectory with exact analytical quadratic surfaces."*

## 1. Exact Ray–Surface Intersection Equations

A streaming neutron at position $\mathbf{r}_0 = (x_0, y_0, z_0)$ moving along unit direction $\boldsymbol{\Omega} = (u, v, w)$ traces the parametric ray:

$$\mathbf{r}(s) = \mathbf{r}_0 + s\,\boldsymbol{\Omega}, \qquad s > 0$$

At every flight step, the Monte Carlo kernel compares the sampled collision distance $s_{\text{coll}} = -\ln(\xi)/\Sigma_t$ against the **exact minimum positive distance $d_{\text{surf}}$** to any bounding surface of the current region.

### 1.1 Planar Surfaces (1D Slabs & Lattice Cell Walls)

For an axis-aligned plane $x = x_p$ (e.g., slab interfaces or square PWR pin-cell boundaries):

$$d = \frac{x_p - x_0}{u}, \qquad \text{valid iff } d > 0$$

### 1.2 Circular Cylinders (PWR Fuel Pellets, Cladding & Control Rods)

For an axial $z$-cylinder centered at $(c_x, c_y)$ of radius $R$, let $\Delta x = x_0 - c_x$ and $\Delta y = y_0 - c_y$. Substituting $\mathbf{r}(s)$ into $(x - c_x)^2 + (y - c_y)^2 = R^2$ produces a quadratic in $s$:

$$a\,s^2 + 2b\,s + c = 0$$

where:
$$a = u^2 + v^2, \qquad b = \Delta x\,u + \Delta y\,v, \qquad c = \Delta x^2 + \Delta y^2 - R^2$$

Notice that $a = 1 - w^2$ automatically projects the 3D ray onto the $(x, y)$ plane while returning the **true 3D flight path length $s$**!
- If discriminant $\Delta = b^2 - a c \le 0$ (or $a = 0$, purely vertical flight): the ray misses the cylinder.
- If $\Delta > 0$: the two roots are
  $$s_{1,2} = \frac{-b \mp \sqrt{b^2 - ac}}{a}$$
  and the exact intersection distance is the smallest strictly positive root ($s > \varepsilon_{\text{tol}}$).

### 1.3 Concentric Spheres (Bare & Reflected Spherical Cores)

For a sphere of radius $R$ centered at the origin, $a = \|\boldsymbol{\Omega}\|^2 = 1$, $b = \mathbf{r}_0 \cdot \boldsymbol{\Omega}$, and $c = \|\mathbf{r}_0\|^2 - R^2$:

$$s_{1,2} = -b \mp \sqrt{b^2 - (\|\mathbf{r}_0\|^2 - R^2)}$$

- **Outward exit** from a spherical shell always hits the outer shell surface at $s_{\text{out}} = -b + \sqrt{b^2 - (\|\mathbf{r}_0\|^2 - R_{\text{out}}^2)}$.
- **Inward chord** inside a reflector shell ($r > R_{\text{in}}$) hits the inner core iff $b < 0$ and $b^2 > \|\mathbf{r}_0\|^2 - R_{\text{in}}^2$, at $s_{\text{in}} = -b - \sqrt{b^2 - (\|\mathbf{r}_0\|^2 - R_{\text{in}}^2)}$.

---

## 2. Lattice Ray Marching in Heterogeneous PWR Assemblies

A commercial $17\times 17$ PWR fuel assembly contains $264$ $\text{UO}_2$ fuel rods plus $25$ guide tubes (for $\text{B}_4\text{C}$ / Ag-In-Cd control rods or instrumentation). Testing a neutron ray against all $289 \times 2 = 578$ cylinders on every step would scale as $O(N_{\text{pins}})$.

Instead, **hierarchical lattice ray marching** (used in OpenMC and `mclab/geometry.py`'s `PinLatticeGeometry`) achieves **$O(1)$ constant-time tracking** per step regardless of assembly size:

1. Locate the neutron's current square lattice index in $O(1)$:
   $$c = \left\lfloor \frac{x}{p} \right\rfloor, \qquad r = \left\lfloor \frac{y}{p} \right\rfloor$$
   where $p = 1.26\,\text{cm}$ is the standard Westinghouse/Hualong-1 PWR pin pitch.
2. Compute distances ONLY to the **four cell walls** and the **1 or 2 local concentric cylinders** inside cell $(r, c)$ (fuel pellet $r_f = 0.4096\,\text{cm}$, Zircaloy-4 cladding $r_c = 0.4750\,\text{cm}$, or $\text{B}_4\text{C}$ rod $r_{\text{rod}} = 0.4500\,\text{cm}$).
3. Advance across the nearest surface with a microscopic floating-point nudge $\epsilon_{\text{bump}} = 10^{-9}\,\text{cm}$ so the particle lands cleanly in the adjacent material or neighboring cell $(r', c')$.

![Actual Monte Carlo simulated 2D neutron tracks in a 5x5 PWR pin lattice](../assets/figures/04-2d-pin-lattice-tracks.svg)

---

## 3. Boundary Conditions: Vacuum vs. Specular Reflection

At outer assembly surfaces with outward unit normal $\mathbf{n}$:
- **Vacuum BC**: Represents leakage into void; neutron history terminates immediately and scores weight $w$ to leakage.
- **Reflective BC**: Models an infinite periodic lattice (e.g., an infinite array of PWR fuel assemblies) by reflecting the direction vector specularly across the boundary plane:
  $$\boldsymbol{\Omega}' = \boldsymbol{\Omega} - 2(\boldsymbol{\Omega} \cdot \mathbf{n})\,\mathbf{n}$$
  while nudging the position inward by $-\epsilon_{\text{bump}}\mathbf{n}$ to prevent surface trapping.

### Why Heterogeneous Pin Modeling Matters (Self-Shielding)

Homogenizing $\text{UO}_2$ fuel and $\text{H}_2\text{O}$ moderator into a uniform mixture severely mispredicts $k_{\text{eff}}$! In a real heterogeneous pin lattice:
1. Fast neutrons escape the fuel pellet into surrounding water, thermalizing *outside* the fuel—bypassing $^{238}\text{U}$ epithermal capture resonances (**spatial self-shielding** increases resonance escape probability $p$).
2. Thermal neutrons diffusing back from water into a high-cross-section $\text{UO}_2$ pin or $\text{B}_4\text{C}$ control rod experience sharp radial flux depression (**thermal disadvantage factor** $\zeta = \bar{\phi}_{\text{mod}} / \bar{\phi}_{\text{fuel}} > 1$).

Exact CSG ray-tracing captures both effects automatically without multi-region equivalence approximations.
