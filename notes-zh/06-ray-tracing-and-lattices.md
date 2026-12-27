# 06 · 构造实体几何（CSG）光线追踪与非均匀栅元晶格

> *“与对曲面燃料棒产生锯齿阶梯近似的体素网格不同，构造实体几何（CSG）将每一条中子飞行射线与精确解析二次曲面直接求交。”*

## 1. 精确射线–曲面求交方程

位于 $\mathbf{r}_0 = (x_0, y_0, z_0)$、沿单位方向 $\boldsymbol{\Omega} = (u, v, w)$ 飞行的中子构成参数射线：

$$\mathbf{r}(s) = \mathbf{r}_0 + s\,\boldsymbol{\Omega}, \qquad s > 0$$

在每一个输运步中，蒙特卡洛内核将指数抽样得到的碰撞距离 $s_{\text{coll}} = -\ln(\xi)/\Sigma_t$ 与到达当前几何区域边界曲面的**最小正交点距离 $d_{\text{surf}}$** 进行比较。

### 1.1 平面边界（一维平板与栅元晶格壁面）

对于轴对齐平面 $x = x_p$（例如多层平板交界面或方形 PWR 栅元边界）：

$$d = \frac{x_p - x_0}{u}, \qquad \text{当且仅当 } d > 0 \text{ 时有效}$$

### 1.2 圆柱面（PWR 燃料芯块、包壳与控制棒）

对于轴线平行于 $z$ 轴、中心位于 $(c_x, c_y)$、半径为 $R$ 的圆柱面，令 $\Delta x = x_0 - c_x$、$\Delta y = y_0 - c_y$。将射线 $\mathbf{r}(s)$ 代入 $(x - c_x)^2 + (y - c_y)^2 = R^2$，得到关于飞行路径长度 $s$ 的二次方程：

$$a\,s^2 + 2b\,s + c = 0$$

其中：
$$a = u^2 + v^2, \qquad b = \Delta x\,u + \Delta y\,v, \qquad c = \Delta x^2 + \Delta y^2 - R^2$$

注意 $a = 1 - w^2$ 自动将三维射线投影至 $(x, y)$ 平面，同时直接给出**真实三维飞行路程 $s$**！
- 若判别式 $\Delta = b^2 - ac \le 0$（或 $a = 0$，即纯轴向飞行）：射线与圆柱面不相交；
- 若 $\Delta > 0$：两实根为
  $$s_{1,2} = \frac{-b \mp \sqrt{b^2 - ac}}{a}$$
  精确交点距离取大于数值容差 $\varepsilon_{\text{tol}}$ 的最小正根。

### 1.3 同心球面（裸球与带反射层球形堆芯）

对于球心在原点、半径为 $R$ 的球面，有 $a = \|\boldsymbol{\Omega}\|^2 = 1$、$b = \mathbf{r}_0 \cdot \boldsymbol{\Omega}$、$c = \|\mathbf{r}_0\|^2 - R^2$：

$$s_{1,2} = -b \mp \sqrt{b^2 - (\|\mathbf{r}_0\|^2 - R^2)}$$

- **向外穿出球壳**必然与外球面相交于 $s_{\text{out}} = -b + \sqrt{b^2 - (\|\mathbf{r}_0\|^2 - R_{\text{out}}^2)}$；
- **位于反射层球壳内（$r > R_{\text{in}}$）向内飞行**，当且仅当 $b < 0$ 且 $b^2 > \|\mathbf{r}_0\|^2 - R_{\text{in}}^2$ 时击中内球芯表面，距离为 $s_{\text{in}} = -b - \sqrt{b^2 - (\|\mathbf{r}_0\|^2 - R_{\text{in}}^2)}$。

---

## 2. 非均匀压水堆组件中的 $O(1)$ 晶格光线步进

一座标准商用 $17\times 17$ 压水堆燃料组件包含 $264$ 根 $\text{UO}_2$ 燃料棒与 $25$ 根导向管（用于插入 $\text{B}_4\text{C}$ / Ag-In-Cd 控制棒或堆芯仪表）。若每步都对全部 $289 \times 2 = 578$ 个圆柱面逐一求交，计算复杂度将随燃料棒总数呈 $O(N_{\text{pins}})$ 增长。

OpenMC 以及 `mclab/geometry.py` 的 `PinLatticeGeometry` 采用**分层晶格光线步进（lattice ray marching）**，实现与组件规模无关的 **$O(1)$ 常数时间单步追踪**：

1. 通过整除在 $O(1)$ 时间内直接定位中子所处的方形栅元索引：
   $$c = \left\lfloor \frac{x}{p} \right\rfloor, \qquad r = \left\lfloor \frac{y}{p} \right\rfloor$$
   其中 $p = 1.26\,\text{cm}$ 为西屋与“华龙一号”压水堆的标准燃料棒栅距；
2. 仅需计算到当前栅元 $(r, c)$ 的**四条栅元壁面**及内部 **1 至 2 个局部同心圆柱面**（燃料芯块 $r_f = 0.4096\,\text{cm}$、锆-4 包壳 $r_c = 0.4750\,\text{cm}$ 或 $\text{B}_4\text{C}$ 控制棒 $r_{\text{rod}} = 0.4500\,\text{cm}$）的交点距离；
3. 将粒子推进跨越最近边界曲面，并施加微小的浮点微移量 $\epsilon_{\text{bump}} = 10^{-9}\,\text{cm}$，确保粒子稳健落入相邻介质或邻近栅元 $(r', c')$。

![5×5 非均匀压水堆栅元晶格中真实蒙卡模拟的二维中子径迹图](../assets/figures/04-2d-pin-lattice-tracks.svg)

---

## 3. 边界条件：真空边界与镜面反射边界

在组件外边界（外法向单位矢量 $\mathbf{n}$）处：
- **真空边界（Vacuum BC）**：模拟中子向外部真空泄漏；历史立刻终止，并将权重 $w$ 计入泄漏计数；
- **镜面反射边界（Reflective BC）**：模拟无限周期性重复的燃料组件晶格，按镜面反射定律翻转飞行方向矢量：
  $$\boldsymbol{\Omega}' = \boldsymbol{\Omega} - 2(\boldsymbol{\Omega} \cdot \mathbf{n})\,\mathbf{n}$$
  同时沿 $-\epsilon_{\text{bump}}\mathbf{n}$ 向内微移，避免粒子滞留在边界平面上。

### 非均匀栅元精细建模的物理意义（自屏效应）

将 $\text{UO}_2$ 燃料与 $\text{H}_2\text{O}$ 慢化剂简单体积均匀化会严重低估 $k_{\text{eff}}$！在真实非均匀燃料栅元晶格中：
1. 快中子逃出燃料芯块进入周围轻水，在燃料**外部**完成大部分慢化，从而绕过 $^{238}\text{U}$ 的超热共振吸收峰（**空间自屏效应**显著提高逃脱共振俘获概率 $p$）；
2. 从轻水扩散回高吸收截面 $\text{UO}_2$ 芯块或 $\text{B}_4\text{C}$ 控制棒的热中子在径向发生剧烈通量凹陷（**热中子不利因子** $\zeta = \bar{\phi}_{\text{mod}} / \bar{\phi}_{\text{fuel}} > 1$）。

精确 CSG 光线追踪无需任何多区等效近似即可自动、严格地复现上述两项非均匀栅元物理效应。
