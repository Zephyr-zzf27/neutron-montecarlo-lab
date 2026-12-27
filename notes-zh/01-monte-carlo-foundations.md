# 01 · 蒙特卡洛基础与随机中子输运

> *“蒙特卡洛方法并非玻尔兹曼输运方程的离散近似，而是对底层马尔可夫中子生命周期的直接随机物理模拟。”*

## 1. 从线性玻尔兹曼输运方程到随机游走

在核增殖介质中，稳态中子角通量密度 $\psi(\mathbf{r}, \boldsymbol{\Omega}, E)$ 满足线性玻尔兹曼中子输运方程：

$$\boldsymbol{\Omega} \cdot \nabla \psi(\mathbf{r}, \boldsymbol{\Omega}, E) + \Sigma_t(\mathbf{r}, E)\,\psi(\mathbf{r}, \boldsymbol{\Omega}, E) = \int_0^\infty dE' \int_{4\pi} d\boldsymbol{\Omega}'\,\Sigma_s(\mathbf{r}, \boldsymbol{\Omega}' \to \boldsymbol{\Omega}, E' \to E)\,\psi(\mathbf{r}, \boldsymbol{\Omega}', E') + \frac{\chi(E)}{4\pi k_{\text{eff}}} \int_0^\infty dE'\,\nu(E')\Sigma_f(\mathbf{r}, E')\,\phi(\mathbf{r}, E')$$

其中 $\phi(\mathbf{r}, E) = \int_{4\pi} \psi(\mathbf{r}, \boldsymbol{\Omega}, E)\,d\boldsymbol{\Omega}$ 为中子标通量，$\Sigma_t = \Sigma_a + \Sigma_s$ 为总宏观截面（单位 $\text{cm}^{-1}$），$k_{\text{eff}}$ 为基波 $k$ 特征值（有效增殖因数），物理上等于第 $m+1$ 代产生的裂变中子数与第 $m$ 代因吸收和泄漏而消失的中子数之比。

确定论方法（如离散纵标法 $S_N$、球谐函数法 $P_N$ 及多群扩散理论）需要将空间、角度与能量离散为有限代数网格，因而不可避免地引入截断误差与射线效应（ray effects）。与之相对，由 Ulam、von Neumann 与 Metropolis 在洛斯阿拉莫斯开创的**蒙特卡洛中子输运方法**，通过在每一次自由飞行和核碰撞中严格按连续概率密度函数（PDF）抽样，直接模拟单个中子的完整随机历史。

---

## 2. 逆累积分布函数（直接抽样法）

设连续随机变量 $X$ 在区间 $[a, b]$ 上具有概率密度函数 $f(x)$ 与累积分布函数 $F(x) = \int_a^x f(t)\,dt$。由于 $F(X)$ 在 $[0, 1)$ 上服从标准均匀分布，只需抽取伪随机数 $\xi \sim \mathcal{U}(0, 1)$ 并求解反函数：

$$x = F^{-1}(\xi)$$

即可获得严格服从 $f(x)$ 的独立样本。

### 2.1 精确自由程长度抽样

考虑中子在总宏观截面为 $\Sigma_t$（$\text{cm}^{-1}$）的均匀介质中自由飞行。中子在微元距离 $ds$ 内发生碰撞的概率为 $\Sigma_t\,ds$，由此得到指数衰减存活律 $p_{\text{surv}}(s) = e^{-\Sigma_t s}$ 与首次碰撞概率密度函数：

$$f(s) = \Sigma_t e^{-\Sigma_t s}, \qquad s \in [0, \infty)$$

对其积分可得累积分布函数 $F(s) = 1 - e^{-\Sigma_t s}$。令 $1 - e^{-\Sigma_t s} = \xi'$，并注意到 $\xi = 1 - \xi' \sim \mathcal{U}(0, 1)$，即得 `mclab/transport.py` 所实现的通用蒙特卡洛自由程抽样公式：

$$s = -\frac{\ln(\xi)}{\Sigma_t}$$

碰撞距离的数学期望恰好等于**中子平均自由程** $\lambda = \mathbb{E}[s] = 1/\Sigma_t$。尤为关键的是，指数分布具有严格的**无记忆性（memoryless property）**：

$$\mathbb{P}(S > s_1 + s_2 \mid S > s_1) = \mathbb{P}(S > s_2)$$

因此，当飞行中的中子在距离 $d_{\text{surf}} < s$ 处穿越内部材料界面（例如由 $\text{UO}_2$ 燃料芯块进入锆-4 包壳或 $\text{H}_2\text{O}$ 慢化剂）时，只需将中子推进至界面另一侧，并以新介质总截面重新抽取自由程 $s' = -\ln(\xi')/\Sigma_{t,\text{new}}$，这一处理在统计上**完全无偏**！

### 2.2 单位球面 $S^2$ 上的各向同性方向抽样

三维单位飞行方向矢量 $\boldsymbol{\Omega} = (u, v, w)$ 在球坐标系中由极角余弦 $\mu = \cos\theta \in [-1, 1]$ 与方位角 $\phi \in [0, 2\pi)$ 参数化。由于立体角微元满足 $d\boldsymbol{\Omega} = \sin\theta\,d\theta\,d\phi = -d\mu\,d\phi$，各向同性发射必须对 **$\mu$ 均匀抽样**（切忌对极角 $\theta$ 均匀抽样）：

$$\mu = 2\xi_1 - 1, \qquad \phi = 2\pi\xi_2, \qquad \boldsymbol{\Omega} = \begin{pmatrix} \sqrt{1 - \mu^2}\cos\phi \\ \sqrt{1 - \mu^2}\sin\phi \\ \mu \end{pmatrix}$$

### 2.3 圆柱燃料棒与球体内的均匀空间抽样

为避免抽样点在 $r = 0$ 处出现人为的径向聚集，空间抽样必须严格遵守几何体积微元的雅可比权重：
- **二维圆盘 / 圆柱燃料棒**（$dA = 2\pi r\,dr$）：$r = R\sqrt{\xi_1}$，$\theta = 2\pi\xi_2$。
- **三维球形堆芯**（$dV = 4\pi r^2\,dr$）：$r = R\,\xi_1^{1/3}$，配合各向同性方向 $(\mu, \phi)$。

---

## 3. 中心极限定理与品质因数（FOM）

设 $N$ 条独立中子历史产生无偏计数样本 $x_1, x_2, \dots, x_N$，其真实数学期望为 $\mu = \mathbb{E}[X]$，有限方差为 $\sigma^2 = \operatorname{Var}(X)$。样本均值与样本方差定义为：

$$\bar{x}_N = \frac{1}{N}\sum_{i=1}^N x_i, \qquad s_N^2 = \frac{1}{N - 1}\sum_{i=1}^N (x_i - \bar{x}_N)^2$$

由**中心极限定理（CLT）**，当 $N \to \infty$ 时，估计误差 $\bar{x}_N - \mu$ 依分布收敛于正态分布 $\mathcal{N}(0, \sigma^2 / N)$，从而给出样本均值的标准误差与相对统计误差：

$$\sigma_{\bar{x}} = \frac{s_N}{\sqrt{N}}, \qquad R = \frac{\sigma_{\bar{x}}}{\bar{x}_N} \propto \frac{1}{\sqrt{N}}$$

这意味着若不采用降方差技术，要将统计不确定度降低为原来的 $1/10$，所需模拟的中子历史数必须增加 **$100$ 倍**。为了在不同输运算法之间公平权衡统计精度与计算耗时，反应堆物理工程中采用**品质因数（Figure of Merit, FOM）**作为核心判据：

$$\text{FOM} = \frac{1}{R^2 \cdot T}$$

其中 $T$ 为程序运行的挂钟计算时间（秒）。因为 $R^2 \propto 1/N$ 且 $T \propto N$，收敛良好的无偏蒙特卡洛模拟其 $\text{FOM}$ 渐近趋于与历史数 $N$ 无关的常数，因而是评估纯模拟输运与隐式俘获、俄罗斯轮盘赌等降方差方法优劣的金标准（参见专论 05）。

---

## 4. `mclab` 中的参考实现对照

| 物理概念 | 模块与函数 | 物理与统计保证 |
| :--- | :--- | :--- |
| 指数自由程抽样 | `mclab/transport.py` → `TransportEngine.transport_batch` | 严格 $s = -\ln(\xi)/\Sigma_{t,g}$，跨界面无记忆重抽样 |
| 三维各向同性方向 | `mclab/transport.py` → `sample_isotropic_direction` | 单位球面 $S^2$ 上严格均匀测度 |
| 圆柱 / 球体源抽样 | `mclab/geometry.py` → `sample_uniform_fission_source` | 严格面积（$r = R\sqrt{\xi}$）与体积（$r = R\xi^{1/3}$）雅可比 |
| FOM 与 CLT 诊断 | `mclab/criticality.py` → `CriticalitySolver.run` | 自动统计 $\sigma_{\bar{k}}$、相对误差 $R$ 及 $\text{FOM} = 1/(R^2 T)$ |
