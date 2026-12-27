# 08 · 解析基准验证与 OpenMC 方法论

> *“没有经过独立解析基准验证的输运程序，充其量只是一个复杂的随机数发生器。”*

## 1. 核工程软件的验证与确认（V&V）体系

在核反应堆物理软件用于安全评审或堆芯设计前，必须通过两个层次截然不同的检验：
- **验证（Verification，“把方程解对”）**：证明数值程序在统计误差范围内严格收敛于精确解析解或高阶确定论输运基准解（$|k_{\text{MC}} - k_{\text{ref}}| < 3\sigma$）；
- **确认（Validation，“解对了物理方程”）**：将模拟得到的 $k_{\text{eff}}$ 与反应率分布与真实临界装置实验（如 ICSBEP 国际临界安全基准手册中的 Godiva、Jezebel 及 B&W 轻水堆临界晶格实验）进行比对。

`mclab/benchmarks.py` 与 `tests/test_mclab.py` 构建了完整的**自动化解析基准验证套件**，直接对标洛斯阿拉莫斯国家实验室报告 **LA-13511**（*Analytical Benchmark Test Set for Criticality Code Verification*, Sood, Forster & Parsons, 2003）。

---

## 2. 精确积分输运基准：Peierls 积分方程

对于厚度为 $L$（光学厚度 $\tau = \Sigma_t L$）、真空边界下的单群均匀各向同性裸平板，沿特征线对角通量积分可直接消去角度变量 $\mu$，得到精确的 **Peierls 积分输运方程**：

$$\phi(x) = \frac{\Sigma_s + \nu\Sigma_f / k_{\text{eff}}}{2}\int_0^L E_1\!\left(\Sigma_t |x - x'|\right)\phi(x')\,dx'$$

其中 $E_n(u) = \int_1^\infty \frac{e^{-u t}}{t^n}\,dt$ 为 $n$ 阶指数积分函数。

### 无奇点碰撞概率法（CPM）离散核

尽管 $E_1(u) \sim -\ln u$ 在 $u = 0$ 处存在对数奇异性，但在光学宽度为 $h = \tau / M$ 的均匀子单元上对 $\phi(x')$ 积分时，可利用精确微商恒等式 $\frac{d}{du} E_2(u) = -E_1(u)$（且 $E_2(0) = 1$）彻底消除奇异性：

$$K_{ii} = 1 - E_2\!\left(\frac{h}{2}\right), \qquad K_{ij} = \frac{1}{2}\Big[E_2\!\big(\Sigma_t|x_i - x_j| - \tfrac{h}{2}\big) - E_2\!\big(\Sigma_t|x_i - x_j| + \tfrac{h}{2}\big)\Big] \quad (i \ne j)$$

矩阵 $\mathbf{K}$ 的最大特征值 $\lambda_{\max}(\mathbf{K})$ 即可给出精度达 $10^{-6}$ 的精确单群输运有效增殖因数：

$$k_{\text{eff}}^{\text{exact}} = \frac{\nu\Sigma_f\,\lambda_{\max}}{\Sigma_t - \Sigma_s\,\lambda_{\max}}$$

对于半径为 $R$ 的**裸球**，作变换 $\psi(r) = r\,\phi(r)$ 即可得到精确奇模积分核 $E_1(\Sigma_t|r - r'|) - E_1(\Sigma_t(r + r'))$。

### 输运理论与扩散近似的系统偏差

考察经典的洛斯阿拉莫斯 $c = (\Sigma_s + \nu\Sigma_f)/\Sigma_t = 1.40$ 单群裸平板算例（$\Sigma_t = 1.0\,\text{cm}^{-1}, \Sigma_s = 0.70\,\text{cm}^{-1}, \Sigma_a = 0.30\,\text{cm}^{-1}, \nu\Sigma_f = 0.70\,\text{cm}^{-1}$）：
- **Peierls 精确输运临界厚度**：$L_c = 1.4732\,\text{cm}$（半厚 $a_c = 0.7366\,\text{mfp}$），精确 $k_{\text{exact}} = 1.00000$；
- **经典单群扩散理论**（$B = \pi/(L_c + 2d), D = 1/(3\Sigma_t)$，Milne 外推距离 $d = 0.710446/\Sigma_t$）：给出 $k_{\text{diff}} = 1.01041$ —— 存在 **$+1.04\%$（$+1{,}041\,\text{pcm}$）的系统正偏差**，原因在于该平板仅厚 $1.47$ 个平均自由程，边界附近强烈的角通量各向异性违背了菲克定律；
- **`mclab` 蒙特卡洛求解器（`CriticalitySolver`）**：在 $1\sigma$ 内精确复现输运基准（$k_{\text{comb}} = 1.00160 \pm 0.00221$，偏差仅 $0.72\sigma$）。

---

## 3. `mclab` 已验证解析基准总表

| 基准验证问题 | 精确解析 / Peierls 公式 | 验证判据与结果 |
| :--- | :--- | :--- |
| 纯吸收体窄束透射衰减 | $T(\tau, \mu_0) = e^{-\Sigma_a L / \mu_0}$ | $3\sigma$ 内通过（$N = 15{,}000$） |
| Placzek 首次飞行逃逸概率 | $P_e(\tau) = \dfrac{1 - 2E_3(\tau)}{2\tau}$ | $3\sigma$ 内通过（$N = 15{,}000$） |
| 单群无限介质增殖因数 | $k_\infty = \dfrac{\nu\Sigma_f}{\Sigma_a}$ | $3\sigma$ 内通过（零泄漏） |
| 两群无限介质增殖因数 | $k_\infty = \dfrac{\nu_1\Sigma_{f1}}{\Sigma_{a1}+\Sigma_{1\to 2}} + \dfrac{\Sigma_{1\to 2}}{\Sigma_{a1}+\Sigma_{1\to 2}}\dfrac{\nu_2\Sigma_{f2}}{\Sigma_{a2}}$ | $3\sigma$ 内通过（零泄漏） |
| 单群临界裸平板（$c = 1.40$） | $L_c = 1.4732\,\text{cm} \implies k_{\text{exact}} = 1.0000$ | $3\sigma$ 内通过（$\sim 150\,\text{pcm}$） |
| 单群临界裸球（$c = 1.40$） | $R_c = 1.9854\,\text{cm} \implies k_{\text{exact}} = 1.0000$ | $3\sigma$ 内通过（$\sim 150\,\text{pcm}$） |
| 质心系各向同性散射（$^1\text{H}, ^{12}\text{C}$） | $\mathbb{E}[\mu_L] = \dfrac{2}{3A}$（分别为 $2/3$ 与 $1/18$） | $3.5\sigma$ 内通过（$N = 40{,}000$） |
| 隐式俘获 vs. 纯模拟对比 | $\mathbb{E}[k_{\text{imp}}] = \mathbb{E}[k_{\text{ana}}]$，$\sigma_{\text{imp}} < \sigma_{\text{ana}}$ | 严格无偏降方差验证通过 |
| $\text{B}_4\text{C}$ 控制棒价值 | $\Delta\rho = \dfrac{k_{\text{rod}} - k_{\text{clean}}}{k_{\text{rod}}\,k_{\text{clean}}} < 0$ | 显著负反应性价值（$> 8\sigma$） |

---

## 4. 衔接生产级 OpenMC 与哈尔滨工程大学船用/压水堆研究

**`neutron-montecarlo-lab`** 的软件架构与 **OpenMC** 的概念工作流完全同构（`Material` 材料截面 → `Geometry` 构造实体几何 → `TransportEngine` 输运内核 → `CriticalitySolver` 源迭代临界与香农熵/网格计数），同时剥离了 C++/HDF5 工程黑盒复杂度，使**哈尔滨工程大学**及全球核工程专业学生能够从第一性原理逐行审视每一个输运方程。

从 `mclab` 过渡到生产级 OpenMC / RMC / MCNP 科研计算时，自然延伸的三大核心环节为：
1. 将两群截面替换为**连续能量 ENDF/B-VIII.0 ACE/HDF5 核数据库**，包含未分辨共振概率表以及轻水中束缚氢的热散射律 $S(\alpha, \beta)$；
2. 将蒙卡功率分布计数与**子通道热工水力模型**双向耦合（计及燃料温度多普勒反馈 $T_f$ 与慢化剂密度轴向反馈 $\rho_{\text{H}_2\text{O}}(z)$），服务紧凑型船用压水堆与小型模块化反应堆（SMR）堆芯设计；
3. 耦合**燃耗求解器**（如采用切比雪夫有理近似 CRAM 矩阵指数法求解贝特曼核素嬗变方程），在多年度燃料寿期内精确追踪 $^{135}\text{Xe}$ 中毒、$^{149}\text{Sm}$ 积累与 $^{239}\text{Pu}$ 增殖。
