# `neutron-montecarlo-lab`

**纯 Python / NumPy 蒙特卡洛中子输运与 $k$ 特征值临界计算实验平台**

[![单元测试](https://img.shields.io/badge/tests-19%20passed-1F6E5C?style=flat-square)](tests/test_mclab.py)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-123B5D?style=flat-square)](mclab/)
[![在线实验平台](https://img.shields.io/badge/web%20lab-GitHub%20Pages-123B5D?style=flat-square)](https://zephyr-zzf27.github.io/neutron-montecarlo-lab/)
[![MIT 许可](https://img.shields.io/badge/license-MIT-4B5563?style=flat-square)](LICENSE)

[在线二维晶格仿真平台（中文）](https://zephyr-zzf27.github.io/neutron-montecarlo-lab/?lang=zh) · [English README](README.md) · [8 篇中文技术专论 (`notes-zh/`)](notes-zh/) · [English Monographs (`notes/`)](notes/) · [个人学术主页](https://zephyr-zzf27.github.io/?lang=zh)

---

## 项目定位与文献依据

`neutron-montecarlo-lab`（内核包名 `mclab`）是一个基于第一性原理编写的蒙特卡洛中子输运与临界特征值（$k$-eigenvalue）求解平台，配套二维非均匀压水堆（PWR）燃料组件在线交互仿真器与八篇反应堆物理技术专论。全部自由程抽样、解析几何求交、降方差算法、计数统计与解析基准验证均基于 NumPy 与 SciPy 显式实现，无黑盒求解器封装。

算法与验证体系立足以下四部核心文献：

- **E. E. Lewis & W. F. Miller, Jr.**（*Computational Methods of Neutron Transport*, 1984）—— 积分与微分-积分形式玻尔兹曼输运方程、碰撞概率核与临界特征值理论。
- **I. Lux & L. Koblinger**（*Monte Carlo Particle Transport Methods*, 1991）—— 指数自由程抽样、碰撞与径迹长度估计器、隐式俘获（存活偏倚）、俄罗斯轮盘赌及品质因数（FOM）分析。
- **A. Sood, R. A. Forster & D. K. Parsons**（*Analytical Benchmark Test Set for Criticality Code Verification*, 洛斯阿拉莫斯国家实验室报告 LA-13511, 2003）—— 单群各向同性裸平板与裸球精确临界输运解析基准。
- **P. K. Romano et al.**（*OpenMC: A State-of-the-Art Monte Carlo Code for Research and Development*, *Ann. Nucl. Energy* 82, 2015）—— 构造实体几何（CSG）晶格光线追踪、源迭代临界循环、香农熵源收敛诊断及空间网格计数框架。

作者：**张泽峰（Zefeng Zhang · `Zephyr-zzf27`）**，**哈尔滨工程大学**核科学与技术学院**核工程与核技术专业（2025 级）**本科生。

---

## 七仓库闭环计算体系位置（04 / 07）

本仓库为核工程七仓库开源计算闭环体系中的**第 04 个模块**，串联数理基础、核数据、确定论反应堆物理、蒙卡中子输运、堆芯热工水力、辐射屏蔽与多物理场堆芯控制：

```text
01 mathematical-physics-map ──▶ 02 nuclear-physics-data ──▶ 03 reactor-physics-atlas
                                                                      │
                                                                      ▼
07 reactor-multiphysics-control ◀── 06 radiation-shielding-kit ◀── 05 pwr-thermohydraulics-sim ◀── 04 neutron-montecarlo-lab
```

| 序号 | 仓库 | 闭环衔接说明 |
| :---: | :--- | :--- |
| `01` | [`mathematical-physics-map`](https://github.com/Zephyr-zzf27/mathematical-physics-map) | 概率测度、线性算子与数值分析基础，为蒙特卡洛抽样、中心极限定理误差估计与幂法源迭代提供数学支撑。 |
| `02` | [`nuclear-physics-data`](https://github.com/Zephyr-zzf27/nuclear-physics-data) | AME2020 核结合能、截面共振与裂变/衰变核数据，为多群宏观截面参数化提供物理基准。 |
| `03` | [`reactor-physics-atlas`](https://github.com/Zephyr-zzf27/reactor-physics-atlas) | 确定论多群扩散理论、中子慢化与临界方程；本仓库将其推广至不依赖菲克定律的精确随机玻尔兹曼输运。 |
| **`04`** | **`neutron-montecarlo-lab`** *（本仓库）* | 精确 CSG 光线追踪蒙卡输运、LA-13511 解析临界验证、隐式俘获降方差、香农熵源平稳性诊断与二维栅元功率分布计数。 |
| `05` | [`pwr-thermohydraulics-sim`](https://github.com/Zephyr-zzf27/pwr-thermohydraulics-sim) | 下游热工水力子通道求解器，读取径向/轴向裂变功率分布与功率峰因子（$F_Q$），计算冷却剂焓升、芯块温度场及偏离泡核沸腾比（DNBR）。 |
| `06` | [`radiation-shielding-kit`](https://github.com/Zephyr-zzf27/radiation-shielding-kit) | 堆外 $\gamma$/中子衰减、点核积分积累因子与多层复合屏蔽剂量分析，衔接深穿透输运问题。 |
| `07` | [`reactor-multiphysics-control`](https://github.com/Zephyr-zzf27/reactor-multiphysics-control) | 核-热双向反馈耦合、氙振荡空间控制与闭环堆芯功率调节，完成反应堆物理至系统控制的工程闭环。 |

---

## 核心架构

### 1. Python / NumPy 蒙特卡洛内核（`mclab/`）

- **多群核截面库（`mclab/materials.py`）**：提供单群解析基准及两群压水堆宏观截面（$\Sigma_t, \Sigma_s, \Sigma_a, \Sigma_f, \nu, \chi, \Sigma_{1\to 2}$），涵盖 $2.0\%\text{–}5.0\%$ $^{235}\text{U}$ 富集度 $\text{UO}_2$ 燃料、密度连续参数化轻水慢化剂 $\text{H}_2\text{O}$、$\text{B}_4\text{C}$ 控制棒、锆-4 包壳及 304 不锈钢反射层。
- **构造实体几何（`mclab/geometry.py`）**：零阶梯近似的解析求交光线追踪，支持一维多层平板、同心裸球/带反射层球体及二维非均匀 $N\times N$ 压水堆栅元晶格（支持真空与镜面反射边界条件）。
- **随机输运引擎（`mclab/transport.py`）**：精确指数自由程抽样 $s = -\ln(\xi)/\Sigma_t$、质心系各向同性弹性散射运动学（$\mathbb{E}[\mu_L] = 2/(3A)$）、纯模拟吸收与隐式俘获（$w' = w\,\Sigma_s/\Sigma_t$）配合无偏俄罗斯轮盘赌，同步统计模拟、碰撞与径迹长度估计器。
- **源迭代临界求解与诊断（`mclab/criticality.py`）**：支持非活跃代/活跃代划分、协方差最小方差联合 $k_{\text{comb}}$ 估计、裂变源香农熵 $H_{\text{src}} = -\sum_j p_j \log_2 p_j$、蒙卡品质因数 $\text{FOM} = 1/(R^2 T)$ 及二维空间网格通量/裂变率计数。
- **解析与积分输运基准（`mclab/benchmarks.py`）**：基于 SciPy 指数积分 $E_2 / E_3$ 构造的无奇点 Peierls 积分输运碰撞概率（CPM）精确求解器、Beer–Lambert 射线透射及 Placzek 首次飞行逃逸概率基准。

### 2. 二维非均匀 PWR 晶格网页实验平台（`docs/`）

- 基于三群二维 CSG 蒙卡内核实时模拟 **7×7 非均匀 PWR 燃料组件**（栅距 $p = 1.26\,\text{cm}$，尺寸 $8.82 \times 8.82\,\text{cm}^2$），支持直接点击栅元插拔 $\text{B}_4\text{C}$ 控制棒，并实时调节 $^{235}\text{U}$ 富集度、$\text{H}_2\text{O}$ 密度、隐式俘获开关及有限边界泄漏。
- 纸质档案风格（默认浅色）画布同步展示快、超热、热三群中子径迹与 $21\times 21$ 裂变功率密度叠加层，配合实时更新的 $k_{\text{eff}} \pm \sigma$ 与香农熵 $H_{\text{src}}$ 收敛曲线。
- 内置离线 **KaTeX + Marked** 渲染引擎浏览全部 8 篇技术专论，支持中英文切换及浅色/深色档案主题。

---

## LA-13511 与输运基准验证结果

`assets/figures/` 下全部 5 张浅色出版级矢量 SVG 图件均由 `py -3.10 scripts/generate_figures.py` 运行真实 `mclab` 蒙特卡洛模拟直接生成：

| 验证算例 | 精确解析 / 参考解 | `mclab` 蒙卡实测结果 | 验证结论 |
| :--- | :--- | :--- | :--- |
| **LA-13511 单群临界裸平板**（$c = 1.40, \Sigma_t = 1.0\,\text{cm}^{-1}$） | Peierls 精确解 $L_c = 1.4732\,\text{cm}$，$k_{\text{exact}} = 1.00000$（扩散解 $k_{\text{diff}} = 1.0104$） | $k_{\text{comb}} = 1.00160 \pm 0.00221$（$\text{FOM} = 6.52 \times 10^4\,\text{s}^{-1}$） | 通过（$0.72\sigma$） |
| **LA-13511 单群临界裸球**（$c = 1.40, \Sigma_t = 1.0\,\text{cm}^{-1}$） | Peierls 精确解 $R_c = 1.9854\,\text{cm}$，$k_{\text{exact}} = 1.00000$ | 单元测试在 $3\sigma$ 内收敛至 $1.00000$（`tests/test_mclab.py`） | 通过（$< 3\sigma$） |
| **隐式俘获 + 俄罗斯轮盘赌**（$N = 8{,}000, w_{\text{cut}} = 0.20$） | 无偏性 $\mathbb{E}[k_{\text{imp}}] = \mathbb{E}[k_{\text{ana}}]$，$\sigma \propto N^{-1/2}$ | **方差降低 $2.25\times$**（$\text{FOM}: 7.82 \times 10^4 \to 1.04 \times 10^5\,\text{s}^{-1}$） | 通过（无偏） |
| **香农熵源分布收敛测试**（7×7 PWR，单角点源冷启动） | 理论上限 $H_{\max} = \log_2(44) = 5.459\,\text{bits}$ | 由 $H_0 = 0.000$ 收敛至 $H_{\text{stat}} = 5.371 \pm 0.014\,\text{bits}$ | 通过（平稳） |
| **7×7 非均匀 PWR 燃料组件**（5 根 $\text{B}_4\text{C}$ 棒，$21\times 21$ 网格） | 吸收体处热通量凹陷与径向功率峰 | $k_{\text{eff}} = 0.94116 \pm 0.00313$，$F_Q = 1.15$ | 通过 |
| **自动化物理验证单元测试**（`tests/test_mclab.py`） | 19 项核物理与统计独立测试 | **19 / 19 全部通过**（`OK`） | 通过 |

<p align="center">
  <img src="assets/figures/01-keff-convergence.svg" alt="LA-13511 临界裸平板 k_eff 收敛曲线" width="49%" />
  <img src="assets/figures/02-shannon-entropy.svg" alt="7x7 PWR 组件香农熵源收敛曲线" width="49%" />
</p>
<p align="center">
  <img src="assets/figures/03-variance-reduction-fom.svg" alt="隐式俘获与模拟蒙卡误差标度及 FOM 对比" width="49%" />
  <img src="assets/figures/04-2d-pin-lattice-tracks.svg" alt="二维 PWR 栅元晶格中子径迹图" width="49%" />
</p>
<p align="center">
  <img src="assets/figures/05-flux-mesh-heatmap.svg" alt="二维空间网格热中子通量与裂变功率密度分布图" width="76%" />
</p>

---

## 快速开始

```bash
# 1. 运行全部 19 项蒙特卡洛物理验证单元测试（需 Python 3.10+、numpy、scipy）
python -m unittest discover -s tests -v

# 2. 运行蒙卡仿真并重新导出 5 张矢量 SVG 科学图件
python scripts/generate_figures.py

# 3. 打包离线 GitHub Pages 静态交互网站
node build.mjs
```

---

## 中文技术专论索引（`notes-zh/`，英文版见 `notes/`）

1. [01 · 蒙特卡洛基础与随机中子输运](notes-zh/01-monte-carlo-foundations.md)
2. [02 · 弹性散射运动学与中子慢化](notes-zh/02-collision-kinematics.md)
3. [03 · 临界计算与源迭代法（$k$ 特征值）](notes-zh/03-criticality-power-iteration.md)
4. [04 · 香农熵与裂变源收敛诊断](notes-zh/04-shannon-entropy-diagnostics.md)
5. [05 · 降方差方法：隐式俘获与俄罗斯轮盘赌](notes-zh/05-variance-reduction.md)
6. [06 · 构造实体几何光线追踪与非均匀栅元晶格](notes-zh/06-ray-tracing-and-lattices.md)
7. [07 · 通量计数器、估计器与联合方差最小化](notes-zh/07-tallies-and-estimators.md)
8. [08 · 解析基准验证与 OpenMC 方法论](notes-zh/08-benchmarks-and-validation.md)

---

## 参考文献

1. E. E. Lewis and W. F. Miller, Jr., *Computational Methods of Neutron Transport*, John Wiley & Sons, New York, 1984 (reprinted by American Nuclear Society, 1993).
2. I. Lux and L. Koblinger, *Monte Carlo Particle Transport Methods: Neutron and Photon Calculations*, CRC Press, Boca Raton, FL, 1991.
3. A. Sood, R. A. Forster, and D. K. Parsons, "Analytical Benchmark Test Set for Criticality Code Verification," *Progress in Nuclear Energy*, 42(1), 55–106, 2003 (Los Alamos National Laboratory Report LA-13511).
4. P. K. Romano, N. E. Horelik, B. R. Herman, A. G. Nelson, B. Forget, and K. Smith, "OpenMC: A State-of-the-Art Monte Carlo Code for Research and Development," *Annals of Nuclear Energy*, 82, 90–97, 2015.

---

## 许可协议与作者

本项目采用 [MIT 许可协议](LICENSE) 开源，© 2026 **张泽峰（Zefeng Zhang · [`Zephyr-zzf27`](https://github.com/Zephyr-zzf27)）**，哈尔滨工程大学核科学与技术学院。
