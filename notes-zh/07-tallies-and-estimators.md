# 07 · 通量计数器、估计器与联合方差最小化

> *“每一段直线飞行径迹与每一次核碰撞都蕴含关于中子通量的独立统计证据——将二者最优联合可以零额外算力代价压低方差。”*

## 1. 三类经典通量与 $k_{\text{eff}}$ 估计器

设 $V$ 为任意计数体积（整个堆芯或单个空间网格单元 $j$），关注的反应率为 $R_x = \int_V \Sigma_x(\mathbf{r})\,\phi(\mathbf{r})\,dV$（例如裂变中子产生率 $\nu\Sigma_f\phi$）。蒙特卡洛输运提供三种数学期望严格相等、但统计方差特征迥异的估计器：

### 1.1 模拟（吸收/裂变）估计器（Analog Estimator）

**仅当**中子在体积 $V$ 内发生真实裂变事件时才记分：

$$\hat{k}_{\text{analog}} = \frac{1}{N} \sum_{i \in \text{fissions}} w_i\,\nu_{g_i}$$

- **优点**：每次飞行无额外算术开销，物理含义直观明了；
- **缺点**：方差最大；对经历多次散射后泄漏的中子记分为零，且无法在启用隐式俘获抑制吸收时直接使用。

### 1.2 碰撞估计器（Collision Estimator）

由于碰撞密度 $\Psi(\mathbf{r}, E) = \Sigma_t(\mathbf{r}, E)\,\phi(\mathbf{r}, E)$，标通量满足 $\phi = \Psi / \Sigma_t$。因此**每一次碰撞**（无论是散射、俘获还是裂变）均可贡献无偏得分：

$$\hat{\phi}_{\text{col}} = \frac{1}{N V} \sum_{c \in V} \frac{w_c}{\Sigma_{t,g_c}}, \qquad \hat{k}_{\text{col}} = \frac{1}{N} \sum_{c} w_c\,\frac{\nu_{g_c}\Sigma_{f,g_c}}{\Sigma_{t,g_c}}$$

- **优点**：与隐式俘获无缝兼容，在光学厚度大的区域方差显著低于模拟估计器；
- **缺点**：在光学极薄区域（如薄壁包壳或细密空间网格）中，许多中子径直穿透而不发生碰撞，仍会出现大量零记分。

### 1.3 径迹长度估计器（Track-Length Estimator）

中子标通量 $\phi(\mathbf{r})$ 在物理上严格等于**单位体积、单位时间内所有中子走过的总径迹长度**！因此，中子在体积 $V$ 内的**每一段长度为 $d_\ell$ 的飞行径迹**——即便未发生任何碰撞——均贡献无偏得分：

$$\hat{\phi}_{\text{tl}} = \frac{1}{N V} \sum_{\ell \in V} w_\ell\,d_\ell, \qquad \hat{k}_{\text{tl}} = \frac{1}{N} \sum_{\ell} w_\ell\,d_\ell\,\nu_{g_\ell}\Sigma_{f,g_\ell}$$

- **优点**：在光学薄区、细粒度空间网格与二维栅元功率分布计数中表现卓越，只要径迹穿过网格便产生非零贡献；
- **缺点**：在光学极厚、强吸收弱散射介质中，径迹极短，其方差有时会略大于碰撞估计器。

![7×7 压水堆组件二维空间网格热中子通量与裂变功率密度热图](../assets/figures/05-flux-mesh-heatmap.svg)

---

## 2. 最小方差联合 $k_{\text{eff}}$ 估计器（Halperin / OpenMC 方法）

由于 $\hat{k}_{\text{col}}$ 与 $\hat{k}_{\text{tl}}$ 是同一个精确本征值 $k_{\text{eff}}$ 的两个无偏估计量，且其代际样本相关系数 $\rho < 1$，因此它们的任意凸线性组合 $\hat{k}_{\text{comb}} = w_c \hat{k}_{\text{col}} + w_t \hat{k}_{\text{tl}}$（$w_c + w_t = 1$）同样严格无偏！

记活跃代上的 $2\times 2$ 样本协方差矩阵为：

$$\mathbf{C} = \begin{pmatrix} s_c^2 & s_{ct} \\ s_{ct} & s_t^2 \end{pmatrix}$$

在约束 $\mathbf{1}^T \mathbf{w} = 1$ 下用拉格朗日乘子法极小化二次型 $\mathbf{w}^T \mathbf{C} \mathbf{w}$，即得 `mclab/criticality.py`（`combine_estimators`）实现的最优权重与最小方差联合估计器：

$$w_c^* = \frac{s_t^2 - s_{ct}}{s_c^2 + s_t^2 - 2 s_{ct}}, \qquad w_t^* = 1 - w_c^*$$

$$\hat{k}_{\text{comb}} = w_c^*\,\bar{k}_{\text{col}} + w_t^*\,\bar{k}_{\text{tl}}, \qquad \sigma_{\text{comb}} = \sqrt{\frac{w_c^{*2} s_c^2 + w_t^{*2} s_t^2 + 2 w_c^* w_t^* s_{ct}}{M_{\text{act}}}}$$

渐近意义下恒成立如下方差压缩不等式：

$$\sigma_{\text{comb}} \le \min(\sigma_{\text{col}}, \sigma_{\text{tl}})$$

---

## 3. 空间网格计数与径向功率峰因子 $F_Q$

在反应堆堆芯热工水力与安全分析中，热管段安全裕度（偏离泡核沸腾比 DNBR 与燃料芯块最高中心温度）直接取决于**二维径向燃料棒功率峰因子**：

$$F_Q^{\text{2D}} = \frac{\max_{p \in \text{fuel}} P_p}{\frac{1}{N_{\text{fuel}}}\sum_{p \in \text{fuel}} P_p}, \qquad P_p = \int_{V_p} \left(\Sigma_{f,1}\phi_1 + \Sigma_{f,2}\phi_2\right)\,dV$$

如上图所示，向 $7\times 7$ 压水堆组件插入五根 $\text{B}_4\text{C}$ 控制棒后，每根吸收体周围都会形成深邃的热中子通量凹陷（$\phi_2 \to 0$），迫使功率向外围未插棒的 $\text{UO}_2$ 燃料棒倾斜，从而使 $F_Q^{\text{2D}}$ 显著高于 $1.0$——这正是实际商用压水堆精心设计控制棒组提插程序与可燃毒物（$\text{Gd}_2\text{O}_3$ / $\text{ZrB}_2$）布置方案的核心物理动因。
