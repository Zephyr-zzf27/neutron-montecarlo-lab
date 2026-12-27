# 03 · 临界计算与源迭代法（$k$ 特征值方法）

> *“在自持链式裂变反应中，裂变位点的空间分布并非预先给定，而是裂变输运算子的基波本征函数。”*

## 1. $k$ 特征值算子方程

将输运方程中的迁移、碰撞与散射项合并记为算子 $\mathcal{L}$，裂变产生项记为算子 $\mathcal{F}$，稳态临界中子输运方程可写为广义本征值问题：

$$\mathcal{L}\psi = \frac{1}{k}\mathcal{F}\psi \quad \Longleftrightarrow \quad S(\mathbf{r}) = \frac{1}{k}\int_V H(\mathbf{r} \leftarrow \mathbf{r}')\,S(\mathbf{r}')\,d\mathbf{r}'$$

其中 $S(\mathbf{r}) = \int_0^\infty \nu\Sigma_f(\mathbf{r}, E)\phi(\mathbf{r}, E)\,dE$ 为裂变中子源密度，$H(\mathbf{r} \leftarrow \mathbf{r}')$ 为**裂变格林核（fission matrix kernel）**，表示在 $\mathbf{r}'$ 处发射一个裂变中子后，在 $\mathbf{r}$ 处单位体积内产生的下一代裂变中子期望数。

根据正紧算子的 **Krein–Rutman（Perron–Frobenius）定理**，存在唯一的最大正实本征值 $k_0 = k_{\text{eff}} > |k_1| \ge |k_2| \ge \dots$，且其对应的基波裂变源本征模 $S_0(\mathbf{r}) \ge 0$ 在整个增殖区内处处非负。

---

## 2. 随机幂迭代（裂变源迭代法）

**OpenMC**、**MCNP** 以及 **`mclab`** 等蒙特卡洛临界程序均通过离散代数（循环）$m = 0, 1, \dots, M_{\text{inact}} + M_{\text{act}} - 1$ 上的**随机源迭代法（stochastic power iteration）**求解 $(k_0, S_0)$：

1. **初始化（$m = 0$）**：在燃料区内抽取 $N$ 个初始裂变源位置 $\{\mathbf{r}_i^{(0)}\}_{i=1}^N$（均匀分布或集中点源测试），并设初始猜测值 $k^{(0)} = 1.0$。
2. **中子输运与裂变源存储**：逐一追踪每个中子 $i$ 直至终止（边界泄漏、俘获、裂变或俄罗斯轮盘赌淘汰）。每当在可裂变区内发生碰撞时，按随机取整规则向下一代裂变源库（fission bank）存入 $n_{\text{bank}}$ 个子代裂变位点：
   $$n_{\text{bank}} = \left\lfloor \frac{w \cdot \nu_g \Sigma_{f,g} / \Sigma_{t,g}}{k^{(m)}} + \xi \right\rfloor, \qquad \xi \sim \mathcal{U}(0, 1)$$
   由于 $\mathbb{E}[\lfloor E + \xi \rfloor] = E$，这种随机取整严格无偏，同时使裂变源库总规模稳定维持在 $N$ 附近。
3. **本征值更新**：综合碰撞、径迹长度与模拟估计器计算本代有效增殖因数 $k^{(m+1)}$（参见专论 07）。
4. **源库重抽样归一化**：从子代裂变源库中精确重抽样 $N$ 个位点作为第 $m+1$ 代的初始源，保持每代粒子数恒定为 $N$，防止 $k_{\text{eff}} > 1$ 时粒子数指数爆炸或 $k_{\text{eff}} < 1$ 时粒子数迅速消亡。

![LA-13511 单群临界裸平板基准的 k_eff 源迭代收敛曲线](../assets/figures/01-keff-convergence.svg)

---

## 3. 优势比（Dominance Ratio）与非活跃代的必要性

将任意初始裂变源猜测 $S^{(0)}(\mathbf{r})$ 按裂变算子 $\mathcal{H}$ 的本征函数系展开：

$$S^{(0)}(\mathbf{r}) = c_0 S_0(\mathbf{r}) + c_1 S_1(\mathbf{r}) + c_2 S_2(\mathbf{r}) + \cdots$$

经过 $m$ 步精确幂迭代后，归一化裂变源演化为：

$$S^{(m)}(\mathbf{r}) \propto S_0(\mathbf{r}) + \frac{c_1}{c_0}\left(\frac{k_1}{k_0}\right)^m S_1(\mathbf{r}) + \frac{c_2}{c_0}\left(\frac{k_2}{k_0}\right)^m S_2(\mathbf{r}) + \cdots$$

高阶谐波误差的衰减速率完全由**优势比（Dominance Ratio, DR）**决定：

$$\text{DR} = \frac{|k_1|}{k_0} \in [0, 1)$$

- **紧凑小尺寸系统**（裸球、小型组件）：$\text{DR} \approx 0.3\text{--}0.6$，高阶谐波在 $5\text{--}15$ 个非活跃代内即可迅速衰减。
- **大型商用压水堆堆芯**（如 $3.66\,\text{m}$ 高堆芯，上下端耦合较弱）：$\text{DR} \approx 0.95\text{--}0.99$，常需要 $50\text{--}200$ 甚至更多非活跃代才能使裂变源达到平稳！

若在 $(k_1 / k_0)^m$ 充分衰减之前即开启活跃代计数，$k_{\text{eff}}$ 与局部燃料棒功率峰因子都将受到系统性的**源收敛偏差**污染。因此，`CriticalitySolver` 会丢弃前 $M_{\text{inact}}$ 个非活跃代，仅在后 $M_{\text{act}}$ 个活跃代内统计 $k_{\text{eff}}$ 与二维空间通量/裂变率网格计数。

---

## 4. 代际自相关与表观方差、真实方差之差

由于第 $m+1$ 代裂变源直接抽样自第 $m$ 代裂变源库，相邻活跃代的 $k^{(m)}$ 序列存在正滞后自相关 $\rho_\ell \propto \text{DR}^\ell$：

$$\operatorname{Var}_{\text{true}}(\bar{k}) = \frac{\sigma_k^2}{M_{\text{act}}}\left[1 + 2\sum_{\ell=1}^{M_{\text{act}}-1}\left(1 - \frac{\ell}{M_{\text{act}}}\right)\rho_\ell\right]$$

在高优势比的大型堆芯中，忽略代际自相关的朴素样本方差可能将真实标准误差低估 $2\text{--}5$ 倍。依据 Ueki、Brown 与 OpenMC 工程最佳实践，应严格遵守：
1. 每代粒子数应足够大（$N \ge 1{,}000\text{--}10{,}000$），以抑制 $O(1/N)$ 量级的裂变源有限样本偏差；
2. 借助**香农熵 $H_{\text{src}}$**（专论 04）实时监测裂变源空间平稳性，确保源分布收敛后再开启活跃代计数；
3. 联合相关系数小于 1 的多种估计器（碰撞 + 径迹长度），在不增加历史数的前提下压低单代方差。
