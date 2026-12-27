# 02 · 弹性散射运动学与中子慢化

> *“为何轻水（$\text{H}_2\text{O}$）只需约 18 次碰撞即可将裂变快中子慢化至热能区，而重核 $^{238}\text{U}$ 却需要超过 2,100 次碰撞。”*

## 1. 质心系（CM）与实验室系（Lab）变换

考虑质量为 $m_n \approx 1\,\text{u}$、实验室速度为 $\mathbf{v}_1$（动能为 $E$）的快中子，与静止靶核（原子质量数 $A = M / m_n$）发生**经典弹性台球碰撞**。

在以速度 $\mathbf{V}_{\text{CM}} = \frac{1}{A + 1}\mathbf{v}_1$ 运动的**质心坐标系（CM）**中：
- 入射中子在质心系中的速率：$v_{c,1} = \frac{A}{A + 1} v_1$
- 靶核在质心系中的速率：$V_{c,1} = \frac{1}{A + 1} v_1$

由于弹性散射同时守恒动能与动量，碰撞后中子在质心系中的速率保持不变（$v_{c,2} = v_{c,1}$）。对于能量低于约 $1\,\text{MeV}$ 的 $s$ 波散射，质心系散射角 $\theta_c$ 呈**严格各向同性分布**：

$$p(\mu_c) = \frac{1}{2}, \qquad \mu_c = \cos\theta_c \in [-1, 1]$$

---

## 2. 精确能量损失与碰撞参数 $\alpha$

将散射后的质心系速度反变换回实验室坐标系（$\mathbf{v}_2 = \mathbf{v}_{c,2} + \mathbf{V}_{\text{CM}}$），即可得到碰撞前后中子能量的精确比值：

$$\frac{E'}{E} = \frac{A^2 + 2A\mu_c + 1}{(A + 1)^2} = \frac{(1 + \alpha) + (1 - \alpha)\mu_c}{2}$$

其中经典的**最大能量损失系数（碰撞参数）$\alpha$** 定义为：

$$\alpha = \left(\frac{A - 1}{A + 1}\right)^2$$

由此可见，单次各向同性弹性散射会使出射中子能量均匀分布在区间 $[\alpha E, E]$ 内：
- **氢核（$^1\text{H}, A = 1$）**：$\alpha = 0$ —— 对心碰撞（$\mu_c = -1$）在单次碰撞中即可将**100% 的中子动能**全部传递给质子。
- **氧核（$^{16}\text{O}, A = 16$）**：$\alpha = (15/17)^2 = 0.7785$ —— 单次碰撞最大能量损失仅为 $22.1\%$。
- **铀-238（$^{238}\text{U}, A = 238$）**：$\alpha = (237/239)^2 = 0.9833$ —— 每次弹性散射最多仅损失 $1.67\%$ 的动能。

---

## 3. 实验室散射角与前向散射偏倚 $\bar{\mu}_0 = \frac{2}{3A}$

将质心系散射角余弦 $\mu_c$ 变换为实验室系散射角余弦 $\mu_L = \cos\theta_L$，可得 `mclab/transport.py` 所采用的精确闭式运动学恒等式：

$$\mu_L = \frac{1 + A\mu_c}{\sqrt{1 + 2A\mu_c + A^2}}$$

结合质心系各向同性概率密度 $p(\mu_c) = \frac{1}{2}$ 积分，即可推导出著名的**实验室系平均散射角余弦**：

$$\bar{\mu}_0 = \mathbb{E}[\mu_L] = \frac{1}{2}\int_{-1}^{1} \frac{1 + A\mu_c}{\sqrt{1 + 2A\mu_c + A^2}}\,d\mu_c = \frac{2}{3A}$$

对于氢核（$A = 1$），该结果展现出极具特征的物理规律：
$$\mu_L = \sqrt{\frac{1 + \mu_c}{2}} \ge 0, \qquad \bar{\mu}_0 = \frac{2}{3}$$

即中子与自由质子弹性碰撞后在实验室系中**不可能发生背向散射（$\theta_L \le 90^\circ$）**！这种强烈的前向散射各向异性显著增大了轻水堆中的输运平均自由程 $\lambda_{\text{tr}} = \frac{1}{\Sigma_t - \bar{\mu}_0 \Sigma_s}$。`mclab` 通过精确的质心系各向同性运动学进行抽样，彻底避免了截断 $P_1$ 线性各向异性近似在 $\bar{\mu}_0 > 1/3$ 时出现负概率密度的非物理缺陷。

---

## 4. 对数能降（勒）与平均对数能降 $\xi$

定义**中子勒（lethargy）** $u = \ln(E_0 / E)$（通常取裂变参考能量 $E_0 = 2\,\text{MeV}$），则单次弹性碰撞的**平均对数能降 $\xi$** 为：

$$\xi = \mathbb{E}\left[\ln\frac{E}{E'}\right] = 1 + \frac{\alpha}{1 - \alpha}\ln\alpha = 1 - \frac{(A - 1)^2}{2A}\ln\left(\frac{A + 1}{A - 1}\right)$$

将裂变快中子从 $E_0 = 2\,\text{MeV}$ 慢化至热中子能量 $E_{\text{th}} = 0.0253\,\text{eV}$ 需要总勒增量 $\Delta u = \ln(2\times 10^6 / 0.0253) \approx 18.2$，因此平均慢化碰撞次数约为 $N_{\text{coll}} \approx \Delta u / \xi$：

| 核素 / 慢化剂 | 质量数 $A$ | $\alpha = \left(\frac{A-1}{A+1}\right)^2$ | $\bar{\mu}_0 = \frac{2}{3A}$ | 平均对数能降 $\xi$ | 慢化碰撞次数（$2\,\text{MeV} \to 0.025\,\text{eV}$） |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $^1\text{H}$（氢） | 1 | $0.0000$ | $0.6667$ | $1.0000$ | $\approx 18$ |
| $^2\text{D}$（氘） | 2 | $0.1111$ | $0.3333$ | $0.7253$ | $\approx 25$ |
| $\text{H}_2\text{O}$（轻水） | $A_{\text{eff}} \approx 1.8$ | — | $\approx 0.37$ | $0.920$ | $\approx 20$ |
| $^{12}\text{C}$（石墨） | 12 | $0.7160$ | $0.0556$ | $0.1578$ | $\approx 115$ |
| $^{16}\text{O}$（氧） | 16 | $0.7785$ | $0.0417$ | $0.1200$ | $\approx 152$ |
| $^{238}\text{U}$（铀-238） | 238 | $0.9833$ | $0.0028$ | $0.0084$ | $\approx 2{,}170$ |

---

## 5. 三维 Rodrigues / 欧拉方向旋转公式

抽样获得实验室系散射角余弦 $\mu_L$ 与均匀方位角 $\phi = 2\pi\xi \in [0, 2\pi)$ 后，需将入射单位方向矢量 $\boldsymbol{\Omega} = (u, v, w)$ 旋转至出射单位方向 $\boldsymbol{\Omega}' = (u', v', w')$：

$$\begin{aligned}
u' &= \mu_L u + \frac{\sqrt{1 - \mu_L^2}}{\sqrt{1 - w^2}}\left(u w \cos\phi - v \sin\phi\right) \\
v' &= \mu_L v + \frac{\sqrt{1 - \mu_L^2}}{\sqrt{1 - w^2}}\left(v w \cos\phi + u \sin\phi\right) \\
w' &= \mu_L w - \sqrt{1 - \mu_L^2}\sqrt{1 - w^2}\cos\phi
\end{aligned}$$

当入射方向趋近极点奇异区 $|w| \to 1$ 时，`mclab/transport.py` 自动平滑切换至精确极轴分支：
$$u' = \sqrt{1 - \mu_L^2}\cos\phi, \qquad v' = \sqrt{1 - \mu_L^2}\sin\phi, \qquad w' = \operatorname{sgn}(w)\,\mu_L$$

该实现确保 $\|\boldsymbol{\Omega}'\|_2 = 1$ 与 $\boldsymbol{\Omega} \cdot \boldsymbol{\Omega}' = \mu_L$ 均保持在双精度机器精度（$10^{-15}$）以内，并已由 `tests/test_mclab.py` 单元测试严格验证。
