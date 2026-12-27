# 05 · 降方差方法：隐式俘获与俄罗斯轮盘赌

> *“降方差技术绝不改变物理期望值——它通过重塑随机游走，使每一微秒的 CPU 算力输出最大的统计信息量。”*

## 1. 纯模拟蒙特卡洛（Analog MC）的统计局限

在**纯模拟蒙特卡洛**中，每个中子始终携带单位统计权重 $w = 1$，并严格按照自然界的真实物理概率决定碰撞去向：
- 以概率 $p_s = \Sigma_s / \Sigma_t$ 发生散射；
- 以概率 $p_a = \Sigma_a / \Sigma_t$ 发生吸收（俘获或裂变），并立刻终止该中子历史。

尽管物理图像最为直观，但每当吸收概率较高（例如靠近 $\text{B}_4\text{C}$ 控制棒或热群燃料芯块）或在深穿透屏蔽问题中（$10^6$ 个模拟中子中仅 $1$ 个到达探测器）时，纯模拟追踪的统计方差急剧膨胀。过早被吸收终止的中子在其潜在的后续飞行轨迹上贡献为零信息。

---

## 2. 隐式俘获（存活偏倚，Implicit Capture / Survival Biasing）

**隐式俘获**以**精确解析期望**取代随机的二元吸收判决。每个中子初始统计权重为 $w_0 = 1.0$。每当它在能群 $g$ 发生碰撞时：

1. **确定性计数沉积**：无条件按期望记入本次碰撞的吸收与裂变产生贡献：
   $$\Delta T_{\text{abs}} = w \frac{\Sigma_{a,g}}{\Sigma_{t,g}}, \qquad \Delta T_{\text{prod}} = w \frac{\nu_g \Sigma_{f,g}}{\Sigma_{t,g}}$$
2. **权重存活折减**：不终止该历史，而是将中子权重乘以散射存活概率，并**强制执行一次散射事件**：
   $$w' = w \cdot \frac{\Sigma_{s,g}}{\Sigma_{t,g}} = w\left(1 - \frac{\Sigma_{a,g}}{\Sigma_{t,g}}\right)$$

### 严格无偏性证明

考察携带权重 $w$ 进入碰撞的粒子对总计数的期望贡献：
- 在**纯模拟蒙卡**中，粒子以概率 $p_s = \Sigma_s/\Sigma_t$ 存活并保持权重 $w$，贡献后续期望得分 $V_{\text{after}}$；以概率 $p_a = \Sigma_a/\Sigma_t$ 被吸收（其中以条件概率 $\Sigma_f/\Sigma_a$ 裂变并得分 $\nu$），因此总期望贡献为：
  $$\mathbb{E}[S_{\text{analog}}] = w\left(\frac{\Sigma_a}{\Sigma_t}\cdot\frac{\Sigma_f}{\Sigma_a}\nu + \frac{\Sigma_s}{\Sigma_t} V_{\text{after}}\right) = w\frac{\nu\Sigma_f}{\Sigma_t} + \left(w\frac{\Sigma_s}{\Sigma_t}\right) V_{\text{after}}$$
- 在**隐式俘获**中，碰撞处确定性记入 $w\frac{\nu\Sigma_f}{\Sigma_t}$，随后粒子以新权重 $w' = w\frac{\Sigma_s}{\Sigma_t}$ 继续输运，总期望与纯模拟**完全一致**：$\mathbb{E}[S_{\text{implicit}}] = \mathbb{E}[S_{\text{analog}}]$！

由**全方差公式（Rao–Blackwell 定理）**，以条件期望替代离散随机抽样严格不增大方差：

$$\operatorname{Var}(S_{\text{implicit}}) \le \operatorname{Var}(S_{\text{analog}})$$

![纯模拟蒙卡与隐式俘获的相对误差收敛标度及品质因数 FOM 对比](../assets/figures/03-variance-reduction-fom.svg)

---

## 3. 俄罗斯轮盘赌（Russian Roulette）：无偏历史终止

若缺乏截断终止机制，在无限介质或全反射栅元中采用隐式俘获的中子将永不停止地散射下去，权重呈几何级数衰减（$w_k = \prod_{j=1}^k p_{s,j} \to 0$），将大量 CPU 算力浪费在 $w \sim 10^{-12}$ 的微不足道粒子上。

**俄罗斯轮盘赌**给出了一种**严格无偏**的截断法则：当粒子权重跌破截断阈值 $w_{\text{cut}}$（`mclab/transport.py` 默认为 `0.25`）时，以目标存活权重 $w_{\text{surv}} > w_{\text{cut}}$（默认为 `1.0`）进行公平博弈：

$$p_{\text{surv}} = \frac{w}{w_{\text{surv}}} \in (0, 1)$$

抽取随机数 $\xi \sim \mathcal{U}(0, 1)$：
- 若 $\xi < p_{\text{surv}}$：粒子**存活**，且权重恢复为 $w' = w_{\text{surv}}$；
- 否则：粒子被**终止**（$w' = 0$）。

检验博弈后的权重数学期望：

$$\mathbb{E}[w'] = p_{\text{surv}} \cdot w_{\text{surv}} + (1 - p_{\text{surv}}) \cdot 0 = \frac{w}{w_{\text{surv}}} \cdot w_{\text{surv}} = w$$

权重的期望值被**恒等守恒**，从而在严格限制平均历史步长的同时，保证所有通量计数与裂变源库完全无偏！

---

## 4. 迈向深穿透屏蔽：权窗与粒子分裂

在深穿透辐射屏蔽问题（例如反应堆压力容器外中子注量率剂量分析）中，由于几何与材料衰减高达 $10^8$ 倍，仅靠隐式俘获仍不足够。工业级输运程序通常将隐式俘获与基于伴随确定论求解器（CADIS / FW-CADIS）生成的**权窗（Weight Windows）** $[w_{\min}(\mathbf{r}, E), w_{\max}(\mathbf{r}, E)]$ 联合使用：
- **粒子分裂（$w > w_{\max}$）**：将高权重粒子分裂为 $m = \lceil w / w_{\text{target}} \rceil$ 个完全相同的子粒子，每个携带权重 $w / m$，从而加密重要探测器区域的样本密度；
- **俄罗斯轮盘赌（$w < w_{\min}$）**：在远离探测器的低重要性区域无偏淘汰低权重粒子。

在 `mclab` 中，无论是在 Python 内核还是在线网页仿真器中切换 `implicit_capture=True/False`，都可以直接定量观测隐式俘获带来的方差缩减倍数与品质因数 $\text{FOM} = 1/(R^2 T)$ 的跃升。
