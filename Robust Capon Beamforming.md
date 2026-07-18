# 文献框架总结

## 摘要
标准 Capon 波束形成器在已知确切导向矢量时具有高分辨率和优良的干扰抑制能力，但当导向矢量存在误差时性能会严重下降。本文提出一种鲁棒 Capon 波束形成器（RCB），适用于导向矢量不确定的情况。RCB 无法用闭式表达，但可通过半定规划等方法高效求解。数值算例验证了其优越性能。

## 一、引言与预备知识

### 1. 信号模型
- 阵列协方差矩阵模型：

$$
\mathbf{R} = \sigma_0^2\mathbf{a}(\theta_0)\mathbf{a}^* (\theta_0) + \sum_{k=1}^{K}\sigma_k^2\mathbf{a}(\theta_k)\mathbf{a}^* (\theta_k) + \mathbf{Q}
$$

其中第一项为期望信号（SOI），后续为干扰，$\mathbf{Q}$ 为噪声协方差矩阵。

- 为简化数值示例，常取 $\mathbf{Q} = \sigma^2\mathbf{I}$，导向矢量采用均匀线阵形式（半波长间距）：

$$
\mathbf{a}(\theta) = \left[1, e^{-j\pi \sin\theta}, \ldots, e^{-j\pi (M-1)\sin\theta}\right]^T
$$

### 2. 导向矢量的不确定性描述
- 假设导向矢量属于一个已知的椭球不确定集：

$$
(\mathbf{a}(\theta_0) - \bar{\mathbf{a}})^* \mathbf{C}^{-1} (\mathbf{a}(\theta_0) - \bar{\mathbf{a}}) \leq 1
$$

其中 $\bar{\mathbf{a}}$ 和正定矩阵 $\mathbf{C}$ 已知。

- 在数值示例中，常简化为球形约束：

$$
\|\mathbf{a}(\theta_0) - \bar{\mathbf{a}}\|^2 \leq \epsilon, \quad \bar{\mathbf{a}} = \mathbf{a}(\theta_0+\Delta)
$$

- 当不确定集在某些维度上"扁平"时，需特殊处理（本文未展开，参见文献[5]）。

## 二、鲁棒 Capon 波束形成方法

### 1. 标准 Capon 波束形成器（SCB）的等价形式
- SCB 求解权重向量 $\mathbf{w}_0$ 使输出功率最小，并满足 $\mathbf{w}^*\mathbf{a}(\theta_0)=1$。
- 其 SOI 功率估计为：

$$
\hat{\sigma}_0^2 = \frac{1}{\mathbf{a}^*(\theta_0)\mathbf{R}^{-1}\mathbf{a}(\theta_0)}
$$

- 该估计等价于求解以下优化问题：

$$
\max_{\sigma^2} \sigma^2 \quad \text{subject to} \quad \mathbf{R} - \sigma^2 \mathbf{a}(\theta_0)\mathbf{a}^*(\theta_0) \succeq 0
$$

即从协方差矩阵中拟合出最大的可能 SOI 分量。

### 2. 鲁棒化问题（RCB）
- 当导向矢量未知但属于椭球集时，直接扩展上述拟合问题为：

$$
\max_{\sigma^2,\mathbf{a}} \sigma^2 \quad \text{subject to} \quad \mathbf{R} - \sigma^2 \mathbf{a}\mathbf{a}^* \succeq 0, \quad (\mathbf{a} - \bar{\mathbf{a}})^*\mathbf{C}^{-1}(\mathbf{a} - \bar{\mathbf{a}}) \leq 1
$$

### 3. 缩放模糊性及校正
- 上述问题存在缩放模糊：$(\sigma^2,\mathbf{a})$ 与 $(\sigma^2/\alpha,\sqrt{\alpha}\mathbf{a})$ 给出相同乘积项，导致 $\sigma^2$ 可能被高估。
- 校正方法：利用真实导向矢量的范数已知（如 $\|\mathbf{a}(\theta_0)\|^2=M$），将解出的 $\hat{\mathbf{a}}_0$ 和 $\tilde{\sigma}_0^2$ 调整为：

$$
\hat{\mathbf{a}}_0 = \sqrt{M} \frac{\hat{\mathbf{a}}_0}{\|\hat{\mathbf{a}}_0\|}, \quad \hat{\sigma}_0^2 = \frac{\tilde{\sigma}_0^2 \|\hat{\mathbf{a}}_0\|^2}{M}
$$

- 数值示例表明，经校正后的 $\hat{\sigma}_0^2$ 比未校正的 $\tilde{\sigma}_0^2$ 精确得多。

### 4. 求解方法
- 问题 (10) 可转化为半定规划（SDP），使用 SeDuMi 等工具求解，复杂度约 $O(M^6)$。
- 可进一步简化为带二次等式约束的二次优化问题：

$$
\min_{\mathbf{a}} \mathbf{a}^* \mathbf{R}^{-1} \mathbf{a} \quad \text{subject to} \quad (\mathbf{a} - \bar{\mathbf{a}})^* \mathbf{C}^{-1} (\mathbf{a} - \bar{\mathbf{a}}) = 1
$$

利用拉格朗日乘子法可在 $O(M^3)$ 内求解，更实用。

## 三、数值示例

### 1. 仿真设置
- 均匀线阵，$M=10$，阵元间距半波长。
- SOI 功率 $20\,\text{dB}$，干扰功率 $40\,\text{dB}$，噪声 $\mathbf{Q}=\mathbf{I}$。
- DOA：SOI 为 $10^\circ$，干扰位置随 $K$ 变化（$K=1$ 到 $8$）。
- 不确定性模型采用球形约束，$\bar{\mathbf{a}} = \mathbf{a}(\theta_0+\Delta)$，$\mathbf{C}=\epsilon\mathbf{I}$。
- $\epsilon_0$ 表示包含真实导向矢量的最小 $\epsilon$；$\Delta=0$ 时 $\epsilon_0=0$；$\Delta=0.2^\circ$ 时 $\epsilon_0=0.0332$。

### 2. 无失配情况（$\Delta=0$）
- SCB 性能良好，RCB 性能略有下降但可接受，且随 $\epsilon$ 增大下降轻微。
- 未校正的 $\tilde{\sigma}_0^2$ 严重高估 SOI 功率。

### 3. 有失配情况（$\Delta=0.2^\circ$）
- SCB 性能严重退化（低估 SOI 功率），且干扰数越少（$K$ 越小）退化越明显。
- 解释：小 $K$（干扰少）时 SCB 有富余自由度，将失配的 SOI 当作干扰一并抑制；大 $K$（干扰多）时 SCB 的自由度被强干扰占满，反而无暇攻击 SOI。
- RCB 在较宽的 $\epsilon$ 范围内都能给出准确的功率估计，对参数选择不敏感。

## 四、结论
- 标准 Capon 波束形成器在导向矢量失配时性能急剧下降。
- 提出的鲁棒 Capon 波束形成器（RCB）具有坚实的理论依据，通过协方差拟合与不确定性集相结合，可直接估计 SOI 功率。
- RCB 通过归一化消除了缩放模糊性，避免了功率高估。
- 计算复杂度与 SCB 相当（$O(M^3)$），但鲁棒性显著提升。
- RCB 有望在雷达、声纳、声学成像等实际应用中恢复数据依赖波束形成器的优势。

## 关键发现总结
本研究的关键发现是：当导向矢量存在误差时，标准 Capon 波束形成器会严重低估信号功率，且干扰数越少（$K$ 越小）退化越严重——因为自由度富裕时 SCB 会额外抑制失配的 SOI。鲁棒 Capon 波束形成器将导向矢量约束在椭球不确定集内，通过求解一个带二次约束的二次优化问题获得稳健的功率估计，再经范数归一化消除缩放模糊，从而在较宽的不确定参数范围内获得准确的估计结果，且计算量适中。
