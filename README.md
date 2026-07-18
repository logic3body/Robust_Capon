# 鲁棒 Capon 波束形成器 (MATLAB)

复现 Stoica, Wang & Li (2003) 的鲁棒 Capon 波束形成器（RCB）算法，包含论文全部数值算例。

## 概述

标准 Capon 波束形成器（SCB）在导向矢量精确已知时具有高分辨率和优良的干扰抑制能力，但当存在失配时性能急剧下降。RCB 将真实导向矢量约束在一个不确定集（球/椭球）内，通过协方差拟合直接估计信号功率，在较宽的参数范围内都能给出准确的估计。

## 功能

- **SCB** — 标准 Capon 波束形成器基线
- **RCB（拉格朗日乘子法）** — O(M³)，特征分解 + 一维二分法
- **RCB（SDP）** — O(M⁶)，SeDuMi 半定规划求解（用于验证）
- **缩放模糊校正** — 归一化导向矢量至 ‖a‖² = M，消除功率高估
- **算法横向对比** — Python 实现 DAS、SCB、LSMI、ESB 和 RCB 对比
- **仿真场景** — 复现论文全部数值算例：
  - 功率 vs ε 扫描（K = 1~8 个干扰源）
  - 无失配（Δ = 0°）和有失配（Δ = 0.2°）
  - 波束方向图对比（SCB vs RCB）

## 项目结构

```
├── main_simulation.m           # 主脚本，运行全部场景
├── config.m                    # 参数配置
├── core/
│   ├── steering_vector.m       # 均匀线阵导向矢量
│   ├── generate_covariance.m   # 理论协方差矩阵
│   ├── scb_power.m             # 标准 Capon 波束形成器
│   ├── rcb_lagrange.m          # RCB 拉格朗日法 (O(M³))
│   ├── rcb_sdp.m               # RCB 半定规划法 (O(M⁶))
│   └── scaling_correction.m    # 导向矢量归一化
├── sim/
│   ├── run_power_vs_epsilon.m  # ε 扫描仿真
│   └── run_beam_pattern.m      # 波束方向图仿真
├── plot/
│   ├── plot_power_vs_epsilon.m # 功率 vs ε 图
│   └── plot_beam_pattern.m     # 波束方向图
└── utils/
    ├── db2pow.m, pow2db.m      # 单位转换
    └── compute_epsilon0.m      # 最小不确定半径
```

## 依赖

- MATLAB R2020b 或更高版本
- SeDuMi（可选，用于 SDP 求解）— `git clone https://github.com/SQLP/SeDuMi.git third_party/sedumi`
- Python 3.9 或更高版本（可选，用于扩展绘图与算法对比）

## 使用方法

```matlab
>> main_simulation
```

输出图片保存至 `results/` 目录。

运行基础验证：

```bash
matlab -batch "test_verify"
```

运行 Python 扩展实验：

```bash
python -m pip install -r requirements.txt
python plot_extra_figures.py
python sim/compare_algorithms.py
```

Python 生成的图片保存在 `results/extra_figures/` 和 `results/comparison/`。

## 算法

RCB 求解以下优化问题：

```
min_a  a'·R⁻¹·a    s.t.    ‖a − ā‖² = ε
```

对 R 进行特征分解 R = V·D·V' 并变换到特征空间后，问题化为一维二分法：

```
g(μ) = Σ |z_i|² · (μ / (d_i + μ))² = ε
```

求得导向矢量后，归一化至 ‖a‖² = M 以消除缩放模糊。

## 仿真参数

| 参数 | 值 |
|------|-----|
| 阵元数 M | 10 |
| 阵元间距 | λ/2 |
| SOI 方向 | 10° |
| SOI 功率 | 20 dB |
| 干扰功率 | 40 dB |
| 噪声 | Q = I |
| 干扰方向 | −75°, −60°, −45°, −30°, −10°, 25°, 35°, 50° |
| 失配角度 | 0°, 0.2° |

## 仿真结果

### 场景 A：无失配（Δ = 0°）

SCB 本身已准确（20.00 dB = 真实值）。RCB 在 ε 增大时轻微高估（ε = 0.5 时约 22 dB），这是换取鲁棒性的代价。

### 场景 B：有失配（Δ = 0.2°）

| K（干扰数） | SCB（失配） | RCB（ε = 0.1ε₀） | RCB（ε = 1.5ε₀） | 真实值 |
|-------------|-----------|------------------|------------------|-------|
| 1 | 17.10 dB | 19.35 dB | 20.01 dB | 20 dB |
| 3 | 17.38 dB | 19.54 dB | 20.02 dB | 20 dB |
| 8 | 18.81 dB | 19.99 dB | 20.06 dB | 20 dB |

SCB 低估 SOI 功率 1~3 dB，且干扰数越少（$K$ 越小）退化越严重。RCB 在 ε/ε₀ ≈ 0.5~3.0 的宽范围内都能恢复接近真实的功率估计。

当前仿真使用理论协方差矩阵，主要验证算法公式与论文数值趋势；尚未引入有限快拍采样和蒙特卡洛统计。

### 波束方向图（K = 3, Δ = 0.2°, ε = 2ε₀）

| 指标 | SCB | RCB |
|------|-----|-----|
| SOI 方向 (10°) 增益 | −27.02 dB | −21.76 dB |
| 最近干扰 (−10°) 增益 | −12.19 dB | −42.36 dB |
| 旁瓣区域平均 | −27.70 dB | −54.31 dB |

RCB 在保持 SOI 增益的同时，干扰抑制和旁瓣抑制均远优于 SCB。

### SDP vs Lagrange

两者差异仅 1.4×10⁻⁴ dB，验证了 SDP 公式化的正确性。Lagrange 法快约 600 倍（0.001s vs 0.57s），实际应用应选 Lagrange 法。

## 参考文献

Stoica, P., Wang, Z., & Li, J. (2003). Robust Capon beamforming. *IEEE Signal Processing Letters*, 10(6), 172–175.
