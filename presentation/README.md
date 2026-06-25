# 课堂展示材料 — 鲁棒 Capon 波束形成器

> 配套项目：`/home/tim/Robust_Capon`  
> 原始论文：Stoica, Wang & Li (2003). *Robust Capon Beamforming*. IEEE Signal Processing Letters, 10(6), 172–175.

---

## 目录结构

```
presentation/
├── outline.md                       # PPT 大纲 + 讲稿（10 分钟）
├── README.md                        # 本文件
├── figures/
│   ├── NEW_FIGURES.md               # 5 张新增图的详细说明
│   ├── paper_fig1..5_*.png          # 5 张论文风格复现图
│   ├── new_fig1..5_*.png            # 5 张新增专题图
│   └── power_vs_eps_*.png           # 16 张 K 扫描详细图（按需备用）
├── tables/
│   ├── report_tables.md             # 仿真场景、数据表
│   └── report_tables.xlsx
├── data/
│   └── all_results.mat              # 原始仿真结果
└── reports/
    ├── 总结报告.md                  # 项目总结报告
    ├── 专业文献阅读报告.md          # 文献阅读报告
    └── figure_captions.md           # 论文风格 5 张图的分析文字
```

---

## 图片清单

### 主展示图（PPT 必用）

| 文件 | 对应大纲页 | 用途 |
|------|-----------|------|
| `paper_fig1_delta0_all_K.png` | Slide 9 | 无失配：RCB 鲁棒性代价 |
| `paper_fig2_delta02_all_K.png` | Slide 10 | 有失配：RCB 功率恢复（★核心证据） |
| `paper_fig3_beam_pattern.png` | Slide 11 | 波束方向图 SCB vs RCB |
| `paper_fig4_summary_bar.png` | Slide 10 备选 | K=1,3,8 柱状图汇总 |
| `paper_fig5_scaling_correction.png` | 备用 | 缩放校正效果 |
| `new_fig1_g_function.png` | Slide 7 | g(μ) 根求解（一维化核心） |
| `new_fig2_covariance.png` | Slide 3 增 | 协方差矩阵结构 + 特征值谱 |
| `new_fig3_scb_degradation.png` | Slide 5 增 | SCB 退化 vs Δ（反直觉） |
| `new_fig4_steering_convergence.png` | Slide 6 增 | 导向矢量修正轨迹 + DOA |
| `new_fig5_rcb_heatmap.png` | Slide 10 增 | (ε, Δ) 平面鲁棒性热力图 |

### 备用图

- `power_vs_eps_Delta0_K*.png` × 8：无失配时 K=1..8 的 ε 扫描
- `power_vs_eps_Delta02_K*.png` × 8：有失配时 K=1..8 的 ε 扫描
- `beam_pattern_*.png` × 3：不同 ε 下的波束方向图

### 重新生成

```bash
# 论文风格 5 张
.venv/bin/python scripts/plot_paper_figures.py

# 新增 5 张
.venv/bin/python plot_extra_figures.py
```

---

## 文档清单

| 文件 | 内容 |
|------|------|
| `outline.md` | 13 张幻灯片大纲 + 完整讲稿 + 答疑预案 |
| `tables/report_tables.md` | 5 张数据表（场景设计、功率对比、波束指标、差距、改进） |
| `data/all_results.mat` | 全部仿真参数的 MATLAB 持久化 |
| `reports/总结报告.md` | 完整项目总结（原理 + 实现 + 结果 + 展望） |
| `reports/专业文献阅读报告.md` | 文献阅读笔记 |
| `reports/figure_captions.md` | 5 张论文风格图的分析文字 |
| `figures/NEW_FIGURES.md` | 5 张新增图的说明 + 讲解词 |

---

## 关键数据速查（用于答疑）

| 指标 | 数值 |
|------|------|
| SCB (Δ=0.2°, K=1) 偏差 | -2.90 dB |
| SCB (Δ=0.2°, K=8) 偏差 | -1.19 dB |
| RCB (Δ=0.2°, K=1, ε=1.5ε₀) 偏差 | +0.58 dB |
| RCB (Δ=0.2°, K=8, ε=1.5ε₀) 偏差 | +0.65 dB |
| ε₀ (Δ=0.2°) | 0.0332 |
| Lagrange vs SDP 差异 | 1.4 × 10⁻⁴ dB |
| Lagrange vs SDP 速度比 | ~600× |
| RCB vs SCB 复杂度 | 相同 O(M³) |
| 旁瓣抑制改善 | 27 dB → 54 dB |
| 干扰零陷改善 | -12 dB → -42 dB |
