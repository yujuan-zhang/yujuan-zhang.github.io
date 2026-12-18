---
title: "两个单突变都变差，为什么双突变反而更好？"
date: 2026-12-06
categories: [bioinformatics, machine-learning, technical-notes]
description: "Measured GB1 single and double mutants reveal background-dependent effects, impossible additive predictions and the limits of interpreting interaction scores."
image: figures/epistasis-background.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并实际运行下文分析；归档日期保留不变。*


第一个突变让结合表现变差，第二个突变也变差。是不是可以不测它们的组合了？

在一个实测 GB1 例子里，这会漏掉相对 fitness 为 **3.1453** 的双突变。野生型为 1，而两个单突变只有 **0.00977 和 0.26582**。

这次用公开实验数据直接重算，不再用一个人为乘法函数说明相互作用，也不把神经网络预测当成实测。

## 先找齐四种状态

[Wu 等人](https://pubmed.ncbi.nlm.nih.gov/27391790/)研究了 GB1 的 39、40、41、54 四个位点。这里使用 [GraphFLA 保存的表格](https://github.com/COLA-Laboratory/GraphFLA/blob/main/data/BioSequence/Wu2016_GB1.csv)，含 149,361 条实测变体，不包含另行插补的部分。

对每条相对野生型 `VDGV` 恰好改变两个位置的序列，再寻找两个对应单突变。只有野生型、两个单突变和双突变都存在测量值，才纳入比较，共 **2,091 个双突变**。没有测到的状态不补零。

在原始相对 fitness 尺度上，加性预测和交互项为：

$$\hat f_{AB}=f_A+f_B-f_{WT},\qquad \epsilon=f_{AB}-f_A-f_B+f_{WT}.$$

```python
predicted_double = single_a + single_b - wild_type
interaction = measured_double - predicted_double
```

这只是指定响应尺度上的差值，不是结合能，不是显著性检验，也不能直接证明两个残基存在物理接触。

![单突变加性预测与双突变实测值，以及不同位点对的交互分布。](figures/epistasis-audit.png)

*真实 GB1 测量。左图包含全部满足条件的双突变，六边形颜色表示记录数；右图按六个位点对分组。共享单突变参考的记录，不是彼此独立的实验重复。*

2,091 个双突变中，有 **996 个**加性预测为负，但记录中的相对 fitness 都非负。把负预测统一截成零，并没有解释问题，只是藏起了所选加性基线的失败。加性预测与测量值的秩相关约为 **0.6577**。

## 看背景改变，比只看 epsilon 更清楚

![固定位置对的交互图，以及一个实测效应反转案例。](figures/epistasis-background.png)

*左图预先固定展示 39 × 54，缺测或不属于双突变的格子留白，不填零；正负色阶在绝对值第 98 百分位饱和。右图是事后挑选的强恢复案例，不代表典型结果，也不是统计筛选出的新发现。*

选出的案例是 G41L 与 V54G：

| 四位点状态 | 实测相对 fitness |
| --- | ---: |
| VDGV，野生型 | 1.00000 |
| VDLV，仅 G41L | 0.00977 |
| VDGG，仅 V54G | 0.26582 |
| VDLG，两个突变 | 3.14527 |

G41L 在野生型背景中使 fitness 降低，在 V54G 背景中却使它提高。另一个突变也会随背景改变效应方向。这比一句“交互分数很高”更具体。

表中有四十个完整双突变符合脚本定义的双向恢复规则；这是描述性计数，不能说成四十种独立验证的机制。

## 选择哪个尺度，也是在选择零假设

原始尺度的加性，只是一种参考。相对 fitness 的乘法关系，取对数后可以变成加法；但整张表有 **29,477 条零值记录**，不能直接取对数。随手加一个伪计数，可能明显改变低 fitness 区域的交互结果。

为了方便核对，保存的表还包含 `log1p` 混合差。VDLG 的原始 epsilon 约为 **3.8697**，log1p 混合差约为 **1.8697**。两者不是对同一个物理常数的不同估计，而是相对于不同尺度的加性偏离。`log1p` 方便使用，但没有因此成为正确的生物学能量尺度。

这个测量分数还可能混合折叠、结合和实验选择过程的影响。只有这四个点估计，并不能得到 epsilon 的不确定性；没有重复或计数层面的模型，就不应该附会一个 P 值或具体生化机制。

对机器学习也有直接启发：主要在单突变上训练的序列模型，应该先在组合变体上检查，再拿来设计组合。总体排序有用，也不代表能识别某个重要的恢复案例。

运行 `python examples/analyze.py` 可复算。[完整脚本](examples/analyze.py)、[实测数据快照](examples/gb1.csv)、[全部完整四状态记录](examples/double-mutants.csv)及[结果、版本和输入哈希](examples/analysis-results.json)均已保存。同一数据上的[积分梯度文章](../2026-12-05integrated-gradients-baseline/index-chinese.html)解释的是拟合模型；本篇直接分析实验测量，两者的问题不同。
