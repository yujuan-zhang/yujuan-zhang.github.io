---
title: "蛋白没变，换个基线，归因为什么就变了？"
date: 2026-12-05
categories: [bioinformatics, machine-learning, technical-notes]
description: "A small model fitted to measured GB1 variants separates baseline-dependent attribution, numerical completeness and actual predictive quality."
image: figures/ig-baselines.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并实际运行下文分析；归档日期保留不变。*


归因图其实是在回答一个问题。参考对象换了，问题就可能换了，即使蛋白和模型都没变。

这次拟合一个小型 GB1 神经网络，用三个不同基线解释同一条预测，再检查积分是否算对。模型本身的不足也保留下来：解释算得精确，并不能让一个预测能力有限的模型自动变可靠。

## 先拟合一个能检查的模型

数据来自 [Wu 等人的 GB1 四位点深度突变扫描](https://pubmed.ncbi.nlm.nih.gov/27391790/)，使用 [GraphFLA 保存的表格](https://github.com/COLA-Laboratory/GraphFLA/blob/main/data/BioSequence/Wu2016_GB1.csv)，包含 149,361 条实测变体。四个字母表示 39、40、41、54 位的残基，**不是只有四个残基的完整蛋白**。野生型是 `VDGV`。

种子 17 抽取 20,000 条，前 16,000 条用于拟合，后 4,000 条作为固定留出集。输入是四个二十维 one-hot，网络为 `80 → 64 → 32 → 1`，隐藏层使用 tanh，训练 35 个 epoch，以均方误差预测**自然对数 `log(1 + 相对 fitness)`**。

随机留出检查的是同一四位点文库内部的插值，不是跨蛋白家族泛化。超参数为演示预先固定，没有用留出集调参。

![模型预测，以及同一查询在不同基线下的位点归因。](figures/ig-baselines.png)

*真实测量上的实际拟合。左图显示 4,000 条留出记录，六边形颜色按计数的对数刻度显示；右图为同一模型、同一查询的位点 IG 总和，共用一个带正负方向的色阶。*

测试 RMSE 为 **0.0907**，但 Spearman 相关只有 **0.3867**。大量低 fitness 记录让平均误差较小更容易实现，不能把这个模型当成很强的排序基准。两个指标都应该展示。

## 一条预测，三个参考对象

选择解释 `MNCA`：它是查看留出集后选出的实测 fitness 最高记录，不代表一般样本。实测相对 fitness 为 5.4837，模型在 log1p 尺度预测为 1.6498。

三个基线分别是全零编码、野生型 `VDGV` 和有效四位点状态 `AAAA`。`AAAA` 的实测 fitness 约为 1.6116，**并不是失活序列**。全零编码则没有在任何位置指定氨基酸，不属于观测到的有效序列表示。

对于模型输出 $f$、输入 $x$ 和基线 $b$，[积分梯度](https://proceedings.mlr.press/v70/sundararajan17a.html)为：

$$IG_i=(x_i-b_i)\int_0^1\frac{\partial f(b+\alpha(x-b))}{\partial x_i}\,d\alpha.$$

实际使用 autograd 求导和中点积分。三个基线对应的归因总和分别约为 **1.7293、1.0257、0.7568**。它们解释的是三个不同的预测差值，本来就不应该加起来一样。

## 总和算对，只通过了一项检查

![基线敏感性、单位置回变，以及积分收敛。](figures/ig-diagnostics.png)

*均为实际模型计算。叉号表示只把查询中的一个位置改回野生型、其余位置不动时的预测差；它与路径归因回答的问题不同。右图检查归因总和与对应基线预测差之间的残差。*

积分步数增加到 1,024 后，完备性残差均小于 $3\times10^{-7}$。这个结果说明数值积分越来越接近模型的输出差，不说明基线生物学上正确，也不能修复模型一般的排序能力。

```python
alpha = (torch.arange(steps) + 0.5) / steps
points = (baseline + alpha[:, None] * (query - baseline)).requires_grad_()
grad = torch.autograd.grad(model(points).sum(), points)[0]
attribution = (query - baseline) * grad.mean(dim=0)
```

完整脚本定义了模型和张量。即使两个端点都是有效 one-hot 序列，直线路径中间也会经过分数编码；数学上的完备性，不意味着这些中间状态是真实蛋白。

把查询的第 54 位改回野生型，模型输出差约为 **1.2807**。这是在当前背景上的条件扰动，不是基线到查询归因中的一个份额。把四次单位置回变效应相加，也不保证得到整个输出差；存在相互作用时，这种记账尤其容易误导。

[模型参数](examples/model-state.pt)、[抽样数据及划分顺序](examples/model-data.csv)、[留出预测](examples/test-predictions.csv)、[归因值](examples/attributions.csv)、[回变效应](examples/reversion-effects.csv)和[完备性检查](examples/completeness.csv)均已保存。运行 `python examples/analyze.py` 可执行[完整脚本](examples/analyze.py)；[汇总与版本](examples/analysis-results.json)包含数据哈希。这些结果解释模型预测，不能当成实验验证的残基因果贡献。
