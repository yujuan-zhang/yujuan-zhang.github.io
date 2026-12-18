---
title: "八个模型意见一致，换一批变体还是会错"
date: 2026-12-07
categories: [bioinformatics, machine-learning, technical-notes]
description: "A measured GB1 residue-specific shift raises error sevenfold without raising average ensemble disagreement."
image: figures/ensemble-audit.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


八个模型给出几乎一样的预测，能让人放心多少？一致性反映的是这些模型之间的差异，不能覆盖它们共同不知道的事情。

这次在实测 GB1 变体上，明确制造一个训练限制：**第 54 位始终为 V**。随后比较同样为 V 的留出变体，以及第 54 位改为 A 的另一批变体。

## 把共同盲区写清楚

从 [149,361 条实测 GB1 记录](https://github.com/COLA-Laboratory/GraphFLA/blob/main/data/BioSequence/Wu2016_GB1.csv)中，取 4,500 条 V-at-54 训练，另外 2,000 条 V 留出，再取 2,000 条 A 构造输入变化。代码和预测表保留种子与序列身份。

八个直方图梯度提升回归器，分别使用同一训练集的 bootstrap 重采样。输入为四个类别残基，100 轮、十五个叶节点、L2 为 1，预测自然对数 `log(1 + 相对 fitness)`。

这里是**提升树集成，不是深度集成或贝叶斯模型**。[Deep Ensembles 论文](https://proceedings.neurips.cc/paper/2017/hash/9ef2ed4b7fd2c810847ffa5fa85bce38-Abstract.html)提供了检查预测差异的背景，但本例没有复现其网络或不确定性结论。

![模型间分歧与实际误差，以及按分歧保留样本后的结果。](figures/ensemble-audit.png)

*真实测量上的实际拟合。标准差来自八个成员。右图在各组内优先保留分歧最小的记录；这是回顾性检查，不是校准区间，也不是已验证的部署拒绝规则。*

V 留出组的平均绝对误差为 **0.02286**，A 组为 **0.16603**，增加约 **7.3 倍**。但平均成员标准差并没有变大，反而从 **0.01532 变成 0.01419**。

跨群体的误差上升，没有被这个平均不确定性指标提醒出来。八个成员都共享了训练范围的限制。第 54 位在训练中是常数，树无法用它分裂；额外对照确认，把评估输入这一位全部改回 V，八个模型的预测都完全不变。

## 它仍然有用，只是不能解释得太强

各组内部，标准差与绝对误差的 Spearman 相关仍为正：V 约 **0.756**，A 约 **0.681**。所以，不能反过来说这个分歧指标完全无用。

真正有问题的是更强的说法：把同一个标准差尺度，当成跨群体通用的可靠性标尺。组内有相关，和组间判断失败，可以同时发生。

![一个低分歧错误，以及两组分歧分布。](figures/ensemble-case.png)

*案例是在查看结果后，选取变化组中分歧最低四分之一里误差最大的记录；是极端检查，不代表典型蛋白，也不是预先规定的新发现。*

`TDNA` 的八个预测都接近零，均值 **0.000184**，标准差 **0.000939**，实测 log1p fitness 却为 **0.34752**。小标准差确实描述了这些模型的高度一致，但没有让共同答案变正确。

少数成员给出略低于零的变换后预测，这是无约束回归器允许的输出；事后统一裁剪会改变模型，也应该另行说明。

## 本例支持到哪一步？

这是同一蛋白文库中某个输入位点的变化，不是跨蛋白家族评估。成员还共享架构、特征、训练来源和 assay 局限；它们的分散程度不是所有可能生物学机制的后验。

实际使用时，应该按相关群体检查误差与不确定性的关系，保留各成员预测，并把拒绝阈值的选择和验证分开。区间还需要独立校准，成员标准差乘 1.96 并不会自动得到 95% 覆盖保证。

运行 `python examples/analyze.py` 可复算。[源数据](examples/gb1.csv)、[成员输出](examples/member-predictions.csv)、[逐变体记录](examples/ensemble-predictions.csv)及[结果和版本](examples/analysis-results.json)均已保存。分歧首先是关于这组模型的证据，也带着它们共同的假设。
