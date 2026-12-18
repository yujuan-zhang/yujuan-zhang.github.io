---
title: "修正了先验，概率为什么还是不准？"
date: 2026-11-28
categories: [bioinformatics, machine-learning, technical-notes]
description: "A fitted GB1 classifier tests prior adjustment under constructed label shift, conditional selection and finite-calibration overconfidence."
image: figures/prior-loss.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


从阳性、阴性各半的开发集，换到命中很少的候选库，概率的含义会变。Bayes 公式提供了一种修正，但前提之一是：送进公式的分数，本来就足够接近真实后验。

这里沿用[筛选文章](../2026-11-27screening-precision/index-chinese.html)的 GB1 模型：各 1,214 条阳性、阴性训练，各 607 条做 isotonic 校准，再用互不重叠的剩余记录评估。命中定义为实测相对 fitness 至少为 1，源校准先验恰好为二分之一。

## 先构造一个来路清楚的变化

不假装知道未来候选库的真实比例，而是给[冻结分数](examples/gb1-screen-scores.csv)重新加权。阳性权重之和等于指定目标先验，阴性权重之和等于其余部分；每类内部等权，就只改变经验类别比例。

第二种构造额外把困难样本的权重放大八倍：源分数低于 0.5 的阳性，以及高于 0.5 的阴性。再归一化到同一个目标命中率。这时先验一样，但类内分数分布也变了。

两者都是实测数据上的受控加权，不是新 assay，也不是独立采集的部署队列。

![不同构造先验下的加权 log loss。](figures/prior-loss.png)

*实际模型分数和实测标签。左图只改变经验先验，右图还改变类内选择。没有估计未知先验。*

目标先验为 1% 时，只改变先验的 log loss 从 **0.1814 降到 0.0659**。额外偏向困难样本时，从 **1.0116 降到 0.3678**，但修正后的平均概率仍为 **6.33%**，而构造的真实命中率只有 1%。

相对原模型变好，不代表概率已经正确。即使只改变先验，修正后的均值也为 **1.64%**，并没有精确回到 1%。

## 精确公式，输入的却是估计分数

真实源后验为 p，且 P(x|y) 不变时，后验 odds 乘上先验 odds 的比值。源先验为二分之一时，可以写成：

```python
corrected = expit(logit(source_score) + logit(target_prior))
```

一般形式还要减去 `logit(source_prior)`。在 log-odds 上实现，可以避免显式生成很大的 odds；但端点仍需数值规则。本例把源分数裁到 [10⁻⁶, 1−10⁻⁶]。

[Saerens 等人的研究](https://doi.org/10.1162/089976602753284446)讨论了先验变化下的分类器输出调整。这里的目标先验是构造后已知的，只使用 odds 公式，没有实现论文中的未知先验估计过程。

![目标先验为 1% 时的加权可靠性图。](figures/prior-calibration.png)

*使用十个等宽分数箱。点面积表示目标概率质量，不是独立样本数；所有分箱仍来自同一份留出记录，少量高分记录不能自动提供精确的校准证据。*

源 isotonic 映射存在饱和的最高分平台。有限校准数据可以把分数推到极端，却不保证留出样本真的都分类正确。先验修正无法替错误的 odds 补上信息。

1% 命中率下，永远预测 1% 的常数模型，log loss 约为 **0.0560**，比修正模型的 0.0659 更好。但修正模型的 Brier 为 **0.00903**，又优于常数模型的 0.0099。排序、概率平方误差和 log loss 在意的失败不同，不能用其中一个好结果替所有方面背书。

## 什么时候才值得用？

应该先保留源抽样方案，独立说明目标命中率的依据，再检查 assay、序列组成和候选选择是否改变。按一个标量分数画出的可靠性图，不能证明完整特征条件下的生物学分布没变。

尤其是 assay 改了，阳性的定义本身也可能变，而不仅是阳性变多或变少。odds 公式和一张更好看的校准图都修不好这个问题。

运行 `python examples/analyze.py` 可复算。[指标](examples/prior-audit.csv)、[分箱](examples/reliability.csv)及[结果和版本](examples/analysis-results.json)均已保存。运行 `python examples/fit-source-model.py` 可从随附[实测 GB1 快照](examples/gb1.csv)重新拟合。这里仍是同一蛋白文库的检查，不能当成新家族迁移的证据。
