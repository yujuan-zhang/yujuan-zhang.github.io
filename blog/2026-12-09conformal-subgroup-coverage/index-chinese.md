---
title: "总体覆盖 89.6%，靠近野生型的一组却只有 59.2%"
date: 2026-12-09
categories: [bioinformatics, machine-learning, technical-notes]
description: "Measured GB1 residuals expose input-defined subgroup failures and the infinite interval required when a group has no calibration observations."
image: figures/subgroup-coverage.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


总体覆盖率接近 90%，不代表我们关心的每类变体都受到同样保护。进一步按组校准，也不能让稀缺证据凭空变多。

这次使用实测 GB1 fitness，按输入相对野生型 `VDGV` 的 Hamming 距离分组。分组不看预测误差，也不需要先知道测试结果。

## 只拟合一次，再分开校准与评估

用四个类别残基，拟合自然对数 `log(1 + 相对 fitness)`。固定随机划分为 20,000 条训练、3,000 条校准、10,000 条测试；直方图梯度提升回归器最多 150 轮，保留内部自动早停，十五个叶节点、L2 为 1。

[实测源表](examples/gb1.csv)由 GraphFLA 保存。随机文库内划分，不能证明新蛋白或新 assay 的泛化，近缘变体也不是独立供者。

对绝对残差使用有限样本 90% 排名。统一校准得到半宽 **0.05069**，给所有测试变体相同的 log1p 尺度区间。

![按输入距离分组的覆盖率，以及校准残差分布。](figures/subgroup-coverage.png)

*实际拟合与留出测量。误差线是观测比例的描述性 Wilson 二项区间，不是 conformal 条件保证或供者层面的不确定性。右图只使用校准残差，阈值没有用测试结果选择。*

总体测试覆盖为 **89.62%**，但距离为二的一组只有 **74/125，即 59.2%**。距离为三时为 **79.47%**；距离为四的变体有 8,166 条，占测试集大多数，覆盖达到 **92.22%**。

总体数字主要由人数最多的一组撑起来。边际保证从来没有承诺，每一种输入邻域都获得相同保护。

## 按组校准，改变了什么？

分别校准后，距离二的半宽增至 **0.14096**，覆盖提高到 **104/125，即 83.2%**。距离三达到 **90.03%**；距离四的区间变窄，覆盖为 **89.55%**。

总体为 **89.56%**，几乎没变。真正发生的是区间宽度和保护程度重新分配，不是总分自动提高。

![每个组的阈值，究竟由多少证据支撑。](figures/subgroup-support.png)

*精确记录校准数、测试数和 log1p-fitness 半宽。无穷大保留为无穷大。距离零或一的组没有校准记录，测试也只有四条。*

最近野生型的一组，**校准数为零**，保守排名规则只能给出无界区间。测试覆盖 100% 很容易做到，却不说明模型理解了这类变体。

距离二也只有 37 条校准记录。本次 83.2% 的覆盖，不足以单独推翻按组 conformal 的保证：相关保证平均了满足前提时的校准随机性，并不要求每次选定校准集后都达到 90%。小组可能碰巧得到过于乐观的阈值。

## 分组规则，要在预测时就能使用

按残基模式或输入距离分组，可以在测量结果出来之前完成。按“真实高 fitness 变体”分组，一般不能用来给尚未测量的候选选择区间。事后按错误分组有诊断价值，但不自动成为可部署的校准规则。

[共形预测教程](https://arxiv.org/abs/2107.07511)讨论了边际与条件保护的区别。真实单细胞任务还要考虑供者、批次和细胞依赖，逐细胞划分不能直接支持新供者的保证。

运行 `python examples/analyze.py` 可从[冻结回归输出](examples/gb1-regression-scores.csv)复算。[残差](examples/residuals.csv)、[分组指标](examples/group-coverage.csv)和[结果](examples/analysis-results.json)均已保存，`python examples/fit-source-model.py` 可重建源模型。每一个子群百分比旁边，都应该放上样本量和区间宽度。
