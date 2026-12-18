---
title: "AUC 有 0.989，96 孔板里到底放了什么？"
date: 2026-11-27
categories: [bioinformatics, machine-learning, technical-notes]
description: "A measured GB1 screen follows ROC performance into a fixed validation budget and uncovers a large calibrated-score tie."
image: figures/screening-audit.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


ROC AUC 达到 **0.9885**，看起来很有希望。但实验室只有九十六个孔，下一步究竟挑谁？

我用实测 GB1 变体，把一个实际训练的分类器一直跟到候选选择。发现除了阳性比例，还有个容易忽略的问题：**1,966 条候选被校准成完全一样的最高分**。ROC 曲线没有替我们决定，从中挑哪九十六条。

## 先说清什么叫命中

[GB1 实验](https://pubmed.ncbi.nlm.nih.gov/27391790/)测量四个位点的组合变体。本例把相对 fitness 至少为 1 定义为命中，也就是达到野生型水平；这不是通用的“有功能”标准。

使用 [GraphFLA 保存的 149,361 条实测记录](https://github.com/COLA-Laboratory/GraphFLA/blob/main/data/BioSequence/Wu2016_GB1.csv)，取 1,214 条命中、1,214 条非命中训练，再取互不重叠的各 607 条做 isotonic 校准。模型是四个氨基酸类别特征上的直方图梯度提升分类器，100 轮、十五个叶节点、L2 为 1。

剩下 **145,719 条候选中有 1,823 条命中，占 1.251%**。这个比例受开发阶段富集阳性抽样影响，不能当成前瞻随机筛选的自然命中率。拟合和校准都在回顾性评估之前完成。

![排序指标，以及有限实验预算下的实际命中曲线。](figures/screening-audit.png)

*真实测量与实际模型分数。AUC 为 0.9885，average precision 为 0.4986。预算曲线按分数降序，再按序列字符串处理同分；随机选择曲线是期望值，不是第二次实验。*

按这个明确规则，前 96 条有 **37 条命中**，precision 为 **38.54%**，只找回全部剩余命中的 **2.03%**。随机挑选的期望约为 1.20 条。模型有用，但 AUC 不能解释成“99% 准确”，也不能说明实验建议几乎都会成功。

## 排名最前面，其实是个平台

![最高分平台，以及不同同分处理造成的差异。](figures/screening-ties.png)

*左图为校准后的源分布分数，数值计算时裁到 [10⁻⁶, 1−10⁻⁶]；右图在固定的同分集合中随机选择 2,000 次。这是同分处理规则的变化，不是新实验测量的置信区间。*

最高的 1,966 条都等于裁剪后的 0.999999，里面没有谁严格排在谁前面。字符串排序能给一个可复现的选择，却没有增加模型证据。

在同分集合中随机选九十六条，命中数中位数为 **55**，第 5–95 百分位为 **48–63**。字符串排序得到的 37 条，是分数和排序规则共同决定的结果，不能单独叫作模型稳定的筛选表现。两种处理都没有使用留出的标签来挑候选。

这也是 isotonic 阶梯状输出的实际代价。可以同时保存校准前的排序分数，作为预先规定的二级排序依据；但不能看完测试命中之后，再决定怎么打破同分。

## 把决策规则一起交给实验室

实际交接时，应该保留候选 ID、分数版本、容量、同分规则和最终名单。PR 曲线有帮助，但依赖评估集合的命中比例；[precision–recall 的定义](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.precision_recall_curve.html)不能被当成不受先验影响的指标。

这些候选属于同一个蛋白的近缘文库，不能据此证明新家族、新 assay 或接近 1 的概率可靠。[先验变化那篇](../2026-11-28label-shift-odds/index-chinese.html)会单独检查概率问题。

运行 `python examples/analyze.py` 可从[冻结分数](examples/gb1-screen-scores.csv)复算。[候选排名](examples/ranked-candidates.csv)、[预算表](examples/budget-audit.csv)和[结果](examples/analysis-results.json)均已保存；运行 `python examples/fit-source-model.py` 可用随附 GB1 快照重新拟合源模型。预算和选择规则，本来就应该写进评估设计。
