---
title: "反向互补标签写错了，F1 为什么还能很好看？"
date: 2026-11-25
categories: [bioinformatics, machine-learning, technical-notes]
description: "Six trained CNNs reveal why a round-trip assertion and a near-perfect sparse-event F1 can both miss an augmentation-label error."
image: figures/RC-profiles.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


我故意把数据增强的标签配错了。其中一次训练，事件 F1 仍达到 **0.9943**，甚至高于正确版本的 **0.9802**。

如果排错只靠“写错了分数就会下降”，这个结果很容易蒙混过去。错误确实存在，只是任务太容易，指标没能把它暴露出来。

## 做一个答案已知的序列任务

构造 600 条长度 96 的随机 DNA，插入 `GATAA` 或它的反向互补 `TTATC`。标签分别记录所有精确匹配的中心位置，包括随机背景里偶然出现的匹配。这是人为定义的 motif 检测任务，**不是结合实验**。

先划分：450 条原序列训练，150 条测试，只增强训练集。网络是五碱基卷积、十六个隐藏通道、ReLU，再逐位置输出背景、正向事件、反向事件三类。两种版本都使用加权交叉熵和 35 个 epoch，在三个种子下分别从相同参数出发。

正确版本把标签位置倒过来，再交换正反向事件。错误版本只对 DNA 做反向互补，标签原样复制。

![已知事件位置与两种模型的实际输出。](figures/RC-profiles.png)

*合成 DNA 上的实际 CNN 预测。展示固定的第一条测试序列，种子 17。反向通道画在零以下方便阅读，概率本身没有负值；各面板使用相同纵轴范围。*

错误模型仍能从原始、标签正确的那半份训练数据中学到规则。额外的错误监督会留下背景和概率偏差，却未必把这个简单任务的峰位置彻底毁掉。

## 变两次能还原，不代表变对了

正确变换做两次会还原。但“什么都不做”也能通过同一个测试。因此，往返断言只能检查一致性，不能证明坐标含义正确。

```python
# 类别：0 背景，1 正向，2 反向；最后一维是位置。
def reverse_target(y):
    return torch.tensor([0, 2, 1])[y.flip(-1)]
```

还需要一个不对称的已知事件：原来的 j 位置，应该移动到 L−1−j，并交换方向。只反转位置、不换通道，与只换通道、不反转位置，是两种不同错误。one-hot DNA 也需要同时反转位置，并按 T、G、C、A 重排原来的 A、C、G、T 通道。

![三个种子下的事件 F1，以及概率层面的反向互补一致性。](figures/RC-audit.png)

*同一份模拟数据的三次初始化，不是独立生物学实验。F1 按方向正确的事件计算，不把大量真阴性背景计入分子。概率 MAE 则先把反向互补输出映回原坐标，再比较。*

正确版本 F1 为 **0.9746–0.9802**；错误版本为 **0.9326–0.9943**。如果只展示最好的一次，反而会选中错误流程。

概率层面的反向互补差异更清楚：正确版本约 **0.00034–0.00064**，错误版本约 **0.0231–0.0283**。只比较 argmax 也可能误导，因为绝大多数位置是背景，错误版本仍能超过 99.6% 一致。

[反向互补等变网络论文](https://proceedings.neurips.cc/paper/2021/hash/706608cfdbcc1886bb7eea5513f90133-Abstract.html)讨论了把这种对称性写进结构的方法。本例使用普通 CNN，直接检查增强是否正确。实际任务仍要先定义输出：无方向区域标签、转录方向和分链 profile，不能共用一个标签变换规则。

运行 `python examples/analyze.py` 可复算。[完整脚本](examples/analyze.py)、[序列与划分](examples/sequences.csv)、[六次训练检查](examples/RC-model-metrics.csv)和[结果及版本](examples/analysis-results.json)已保存。分数很好看时，语义检查仍然不能省。
