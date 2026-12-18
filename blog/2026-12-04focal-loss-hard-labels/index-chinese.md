---
title: "Focal Loss 找到了难样本，但其中一些标签本来就错了"
date: 2026-12-04
categories: [bioinformatics, machine-learning, technical-notes]
image: figures/focal-noise.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*本文于 2026 年 12 月 18 日重写并实际运行分析；页面日期保留原文章归档日期。*


一个细胞分类器总是分错少数几个样本。让损失函数多关注它们，会不会更好？

有可能。不过，一个总是分错的细胞，可能属于稀有状态，也可能是图像模糊、doublet，或者标签原本就标错了。损失函数只看得到“预测和标签不一致”，分不清背后的原因。

[Focal Loss 原论文](https://arxiv.org/abs/1708.02002)处理的是密集目标检测中大量简单背景样本占据训练的问题。这篇换一个更具体的问题：**如果训练标签里混进了错误，强调难样本会发生什么？**

## 真实特征，人工加入错标签

这里使用 [Wisconsin Diagnostic Breast Cancer 数据集](https://archive.ics.uci.edu/dataset/17/breast+cancer+wisconsin+diagnostic)：569 条记录、30 个由细胞核图像提取的数值特征。它不是 RNA 表达矩阵，这次也没有重新分析原始图像。

使用种子 17 分层划分，得到 398 条训练记录、171 条测试记录。标准化只在训练集拟合。随后，在训练集随机翻转约 0%、5%、15% 的标签；测试标签不动。每种情况使用 20 个随机种子，让普通 BCE 和 Focal Loss（$\gamma=2$）训练同一种线性分类器，两者使用完全相同的错标位置。合计实际完成 120 次拟合；其中无噪声的 20 次，是同一个确定性计算的重复。

目标函数是平均损失加 $0.01\|w\|^2/2$，截距不惩罚；不使用类别权重或 focal alpha。固定惩罚系数便于比较，但不同损失的梯度尺度不同，**这并不等于它们的有效正则化强度相同**。

![逐渐增加错标比例后，两种损失的测试表现。](figures/focal-noise.png)

*真实公开数据上的实际拟合，标签翻转为人工模拟。曲线为均值，阴影为错标随机实现之间的第 10–90 百分位，不是独立队列的置信区间。所有模型使用同一测试集。*

15% 标签被翻转时，BCE 的平均测试 AUROC 为 **0.9912**，Focal Loss 为 **0.9887**；Brier 分数分别为 **0.0731 和 0.1485**，越小越好。没有翻转标签时，两者准确率同为 0.9708，Brier 分数却已经不同：0.0213 和 0.0429。

所以，不能把图上的概率质量差异全部归因于“更容易受噪声影响”。换损失函数本身，就可能改变输出分数的含义。

## 它到底把力气花在哪里？

设 $p_t$ 是模型分给训练标签的概率，Focal Loss 为：

$$L=-(1-p_t)^\gamma\log(p_t).$$

看到前面的因子，很容易把它理解为“给 BCE 乘一个权重”。但这个因子随预测变化，求导时也要算进去。令 $u=(2y-1)z$，则：

$$\frac{\partial L}{\partial u}=(1-p_t)^\gamma[\gamma p_t\log(p_t)-(1-p_t)].$$

脚本中的核心导数如下，完整版本还加上正则项的梯度：

```python
s = 2*y - 1
u = s * (X @ w)
p = expit(u)
logp = -np.logaddexp(0, -u)
q = expit(-u)
derivative = q**gamma * (gamma*p*logp - q) * s
```

解析梯度经过有限差分核对，误差小于 $3\times10^{-8}$。脚本检查了每次优化是否收敛；这仍不等于证明 focal 目标达到了全局最优。

![同一组预测下的梯度比值，以及梯度集中程度。](figures/focal-gradients.png)

*选取一组 15% 错标实验，在 BCE 模型同一套 logits 上计算两种损失。粉色点是已知被翻转的标签；右图分别按各自的梯度绝对值排序。*

被翻转的记录占训练集 **15.08%**，却占据 BCE 的 logit 梯度绝对值总量的 **40.44%**；换成 Focal Loss 后，这个比例变成 **73.29%**。因为预测值没换，这里看到的差异直接来自损失函数。

这里统计的是对 logit 的导数，不能直接说成每条记录对模型参数的完整贡献——后者还要乘上特征。但它已经能说明问题：那些标错、又难以拟合的记录，吸引了更大比例的训练压力。

## 调大 gamma 之前，先看什么

我会先把损失最高的记录找出来，连同原始输入和标注来源一起看。是稀有状态，还是同一类图像总被错标？这两个问题需要的处理完全不同。只看 loss 排名，无法做这个判断。

还要把排序能力、阈值下的漏报误报、概率质量分开检查。[Charoenphakdee 等人的理论分析](https://arxiv.org/abs/2011.09172)指出，Focal Loss 不是严格适当的损失，最优输出不一定等于真实类别概率。这个总体层面的结论不能替我们判定一次小实验的胜负，但提醒我们：经过 sigmoid，不代表已经得到可靠概率。

这次线性模型实验不能替代 RetinaNet 或细胞图像深度模型的评估。它提供的是一个值得排查的现象：模型觉得难的样本，未必就值得更用力地学。

## 复现

在文章目录运行 `python examples/analyze.py`。依赖 NumPy、pandas、SciPy、scikit-learn 和 Matplotlib。[已运行脚本](examples/analyze.py)、[划分记录](examples/split.csv)、[120 次拟合结果](examples/noise-experiments.csv)、[逐条梯度记录](examples/gradient-audit.csv)以及[环境版本和汇总](examples/analysis-results.json)均已保存。脚本使用 scikit-learn 自带数据；错标为模拟，结果不构成临床验证。
