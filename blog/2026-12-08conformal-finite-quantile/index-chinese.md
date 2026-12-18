---
title: "只有九个校准分数，90% 分位数为什么可能只覆盖 82%？"
date: 2026-12-08
categories: [bioinformatics, machine-learning, technical-notes]
description: "Order-statistic calculations and 4,000-repeat experiments separate finite-sample conformal ranks from interpolated percentiles."
image: figures/quantile-coverage.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


分位数函数会返回一个数字，却不会问我们想使用哪个覆盖率保证。只有九个校准分数时，默认插值的 90% 分位数，可能系统性地低于 split conformal 需要的阈值。

在下面可精确计算的例子中，期望覆盖率会从 **90% 变成 82%**，并不是无关紧要的下标细节。

## 选一个能算清楚的分数分布

独立生成 Uniform(0,1) 分数。它们是明确的合成分数，不是某个生物预测器的残差。这样，非负阈值 q 对独立测试分数的覆盖率，可以直接计算为 `min(q,1)`。

校准集大小分别取 4、9、19、49、99、199，每种生成 4,000 组。每组同时记录精确条件覆盖率，以及一个独立测试分数是否被覆盖。这是 Monte Carlo 检查，不是在验证某个蛋白模型。

标准有限样本 split-conformal 排名为：

$$k=\lceil(n+1)(1-\alpha)\rceil.$$

取第 k 小的校准分数；如果 k>n，就返回无穷大。n=9、alpha=0.1 时，k=9，也就是校准分数最大值。通常还要求校准、测试可交换，预测器不能使用校准标签拟合；排名写对了，也救不了错误划分。

![校准样本量变化时的覆盖率，以及无界阈值出现的情况。](figures/quantile-coverage.png)

*实际 Monte Carlo 计算。曲线为不同校准抽样下精确条件覆盖率的均值；阴影为第 10–90 百分位，不是均值置信区间或实验队列区间。第二幅图如实记录无穷大，没有悄悄截断。*

n=9 时，正确排名的平均条件覆盖率为 **89.81%**，插值方法为 **81.59%**。理论期望分别为 90% 和 82%，有限模拟当然会波动。另用一个测试抽样估计的覆盖率更嘈杂，也保存在结果表里。

## 82% 是怎么算出来的？

n 个独立均匀分数，第 i 小的期望为 i/(n+1)。默认线性插值的 0.9 分位数使用零起始位置 `(n−1)×0.9`，所以期望为：

$$\frac{1+0.9(n-1)}{n+1}.$$

n=9 时就是 8.2/10，即 0.82。这个精确数值依赖均匀分布，但使用 conformal 排名并不要求生物残差服从均匀分布。

![一次抽样的排名示意，以及不同校准抽样的条件覆盖率分布。](figures/quantile-ranks.png)

*左图是固定的一组九个分数；右图重新抽样九个分数。正确规则也不是每次都恰好得到 90% 条件覆盖率。*

标准保证平均了规定设置下的校准与测试随机性，不能理解成：选定任意一次校准集之后，条件覆盖率都必须精确等于 90%。

## 样本太少时，应该怎样？

n=4 需要第五名，这个规则只能给出无穷大，相当于一个什么都覆盖、却没多少信息的阈值。把它改成最大观测值，会得到有限答案，但改变了保证；本例插值方法的期望覆盖率只有 74%。

一个避免浮点排名意外的简短实现是：

```python
k = math.ceil(Fraction(9, 10) * (len(scores) + 1))
q = sorted(scores)[k - 1] if k <= len(scores) else math.inf
```

这里的 9/10 表示目标覆盖率，不是错误概率。实际代码还应检查分数是否有限、样本量、alpha，以及并列和随机化规则。

[Angelopoulos 与 Bates 的教程](https://arxiv.org/abs/2107.07511)介绍了完整框架。生物学应用中的相关细胞、近缘序列、校准集调参，都可能破坏前提，即使这行代码完全正确。

运行 `python examples/analyze.py` 可复算。[脚本](examples/analyze.py)、[模拟与理论汇总](examples/coverage-simulation.csv)及[结果和版本](examples/analysis-results.json)均已保存。API 给出一个有限分位数，不等于给出了有限样本覆盖保证。
