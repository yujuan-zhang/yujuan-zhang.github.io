---
title: "把“IC50 大于上限”填成上限，回归曲线会怎样？"
date: 2026-12-16
categories: [bioinformatics, machine-learning, technical-notes]
description: "Eighty simulated assay datasets compare clipping, deletion and a fitted censored likelihood as the detection limit changes."
image: figures/censoring-fits.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并实际运行下文分析；归档日期保留不变。*


表格里写着 `IC50 > 31.6 μM`。回归程序需要一个数字，于是填成 31.6。程序可以跑了，但它学到的是一条实验并没有测出的精确值。

这次不只比较两个似然数值，而是拟合完整的响应关系，看看处理上限的方式会怎样影响斜率。

**本文全部响应数据都是模拟的，没有分析真实药物实验或临床数据。**模拟的价值在于：知道真实的条件均值，可以直接检查拟合偏到哪里。

## 先生成关系，再加测量上限

设变换后的响应为：

$$z=\log_{10}(IC50/\mu M)=1+1.5x+\varepsilon,\quad
x\sim U(-1,1),\quad\varepsilon\sim N(0,0.45^2).$$

每组 600 条独立记录，种子 200–279 共生成八十组数据。对每一组相同的潜在数值，分别施加 $c=0.5,1,1.5,2$ 四个上限。超过上限的值，只记录“大于 c”。$c=1.5$ 对应浓度约 31.6 μM。

比较三种拟合：把超限值填成上限后做普通最小二乘；删除超限记录后做最小二乘；使用删失高斯回归，同时估计截距、斜率和残差标准差。

![一组模拟数据的拟合，以及不同删失比例下的斜率。](figures/censoring-fits.png)

*模拟数据上的实际拟合。左图三角形表示仅知道超过上限的记录，不是恰好测到该高度；黑色虚线是真实对数响应条件均值。右图为八十组独立生成数据的平均结果，不是八十个生物学重复。*

上限为 1.5 时，平均 **33.86%** 的记录被右删失。真实斜率是 1.5；填上限后的平均估计为 **1.0717**，删除后的估计为 **1.1703**，删失似然拟合为 **1.4996**。

第一种方法把高响应压平；第二种方法优先删除实际结果较高的记录，留下的样本也变了。所以，“不填，直接删掉”并不是自动中性的处理。

## 一条“大于上限”贡献什么信息？

未删失值贡献正态密度；右删失值贡献超过界限的概率：

$$P(Z>c\mid x)=\Phi\left(\frac{\mu(x)-c}{\sigma}\right).$$

```python
mu = X @ theta[:2]
sd = np.exp(theta[2])
right_censored_nll = -log_ndtr((mu - limit) / sd)
```

完整脚本把它与未删失记录的负对数密度合在一起，并检查优化是否收敛。这里用 `log_ndtr` 稳定地计算对数概率，避免先算很小的尾概率、再取对数时发生下溢。

模型并没有偷看到超限记录的真实值。它使用的是实际可观察的信息：结果落在界限以上。此次拟合效果好，也因为所拟合分布恰好符合模拟数据的生成分布。

![斜率的抽样变化，以及与已知真实均值的误差。](figures/censoring-diagnostics.png)

*左图为上限 1.5 时八十组模拟数据的经验分布；右图为每次拟合与该组已知条件均值曲线的 RMSE。这是模拟中才能直接计算的检查，不是真实新药物面板的测试性能。*

此时三种方法的平均条件均值 RMSE 分别约为 **0.3178、0.2743、0.0324**。删失越严重，留下的信息越少；即使似然写对，也不能保证大部分值都超限时仍然估得很精确。

## 换成真实 IC50 表，还要注意什么？

变换响应时，界限也必须一起变。正浓度取 log10 保持不等号方向；换成按摩尔浓度定义的负对数 pIC50，会反转方向。本例 `IC50 > 31.6 μM` 对应 `pIC50 < 4.5`，不能继续保留大于号。

还要保存单位、assay、上下界和删失原因。一条失败的剂量反应曲线，不一定能当成固定实验上限。不同 assay 的界限、选择流程和方差结构混在一起，也可能违反这个简单模型的假设。

[XGBoost AFT 官方文档](https://xgboost.readthedocs.io/en/stable/tutorials/aft_survival_analysis.html)提供了有界标签的具体接口；本篇实际使用 SciPy 拟合小型高斯回归，没有运行 XGBoost，也没有验证某个真实药物任务适合 AFT。

运行 `python examples/analyze.py` 可复算。[已运行脚本](examples/analyze.py)、[960 次拟合记录](examples/simulation-fits.csv)、[一组模拟观测](examples/example-observations.csv)和[结果及环境版本](examples/analysis-results.json)均已保存。这里的拟合均值在对数尺度上；直接取指数，不能随意称为原始 IC50 的算术平均值。
