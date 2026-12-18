---
title: "区间没有重叠，模型输入却重叠了"
date: 2026-11-26
categories: [bioinformatics, machine-learning, technical-notes]
description: "An actual hg38 CpG-island audit follows 737 disjoint regions through five input-window lengths and verifies a component-based split."
image: figures/window-locus.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并实际运行下文分析；归档日期保留不变。*


样本表里的两个区域没有重叠，不代表模型收到的两段序列也没有重叠。只要在中心两侧扩展窗口，原本干净的训练、测试边界就可能被重新连起来。

这次使用真实的 [UCSC hg38 注释表](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/) `cpgIslandExt`。它记录的是 **CpG 岛，不是 ATAC peaks**。我们只检查区间几何，不假设这些位置在某个细胞中开放。

## 一直跟到最终输入的坐标

保留 chr22 区间，按起点排序，依次排除与上一个保留区间重叠的记录，得到 **737 个互不重叠的区域**。种子 17 随机分出 221 个测试区域和 516 个训练区域。

以 `floor((start + end)/2)` 为中心，分别构造 512、1,024、2,114、4,096、8,192 bp 的定长窗口。这些窗口是人为构造的模型输入；没有提取 DNA，也没有训练网络。

![真实注释区间及扩展后的模型窗口。](figures/window-locus.png)

*真实 hg38 chr22 坐标。青色为训练，粉色为测试。图中选择的是 2,114 bp 设置下跨集合重叠最大的一对，属于事后挑选的极端案例，不是随机位点。*

原区间没有交集，扩展后却共享 **1,604 bp**，约占各自输入的 **75.9%**。也就是说，同一段坐标范围的大部分内容，会出现在评估边界两侧。

这还不能直接说模型分数被抬高多少。本次没有拟合预测器，也没有比较序列内容；确认的是一种精确的输入依赖，而原始区间检查没有发现它。

## 窗口越长，影响有多大？

![不同窗口长度下的跨集合重叠，以及逐窗口分布。](figures/window-audit.png)

*由真实注释计算得到。左图统计至少与一个训练窗口相交的测试窗口比例；右图记录每个测试窗口与单个训练窗口共享比例的最大值，包括零。这不是模型性能，也不是进化序列相似性。*

512 bp 时，221 个测试窗口中只有 **1 个**与训练窗口重叠。2,114 bp 时变成 **12 个，即 5.43%**，涉及十三对跨集合区间。8,192 bp 时达到 **67 个，即 30.32%**。

但每种设置下，“最大共享比例”的中位数仍然是零，因为多数测试窗口没有重叠。只报一个中位数，会漏掉受影响的子集；只展示最夸张的位点，又会让人高估问题的普遍程度。总体分布和具体案例应该放在一起看。

## 划分要经得起后续提取

对于半开区间，交集长度为：

```python
shared = max(0, min(end_a, end_b) - max(start_a, start_b))
```

这里按**最终窗口**的重叠关系连边，再把连通分量整体分配到训练或测试集，最后检查真实分界是否仍有交集。2,114 bp 时有 706 个分量，最大分量含四个区域；这次分配得到 221 个测试区域，跨集合字面重叠为零。

它堵住的是已经定义的坐标重叠路径，不能消除附近调控背景的相关性、其他染色体上的重复序列、共享供者或预训练暴露。按染色体留出也是一种评估设计，但本例只有一条染色体，没有评估它。

实际提取器还要记录染色体边界、补齐或截断规则、基因组版本和训练时的随机位移。如果划分后才加 jitter，而分组或隔离带没有包含全部可能位置，边界还可能再次被打开。

[ChromBPNet 工作流](https://github.com/kundajelab/chrombpnet)就是需要区分区域名称与序列上下文的实际例子。这里的五种宽度只是敏感性检查，并没有训练五个 ChromBPNet 模型。

[注释快照](examples/cpgIslandExt.txt.gz)、[保留区间和分组](examples/regions-and-splits.csv)、[汇总表](examples/window-audit.csv)、[已运行脚本](examples/analyze.py)及[结果和输入哈希](examples/analysis-results.json)均随文保存。运行 `python examples/analyze.py` 可复算。检查评估边界时，应该一直跟到最后一个改变模型输入的操作。
