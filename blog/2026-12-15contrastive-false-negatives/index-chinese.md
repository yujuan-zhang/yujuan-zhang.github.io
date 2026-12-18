---
title: "对比学习的 loss 降了，保住的是哪种细胞关系？"
date: 2026-12-15
categories: [bioinformatics, machine-learning, technical-notes]
description: "Two actually trained PBMC projection objectives reveal a trade-off between cell-instance retrieval, annotation neighborhoods and representation rank."
image: figures/contrastive-neighbors.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


同一个细胞的两个噪声视图应该靠近，那其他细胞是不是都该推远？要看目标是识别单个细胞、保留大类状态，还是分辨状态内部的变化。

这里在固定的小批 PBMC 上，比较两种明确的目标：只有配对视图为正样本；或者借已有注释，把同类都设为正样本。后者是**有监督的 oracle 诊断对照**，不是无监督解决假阴性的方法。

## 表示不变，batch 也不变

从[处理后 PBMC3k](https://scanpy.scverse.org/en/stable/api/generated/scanpy.datasets.pbmc3k_processed.html)随机取 128 个细胞，使用前三十个已有 PC，逐细胞归一化，再各加两份标准差为 0.08 的高斯扰动。这是计算视图，不是两次独立分子测量，也不是已验证的测序增强策略。

无 bias 的线性层把三十维投影到十二维，再做 L2 归一化。两种方法从相同权重出发，温度 0.2，在同一双视图 batch 上训练 250 步 Adam。

单正样本目标只认配对视图；oracle 对所有已有注释相同的其他视图平均 log probability。两者都排除自身比较。

![两种目标训练后的细胞相似性。](figures/contrastive-neighbors.png)

*同一批第一视图细胞的实际学习余弦相似度，按已有注释排序。对角线遮白，两图共享色阶。这是训练 batch 内诊断，不是留出生物学性能。*

Oracle 的注释方块更清楚，这本来就是预期，因为训练直接用了注释。不能再用这些方块证明模型独立发现了类别。

## 看看负样本梯度花在哪里

训练之前，先统计负样本 softmax 概率质量里，有多少落在同一大类注释的细胞上。单正样本损失对负 logit 的导数，是 softmax 概率除以 batch 大小，因此这个比例也描述了负 logit 梯度绝对值的分配。

同注释份额的均值为 **53.03%**，中位数 **59.27%**。但把这些细胞全叫作“假阴性”，已经偷偷假设了它们在目标任务中应该等价。两个 CD4 T 细胞可以同名，却存在值得保留的状态差异。

[Debiased Contrastive Learning 论文](https://arxiv.org/abs/2007.00224)分析了采样负例混入语义相似对象的问题。本例用标签 oracle 展示目标的后果，没有实现论文的修正方法。

![负样本概率质量，以及两种目标实际保留的关系。](figures/contrastive-audit.png)

*左图为初始化时按注释分组的诊断。右图为训练后 batch 内指标，有效秩除以十二以共用纵轴。两种正样本目标不同，原始 loss 不直接比较。*

单正样本版本，配对视图 top-1 检索达到 **99.22%**，同注释十近邻比例为 **55.47%**。Oracle 把后者提高到 **96.17%**，但单细胞实例检索降到 **27.34%**，有效秩从 **11.86 降到 4.40**。

这是不同的成功标准。把细胞压成注释团块，可能有利于粗粒度任务，也可能丢掉群内差异。有效秩汇总中心化表示的方差结构；目标本来就要归类时，秩降低也不自动代表失败。

## 别让评估自己回答自己

注释来自同一份 RNA 数据，而且训练与检查使用同一批 128 个细胞，这些数值只能展示学到的几何，不是泛化估计。PCA 也来自整份处理后数据。

真正比较时，需要留出细胞或供者、合理视图和独立下游证据。用标签定义正例，就明确叫有监督；没有标签时，换采样方法或加去偏修正，也会引入需要检验的假设，不会自动告诉我们哪些细胞应该等价。

按[数据来源与哈希](examples/input-source.json)获取文件后，运行 `python examples/analyze.py /path/to/pbmc3k.h5ad`。[完整脚本](examples/analyze.py)、[细胞 ID](examples/batch.csv)、[负样本份额](examples/negative-mass.csv)、[目标指标](examples/objective-metrics.csv)和[结果及版本](examples/analysis-results.json)均已保存。Loss 下降，最终还是要连接到一个说清楚的生物学目标。
