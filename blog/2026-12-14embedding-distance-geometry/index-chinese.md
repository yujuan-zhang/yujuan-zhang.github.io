---
title: "只换了距离，单细胞的邻居为什么就变了？"
date: 2026-12-14
categories: [bioinformatics, machine-learning, technical-notes]
image: figures/distance-audit.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*本文于 2026 年 12 月 18 日重写并实际运行分析；页面日期保留原文章归档日期。*


“欧氏距离还是余弦距离？”看起来像一个很小的参数选择。但在邻居图里，它决定了哪些细胞有机会互相影响。

这次固定 PBMC3k 的前 30 个 PC，分别找两种距离下的邻居。没有重新训练模型，没有换批次整合方法，UMAP 坐标也不动。只改一件事：怎么算“近”。

## 两种距离，问的不是同一个问题

欧氏距离同时受向量方向和长度影响；余弦相似度通过归一化点积比较方向，定义见 [scikit-learn 文档](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.pairwise.cosine_similarity.html)。

非零向量归一化到单位长度后，有：

$$\|\hat x-\hat y\|^2=2(1-\cos(x,y)).$$

因此，先逐行归一化，再用欧氏距离，邻居排序应与余弦距离一致，数值并列情况除外。但在归一化之前，两者保留的信息不同。这个公式本身不告诉我们哪种更符合生物学。

每个细胞找 20 个邻居，排除自己。用 Jaccard 比较两个邻居集合 $E$ 和 $C$：

$$J=\frac{|E\cap C|}{|E\cup C|}.$$

![同一份 PBMC 表示中，邻居集合改变的程度。](figures/distance-audit.png)

*实际 PC 空间计算结果，投影到同一套已有 UMAP。左图为逐细胞 Jaccard；中图比较 PC 向量长度与 Jaccard；右图比较两种距离下同注释邻居的比例，重叠点可对应多个细胞。*

Jaccard 中位数为 **0.4815**。两边各 20 个邻居时，这相当于共有 13 个邻居、并集有 27 个；不能理解为“每份邻居列表只共享 48%”。约 **59.0% 的细胞**，Jaccard 小于 0.5。

可是，邻居与查询细胞具有相同已有注释的平均比例，几乎没有变化：欧氏距离为 **0.9143**，余弦距离为 **0.9138**。粗粒度的细胞类型指标很稳定，具体邻居却换掉了不少。只看一个 purity 均值，很容易漏掉这种变化。

## 跟着一个细胞看

![一个变化最大的查询细胞，以及向量缩放的对照实验。](figures/neighbors-case-study.png)

*前两图选择全体细胞中 Jaccard 最小的一个，属于检查后挑出的极端例子，不能代表所有细胞。青色星号为查询细胞，粉色点为邻居。右图是人工缩放 PC 向量后的邻居稳定性。*

`AATCAAACTATCGG-1` 的两组 20 近邻，没有一个重合。[按排名列出的邻居 ID](examples/query-neighbors.csv)已经保存，可以逐个核对。这里不能按 UMAP 上看起来离得远近来判断对错：邻居始终是在原 PC 空间计算的。

再做一个对照：随机抽取 20% 的 PC 向量，乘以 3，方向不变。这是计算扰动，不是新的生物学状态，更不是重新测了一次序。余弦邻居全部保持不变；欧氏邻居在缩放前后的 Jaccard 中位数为 **0.6667**。

把原 PC 向量逐行归一化后，两种距离在本次计算中给出完全一致的排序，也核对了前面的公式。计算使用 float64，减少邻居边界处的舍入差异。

## 要不要去掉长度，是一个分析决定

向量长度可能包含技术因素，也可能包含生物学信号，还可能两者都有。对于中心化后的 PC，余弦比较的是相对于这个表示原点的方向；不能自动理解成“已经去除了测序深度的表达相似性”。PC 向量长，也不等于这个细胞的文库大。

只因为图更稳定就归一化，可能丢掉有用信号；保留所有长度差异，也可能把不希望保留的变化带进邻居图。需要先说明这个表示里哪些变化值得保留，再检查下游结论是否受影响。

把邻居数改成 10、20、40，Jaccard 中位数分别约为 **0.4286、0.4815、0.4815**。邻居身份变化并不只发生在某一个 k，但变化程度与 k 有关。

实际比较时，我会固定细胞和表示，先看重合程度，再追踪不稳定细胞，最后检查真正关心的下游结果。已有注释也来自同一份表达数据，不能仅凭注释一致率，就判定哪个距离更符合生物学。[逐细胞检查表](examples/neighborhood-audit.csv)保留两种结果，让选择有依据，而不急着宣布一个赢家。

## 数据与复现

这里重新分析的是 [Scanpy 的 PBMC3k 处理后示例](https://scanpy.scverse.org/en/stable/api/generated/scanpy.datasets.pbmc3k_processed.html)：2,638 个细胞、1,838 个筛选特征，以及文件内已有的 PC、UMAP 和 Louvain 注释。所用 `.raw` 是保存下来的对数表达矩阵，**不是原始 UMI 计数**。所有面板共用同一套 UMAP 坐标；邻居在 PC 空间计算，不在二维图上计算。

这些表示和注释都来自整份数据。与已有注释一致，只能作为技术检查，不能当作独立的生物学准确率；也不能由此推断新供者上的表现。

下载[原始 H5AD 文件](https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad)，在文章目录执行：

```bash
python examples/analyze.py ARTICLE_NAME /path/to/pbmc3k.h5ad
```

把 `ARTICLE_NAME` 换成本篇完整目录名。[已运行脚本](examples/analyze.py)、[数据来源与 SHA-256](examples/input-source.json)、[环境版本](examples/requirements.txt)和[结果文件](examples/analysis-results.json)随文保存。脚本会核对输入文件的哈希值。文中的打乱、扩散和缩放属于计算实验，不能当成新测序数据。
