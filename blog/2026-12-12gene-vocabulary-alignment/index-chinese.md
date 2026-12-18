---
title: "形状没错，基因全错：一次 PBMC 输入对齐检查"
date: 2026-12-12
categories: [bioinformatics, machine-learning, technical-notes]
image: figures/alignment-confusion.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*本文于 2026 年 12 月 18 日重写并实际运行分析；页面日期保留原文章归档日期。*


模型加载成功，输入列数也对，输出还是一组加起来等于 1 的概率。程序从头到尾没有报错。

但第 100 列已经不是训练时的那个基因了。

这个错误讲起来很简单。不过，单靠检查 shape，到底能不能发现？我把一份真实 PBMC 表达矩阵的列顺序打乱，再按基因名恢复，用同一个模型比较三次输出。

## 模型不动，只改输入接口

数据包含 2,638 个细胞和 1,838 个筛选后的基因。按文件已有注释分层划分：1,582 个细胞用于拟合，1,056 个用于技术测试，随机种子为 17。StandardScaler 只在拟合细胞上训练，分类器使用逻辑回归，`C=0.1`。

这里的特征筛选、前期预处理和注释已经用过完整数据，所以**不能把它包装成独立的细胞类型预测评测**。我们只检查一个固定计算：同样的模型，能被输入错位影响到什么程度？

三种输入分别是：正确顺序；随机打乱列后直接转成 NumPy；打乱后按原基因顺序重新索引。打乱种子同样为 17。细胞没换，表达值没换，基因名也没丢；真正改变的是交给模型时的位置。

![忽略基因顺序前后的预测混淆矩阵。](figures/alignment-confusion.png)

*1,056 个技术测试细胞的实际结果。颜色按每行已有注释归一化，格内数字为细胞数。已有注释不能当成独立确认的生物学真值。*

与已有注释的一致率从 **92.80% 降到 34.75%**。对这次检查更直接的结果是：**62.22% 的细胞改变了预测类别**。前者依赖参考标签，后者直接告诉我们输入接口对固定模型造成了多大影响。

正确对齐时，模型也不是每类都预测得好，稀有类别尤其值得单独查看。图里按行归一化，就是为了让小群体的失败也看得见，而不是被数量很多的 T 细胞盖过去。

## 概率格式完全正确，结果仍可以错得很远

![预测改变的位置，以及逐细胞概率变化的分布。](figures/alignment-recovery.png)

*左图共用文件已有 UMAP，测试细胞叠加在全体细胞背景上；红色表示预测类别改变，蓝色表示未改变。右图统计每个细胞所有类别中最大的概率绝对变化。*

每个细胞取一个“变化最大的类别概率”，这些变化的均值达到 **0.6351**。这已经远不只是阈值附近的小波动。然而，输出仍是规范的概率分布，检查概率之和根本不会报警。

按名字恢复列顺序后，与原预测相比，最大概率差为 **0**。这个恢复实验很关键：信息并没有被破坏，只是被送到了错误的位置。

## 保存模型时，也保存它认识的基因顺序

下面是接口检查的核心片段，假设输入仍是保留基因名的 pandas DataFrame：

```python
expected = pd.Index(training_gene_ids)
assert expected.is_unique
assert incoming.columns.is_unique
assert set(incoming.columns) == set(expected)
aligned = incoming.reindex(columns=expected)
assert aligned.columns.equals(expected)
probabilities = model.predict_proba(scaler.transform(aligned))
```

这里故意要求基因集合完全相同。缺基因时，单独调用 `reindex` 可能补进缺失值；再统一填零，则额外引入了一种表达假设。重复基因符号、带版本号的 Ensembl ID，也应该有明确的处理规则，不能随手清理字符串就算完成。

细胞行同理：把预测接回元数据时，应按 cell ID 对齐，不能假定一次合并之后行顺序还在。保存一份模型要求的基因表，比只记录 `n_features=1838` 有用得多。

这条经验针对按固定矩阵位置解释特征的模型。明确用 token 携带基因身份的模型，接口要求可以不同。先读清输入约定，再决定需要检查哪些顺序。

[特征顺序表](examples/feature-contract.csv)和[逐细胞预测](examples/predictions.csv)均已保存。模型能加载、矩阵大小正确，只是检查的起点。

## 数据与复现

这里重新分析的是 [Scanpy 的 PBMC3k 处理后示例](https://scanpy.scverse.org/en/stable/api/generated/scanpy.datasets.pbmc3k_processed.html)：2,638 个细胞、1,838 个筛选特征，以及文件内已有的 PC、UMAP 和 Louvain 注释。所用 `.raw` 是保存下来的对数表达矩阵，**不是原始 UMI 计数**。所有面板共用同一套 UMAP 坐标；邻居在 PC 空间计算，不在二维图上计算。

这些表示和注释都来自整份数据。与已有注释一致，只能作为技术检查，不能当作独立的生物学准确率；也不能由此推断新供者上的表现。

下载[原始 H5AD 文件](https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad)，在文章目录执行：

```bash
python examples/analyze.py ARTICLE_NAME /path/to/pbmc3k.h5ad
```

把 `ARTICLE_NAME` 换成本篇完整目录名。[已运行脚本](examples/analyze.py)、[数据来源与 SHA-256](examples/input-source.json)、[环境版本](examples/requirements.txt)和[结果文件](examples/analysis-results.json)随文保存。脚本会核对输入文件的哈希值。文中的打乱、扩散和缩放属于计算实验，不能当成新测序数据。
