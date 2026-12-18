---
title: "蛋白放进测试集了，近亲可能还在训练集里"
date: 2026-11-24
categories: [bioinformatics, machine-learning, technical-notes]
description: "A real UniProt beta-globin sequence audit reveals both cross-split similarity and the imbalance created by connected-component splitting."
image: figures/protein-audit.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并实际运行下文分析；归档日期保留不变。*


换了一个 accession，不一定就换了一个预测问题。测试蛋白可能与训练集里的某条序列几乎一样。

这次直接下载 UniProt 查询 `gene:HBB AND reviewed:true` 返回的一页 120 条已审阅记录。保留长度 130–170、只含二十种标准氨基酸的序列后，剩下 113 条。这是一批刻意选择的近缘序列，不能代表整个蛋白数据库。

## 测试蛋白离训练集有多近？

先用 [Biopython 全局比对](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html)计算所有序列对，替换矩阵为 BLOSUM62，gap-open 为 −10，gap-extension 为 −0.5。

这里的一致性定义为：比对后相同残基数，除以两条完整序列中较长的长度。覆盖度则是残基与残基配对的列数，除以同一个长度。不同工具可能采用不同分母，不能只看一个百分比就直接比较。

种子 17 随机划分出 85 条训练序列和 28 条测试序列。对每条测试序列，记录它与训练集之间最高的一致性。

![真实蛋白的一致性矩阵，以及测试序列最近训练邻居的分布。](figures/protein-audit.png)

*实际 UniProt 序列及全局比对结果。矩阵为展示而按平均连接聚类重排。右图两种划分的样本数不同，不能当成同等条件下的分类器性能比较。*

随机测试集的最近训练邻居，一致性中位数达到 **96.92%**。28 条测试序列中，有 26 条，即 **92.86%**，能在训练集找到一致性至少 80% 的近亲。

这并不自动说明划分无效。如果目标就是预测熟悉蛋白群里的另一个成员，它可能符合实际用途。但拿它证明模型能处理陌生家族，就缺乏说服力。本次没有训练分类器，因此不能把这个数字说成准确率被抬高了多少。

## 把近亲放在一起，也有代价

当一致性至少 80%、覆盖度至少 90% 时连边，然后把每个连通分量整体分配给训练或测试集。

```python
adjacency = (identity >= 0.80) & (coverage >= 0.90)
n_groups, groups = connected_components(adjacency, directed=False)
# 整组分配后，再检查实际边界。
assert not adjacency[np.ix_(test_rows, train_rows)].any()
```

关键是“连通”：A 接近 B、B 接近 C，就会把三者连在一起，即使 A 和 C 本身没达到阈值。

脚本用种子 17 打乱分量顺序，累计选择测试组，直到至少达到 25% 的目标。80% 阈值下有十四个分量，但整组加入之后，测试集一下变成 **89 条，训练集只剩 24 条**。最近训练邻居的一致性中位数降到 71.43%，与此同时，评估条件也明显改变了。

![阈值改变时的分组结构，以及一条具体序列的近亲。](figures/protein-components.png)

*左图分别显示分量数和最大分量中的序列数，虽然都使用计数轴，含义不同。右图包含查询序列自身，作为一致性为 1 的对照，不把自己算作训练邻居。*

改成 90% 阈值后有四十个分量，这次分配恰好得到 28 条测试、85 条训练。70% 时，较大的近缘群让比例更难控制。为了凑一个好看的比例，再悄悄拆开连通组，就破坏了原先承诺的分离规则。

## 发表分数时，应该一起保存什么？

我会保存划分 ID、比对与覆盖度定义、分量大小，以及测试序列到训练集的最近相似性分布。若有任务标签，还应该比较一个最近邻基线。对于预训练模型，下游划分也不能证明测试蛋白没在预训练中出现；那是另一个需要检查的信息来源。

本例使用短、长度相近的序列和全局比对。多结构域蛋白、片段序列或大数据库，需要更合适的搜索方法和覆盖度规则。[DataSAIL 研究](https://www.nature.com/articles/s41467-025-58606-8)讨论了更一般的依赖关系划分；这里没有复现该方法。

数据来自 [UniProt API](https://www.uniprot.org/api-documentation/)，只取一页 120 条，并非查询的全部结果。[原始 FASTA](examples/hbb.fasta)、[一致性矩阵](examples/pairwise-identity.csv)、[划分汇总](examples/split-summary.csv)和[逐条测试记录](examples/test-neighbors.csv)均已保存。运行 `python examples/analyze.py` 可复算；[完整脚本](examples/analyze.py)及[结果、版本和输入哈希](examples/analysis-results.json)随文提供。
