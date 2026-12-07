---
title: "批次和处理组是同一列时，校正还能做什么？"
date: 2026-10-14
---

对照组全部在周一建库，处理组全部在周五建库。PCA 把两组分得很漂亮。

这是处理效果、建库日期，还是两者都有？

如果批次确实带来额外差异，把它加入模型通常是合理的。但有一种情况，加进去会暴露问题，而不是解决问题：**批次与处理组记录了完全相同的信息。**

今天不用下载测序数据，直接复现这个问题。下面的样本和表达值都是教学构造。

## 1. 先看样本表，再看 PCA

假设有六个独立样本：

| 样本 | 批次 | 条件 |
| --- | --- | --- |
| S1 | A | control |
| S2 | A | control |
| S3 | A | control |
| S4 | B | treated |
| S5 | B | treated |
| S6 | B | treated |

有生物学重复，但任何一个批次内部都没有处理与对照的比较。再往 A 加十个对照、往 B 加十个处理样本，问题仍然存在。

![完全混杂的设计与交叉安排](figures/design.svg)

*图 1. 原创示意图。左边：处理变化时，批次也一起变化。右边：每个批次都有两种条件，每种组合有两个独立样本。*

PCA 总结的是表达数据里的变化。它不能补出样本表里缺失的比较，仅凭分群形状也不能确定差异来源。

## 2. 把公式展开成数字

[R 的 model.matrix 文档](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/model.matrix.html)介绍了怎样把分类变量展开成设计矩阵。明确参考水平，使用通常的 treatment 编码：

```r
meta <- data.frame(
  batch = factor(c("A", "A", "A", "B", "B", "B"), levels=c("A", "B")),
  condition = factor(c("control", "control", "control", "treated", "treated", "treated"),
                     levels=c("control", "treated"))
)
X <- model.matrix(~ batch + condition, data=meta)
print(X)
print(c(rank=qr(X)$rank, columns=ncol(X)))  # 秩为 2，列数为 3
```

三列分别是截距、批次 B 和处理组：

```text
1  0  0
1  0  0
1  0  0
1  1  1
1  1  1
1  1  1
```

后两列一模一样。列满秩的设计能为各个系数提供独立信息；这里想估计三个系数，矩阵的秩却只有二。

[DESeq2 文档的 “Model matrix not full rank” 部分](https://www.bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#model-matrix-not-full-rank)把完全混杂列为报错原因之一。冗余变量、缺失的分类组合也可能造成问题，所以看到报错应该检查矩阵，不能只凭提示就认定原因。

## 3. 三种解释，得到完全一样的拟合

先用一个简单线性模型看清问题：

```text
拟合表达 = 截距 + 批次效应 × 是否批次 B
                + 处理效应 × 是否 treated
```

这里的表达单位是任意构造的，不是在拟合 RNA-seq 计数。观测值为 `[3, 4, 5, 7, 8, 9]`，两组均值是 4 和 8。

下面三种解释，都会得到 `[4, 4, 4, 8, 8, 8]`：

| 解释 | 截距 | 批次效应 | 处理效应 |
| --- | ---: | ---: | ---: |
| 差异全归给批次 | 4 | 4 | 0 |
| 差异全归给处理 | 4 | 0 | 4 |
| 两边各分一半 | 4 | 2 | 2 |

残差也完全相同。更一般地，把一个效应增加任意数，再从另一个效应减去相同的数，所有样本的拟合值都不变。

```python
import numpy as np

condition = np.array([0, 0, 0, 1, 1, 1])
batch = condition.copy()
X = np.column_stack([np.ones(6), batch, condition])
beta_batch = np.array([4., 4., 0.])
beta_treatment = np.array([4., 0., 4.])
np.testing.assert_allclose(X @ beta_batch, X @ beta_treatment)
print(X @ beta_batch)  # [4. 4. 4. 8. 8. 8.]
```

![不同系数分配产生相同拟合](figures/ambiguity.svg)

*图 2. 使用已计算教学例子绘制的原创图解。现有样本只提供批次效应与处理效应之和的信息。*

最小二乘求解器仍可能返回一组系数。这个例子里，NumPy 的最小范数解把差异平分。这只是选择一个解的数学规则，不证明技术与生物学各贡献一半。

同样，加入先验或正则化也可能让程序返回唯一答案。但拆分依据来自新增的假设，不是这六个样本突然提供了新信息。

## 4. 批次校正不能补出什么？

想去掉批次、保留处理效应，首先得有合理依据把两者分开。在上述模型中，这些样本没有提供这个依据。

忽略处理因素，只移除批次，可能把你想研究的组间差异一起去掉。把处理放进“保护”设计，也不会补出独立的批次比较。换名字、调换公式顺序，都不会改变已有信息。

[Chatomics 的批次效应文章](https://divingintogeneticsandgenomics.com/post/batch-effect-correct-or-not-bulk-rnaseq/)讨论了画图时调整数据、差异分析时在模型中处理批次的区别。本文聚焦的是更前面的设计问题：如果两种来源无法分开，图和统计解释都要受这个限制。

设计合适时，DESeq2 通常保留符合要求的计数输入，在公式里一起建模批次和条件。[DESeq2 原始论文](https://link.springer.com/article/10.1186/s13059-014-0550-8)介绍了它的负二项模型。上面的线性例子只是解释设计问题，不是复现整个计数分析。

```r
# 未运行的 DESeq2 模板；先确认设计和输入符合要求。
# counts：基因 × 样本；meta 行顺序必须与计数列顺序一致。
stopifnot(identical(colnames(counts), rownames(meta)))
X <- model.matrix(~ batch + condition, data=meta)
stopifnot(qr(X)$rank == ncol(X))

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData=counts, colData=meta, design=~ batch + condition
)
```

不要因为 PCA 更好看，就把任意减过批次、做过变换的矩阵送进计数模型。

## 5. 更好的设计，增加了什么信息？

图 1 右边每个批次都有两种条件。在加性模型下，批次内比较帮助估计处理效应，跨批次比较帮助估计批次效应。

```r
meta_balanced <- data.frame(
  batch = factor(rep(c("A", "B"), each=4), levels=c("A", "B")),
  condition = factor(rep(c("control", "control", "treated", "treated"), 2),
                     levels=c("control", "treated"))
)
Z <- model.matrix(~ batch + condition, data=meta_balanced)
stopifnot(qr(Z)$rank == ncol(Z))  # 秩为 3
```

完全平衡很有帮助，但不是满秩的必要条件。反过来，满秩也不保证分析可靠：条件重叠太少、重复不足、异常样本或错误假设，都可能让估计不稳定。如果不同批次的处理效应不同，加性模型也可能不够。

收数据之前，把条件与建库日期、中心、板号及其他可能的技术因素列成交叉表。条件允许时，随机化并把不同条件分配到各处理批次。记录真实批次；随手编的重复编号不自动等于批次。

如果实验已经完全混杂，就如实报告限制。额外的跨批次对照或校准信息，只有在明确、合理的假设下才能帮助拆分。最有力的补救，往往是新增真正提供缺失比较的观测。

## 自己运行检查

[基础 R 脚本](examples/design_check.R)打印样本交叉表并检查秩；[NumPy 脚本](examples/design_demo.py)检查相同拟合与秩变化。两者已实际运行，输出保存在脚本旁。

```bash
Rscript --vanilla examples/design_check.R
python3 examples/design_demo.py
```

DESeq2 模板没有运行，本文也没有分析真实生物数据。下次画 PCA 之前，先花一分钟看看样本表。有时最有用的分析，就是发现实验从来没有做过哪一种比较。

*资料核查日期：2026 年 10 月 14 日。全部图解为原创教学图。数值结果见 [results.json](examples/results.json)，基础 R 输出见 [R-check.txt](examples/R-check.txt)。*
