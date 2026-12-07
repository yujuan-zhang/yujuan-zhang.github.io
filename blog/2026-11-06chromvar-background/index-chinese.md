---
title: "先别急着说转录因子被激活：chromVAR 用了什么背景？"
date: 2026-11-06
---

某个 motif 的分数在一群细胞里特别高，图也很漂亮。接下来很容易写成：“这个转录因子被激活了。”

我会先往回看一步：这个分数用了什么背景峰？这个问题没那么吸引眼球，却常常决定后面的解释靠不靠谱。

今天用四行矩阵拆开 **chromVAR** 的一部分计算。这不是新方法发布：[原始论文发表于 2017 年](https://www.nature.com/articles/nmeth.4401)，通过汇总带有相同 motif 或其他注释的峰，在稀疏可及性数据里提取变化，同时处理技术偏差。读新的单细胞图谱时，理解分数的参照仍然很有用。

## 一、先弄清楚比较的是什么

假设计数矩阵的行是峰，列是细胞。先算每个峰占整个数据集总计数的比例，再乘以某个细胞的总计数，就得到这个峰在该细胞中的期望计数。

对一组含 motif 的峰，分别加总观测值与期望值，再计算：

```text
原始偏差 =（观测值 − 期望值）/ 期望值
```

[作者的实现](https://github.com/GreenleafLab/chromVAR/blob/master/R/compute_deviations.R)还会减去背景偏差的均值，得到校正后的偏差；再除以背景偏差的标准差，得到偏差 Z 分数。两者的单位不同，校正偏差 0.5 和 Z 分数 0.5 不是一回事。

这里的期望来自汇总数据，不是一个未经处理的对照样本，也不是转录因子绝对结合量的预测。

## 二、四个峰，就能看出问题

下面的计数完全是为教学构造的，没有来自真实实验的条目。

| 峰 | 本例中的角色 | 细胞 1 | 细胞 2 |
|---|---|---:|---:|
| p1 | 含目标 motif 的峰 | 40 | 10 |
| p2 | 假设可比的对照峰 | 40 | 10 |
| p3 | 另一种对照选择 | 10 | 40 |
| p4 | 其他峰 | 10 | 40 |
| 合计 | | 100 | 100 |

每个峰在全数据的 200 个计数里都占 50，因此两个细胞中的期望计数都是 25。p1 的原始偏差分别是 `(40-25)/25 = 0.6` 和 `(10-25)/25 = -0.6`。

减去 p2 的偏差，两个结果都变成 0。如果换成 p3，差异反而加倍，变成 1.2 和 -1.2。

motif 峰的计数一个都没改。改的是我们拿什么来比较。

![不同背景选择下的偏差](figures/deviations.png)

*图 1：原创计算图，展示人工构造数据的精确结果。背景由手工指定，只演示计算逻辑，没有模拟 chromVAR 的背景抽样，也不能据此认定真实数据中的某种信号就是技术偏差。*

用代码算一遍：

```python
counts = [[40, 10], [40, 10], [10, 40], [10, 40]]
depth = [sum(row[c] for row in counts) for c in range(2)]
expected = [[sum(row) / sum(depth) * d for d in depth]
            for row in counts]
raw = [[(o - e) / e for o, e in zip(row, exp)]
       for row, exp in zip(counts, expected)]
matched = [raw[0][c] - raw[1][c] for c in range(2)]
wrong = [raw[0][c] - raw[2][c] for c in range(2)]
print(raw[0], matched, wrong)
```

```text
[0.6, -0.6] [0.0, 0.0] [1.2, -1.2]
```

[完整脚本](examples/background_demo.py)会检查数字、保存 [JSON 结果](examples/results.json)，并生成配套 SVG。正文图由已执行的 [base R 脚本](examples/plot_deviations.R)生成。只用 Python 标准库，本文已经实际执行。

只有一组对照，无法估计一个有用的背景标准差。因此这里算到校正偏差就停下。再报一个 Z 分数，就超出了这个小例子提供的信息。

## 三、随机抽一些峰，不一定就是好背景

[官方教程](https://bioconductor.org/packages/release/bioc/vignettes/chromVAR/inst/doc/Introduction.html)说明，背景峰会匹配 **GC 含量和平均可及性**。可以用 `getBackgroundPeaks()` 取得背景峰索引，再显式传给 `computeDeviations()`。

这种比较关心的是：相对于这些测量属性相近的峰，目标 motif 所在的峰是否还有额外变化？如果改成从全体峰中均匀随机抽取，问题就变了。背景数量再多，也可能与目标峰系统性地不同。

小例子还有一个不能略过的限制：p2 和 p3 的平均计数相同，而且我们没有提供序列和 GC 信息。因此，无法从这四行判断真实匹配程序会更倾向谁。“可比对照”是人为设定的情境，不是程序从数据里识别出的结论。匹配两个属性，也不保证所有变化来源都一样。

校正后等于零，表示相对于这个参照没有额外偏差。它不等于区域关闭，更不等于转录因子不存在。

## 四、真正跑数据时，我会留下什么

下面是**没有实际执行的接入模板**，函数接口已对照官方文档检查。它需要真实的过滤后计数、行顺序一致的 motif 注释，以及匹配的基因组；本文不附带这些输入。

```r
# Prerequisites: filtered peak-by-cell counts in a SummarizedExperiment,
# genomic rowRanges and matching motif annotations in exactly the same order.
# genome must be a BSgenome object matching the peak coordinate assembly.
library(chromVAR)
set.seed(20261106)
counts_gc <- addGCBias(counts_filtered, genome = genome)
bg <- getBackgroundPeaks(counts_gc)
dev <- computeDeviations(counts_gc, annotations = motif_ix,
                         background_peaks = bg)
corrected <- deviations(dev)
z <- deviationScores(dev)
saveRDS(list(background = bg, deviations = dev), "chromvar-results.rds")
sessionInfo()
```

除了保存 RDS，我还会保存峰坐标和顺序。背景索引记的是行号：换了峰的排列，行号就指向了别处。设置随机种子，不能修好基因组版本不匹配，也不能修好错位的注释。

比较分数前，先检查三件事：

- **身份是否一致：** 计数矩阵、基因组坐标和 motif 注释，是不是同一批峰、同一种排列？
- **参照是否一致：** 待比较的细胞，是否使用同一套峰集合和背景生成过程？
- **结果是否稳定：** 分别看不同生物学样本，并适当改变过滤条件或背景抽样，主要模式还在不在？

每个样本单独运行，汇总期望和抽到的背景都可能改变。把这些 Z 分数放到同一张图上，不会自动让它们的参照变得相同。解释跨样本差异之前，应先把分析设计交代清楚。

## 五、motif 的名字，不是蛋白测量结果

motif 是 DNA 上的一类序列模式。不同转录因子可能识别相近的模式。如果两个因子在注释矩阵中的 motif 命中列完全相同，依赖这些列的可及性计算就没有信息把它们区分开。

这件事不需要换一个更大的模型才能理解。可以加入 RNA、蛋白测量或靶向占据实验寻找额外证据，但这些测量回答的问题不同，要分别说明。

写图注时，我会先写“含 motif X 的峰具有更高的 chromVAR 偏差 Z 分数”。要进一步说某个具体蛋白被激活，还需要另一块证据。

**范围与运行说明：** 本例是确定性的教学数据，不是性能评测，也不是 chromVAR 的完整复刻。Python 计算、base R 绘图和 SVG 生成已经运行；R 模板和原始测序分析没有运行。来源核查日期为 2026 年 11 月 6 日。在本文目录执行 `python3 examples/background_demo.py` 可以重算。
