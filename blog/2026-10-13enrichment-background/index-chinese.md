---
title: "通路显著了，但你拿它和哪些基因比？"
date: 2026-10-13
---

筛出来 100 个基因，其中 20 个属于一个免疫相关基因集。富集分析结果看上去很漂亮。

解释结果之前，先问一个不那么吸引人的问题：**哪些基因本来有机会进入这份名单？**

这个问题决定了背景基因集，也叫 universe。它是统计模型的一部分，不是函数最后随手填的参数。

## 1. 同样是 20 个命中，可以有两种解释

来看一个构造的例子。实验实际检验了 2,000 个基因，其中 400 个属于某个基因集。最后选出 100 个基因，有 20 个命中。

换两种背景，计算会怎样？

| 数量 | 实际检验的基因 | 全基因组背景 |
| --- | ---: | ---: |
| 背景基因数 N | 2,000 | 20,000 |
| 背景中的基因集成员 K | 400 | 500 |
| 入选基因数 n | 100 | 100 |
| 入选的基因集成员 k | 20 | 20 |
| 期望命中数 nK/N | 20 | 2.5 |
| 富集倍数 (k/n)/(K/N) | 1 | 8 |
| 单侧原始 p 值 | 0.542 | 5.26 × 10⁻¹³ |

这不是 RNA-seq 实测结果，而是人工构造并计算的例子。较大背景额外加入了 18,000 个基因，其中只有 100 个属于该基因集；在这个设定里，这些额外基因没有机会在实验中入选。

命中名单没有变，参照人群变了。与实际检验的基因相比，20 个命中正好是期望值；与扩大的背景相比，它们却显得异常多。

![名单不变，比较背景改变](figures/background.svg)

*图 1. 使用上述构造计数绘制的原创示意图。背景更大，不意味着背景更合适。*

这不代表背景越大，p 值就一定越小。N 和 K 都会影响结果，也不能挑一个更容易显著的背景。

## 2. 这个检验到底在问什么？

过度代表分析（ORA）把一份筛选后的名单，与一个参照群体比较。[富集分析基础文档](https://yulab-smu.top/biomedical-knowledge-mining-book/enrichment-foundations.html)介绍了对应的单侧超几何检验。

列联表可以写成：

| | 属于基因集 | 不属于基因集 |
| --- | ---: | ---: |
| 入选 | k | n − k |
| 未入选 | K − k | N − K − n + k |

零假设把入选名单视为从 N 个背景基因里等概率、不放回地抽取 n 个。p 值回答：在这个模型下，至少出现 k 个命中的概率是多少？真实基因可能不满足这些假设；检验也不能直接证明通路活性或因果关系。

下面是[配套 Python 脚本](examples/background_demo.py)里的核心计算，只需要标准库：

```python
from math import lgamma, exp, fsum

def logchoose(n, k):
    if not 0 <= k <= n:
        return float('-inf')
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)

def upper_tail(N, K, n, k):
    return min(1.0, fsum(
        exp(logchoose(K, i) + logchoose(N - K, n - i)
            - logchoose(N, n))
        for i in range(k, min(n, K) + 1)
    ))

print(upper_tail(2000, 400, 100, 20))    # 约 0.542
print(upper_tail(20000, 500, 100, 20))   # 约 5.26e-13
```

例子的计数符合列联表约束。完整脚本检查了这些约束，还用小规模的直接组合数计算核对实现。这里每次只检验一个基因集，得到原始 p 值。真实分析同时检验许多基因集，需要多重检验校正。

## 3. 在看结果之前，先确定背景

差异表达名单的背景，应从该比较中真正有资格入选的基因出发，并考虑前面的过滤。不要只拿显著基因作背景，也不要默认整个基因组都参加了比赛。

没有可用证据的基因、检验前被过滤的基因，以及检验过但不显著的基因，不是一回事。如果独立过滤影响了哪些基因能满足你的校正 p 值筛选规则，要记录它怎样改变入选资格。校正 p 值缺失也应查原因，不能一律处理。

靶向 panel 的背景，应先从 panel 成员考虑。按细胞类型做分析时，不同细胞类型的可检验基因也可能不同。这些背景对应不同条件下的问题，横向比较时要留意。

注释还会再过滤一遍。[GO 富集文档](https://yulab-smu.top/biomedical-knowledge-mining-book/go-enrichment.html)介绍了 `enrichGO` 与背景参数。检查 ID 类型、物种、重复、未映射基因，以及最后实际进入检验的背景。传进去 12,000 个 ID，不代表 12,000 个都参加了检验。

```r
# 未运行的模板；两组 ID 都是去重后的 ENTREZID 字符串。
# background_ids：该比较中有资格入选的基因，不只是显著基因。
stopifnot(is.character(background_ids), is.character(selected_ids))
stopifnot(!anyDuplicated(background_ids), !anyDuplicated(selected_ids))
stopifnot(all(selected_ids %in% background_ids))

result <- clusterProfiler::enrichGO(
    gene = selected_ids,
    universe = background_ids,
    OrgDb = org.Hs.eg.db::org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH"
)
```

保存筛选规则、输入与映射后的基因数、注释日期或版本，以及软件版本。上面的断言只检查你提供的 ID，不能证明每个 ID 都有相关 GO 注释。

## 4. 背景对了，不代表偏差全消失

即便都有资格入选，不同基因进入差异表达名单的概率也可能不同。[Young 等人（2010）](https://link.springer.com/article/10.1186/gb-2010-11-2-r14)提出 GOseq，处理 RNA-seq 富集分析中与基因长度和表达有关的选择偏差。

这与把没机会入选的基因放进背景，是两类问题。背景合适，只是选对了比较人群，不会让每个基因的检出能力相同。是否需要长度校正，取决于测定方式和筛选过程；不能直接把 bulk reads 的假设搬到 UMI 数据里。

![解释富集结果前的三项检查](figures/checks.svg)

*图 2. 原创流程示意图。入选资格、注释覆盖与选择偏差，需要分别检查。*

写下“免疫通路被激活”之前，看看究竟哪些基因支持这个结果、它们上调还是下调，以及实验到底测量了什么。把上调和下调混在一起做 ORA，不会自动给出方向。多个重叠 GO 条目也可能反复讲述同一批基因。

一份有用的报告，会说明选了什么、与什么比较，以及合理改变设定后结论是否稳健。尝试其他有科学依据的背景，是为了理解不确定性，不是为了寻找显著。

在本文目录运行完整例子：

```bash
python3 examples/background_demo.py
```

*资料核查日期：2026 年 10 月 13 日。Python 计算已运行，结果保存在 [results.json](examples/results.json)。R 代码是未运行的模板；本文没有分析真实生物数据。*
