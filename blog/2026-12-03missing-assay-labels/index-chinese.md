---
title: "缺失标签填零后，有的指标还变好了，这就对了吗？"
date: 2026-12-03
categories: [bioinformatics, machine-learning, technical-notes]
description: "Twenty-four actual Tox21 classifier fits expose how missing-as-negative changes probability levels without forcing every ranking metric to worsen."
image: figures/missing-label-audit.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


多任务 assay 表里的空白很麻烦。填成零，训练就方便了；但也相当于替实验写下一个原表没有提供的阴性结论。

这次在真实 Tox21 数据上比较两种处理。有些 average precision 填零后反而提高了。它没有把空白变成可信阴性，只说明排错不能指望所有指标都会配合着变差。

## 输入简单一点，评估条件固定

[DeepChem 的 Tox21 发布表](https://deepchem.readthedocs.io/en/latest/api_reference/moleculenet.html#tox21-datasets)有 7,831 行、十二个核受体或应激响应端点。排除本次 RDKit 无法解析成有限描述符的八条 SMILES 后，保留 **7,823 个分子**；端点记录中 **17.06% 缺失**。

缺失只说明这份发布表没有提供可用二分类标签。不能仅凭空白，就断定实验从未做过；也可能是结果不确定、被过滤或其他原因。

使用八个描述符：分子量、logP、TPSA、氢键供受体数、可旋转键数、环数及 sp3 碳比例。按 canonical SMILES 分组随机划分，种子 17，训练 5,476 个分子、测试 2,347 个。相同规范化结构不跨边界，但这仍不是骨架留出或前瞻评估。

Scaler 只在训练分子上拟合。每个端点训练两个相同特征、C=1 的逻辑回归：一个只用已知标签，一个把缺失补零后使用全部训练行。**两者只在同一批已知测试标签上比较**，总共实际拟合二十四个模型。

![真实标签矩阵，以及平均预测概率的改变。](figures/missing-label-audit.png)

*左图为前 200 个成功解析分子，缺失、零、一使用离散颜色，不在类别间插值；右图显示十二个端点在各自已知测试标签上的结果。只标注部分名称避免拥挤，颜色对应训练缺失比例。*

十二个端点的平均预测概率全部下降。以 **SR-MMP** 为例，从 **0.1549 降到 0.1076**，而已知测试标签中的阳性率为 276/1,706，约 **16.18%**。

## 排序变好，概率仍然可能变差

![两种标签处理下的逐任务指标。](figures/missing-label-metrics.png)

*实际留出指标。线连接同一个任务的两种处理，不是学习曲线、显著性证据或独立生物学重复。*

SR-MMP 的 average precision 从 **0.5081 升到 0.5200**，Brier 却从 **0.10395 变差到 0.11251**。在已观察的结果里，排序稍好了一点，概率水平却偏得更明显。

因此，不能因为排行榜上提高了一点，就认定补造标签是对的。错误的观测处理，也可能通过改变有限模型的偏好，让某个指标碰巧改善。

真正训练多任务网络时，可以先选择有效测量，再计算损失：

```python
observed = torch.isfinite(target)
assert observed.any()
loss = F.binary_cross_entropy_with_logits(
    logits[observed], target[observed]
)
```

这是实现片段，不是本次逻辑回归脚本。先在 NaN 标签上算 loss，再乘零，仍可能留下 NaN。全空 batch 需要明确处理；把全部有效条目一起平均，还会让测得多的任务权重更大，与每个任务等权不同。

Mask 也解决不了选择偏差。只在已知标签上评估，回答的是已测子集上的问题；如果实验优先测某类候选，这个子集可能不代表全部候选。[MoleculeNet 论文](https://doi.org/10.1039/C7SC02664A)提供基准背景，并不替这些简单描述符模型证明新化学系列上的可靠性。

运行 `python examples/analyze.py` 可复算。[源快照](examples/tox21.csv.gz)、[划分](examples/split.csv)、[任务指标](examples/task-metrics.csv)、[逐分子预测](examples/test-predictions.csv)和[结果与版本](examples/analysis-results.json)均已保存。保留缺失，首先是保留实验事实，不是保证每个分数都上涨。
