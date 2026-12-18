---
title: "温度调高之后，变小的不只是概率差"
date: 2026-12-10
categories: [bioinformatics, machine-learning, technical-notes]
description: "Actual PBMC teacher/student fits connect temperature scaling, logit-gradient magnitude, loss weighting and rare-group recall."
image: figures/distillation-audit.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


学生模型可能悄悄地不再从教师那里学到多少东西，却没有任何报错。温度提高之后，不只软标签变了，梯度的尺度也变了；硬标签项不动时，两部分的相对影响自然不同。

这次用处理后的 PBMC3k 实际训练教师与学生，不再只对一个二分类 sigmoid 求导。

## 固定数据，也固定学生能看到的信息

[Scanpy 处理后文件](https://scanpy.scverse.org/en/stable/api/generated/scanpy.datasets.pbmc3k_processed.html)含 2,638 个细胞、已有 PC 和 Louvain 注释。分层划分得到 1,582 个训练、1,056 个测试细胞，标准化只在训练行拟合。

逻辑回归教师看三十个 PC，八分类线性学生只看前五个。教师与已有测试注释的一致率为 **94.98%**，NLL 为 **0.1373**。原表示和注释已经用过完整数据，因此这是损失实现比较，不是独立生物学准确率或新供者验证。

温度取 1、2、4、8，学生都训练 250 个完整 batch 的 SGD 步骤，学习率 0.2，比较两个初始化。损失均由一半硬标签交叉熵、一半教师—学生软 KL 构成；区别仅是是否给软项乘 T²。

![初始软损失梯度，以及实际训练后的测试结果。](figures/distillation-audit.png)

*左图固定学生初始 logits，只改变温度；其他面板为同一划分的两次初始化均值，不是独立数据集。NLL 和一致率都相对已有注释计算。*

原始学生 logit 梯度范数从 **T=1 的 0.02132**，降到 **T=8 的 0.000703**。乘 T² 后，T=8 为 **0.04499**，并没有精确回到 0.02132。这个因子补偿的是高温下的量级变化，不是让所有温度完全等价。

## 把 KL 的方向和分母写出来

温度 T 下，教师概率为 q、学生为 p，软损失对学生 logit 的导数与 `(p − q)/T` 成比例。固定有限 logits 时，高温下概率差本身也往往按 1/T 缩小，这就是[原始蒸馏文章](https://arxiv.org/abs/1503.02531)中 T² 的常见依据。

```python
soft = F.kl_div(
    F.log_softmax(student_logits / T, dim=1),
    F.softmax(teacher_logits / T, dim=1),
    reduction="batchmean"
)
loss = 0.5 * hard_cross_entropy + 0.5 * T * T * soft
```

本例教师 logits 冻结。PyTorch 这里第一个参数是对数概率，第二个是目标概率；`batchmean` 按 batch 大小除，换一种 reduction 还可能多出类别数因子。[KL 官方文档](https://docs.pytorch.org/docs/stable/generated/torch.nn.KLDivLoss.html)说明了区别，实际运行版本为 2.2.2。

T=4 时，两次初始化的平均测试一致率，从不乘因子的 **91.48%**，变为乘因子的 **93.04%**；平均 NLL 从 **0.2794 变为 0.2040**。这比较的是固定训练预算下不同有效目标和优化过程，不能全部归因于温度提供了更多信息。[只用硬标签的对照](examples/hard-label-baseline.csv)平均一致率已为 **92.95%**、NLL 为 **0.2451**，准确率很接近乘因子的学生。因此，相比未缩放 T=4 的明显提升，很大一部分涉及损失权重，而不是教师额外带来了很大的准确率收益。

![T=4 时，教师和学生在哪些类别仍然失败。](figures/distillation-classes.png)

*种子 17 的逐类 recall。学生只看五个 PC，教师看三十个；统一色阶，不能用总体高分替所有小群体背书。*

Dendritic cells 的十五个测试细胞，教师预测对 **10 个**，乘因子的学生对 **2 个**，未乘的对 **1 个**。损失尺度修正不能自动找回输入丢掉的信息，这么小的样本量也不支持很强的稀有细胞性能结论。

按[来源与哈希](examples/input-source.json)下载数据后，运行 `python examples/analyze.py /path/to/pbmc3k.h5ad`。[完整代码](examples/analyze.py)、[学生指标](examples/student-metrics.csv)、[初始梯度](examples/initial-gradients.csv)、[分类别结果](examples/class-recall.csv)和[汇总与版本](examples/analysis-results.json)均已保存。温度、混合权重、分母和训练步数，应该放在同一个实验描述里。
