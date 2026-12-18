---
title: "Attention 最大的位置，为什么不是贡献最大的位置？"
date: 2026-12-11
categories: [bioinformatics, machine-learning, technical-notes]
description: "An actual multi-head block on a beta-globin sequence reconstructs its scalar output and compares projected terms with alanine replacements."
image: figures/attention-audit.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


同一条 β-globin 序列里，平均 attention 最大在 **95 位**，直接项绝对值最大在 **121 位**，丙氨酸替换效应最大却在 **65 位**。

它们来自同一个计算块、同一个输出，并不矛盾。Attention、加性分解和输入扰动，本来就在回答不同问题。

## 先做一个账能算清楚的块

使用[UniProt 快照](examples/hbb.fasta)中的人 β-globin P68871，共 147 个残基。输入为 24 维 embedding 加正弦位置编码，经过三头 attention，无 bias、无 dropout。用固定随机向量，把 **query 第 65 位**的输出投影成一个标量。

权重刻意不训练，种子为 17。这是实现检查，不是 β-globin 功能模型，标量没有生物学单位。真实序列提供实际输入尺寸，却不会让随机 attention 自动获得生物学意义。

对 head h、输入位置 j，保留 attention 系数、value 投影和对应的输出投影。若读出向量为 w，直接项为：

$$c_{hj}=a_{qj}^{(h)}\,w^T W_O^{(h)}v_j^{(h)}.$$

把所有项相加，可以在浮点精度内重构输出 **−0.4828580136921483**。与简单的“权重乘一个标量”相比，这里实际计算了多头投影和符号。

![Attention、直接投影项，以及重新计算后的完整替换效应。](figures/attention-audit.png)

*实际诊断块计算。虚线是 query 位置；三行纵轴含义和尺度不同，不能按图上高度横向比较。本例没有使用训练好的蛋白功能预测器。*

直接项可以为负，也可以在不同 head 间抵消。只平均 attention 系数，会丢掉投影后的方向和被乘上的 value 信息。

## 再改变输入，把整个块重算一遍

逐位置把氨基酸 embedding 换成丙氨酸，保留位置编码，再运行整个块，读取同一个标量。原本就是丙氨酸的位置，替换效应按定义为零。

非 query 残基改变时，key、value 都可能变化，其他位置分到的 attention 也会重新调整。query 残基改变时，连 query 向量本身也变了。因此，完整替换效应不等于原先那一项直接贡献。

![三个诊断量相关，但不能互相替代。](figures/attention-perturbations.png)

*每个点是一个残基，颜色按序列位置变化；左图比较 attention 与直接项绝对值，右图比较直接项与完整丙氨酸替换效应的绝对值。*

Attention 与直接项绝对值的 Spearman 相关为 **0.3941**；直接项与替换效应绝对值的相关为 **0.6339**。这些数值只描述这个固定种子的诊断块，不能推广成解释方法的普遍优劣。

替换效应最大的是 query 第 65 位，也很好理解：这次干预改变的不只是被查看的内容，还改变了 attention 提问的方式。

## 画序列 logo 之前，先写清解释对象

这里能精确分解，是因为模型只有无 bias 的 attention 块和固定线性读出。真正 Transformer 的残差、前馈非线性、LayerNorm 和后续层，都需要另行计算。某一层的局部项相加，不自动等于最终表型预测的解释。

[Attention 与解释性的讨论](https://aclanthology.org/N19-1357/)关心的是证据能支持什么，不等于 attention 没用。[PyTorch 多头接口](https://docs.pytorch.org/docs/stable/generated/torch.nn.MultiheadAttention.html)也把是否平均 head 作为一个选择，本次实际运行版本为 2.2.2。

运行 `python examples/analyze.py` 可复算。[完整代码](examples/analyze.py)、[编码辅助代码](examples/protein_encoder.py)、[逐残基记录](examples/residue-audit.csv)和[重构结果及版本](examples/analysis-results.json)均已保存。若要讨论生物学，应该在经过验证的训练模型上重做，并与独立扰动证据比较；这里三个峰都不是因果残基的发现。
