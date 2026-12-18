---
title: "只给平均值加 mask，为什么还救不回蛋白向量？"
date: 2026-12-01
categories: [bioinformatics, machine-learning, technical-notes]
description: "A real beta-globin sequence passes through a diagnostic Transformer to separate attention masking from final pooling masking."
image: figures/padding-audit.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并运行分析，保留原归档日期。*


同一条蛋白，不应该因为 batch 多分配了一些 padding，就得到不同的汇总向量。对常见的平均池化来说，masked mean 很必要；但如果 padding 已经改变了有效残基的隐藏状态，最后再遮住它，仍然不够。

这里用真实的人 β-globin 序列 **P68871，147 个残基**，来自[已审阅 HBB 查询快照](examples/hbb.fasta)。计算工具是一个刻意不训练的网络：24 维 embedding、正弦位置编码、一个三头 Transformer 编码层，前馈宽度 48，dropout 为零。

它用来检查张量行为，不是有生物学用途的预训练蛋白模型。随机权重足以暴露实现错误，但不能说明蛋白表示的质量。

## 蛋白不动，只增加 padding

把同一序列分别编码到 147、176、224、320、448 个 token。比较四种实现：两个 mask 都加、只加 attention mask、只加 pooling mask、两个都不加。使用 CPU float64。

![汇总向量的变化，以及最终 pooling 无法修复的隐藏状态变化。](figures/padding-audit.png)

*同一真实序列上的实际诊断网络计算。左图相对于无额外 padding 的单条编码；右图显示只遮住 pooling 时，有效残基状态已经改变。不同 padding 长度是人为压力测试，不是新蛋白。*

长度 448 时，两个 mask 都正确使用，汇总向量只变化 **1.17 × 10⁻¹⁶**。只遮住最后的均值，L2 差仍为 **0.4426**，有效隐藏坐标的最大差达到 **0.3193**。

只加 attention mask 可以保住有效残基状态，但最终向量仍变化 **1.8636**，因为平均值混进了 padded query 的输出。key-padding mask 排除的是被关注的 padding key，并不保证所有 padding 位置的输出自动为零。

## 两个 mask，保护两个环节

```python
hidden = encoder(tokens, src_key_padding_mask=padding_mask)
valid = (~padding_mask).unsqueeze(-1)
pooled = (hidden * valid).sum(dim=1) / valid.sum(dim=1)
```

片段假设每条序列至少有一个有效残基。这个 API 的 key-padding mask 用 `True` 表示 padding，pooling 则需要有效位置为真。其他 attention API 的布尔约定可能不同，不能只看变量名就照搬。

位置编码也说明了为什么 `padding_idx=0` 不够：即使查表得到零向量，加上位置编码后也不再是零。后续 attention、残差和归一化还会继续改变它。embedding 的规则没有替所有后续步骤完成 masking。

[PyTorch attention 文档](https://docs.pytorch.org/docs/stable/generated/torch.nn.MultiheadAttention.html)解释了这些角色。本次实际运行版本为 PyTorch 2.2.2，版本已保存；没有测试所有优化 attention 后端。

![逐残基差异，以及真实混合长度 batch 的对照。](figures/padding-states.png)

*左图汇总每个有效残基各隐藏坐标变化的范围；右图比较同一蛋白单独编码与放入三条蛋白 batch。落在对角线上是数值一致，不是生物学验证。*

混合 batch 的最大坐标差为 **1.11 × 10⁻¹⁶**。这个检查值得保留，因为只在单条输入里改变 padding 预算，并没有覆盖真实组 batch 的全部操作。

换成预训练模型，还要把 tokenizer 一起检查：特殊 token、残基 mask、截断和位置偏移都会影响 pooling。应在评估模式下，同时比较有效隐藏状态与最终向量，并按 dtype 和后端选择容差。全被 mask 的输入也需要明确策略。

运行 `python examples/analyze.py` 可复算。[编码器辅助代码](examples/protein_encoder.py)、[padding 核对表](examples/padding-audit.csv)、[汇总坐标](examples/pooled-vectors.csv)以及[结果和来源哈希](examples/analysis-results.json)均已保存。最终向量是否稳定，应该从完整流程验证，而不是从最后一个除法推断。
