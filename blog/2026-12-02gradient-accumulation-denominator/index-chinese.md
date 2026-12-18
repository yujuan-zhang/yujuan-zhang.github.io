---
title: "Loss 看着差不多，累积梯度真的一样吗？"
date: 2026-12-02
categories: [bioinformatics, machine-learning, technical-notes]
description: "Actual PyTorch backward passes compare full-batch and microbatch gradients, then follow the error into an SGD parameter update."
image: figures/gradient-audit.png
resources: [index-chinese.html, "figures/**", "examples/**"]
format:
  html:
    include-in-header: lang-switch.html
---

*2026 年 12 月 18 日重写并实际运行下文分析；归档日期保留不变。*


梯度累积常见的写法，是把 loss 除以累积步数。但每个 microbatch 里有效 token 数不同时，这个操作可能悄悄换掉训练目标。

原来的例子只比较两个平均数。这次直接运行 PyTorch 的反向传播，再走一次优化器更新，检查模型里到底哪里变了。

## 五条序列，121 个有效残基

构造五条长度分别为 **7、13、29、61、11** 的氨基酸 token 序列，字母表大小为二十，三分类标签按确定性规则生成。这不是实测蛋白标签。

模型由八维 embedding 和三分类线性层组成，共 **187 个参数**。使用 CPU、float64，不加 dropout、BatchNorm 或 padding，每个残基独立处理。这样可以先把分母问题单独看清楚。

从完全相同的参数出发，比较三种计算：

- 拼接全部 121 个残基，一次计算平均交叉熵。
- 每个 microbatch 计算损失之和，**除以 121** 后反向传播。
- 每个 microbatch 先算平均损失，再**除以五**后反向传播。

三者都等整个累积组结束，才更新参数。

![实际参数梯度的比较。](figures/gradient-audit.png)

*真实 PyTorch 计算，输入为合成 token。左图比较全部 187 个梯度分量；中图显示平均 microbatch 均值造成的绝对差；右图为另外构造的两条序列。右图中长度与 token 内容同时变化，不能当成普遍的纯长度定律。*

正确归一化后，每个梯度分量与完整 batch 的最大差仅 **2.78 × 10⁻¹⁷**。先平均 microbatch 均值的方法，相对 L2 梯度误差达到 **0.3773**，与参考梯度的余弦相似度为 **0.9394**。

这不只是学习率整体变大或变小，梯度方向也改变了。学习率为 0.1，执行一次 SGD 后，参数的最大差异为 **0.01053**；正确累积仍在浮点精度范围内一致。

## 每个残基到底分到了多少权重？

按全部 token 平均时，每个残基的权重是 $1/121$。先平均五个 microbatch 的均值时，第 $j$ 条序列中的残基权重变成 $1/(5n_j)$。

七个残基的短序列中，一个残基的权重大约是六十一个残基长序列中的 **8.7 倍**。两种目标都可以有用途，但不能说它们等价。

![两种目标隐含的序列权重和残基权重。](figures/token-weights.png)

*执行案例中的精确权重。左图为每条序列占整个目标的份额；右图为拼接后每个残基的权重。这不是模型学到的 attention。*

## 把分母放在 backward 旁边

下面的解释片段假设 microbatch 及其有效标签 mask 已经定义：

```python
optimizer.zero_grad()
total_valid = sum(int(mask.sum()) for _, _, mask in microbatches)
assert total_valid > 0
for x, y, mask in microbatches:
    logits = model(x)
    loss_sum = F.cross_entropy(logits[mask], y[mask], reduction="sum")
    (loss_sum / total_valid).backward()
optimizer.step()
```

这不是可以单独运行的完整脚本。[实际运行版本](examples/analyze.py)使用没有 padding 的 token 列表，复制相同初始参数，并在绘图前断言梯度一致。全被 mask 的 microbatch 也需要明确处理，不能对空张量直接求均值；分布式训练还要考虑同步要求。

[Hugging Face 关于梯度累积的修正说明](https://huggingface.co/blog/gradient_accumulation)讨论了语言模型中的同类分母问题。本例只隔离这个机制，没有评测某个当前 Trainer 版本。

## 等价的边界在哪里？

真实网络可能有 dropout 或依赖 batch 的状态。每个 microbatch 分别裁剪梯度，也不同于全部累积后统一裁剪。混合精度、分布式梯度平均和框架自带的损失归一化，都可能影响最终计算；手动除一次，再让框架自动除一次，同样会出错。

所以，大训练之前，我会用一个确定性小例子，同时比较梯度和一次参数更新。先决定是让残基、蛋白还是患者获得相同权重，再选择分母。节省显存的实现，应当保留原先想优化的目标。

运行 `python examples/analyze.py` 可复算。[逐参数梯度](examples/parameter-gradients.csv)、[核对表](examples/gradient-check.csv)以及[结果与环境版本](examples/analysis-results.json)均已保存。这里没有评估任何生物学预测性能。
