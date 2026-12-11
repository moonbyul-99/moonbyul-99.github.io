---
layout: post
title: 文章标题写在这里
date: 2026-12-11 14:00:00 +0800
section: tech            # tech = 技术博客；notes = 个人感想（线上以此字段为准）
tags: [计算生物学, scRNA-seq]
author: 孙睿
description: 一句话摘要，会作为标题下方的副标题显示（可选）
# subtitle: 也可以单独写副标题；不写则使用上面的 description（可选）
header-img: img/20250114/gondolin.jpg   # 题图，可省略；省略后文章页不显示大图
published: true          # 改成 false 就只在本地保留、不出现在列表里
---

开头一两段写清楚这篇在讲什么。首页列表和标签页的摘要会自动取正文开头
大约 96 个字，所以开头不要写废话。

## 第一节：用二级标题分节

正文段落，首行会自动缩进。行内公式写成 $x_i$，行间公式单独成段：

> 行内公式里**不要写裸的 `|`**（例如 `$|V|$`）：kramdown 会把含 `|` 的整行
> 当成表格，段落会被拆成好几列。写成 `$\lvert V \rvert$`（或 `$\lVert x \rVert$`）即可。

$$
\mathrm{MMD}(P,Q) = \left\| \mu_P - \mu_Q \right\|_{\mathcal{H}}^2
$$

### 三级标题会进入目录

正文、列表、引用都按标准 Markdown 写：

- 列表项一
- 列表项二

> 引用写在段落前加 `>`，渲染成左侧细线的引文。

代码块一定要在开头三个反引号后写语言名，这样才有语法配色和右上角的语言标签：

```python
def hello(name: str) -> None:
    print(f"hello, {name}")
```

表格用标准 Markdown 表格：

| 参数 | 说明 |
| --- | --- |
| `n_comps` | PCA 主成分数量 |
| `batch_key` | 批次列名 |

图片放在 `img/YYYYMMDD/` 目录下，引用时用站点绝对路径，不要写内联样式
（主题会自动处理边框和大小）：

![图注写在这里](/img/20261211/screenshot.png)

## 最后

收尾一段。正文里的 `##` 和 `###` 会自动生成文章页左侧的目录，不需要额外配置。
