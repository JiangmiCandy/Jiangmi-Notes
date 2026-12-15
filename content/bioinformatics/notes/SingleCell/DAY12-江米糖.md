---
title: "DAY12-江米糖"
date: 2026-04-20
tags:
  - 生信学习
  - 单细胞转录组
  - R语言
source: https://www.kdocs.cn/l/cdETzkfHtlE0
publish: true
---

> 单样本拟时序（有点抽象）

## 1. 拟时序分析

### 1.1 用途：

拟时序分析（Pseudo-time analysis）是一种用于理解细胞状态和细胞命运变化的计算生物学方法。这种分析通常用于单细胞测序数据，其目的是重建细胞发育或疾病进程中的时间序列，即使实际的时间信息不可用。以下是进行拟时序分析的几个主要目的：1. **细胞状态推断**：通过分析单个细胞的基因表达模式，推断细胞在生物学过程中所处的状态。2. **细胞轨迹追踪**：重建细胞从一种状态转变到另一种状态的路径，这有助于理解细胞分化、发育或疾病进展的过程。3. **细胞命运预测**：预测细胞随时间可能采取的发育轨迹，尤其是在干细胞分化或癌症发展的研究中。4. **动态过程建模**：创建细胞状态变化的动态模型，这有助于揭示细胞行为的内在规律和调控机制。5. **细胞亚群识别**：在复杂的细胞群体中识别不同的细胞亚群，并理解它们在生物学过程中的作用。6. **基因调控网络推断**：通过分析基因表达随“拟时间”的变化，推断基因调控网络和信号传导途径。7. **疾病机理探索**：在疾病研究中，拟时序分析有助于揭示疾病发生和发展的分子机制。8. **药物作用机制研究**：通过观察药物处理前后细胞状态的变化，研究药物的作用机制和效果。拟时序分析是一种强大的工具，它可以帮助研究者在没有直接时间标记的情况下，通过基因表达数据来探索细胞状态的变化和动态过程。这种方法在单细胞生物学、发育生物学、癌症生物学和神经科学等领域有着广泛的应用。

### 1.2 理解：

一个非常直观的类比：

想象你有一堆照片：

- 有婴儿、儿童、青少年、成年人、老人
- 但**没有时间标签**

👉 你的任务：把这些照片按“成长过程”排出来

你会怎么做？

- 看脸型、身高、皱纹等特征
- 找“相似程度”
- 推测一个从小到大的顺序

👉 这个“推测出来的顺序”就是**拟时序**

所以：

**拟时序 = 根据基因表达相似性，推测细胞的“发展轨迹”**

### 1.3 具体流程

它具体在做什么：

1. **降维**（比如 PCA / UMAP）

- 把高维基因表达压到2D/3D空间

2. **构建轨迹（trajectory）**

- 用算法（如 Monocle、Slingshot）
- 把点连成一条“路径”或“树”

3. **定义起点**

- 比如干细胞 / 初始状态

4. **计算“伪时间”**

- 每个细胞得到一个数值（0 → 1 或 0 → max）

👉 这个数值就是：**拟时序值（pseudotime）**

### 1.4 处理数据：

```r
rm(list = ls())
library(Seurat)
library(monocle)
library(dplyr)
load("../Day10/sce.Rdata")
scRNA = sce
table(Idents(scRNA))

head(scRNA@meta.data)

DimPlot(scRNA,label = T)
```

![](/bioinformatics/assets/images/DAY12/DAY12-01.png)

输入数据是seurat做完降维聚类分群注释的数据。celltype是细胞类型注释，用以下代码添加：

```r
scRNA$celltype = Idents(scRNA)
```

做拟时序分析通常不是拿全部的细胞，而是拿感兴趣的**一部分**。用subset提取子集即可。因为要使用差异基因来排序，所以要**两类及以上**细胞。基于背景知识选择有进化关系的细胞类型。

**提取两种细胞：**

```r
levels(Idents(scRNA)) #打出来细胞类型供复制
```

然后选择要做拟时序的细胞：

```
scRNA = subset(scRNA,idents = c("NK","CD8 T"))
```

![](/bioinformatics/assets/images/DAY12/DAY12-02.png)

**抽样：**

注意差异分析那里加上了存在即跳过的代码，换了输入数据是要**删除Rdata**重新跑，或者是换一个工作目录跑。

```r
table(Idents(scRNA))

set.seed(1234)
scRNA = subset(scRNA,downsample = 100)
```

如果只想做**一类**细胞的拟时序，有两个选择：二次分群再做（和提取两种细胞是一样的道理），或者是选择其他基因用于排序（在后面有）。

因为`monocle`和`seurat`是两个不同的体系，所以需要将`seurat`对象转换为`monocle`可以接受的`CellDataSet`对象。虽然`monocle3`已经出来很久了，但大家都不约而同的选择`monocle2`，大概就是习惯了吧。

## 2. 创建CellDataSet对象

理论上，`importCDS`函数可以直接把`seurat`对象转换为`CellDataSet`对象，但是`seurat`更新了，`monocle`没有，所以这个函数目前不适配新版的`seurat`对象。

```r
# count矩阵，官方建议用count
ct <- scRNA@assays$RNA$counts
# 基因注释
gene_ann <- data.frame(
  gene_short_name = row.names(ct),
  row.names = row.names(ct)
)
fd <- new("AnnotatedDataFrame",
          data=gene_ann)
# 临床信息
pd <- new("AnnotatedDataFrame",
          data=scRNA@meta.data)
#新建CellDataSet对象
sc_cds <- newCellDataSet(
  ct,
  phenoData = pd,
  featureData =fd,
  expressionFamily = negbinomial.size(),
  lowerDetectionLimit=1)
sc_cds
```

![](/bioinformatics/assets/images/DAY12/DAY12-03.png)

## 3. 构建细胞发育轨迹

**选择基因有不同的策略:**

1. 使用seurat给出的高变化基因
2. 按照平均表达量大于某个数字(比如0.1，官网用的是这个)的基因。
3. 使用不同细胞类型之间的差异基因，differentialGeneTest计算。

根据以往经验，选择使用最后一个策略效果可能会更好。

差异分析是一个非常漫长的过程，几十个细胞都要算上一分钟，所以拟时序非常耗费计算资源。 `cores = 4`是使用4个核来计算。

一定要设置的比总数小，不要有几个核用几个。

```r
sc_cds <- estimateSizeFactors(sc_cds)
sc_cds <- estimateDispersions(sc_cds)
fdif = "diff_test_res.Rdata"
if(!file.exists(fdif)){
  diff_test_res <- differentialGeneTest(sc_cds,
                                        fullModelFormulaStr = "~celltype",
                                        cores = 4)
  save(diff_test_res,file = fdif)
}
load(fdif)
ordering_genes <- row.names(subset(diff_test_res, qval < 0.01))
#查看基因，筛选适合用于排序的，设置为排序要使用的基因
head(ordering_genes)

## [1] "TNFRSF18" "TNFRSF4"  "TNFRSF9"  "EFHD2"    "FGR"      "MARCKSL1"

length(ordering_genes)

## [1] 278

sc_cds <- setOrderingFilter(sc_cds, ordering_genes)
#画出选择的基因
plot_ordering_genes(sc_cds)
```

但是会报错：

![](/bioinformatics/assets/images/DAY12/DAY12-04.png)

**因为Monocle2 还在用旧版本 dplyr 的函数（group_by\_）**

**但你现在的 dplyr 已经把这个函数删除了**

跟gpt商量了一下之后觉得重新配置环境还是太难了，很多镜像都已经没有旧版本了，于是打算直接画：

```r
library(Seurat)
ordering_genes <- VariableFeatures(scRNA)
# 雀润
length(ordering_genes)
head(ordering_genes)

library(ggplot2)

# 取 raw counts
expr <- as.matrix(scRNA@assays$RNA$counts)

# 计算每个基因平均表达
mean_expression <- rowMeans(expr)

# 计算每个基因方差
gene_var <- apply(expr, 1, var)

# 计算离散度
dispersion_empirical <- gene_var / (mean_expression + 1e-6)

# 整理数据
plot_df <- data.frame(
  gene = rownames(expr),
  mean_expression = mean_expression,
  dispersion_empirical = dispersion_empirical,
  is_ordering = rownames(expr) %in% ordering_genes
)

# 去掉异常值
plot_df <- plot_df[is.finite(plot_df$mean_expression) &
                     is.finite(plot_df$dispersion_empirical), ]
plot_df <- plot_df[plot_df$mean_expression > 0 &
                     plot_df$dispersion_empirical > 0, ]

# 作图
ggplot(plot_df, aes(x = mean_expression, y = dispersion_empirical)) +
  geom_point(aes(color = is_ordering), size = 1, alpha = 0.7) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "black")) +
  scale_x_log10() +
  scale_y_log10() +
  geom_smooth(method = "loess", se = FALSE, color = "red") +
  theme_bw() +
  labs(
    x = "mean_expression",
    y = "dispersion_empirical",
    color = NULL
  )
```

![](/bioinformatics/assets/images/DAY12/DAY12-05.png)

**成功拿到了** `ordering_genes`**：**

- 数量：2000
- 说明：这是一组可用的高变基因
- 前几个基因像 `IGKC`、`IGHG4`、`DCN` 也很正常，说明数据里确实有不同细胞群的特征信号

接下来就可以直接画那张“ordering genes 风格图”

**这张图和教程里的核心含义是一致的：**

- 灰点：所有普通基因
- 黑点：你选出的 ordering genes
- 红线：整体趋势

你现在这一步已经不需要继续纠结 Monocle2 的 `plot_ordering_genes()` 了，因为这张图已经能完成同样的展示任务。

##### 但是你以为这就结束了吗？

在群里正好有人问起这个问题，某位不愿透露姓名的老师给出了终极解决方案：

[Monocle史诗级排雷，他们不更新我给你更新](https://mp.weixin.qq.com/s/j50ukeQXDTJbm49AxJzZ-A)

![](/bioinformatics/assets/images/DAY12/DAY12-07.png)

神医啊，啪的一下就给我修好了。

跟gpt吵了几个小时的我简直就像个sb。

然后就是：

```r
#降维
sc_cds <- reduceDimension(sc_cds)
#细胞排序
sc_cds <- orderCells(sc_cds)
```

## 4.绘图展示

### 4.1 发育轨迹图

```r
library(ggsci)
p1 = plot_cell_trajectory(sc_cds)+ scale_color_nejm()
p2 = plot_cell_trajectory(sc_cds, color_by = 'Pseudotime')
p3 = plot_cell_trajectory(sc_cds, color_by = 'celltype')  + scale_color_npg()
library(patchwork)
p2+p1/p3
```

![](/bioinformatics/assets/images/DAY12/DAY12-08.png)

**Pseudotime**数值从小到大就是顺序就是推断的发育顺序。图上的点颜色越深，时间越早，颜色越浅，时间越晚。

**state**是发育的不同阶段，数值越小越靠前。

**celltype**则可以看到具体的细胞类型在时间轨迹图上的分布。

每条线的尽头有些没有画在轨迹上的属于正常。还有，如果你选择的细胞类型太多太杂，或者是多样本数据没有去除批次效应就会分叉太多，像个蜈蚣

#### 4.2 经典的拟时序热图

展示了一些基因是如何随着时间轨迹的变化而渐变的，这个渐变不同于findmarkers，是体现变化过程的，而不是直接给出差异表达的基因。

> 理论上应该是一句代码一行，如果两句代码想放在同一行上就要用`;`隔开。可以减少点`Run`或者按快捷键的次数。

选择了q值最小的50个基因来画热图。数量可以按需调整，其他代码不用改。

```r
gene_to_cluster = diff_test_res %>% arrange(qval) %>% head(50) %>% pull(gene_short_name);head(gene_to_cluster)

## [1] "GNLY"   "IGKC"   "AREG"   "XCL1"   "SOX4"   "TYROBP"

plot_pseudotime_heatmap(sc_cds[gene_to_cluster,],
                        num_clusters = nlevels(Idents(scRNA)),
                        show_rownames = TRUE,
                        cores = 4,return_heatmap = TRUE,
                        hmcols = colorRampPalette(c("navy", "white", "firebrick3"))(100))
```

![](/bioinformatics/assets/images/DAY12/DAY12-09.png)

`num_clusters = nlevels(Idents(scRNA))`是把基因聚成几簇，推荐是由几类细胞就设置几，用nlevels实现了自动化。

`colorRampPalette(c("navy", "white", "firebrick3"))(100)`是把3种颜色切割成渐变的100种颜色，热图设置颜色都是这样设置。

上面的代码得到的100种颜色就是👇

![](/bioinformatics/assets/images/DAY12/DAY12-10.webp)

#### 4.3 基因轨迹图

用感兴趣的基因给轨迹图着色，gs可以换成你想换的基因。

```r
gs = head(gene_to_cluster)
plot_cell_trajectory(sc_cds,markers=gs,
                     use_color_gradient=T)
```

![](/bioinformatics/assets/images/DAY12/DAY12-11.png)

#### 4.4 基因拟时序点图

横坐标是按照pseudotime排好顺序的。

```
plot_genes_in_pseudotime(sc_cds[gs,],
                  color_by = "celltype",
                  nrow= 3, #6个基因所以排了3行，数量有变化时要改
                  ncol = NULL )
```

![](/bioinformatics/assets/images/DAY12/DAY12-12.png)

## 5. 换另外两种来画

> 用了"naive B"和"plasma B"来画

![](/bioinformatics/assets/images/DAY12/DAY12-13.png)

![](/bioinformatics/assets/images/DAY12/DAY12-14.png)

![](/bioinformatics/assets/images/DAY12/DAY12-15.png)

![](/bioinformatics/assets/images/DAY12/DAY12-16.png)

![](/bioinformatics/assets/images/DAY12/DAY12-17.png)

## 对于那张另外画的图

> 我们来看看gpt怎么说

Q：第一张是教程的图，第二章是自己画的图，想问一下自己画的那张图对吗？以及新的写法跟教程的区别在哪里，有没有什么算法改动，详细讲解一下新旧写法以及区别

A:

##### 结论：

你的第二张图 **不是“错图”**，但它 **不是教程那张图的严格复现版**。

它更像是一个**自己手工做出来的“近似替代图”**，能表达“哪些基因更离散、更适合作为排序基因”这个直觉，但**底层算法和教程图并不一样**。

所以：

- 想做展示、帮助理解：**可以用**
- 想严格说“这就是 `plot_ordering_genes(sc_cds)` 的结果”：**不能完全这么说**

### 一、为什么两张图看起来差这么多

你最明显的差异是红线趋势：

- 教程图：红线整体 往下走
- 你画的图：红线整体 往上走

**这不是你画错了，而是因为你们算的根本不是同一个东西。**

### 二、教程图到底是什么

教程那张图，本质来自 Monocle2 的这套流程：

```r
sc_cds <- estimateSizeFactors(sc_cds)
sc_cds <- estimateDispersions(sc_cds)
plot_ordering_genes(sc_cds)
```

它背后做了几件事：

##### 1. 先做标准化

`estimateSizeFactors()` 会先考虑每个细胞测序深度不同的问题。

也就是：

- 有些细胞测得多
- 有些细胞测得少

Monocle 会先把这个差异校正掉。

##### 2. 再做离散度估计

`estimateDispersions()` 不是简单地算一个 `方差 / 均值`。

它是基于 **负二项分布模型** 去估计每个基因的离散度。

也就是说，它考虑的是：

- 计数数据本身的随机性
- 不同表达水平下噪声的变化
- 均值和方差的统计关系

所以教程图里的纵轴虽然也叫 `dispersion_empirical`，但它不是你手算的那种最朴素离散度。

##### 3. 红线不是普通平滑线

教程图里的红线不是简单 `loess` 把点连一下。

它更接近：

> Monocle 基于全体基因的均值-离散度关系，拟合出来的一条“期望离散度曲线”

这条线的作用是：

- 告诉你在某个平均表达量下
- 正常情况下离散度大概应该是多少

黑点如果明显高于红线，说明这些基因比背景更“活跃”、更有信息量。

### 三、你自己画的图到底是什么

你现在的代码本质是：

```r
mean_expression <- rowMeans(expr)
gene_var <- apply(expr, 1, var)
dispersion_empirical <- gene_var / (mean_expression + 1e-6)
```

也就是：

##### 你画的是“原始 counts 的简单离散度图”

**它的特点是：**

1. 用的是 raw counts

没有先做 Monocle 那套 size factor 校正。

2. 离散度定义很简单

你这里实际上是：

![](/bioinformatics/assets/images/DAY12/DAY12-18.png)

这是一个很直观的定义，但它和 Monocle2 的离散度估计**不是同一个统计量**。

### 3. 红线只是 `loess` 平滑

你画的红线只是：

> 把所有点按趋势平滑一下

它不是 Monocle 的“模型期望曲线”。

### 四、为什么你这张图的红线会往上升

因为在你这个新写法里，随着基因平均表达升高，方差通常也会升高，而且往往升得更快。

所以：

![](/bioinformatics/assets/images/DAY12/DAY12-19.png)

很容易随着均值增加而增加，于是红线自然就往上走。

这在 raw counts 里很常见，**并不奇怪**。

### 五、教程图为什么反而往下走

因为 Monocle2 不是直接拿 raw counts 算 `var/mean`。

它做的是：

- 先标准化
- 再在模型框架下估计 dispersion
- 再画经验离散度和期望离散度的关系

经过这种处理后，很多低表达基因会显得“更不稳定”，而高表达基因的离散度在模型下可能趋于平稳或下降，所以会看到一条往下走或者先降后平的红线。

所以这两张图**不是谁对谁错**，而是：

> **统计定义不同，所以形状不同**

### 六、黑点的意义其实也不完全一样

这点非常重要。

##### 1. 教程图里的黑点:

```r
ordering_genes <- row.names(subset(diff_test_res, qval < 0.01))
sc_cds <- setOrderingFilter(sc_cds, ordering_genes)
plot_ordering_genes(sc_cds)
```

也就是：

> 黑点 = Monocle 选出来准备用于排序的基因
> 往往来自差异分析结果

##### 2. 你图里的黑点:

```r
ordering_genes <- VariableFeatures(scRNA)
```

也就是：

> 黑点 = Seurat 选出来的高变基因

它们的意义是：

- 这些基因波动大
- 适合做降维、聚类、下游分析

但它们**不一定等于** Monocle 真正想用来构建拟时序的 ordering genes。

### 七、新旧写法的核心区别

我给你直接整理成表格。

| **项目** | **教程旧写法**              | **你现在的新写法**       |
| -------- | --------------------------- | ------------------------ |
| 工具     | Monocle2                    | Seurat + ggplot2         |
| 输入     | CellDataSet                 | Seurat对象中的 counts    |
| 均值     | Monocle内部处理后的表达均值 | raw counts 的行均值      |
| 离散度   | Monocle基于负二项模型估计   | 简单的 `var / mean`      |
| 红线     | 模型拟合出的期望离散度      | loess 平滑趋势线         |
| 黑点来源 | Monocle 的 ordering genes   | Seurat 的高变基因        |
| 用途     | 严格服务于 Monocle 拟时序   | 近似展示“高变基因更离散” |

### 八、有没有“算法改动”

有，而且改动不小。

你现在不是“换一种写法画同一个算法”，而是：

> **换了一套更简单、更直观的算法来近似表达相似思想**

可以理解成：

##### 3. 教程旧写法:

“统计建模版”

更严格，和 Monocle 后续分析强绑定。

##### 4. 你现在的新写法:

“直观近似版”

更容易跑通，更容易解释，但统计上没那么严格。

### 九、那你的图还能不能用

能用，但你要知道怎么表述。

##### 5. 可以这样说

“基于 Seurat 高变基因和 raw counts 手工绘制了 mean-expression 与 empirical dispersion 的关系图，用于近似展示排序基因相较于背景基因具有更高离散度的特征。”

##### 6. 不建议这样说

“这就是 Monocle2 的 `plot_ordering_genes()` 原始结果。”

### 十、如果想让你的图更接近教程图，怎么改

可以从三个方向逼近：

##### 1. 黑点不要用 `VariableFeatures(scRNA)`

改成真正和细胞类型差异有关的基因，比如：

markers <- FindAllMarkers(scRNA)

ordering_genes <- unique(markers$gene)

这样更接近 Monocle 用差异基因做排序的思路。

##### 2. 不直接用 raw counts 的 `var/mean`

可以先做一点标准化，再算离散度。

这样图形会比现在更接近教程逻辑。

##### 3. 红线不要只用 loess

如果真想更像教程，就要拟合“均值-离散度模型”，而不是只做平滑。

但这一步其实已经开始接近 Monocle 的内部逻辑了，写起来会复杂很多。

### 十一、你现在这张图怎么看

从你图上看：

- 黑点整体确实比灰点更偏高
- 说明你选出来的高变基因确实更有变异性
- 这件事本身是合理的

所以从“分析直觉”上说，你的图是**说得通的**。

只是它表达的是：

> **高变基因相对普通基因更离散**

而教程图更强调：

> **在 Monocle 模型下，这些 ordering genes 相对期望离散度更突出**

### 十二、一句话总结

你的第二张图**可以作为教程图的替代版**，但它不是 Monocle2 原算法的等价复现；两者最大的区别在于：**教程图基于 Monocle 的标准化和负二项分布离散度建模，而你现在的图是基于 raw counts 的简单** `var/mean` **加 loess 平滑得到的经验图。**
