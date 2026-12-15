---
title: "DAY9-江米糖"
date: 2026-03-28
tags:
  - 生信学习
  - 单细胞转录组
  - R语言
source: https://www.kdocs.cn/l/ceH9ZU7NgZnV
publish: true
---

## 1. 下载和整理数据

> 对[**GSE231920**](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231920)**的第一个样本数据进行处理**

![](/bioinformatics/assets/images/DAY09/DAY09-01.png)

### 1.1 解包文件

由于该数据集为10X标准文件，10X标准文件包含cellranger上游比对分析产生的barcodes.tsv.gz，features.tsv.gz和matrix.mtx.gz 3个文件，分别代表细胞标签(barcode)、基因ID(feature)、表达数据（matrix） 。

下载得到`.tar`文件：

![](/bioinformatics/assets/images/DAY09/DAY09-02.png)

接下来需要对这个 `.tar` 文件进行解包操作，以获取其中的 barcodes.tsv.gz，features.tsv.gz 和 matrix.mtx.gz 3 个文件：

`untar("GSE231920_RAW.tar",exdir = "input")`

![](/bioinformatics/assets/images/DAY09/DAY09-03.png)

“barcodes.tsv.gz”：存储的是barcodes，相当于细胞的编号，是表达矩阵的列名。 “features.tsv.gz”：存储的是基因名称，是表达矩阵的行名。 “matrix.mtx.gz”:存储的是每个位置的数值，是表达矩阵的内容，仅存储了**非零的**数值。

### 1.2 修改文件名称

1. 先通过`nn`预先确定定修改后的文件名称

```r
library(stringr)
nn = str_remove(dir("input/"),"GSM7306054_sample1_")
nn
```

2. 通过rename批量修改文件为`nn`并检查（使用`paste0`拼接成完整路径）

```r
file.rename(paste0("input/",dir("input/")),
            paste0("input/",nn))
dir("input/")
```

![](/bioinformatics/assets/images/DAY09/DAY09-04.png)

## 2. 读取并创建Seurat对象

### 2.1 读取文件

> 读取标准文件使用的是Read10X这个函数，接受的参数是**文件夹名称**。文件夹里的三个文件合到一起才是完整的单细胞表达矩阵。

---

```r
rm(list = ls())    #清空右上角的所有变量，方便反复调试代码
library(Seurat)
library(patchwork)
library(tidyverse)
ct = Read10X("input/")
dim(ct)    #输出行数（基因数）和列数（细胞数）
```

![](/bioinformatics/assets/images/DAY09/DAY09-05.png)

### 2.2 稀疏矩阵

```r
class(ct)

## [1] "dgCMatrix"
## attr(,"package")
## [1] "Matrix"

ct[c("CD3D","TCL1A","MS4A1"), 1:30]

## 3 x 30 sparse Matrix of class "dgCMatrix"
##
## CD3D  . . 5 . . 1 . . 2 . 3 . . . 4 . . 3 . . . . . . . 5 3 . . .
## TCL1A . . . . . . . . . . . . 3 . . . . . . . . 1 1 . . . . . . .
## MS4A1 4 . . . . . . . . 4 . . 1 . 1 . 2 . . . . 2 4 7 5 . . . 1 .
```

![](/bioinformatics/assets/images/DAY09/DAY09-06.png)

**接下来逐行分析：**

1. `ct` 是一个 **稀疏矩阵（sparse matrix），**来自 Matrix 包
2. `dgCMatrix`是一个标准类型，全名可以理解为：

- **d** = double（数值型）
- **g** = general（非对称矩阵）
- **C** = compressed（压缩存储，按列）

本质：**只存“非零值”的矩阵**

3. `ct[c("CD3D","TCL1A","MS4A1"), 1:30]`含义：

- 行：选3个基因
- 列：选前30个细胞

| **基因**     | **细胞类型**  |
| ------------ | ------------- |
| CD3D         | T细胞         |
| TCL1A        | B细胞（早期） |
| MS4A1 (CD20) | B细胞         |

4. `## 3 x 30 sparse Matrix of class "dgCMatrix"`表示：

- 3 行（基因）
- 30 列（细胞）

5. 数据内容：

```
CD3D  . . 5 . . 1 . . 2 . 3 . . . 4 . . 3 . . . . . . . 5 3 . . .
TCL1A . . . . . . . . . . . . 3 . . . . . . . . 1 1 . . . . . . .
MS4A1 4 . . . . . . . . 4 . . 1 . 1 . 2 . . . . 2 4 7 5 . . . 1 .
```

- `.`为零表达，即该基因在对应细胞中没有表达。
- 数字为表达量：UMI count（最常见）或 log-normalized value
- e.g. 第一个细胞:

```
CD3D   .
TCL1A  .
MS4A1  4
```

说明：

没有 CD3D（不是T细胞）;

没有 TCL1A;

有 MS4A1（B细胞marker）

**故这是一个B细胞**

- e.g. 第三个细胞:

```
CD3D 5
TCL1A .
MS4A1 .
```

**这是T细胞**

- e.g. 第十三个细胞:

```
CD3D .
TCL1A 3
MS4A1 1
```

**这是B细胞（可能偏早期）**

### 2.3 创建Seurat对象

下面是创建Seurat对象，后续的一切分析与作图全部都是靠这个对象。

```r
seu.obj <- CreateSeuratObject(counts = ct,
                           min.cells = 3,
                           min.features = 200)
dim(seu.obj)

## [1] 20648 10105
```

![](/bioinformatics/assets/images/DAY09/DAY09-07.png)

创建对象的同时设置了`min.cells = 3, min.features = 200`这两个参数，完成了初步的过滤：

一个基因至少要在3个细胞里有表达，才被保留；

一个细胞里至少要200个基因有表达，才被保留。

可以看到dim变了，行列数都减少了。

### 2.4 细胞抽样

节省计算资源（毕竟只是练习）

```
set.seed(1234)
seu.obj = subset(seu.obj,downsample = 3000)
```

set.seed(1234)是设计随机种子，作用是让后面的随机抽样变得可重复，只要多次运行时，setseed的括号里的数字没变，抽样的结果就不会变。

`downsample`：每个 cluster（细胞群）最多保留 3000 个细胞

### 2.5 对象

> 什么？你说你单身？

**广义**的“对象”是Rstudio右上角所有的数据，向量数据框矩阵列表都是对象。

**狭义**的“对象”是由R包的作者定义的，以固定模式组织的数据，里面的结构都是规定好的。

当使用`class()`查看对象时,会输出三行结果:

![](/bioinformatics/assets/images/DAY09/DAY09-08.png)

意思是：这是一个Seurat对象，出自于SeuratObject这个包。

![](/bioinformatics/assets/images/DAY09/DAY09-09.png)

这是一个dgCMatrix对象，出自于Matrix这个包。

要**提取它的子集**，有 `@` 和 `$` 两个符号，具体该用哪一个可以试试，或者是从右边点开看，或者是用代码查看。一般第一层次都是 `@`，后面的就不一定了（一般用 `$`）。

那为什么会有 `@` 和 `$` 两种写法？

由于对象`seu.obj`来自 Seurat,本质是一个 **S4对象（复杂结构体）:**

| **符号** | **用途**          | **本质** |
| -------- | ----------------- | -------- |
| `@`      | 访问“槽”（slot）  | 严格结构 |
| `$`      | 访问列表/数据框列 | 更灵活   |

故,

**第一层（必须用** `@`**）**,因为这些是 **S4 slot**：

```r
seu.obj@meta.data
seu.obj@assays
seu.obj@reductions
```

**第二层（通常用** `$`**）**，因为`meta.data` 是一个 data.frame所以用 `$`：

`seu.obj@meta.data$nFeature_RNA`

`str(seu.obj, max.level = 2)`的作用为**快速查看对象结构（像“解剖图”一样）**

- `max.level = 2`：只展开两层，否则会展开过多层级，导致输出信息过于繁杂难以查看。

![](/bioinformatics/assets/images/DAY09/DAY09-10.png)

**这一步的意义：**帮你回答三个关键问题

- 有哪些 slot（@能取什么）
- 每个 slot 是什么类型（决定用 `$` 还是 `@`）
- 数据存在哪里（RNA表达？meta？降维？）

**e.g.**

- 提取表达矩阵: `seu.obj@assays$RNA@counts`

结构：

```
seu.obj
 └── @assays
      └── $RNA
           └── @counts
```

- 提取细胞信息: `seu.obj@meta.data`或`seu.obj@meta.data$seurat_clusters`
- 提取UMAP坐标: `seu.obj@reductions$umap@cell.embeddings`

### 2.6 探索Seurat对象的meta信息

以下两种方式都可以提取到meta信息:

```r
seu.obj@meta.data %>% head()

##                       orig.ident nCount_RNA nFeature_RNA
## AAACCCACAGTCGGTC-1 SeuratProject       4243         1256
## AAACGAAAGAATCGCG-1 SeuratProject       7307         2577
## AAAGAACAGCTTACGT-1 SeuratProject       8154         1881
## AAAGAACAGGTTCATC-1 SeuratProject       8223         2182
## AAAGAACAGTCTGTAC-1 SeuratProject       3884         1377
## AAAGAACTCCACCTCA-1 SeuratProject       3997         1307

seu.obj[[]] %>% head()

##                       orig.ident nCount_RNA nFeature_RNA
## AAACCCACAGTCGGTC-1 SeuratProject       4243         1256
## AAACGAAAGAATCGCG-1 SeuratProject       7307         2577
## AAAGAACAGCTTACGT-1 SeuratProject       8154         1881
## AAAGAACAGGTTCATC-1 SeuratProject       8223         2182
## AAAGAACAGTCTGTAC-1 SeuratProject       3884         1377
## AAAGAACTCCACCTCA-1 SeuratProject       3997         1307
```

![](/bioinformatics/assets/images/DAY09/DAY09-11.png)

> 对第二种写法:

---

| **写法**      | **含义**       |
| ------------- | -------------- |
| `seu.obj[]`   | 返回对象本身   |
| `seu.obj[[]]` | 返回 meta.data |

---

> 管道符应该是流式输入输出的鼻祖了

可以看到，创建Seurat对象时，自动生成的，共有3列，分别是: orig.ident, nCount_RNA, nFeature_RNA

其中，

- **行名**是barcodes,也就是表达矩阵里面的列名，相当于细胞的编号。
- **orig.ident**是细胞的原始分类，如果是单样本数据，在前面CreateSeuratObject时，如果指定project参数，就会显示在这一列，整列都是同一个单词，因为我们前面没指定，所以显示默认值SeuratProject。
- **nCount_RNA** 是每个细胞中所有基因的表达量之和，也就是表达矩阵的列和。
- **nFeature_RNA**是每个细胞中表达量不为零的基因的数量。

**让我们以第一个细胞为例计算检验理解一下:**

```r
exp = seu.obj@assays$RNA$counts #这是表达矩阵
exp[1:4,1:4]

## 4 x 4 sparse Matrix of class "dgCMatrix"
##            AAACCCACAGTCGGTC-1 AAACGAAAGAATCGCG-1 AAAGAACAGCTTACGT-1
## AL627309.1                  .                  .                  .
## AL627309.3                  .                  .                  .
## AL669831.5                  .                  .                  .
## FAM87B                      .                  .                  .
##            AAAGAACAGGTTCATC-1
## AL627309.1                  .
## AL627309.3                  .
## AL669831.5                  .
## FAM87B                      .

sum(exp[,1])

## [1] 4243

table(exp[,1]!=0) #统计TRUE和FALSE的个数

##
## FALSE  TRUE
## 19392  1256
```

![](/bioinformatics/assets/images/DAY09/DAY09-12.png)

- 行（rows）= 基因

```
AL627309.1
AL627309.3
AL669831.5
FAM87B
```

这些是基因名（很多是： lncRNA, 未注释基因, 低表达基因）

可以看出来这四个基因在四个细胞中都没表达

- 可以看到sum和table的结果与meta.data第一行是能呼应上的，分别是第一个细胞的ncount和nfeature.这两个指标可以作为后面质控过滤的标准。

## 3. 质控

### 3.1 质控的指标及原因

这里是对**细胞**进行的质控，指标是：

- 线粒体基因含量不能过高；
- nFeature_RNA 不能过高或过低

> 为什么？ nFeature_RNA是每个细胞中检测到的基因数量。nCount_RNA是细胞内检测到的分子总数。nFeature_RNA过低，表示该细胞可能已死/将死或是空液滴。太高的nCount_RNA和/或nFeature_RNA表明“细胞”实际上可以是两个或多个细胞。结合线粒体基因count数除去异常值，即可除去大多数双峰/死细胞/空液滴，因此它们过滤是常见的预处理步骤。 参考自：[https://www.biostars.org/p/407036/](https://www.biostars.org/p/407036/)

所以现在需要计算线粒体基因比例。

### 3.2 计算线粒体基因比例

人类的线粒体基因都是以`MT-`开头，下面的pattern = “^MT-”代表正则表达式匹配以`MT-`开头的基因。小鼠是mt-，小写。

```r
seu.obj[["percent.mt"]] <- PercentageFeatureSet(seu.obj, pattern = "^MT-")
head(seu.obj@meta.data)

##                       orig.ident nCount_RNA nFeature_RNA percent.mt
## AAACCCACAGTCGGTC-1 SeuratProject       4243         1256   6.292717
## AAACGAAAGAATCGCG-1 SeuratProject       7307         2577   2.572875
## AAAGAACAGCTTACGT-1 SeuratProject       8154         1881   4.083885
## AAAGAACAGGTTCATC-1 SeuratProject       8223         2182   4.377964
## AAAGAACAGTCTGTAC-1 SeuratProject       3884         1377   4.763131
## AAAGAACTCCACCTCA-1 SeuratProject       3997         1307   3.402552
```

![](/bioinformatics/assets/images/DAY09/DAY09-13.png)

- percent.mt =(线粒体基因表达总和 / 所有基因表达总和) × 100%
- `seu.obj[["percent.mt"]] <- ...`把计算结果作为一列加入 **meta.data**并命名为percent.mt

1. 它是**细胞质量的核心指标,生物学意义为:**

**正常细胞：**

- 线粒体RNA比例较低

**异常细胞（关键）：**

- 细胞破裂
- 膜受损
- RNA泄漏

会导致：线粒体RNA比例升高

2. **典型阈值**（不同组织会有差异）:

| **percent.mt** | **解释**   |
| -------------- | ---------- |
| < 5%           | 很好       |
| 5–10%          | 正常       |
| > 10%          | 可疑       |
| > 20%          | 低质量细胞 |

**画QC图(小提琴图):**

```r
VlnPlot(seu.obj,
        features = c("nFeature_RNA",
                     "nCount_RNA",
                     "percent.mt"),
        ncol = 3,pt.size = 0.5)
```

![](/bioinformatics/assets/images/DAY09/DAY09-14.png)

1. 可以直接接受Seurat对象画图，这张图的点虽然横坐标看起来有差别，但实际上没差别，都是一个样本里的，点分散开是为了避免重叠。

- 宽证明拥有对应数值数量该指标的细胞多
- 窄则表示拥有对应数值数量该指标的细胞少
- 长尾表示该指标的数值分布存在较大的极端情况(异常)

2. 每个点 = 一个细胞

- `pt.size = 0.5` → 点比较小（防止遮挡）
- 如果细胞很多 → 看起来像“云”
- 如果以后遇到点的数量太多，把小提琴都给盖上的情况，那就pt.size = 0，大小为0就是不画点:

![](/bioinformatics/assets/images/DAY09/DAY09-15.png)

3. 根据上面的小提琴图里可以看到所有细胞的三个指标的分布情况，我们过滤就是把三个指标比大部队数值大的点给过滤掉。例如这个数据过滤标准可以是：

```
seu.obj = subset(seu.obj,
                nFeature_RNA < 6000 &
                nCount_RNA < 30000 &
                percent.mt < 18)
```

![](/bioinformatics/assets/images/DAY09/DAY09-16.png)

![](/bioinformatics/assets/images/DAY09/DAY09-17.png)

标准不是唯一的,只要不是太尖，不过滤也可以。有的公共数据拿到时就已经是过滤好的。

如果小提琴图变成两个了怎么办:[什么？一个单细胞样本变成俩了？](https://mp.weixin.qq.com/s/mIHqcKHHhRcTLqLZMSplfw)

有的数据可能出现percentmt都是0的情况，这说明数据的原作者上传到公共数据库的数据是处理过的，它们把线粒体基因删除掉了,这是个常见的做法

## 4. 降维聚类分群

### 4.1 什么是降维

对于表达矩阵来说，一个基因就是一个维度，有几万个维度，太多了，需要减少，称之为降维。

PCA是主成分分析，完成线性的降维，会把几万个维度转换为几十个新的维度，而UMAP和tSNE是非线性的降维，线性降维不够彻底，整点高级的，进一步降维。

UMAP 和tSNE二选一就行，没有必须用哪个的说法，只能说UMAP用的多一些，图一般会紧凑一些。

### 4.2 存在即跳过

有时候数据里已经有PCA、UMAP和tSNE，就不用再做了，直接跳过这一步。

file.exists是判断一个文件在工作目录下是否存在的函数。

比如我的工作目录现在是：

![](/bioinformatics/assets/images/DAY09/DAY09-19.png)

存在返回`TRUE`,不存在则返回`FALSE`:

![](/bioinformatics/assets/images/DAY09/DAY09-20.png)

**所以：**

如果工作目录下**不存在**`obj.Rdata`这个文件，则运行大括号里的代码(最后一句是save，所以运行完也就保存了”obj.Rdata”)； 如果工作目录下**存在**”obj.Rdata”这个文件(说明大括号里的代码已经运行过了)，则不运行大括号里的代码，也就跳过了这个耗时比较长的**限速步骤**。

因此，这个技巧可以避免多次重复运行限速步骤，非常实用。但需要**注意两件事**⚠**：**

1. 一旦输入数据有改动，比如说前面的过滤标准改了，那么就**要删除**工作目录下的obj.Rdata文件，才能重新运行这段代码。
2. 当你使用存在即跳过，**决不能**在同一个文件夹下处理不同的数据(换数据就应该换工作目录，养成好习惯。)，否则就乱套了。

### 4.3 umap和tsne

```r
f = "obj.Rdata" #只是一个文件名称而已
if(!file.exists(f)){
  seu.obj = seu.obj %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData(features = rownames(.)) %>%
  RunPCA(features = VariableFeatures(.))  %>%
  FindNeighbors(dims = 1:15) %>%
  FindClusters(resolution = 0.5) %>%
  RunUMAP(dims = 1:15) %>%
  RunTSNE(dims = 1:15)
  save(seu.obj,file = f)
}
load(f)
ElbowPlot(seu.obj)
```

![](/bioinformatics/assets/images/DAY09/DAY09-21.png)

```r
p1 <- DimPlot(seu.obj, reduction = "umap",label = T)+NoLegend();p1
```

![](/bioinformatics/assets/images/DAY09/DAY09-22.png)

**umap和tsne的图带一点点随机性**，但在每台电脑上都可以重复出一样的结果，这是现象，但原因是个谜。

这段代码是一气呵成的降维聚类分群，标准动作，不用拆解。这里是把umap和tsne都做了，后面画dimplot时你可以自行选择选。有两个地方可能会需要改动：

一个是**dims = 1:15**,代表选择前15个维度，15是个比较折中的值，选择的数量越多计算量越大，而且信息越冗余；选的太少又不具有代表性。一般是10-20，根据ElbowPlot来选择拐点的横坐标(拐点就是在这个点之前纵坐标下降比较快，在这个点之后纵坐标下降比较慢)。不是很重要，只要拐点在15之前，选15就一点问题都没有。

一个是**resolution = 0.5**，代表分群的分辨率是0.5，这个参数的选择范围是0.1-1.5之间，数值越大分出来的群越多，数值越小分出来的点越少。0.5也是一个比较折中的值，如果后面注释不困难，就不用改动。

如果决定要改动那么就不能只改代码，要**把obj.Rdata从工作目录下删掉**，再重新运行修改后的代码。
