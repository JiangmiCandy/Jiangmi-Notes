---
title: "DAY10-江米糖"
date: 2026-04-20
tags:
  - 生信学习
  - 单细胞转录组
  - R语言
source: https://www.kdocs.cn/l/ccI7Pz9hojFP
publish: true
---

## 1. 加载数据

```r
rm(list = ls())
library(Seurat)
load("../day9/sample1/obj.Rdata")
p1 = DimPlot(seu.obj,reduction = "umap",label = T)
p1
```

![](/bioinformatics/assets/images/DAY10/DAY10-01.png)

## 2. markergene

1. marker基因和差异基因里面的上调基因有点类似，某个基因在某一簇细胞里表达量都很高，在其他簇表达量很低，那么这个基因就是这簇细胞的象征。

理论上，上调和下调都算marker基因，但我们会设置 only.pos = TRUE，只关注上调。

> 为什么只看上调？
> 假设下面这个基因是下调差异基因，但是没有标志意义，所以不能代表A

---

| **cluster A** | **others** |
| ------------- | ---------- |
| 0             | 10         |

FindAllMarkers，又是一个限速步骤，随着细胞数量的增大会更慢，它会计算出所有细胞簇的marker基因，比如计算0这一簇时，就是0 vs 剩下的1-10，1-10全部算一个组。

min.pct这个参数值的注意，它的意思是一个基因至少要在25%的细胞中表达。还是以0这一簇为例，就是说要么在0这一簇里25%以上的细胞中表达，要么在剩下的1-10簇里（1-10全部算一个组）25%以上的细胞中表达。这样可以去掉一些表达比例太少的基因，比例太少的话不能代表这个簇的整体情况，即使logFC很大也没有意义。

- 表达量：决定信号是否“可检测”（避免噪音）
- logFC：决定差异是否“足够大”（区分能力）
- p-value/FDR：决定差异是否“可信”（统计可靠性）

表达量决定能不能看，logFC决定差多少，p值决定信不信

```r
library(dplyr)
f = "markers.Rdata"
if(!file.exists(f)){
  markers <- FindAllMarkers(seu.obj, only.pos = TRUE,min.pct = 0.25)
  save(markers,file = f)
}
load(f)
```

![](/bioinformatics/assets/images/DAY10/DAY10-02.png)

2. 取每个细胞簇logFC排名前n的marker基因

```r
mks = markers %>% group_by(cluster) %>% top_n(n = 2, wt = avg_log2FC)
g = unique(mks$gene)
```

n=2就是每个簇取前2，n= 6就是每个簇取前6

很有可能有重复，就是有一些基因在不同簇中都被计为marker基因，排名都比较靠前。但有重复的话后面画图就会出错，所以保险起见都加上unique(),去除重复。

| **阶段**                   | **是否需要去重** |
| -------------------------- | ---------------- |
| PCA / UMAP / clustering    | ❌ 不需要        |
| marker分析结果整理         | ❌ 不一定        |
| 热图 / 富集分析 / 下游分析 | ✅ 必须          |

## 3. markergene的五种可视化

每个图都是一个现成的函数画出来的，可以看到每个基因在所有簇里的表达情况。

### 3.1 热图

一行是一个基因，一列是一个细胞（按簇排列），红色代表高表达。

```r
library(ggplot2)
DoHeatmap(seu.obj, features = g) + NoLegend()+
  scale_fill_gradientn(colors = c("#2fa1dd", "white", "#f87669"))
```

![](/bioinformatics/assets/images/DAY10/DAY10-03.png)

### 3.2 气泡图

红色代表高表达,气泡的大小代表基因在某一簇里的表达比例

```r
DotPlot(seu.obj, features = g,cols = "RdYlBu") +
  RotatedAxis()
```

![](/bioinformatics/assets/images/DAY10/DAY10-04.png)

### 3.3 小提琴图

每个基因在每一簇里的表达情况

```r
VlnPlot(seu.obj, features = g[1:2])
```

![](/bioinformatics/assets/images/DAY10/DAY10-05.png)

### 3.4 Featureplot

本质上还是umap图，只是换了一种着色方式，一张图对应一个基因，展示了该基因在所有细胞里的表达情况

```r
FeaturePlot(seu.obj, features = g[1:4])
```

![](/bioinformatics/assets/images/DAY10/DAY10-06.png)

### 3.5 峰峦图

或者是山脊图，其实就是密度图，横坐标是基因表达量，最多的其实还是0，这种图用的比较少

```r
RidgePlot(seu.obj, features = g[1:2])
```

![](/bioinformatics/assets/images/DAY10/DAY10-07.png)

> 最好上下拉长点看,这全都叠在一起了

## 4. 注释亚群

注释分为手动注释和自动注释。手动注释是金标准，但费时费力费眼睛，能注释到什么程度基本上取决于背景知识。自动注释一气呵成，方便，但也有明显的局限性：

- 没有把组织、疾病类型等背景知识考虑在内
- 现成的参考数据只有人类和小鼠的
- 切换不同的参考数据就会给出不同的注释结果

### 4.1 手动注释

手动注释需要：

先看数据是什么器官什么组织的，查查其他同样器官和组织的数据的文献，看都可能有哪几种细胞，以及自己找的公共数据的参考文献或者同类数据的文献里有没有提供marker基因。好的文章里的marker基因就直接用它。如果没有的话就自行查找。每种可能的细胞类型已知的marker基因，可以从文献里查，可以从数据库里查。不管从哪里找的，都要整理成下面提到的my_markers.txt的格式。

> 这里也叫marker基因，和前面自行计算出来的略有差别，这里是基于已有知识查找到的，xx基因是xx细胞的marker基因。例如PPBP是血小板细胞的marker基因，所以后面画图显示PPBP在哪一簇高表达那么哪一簇就是血小板。

可以查阅文献或是常用的三个数据库，找出某某组织的某某细胞对应的marker基因是什么：

[http://xteam.xbio.top/CellMarker/](http://xteam.xbio.top/CellMarker/)

[https://panglaodb.se/](https://panglaodb.se/)

[https://www.gsea-msigdb.org/gsea/msigdb/human/genesets.jsp?collection=C8](https://www.gsea-msigdb.org/gsea/msigdb/human/genesets.jsp?collection=C8)

1. **如果是使用别人的公共数据，务必看看参考文献（在GSE页面上面就有）**，很有可能在参考文献里找到原作者使用的marker基因列表，比如我们这个示例数据文献中的marker基因是这些(方法看文章末尾“实用技能”)：

![](/bioinformatics/assets/images/DAY10/DAY10-08.jpeg)

以及以下是一些常用的maker：

```
epithelial,EPCAM
endothelial,PECAM1
endothelial, VWF
Fibroblasts,FGF7
Fibroblasts,MME
Naive CD4 T,IL7R
Naive CD4 T,CCR7
Memory CD4 T,S100A4
CD8 T,CD8A
naive B,CD19
naive B,CD22
naive B,TCL1A
naive B,CD83
plasma B,CD38
plasma B,TNFRSF17
plasma B,IGHG1
plasma B,IGHG4
NK,GNLY
NK,NKG7
DC,FCER1A
DC,CST3
Platelet,PPBP
CD14+ Mono,CD14
CD14+ Mono,LYZ
FCGR3A+ Mono,FCGR3A
FCGR3A+ Mono,MS4A7
```

放到my_markers.txt文件里，文件要放在工作目录下。

每一行放一个细胞名和一个marker基因名，如果一种细胞有多个marker基因就拆成多行。

使用**逗号**分隔细胞与基因，因为有时候细胞名称中间有空格，用空格或制表符做分隔会显的乱。

2. **然后是读取它，拆分为列表的格式(split)**，这样画气泡图时就可以看到基因与

细胞之间的对应关系了。

```r
a = read.table("my_markers.txt",sep = ",")
gt = split(a[,2],a[,1])

DotPlot(seu.obj, features = gt,cols = "RdYlBu") +
  RotatedAxis()
```

![](/bioinformatics/assets/images/DAY10/DAY10-09.png)

如果这张图显示的很拥挤，你就自己点zoom，然后拉宽一下,copy下来就方便看了。

忽略warning，我们查阅的结果文件里面有一些表达矩阵里没有的基因，很正常。

3. **列出细胞类型，方便后面复制**

```r
unique(a$V1)

##  [1] "epithelial"   "endothelial"  "Fibroblasts"  "Naive CD4 T"  "Memory CD4 T"
##  [6] "CD8 T"        "naive B"      "plasma B"     "NK"           "DC"
## [11] "Platelet"     "CD14+ Mono"   "FCGR3A+ Mono"
```

4. 填写anno.txt

气泡图就是我们指定每个簇是什么细胞类型的依据了，是最费眼睛的部分。为了防止看错抄错，放到一个txt文件里，然后再抄比较方便。

```r
writeLines(paste0(0:11,","))

## 0,
## 1,
## 2,
## 3,
## 4,
## 5,
## 6,
## 7,
## 8,
## 9,
## 10,
## 11,
```

新建一个txt，把上面代码输出的结果复制粘贴到txt里面，然后照着Dotplot来填空，保存为anno.txt即可。

不用按照0-11的顺序填，先看每一个细胞又大又红的点，对应的簇是什么。没有又大又红的只能退而求其次，看最大的点或者是最红的点。

有时最大的和最红的不是同一个，就为难了，没有标准答案：

如果有以某基因命名的细胞（比如CD14+ Mono），不管”某基因(比如CD14)“在你所纠结的那一簇里是小+红还是大+不红，都按照它为准，毕竟拿来命名的基因通常是非常重要且特异。

如果没有上一段所说的情况，可以优先按照最红的，除非最红的太小了才按照最大的.

```r
celltype = read.table("anno.txt",sep = ",")
celltype

##    V1          V2
## 1   0     naive B
## 2   1       CD8 T
## 3   2 Naive CD4 T
## 4   3 Naive CD4 T
## 5   4 Naive CD4 T
## 6   5    plasma B
## 7   6  CD14+ Mono
## 8   7 endothelial
## 9   8 Fibroblasts
## 10  9          NK
## 11 10 endothelial
## 12 11          DC
```

5. 然后就可以**给seurat object 重新规定Idents**了。它现在的Idents是：

```r
levels(Idents(seu.obj))

##  [1] "0"  "1"  "2"  "3"  "4"  "5"  "6"  "7"  "8"  "9"  "10" "11"

levels(seu.obj)

##  [1] "0"  "1"  "2"  "3"  "4"  "5"  "6"  "7"  "8"  "9"  "10" "11"
```

6. **RenameIdents实现修改分类**

```r
new.cluster.ids <- celltype$V2
names(new.cluster.ids) <- levels(seu.obj)
sce <- RenameIdents(seu.obj, new.cluster.ids)
save(sce,file = "sce.Rdata")
p2 <- DimPlot(sce, reduction = "umap",
              label = TRUE, pt.size = 0.5) + NoLegend()
p1+p2
```

![](/bioinformatics/assets/images/DAY10/DAY10-10.png)

> 手动注释要检查是否合理，比如T细胞和NK细胞应该是在一起的，B细胞应该是单独的。

### 4.2 自动注释

1. **最常用的自动注释R包是SingleR**。它使用的参考数据是celldex里的。

```r
library(celldex)
library(SingleR)
ls("package:celldex")

[1] "BlueprintEncodeData"              "DatabaseImmuneCellExpressionData" "defineTextQuery"
 [4] "fetchLatestVersion"               "fetchMetadata"                    "fetchReference"
 [7] "HumanPrimaryCellAtlasData"        "ImmGenData"                       "listReferences"
[10] "listVersions"                     "MonacoImmuneData"                 "MouseRNAseqData"
[13] "NovershternHematopoieticData"     "saveReference"                    "searchReferences"
[16] "surveyReferences"
```

其中，以Data结尾的是celldex提供的参考数据，其他的是函数。数据共有7个，除了ImmGenData和MouseRNAseqData是小鼠的，其他都是人类的。每个参考数据的介绍要看它的帮助文档（例如?BlueprintEncodeData）

2. **可以下载对应的Rdata并放在工作目录下**

```r
f = "ref_BlueprintEncode.RData"
if(!file.exists(f)){
  ref <- celldex::BlueprintEncodeData()
  save(ref,file = f)
}
ref <- get(load(f))
```

建议尝试不同的参考数据，在切换时注意，有两处”BlueprintEncodeData”，都换成别的数据名字，千万不要只改一个不改另一个，那就乱了套了。 一气呵成不用改动的SingleR：

```r
library(BiocParallel)
scRNA = seu.obj
test = scRNA@assays$RNA$data
pred.scRNA <- SingleR(test = test,
                      ref = ref,
                      labels = ref$label.main,
                      clusters = scRNA@active.ident)
pred.scRNA$pruned.labels

##  [1] "B-cells"           "CD8+ T-cells"      "CD4+ T-cells"
##  [4] "CD4+ T-cells"      "CD4+ T-cells"      "B-cells"
##  [7] "Monocytes"         "Endothelial cells" "Fibroblasts"
## [10] "NK cells"          "Endothelial cells" NA

new.cluster.ids <- pred.scRNA$pruned.labels
new.cluster.ids[is.na(new.cluster.ids)] = "unknown"#如有NA，就替换为unknown,没有NA的话这句代码运行完就没有变化，不需要删掉。
names(new.cluster.ids) <- levels(scRNA)
scRNA <- RenameIdents(scRNA,new.cluster.ids)
p3 <- DimPlot(scRNA, reduction = "umap",label = T,pt.size = 0.5) + NoLegend()
p2+p3
```

![](/bioinformatics/assets/images/DAY10/DAY10-11.png)

输入数据是单细胞表达矩阵；注释完就会给出每个簇对应的细胞类型；然后给表达矩阵改分类、画图。

代码里有scRNA = seu.obj这样的，是因为衔接两套流程使用的是不同的变量名称，前面是seu.obj，后面是scRNA。你说为啥不查找-替换呢？因为麻烦，批量的替换又容易出错(万一你的变量名称是某个函数或者文件名称的一部分就会出错)，加上这个衔接的代码方便且不容易出错。

## 实用技能

### 1. github的R包安装

有一些包没有投到专门的R包管理网站上，而是放在开发者的github仓库里。这样的R包也是可以安装和使用的。

- 如果网络好的话,可以用在线安装方法：

```r
if(!require(devtools))install.packages("devtools")
if(!require(presto))devtools::install_github("immunogenomics/presto",upgrade = F,dependencies = T)
```

- 如果网络不好的话，就搜索打开这个包对应的github页面,Download zip,放在**工作目录**下:

```r
if(!require(presto))devtools::install_local("presto-master.zip",upgrade = F,dependencies = T)
```

- 但是我的版本太新了只能从gayhub上扣:

```r
install.packages("pak")
pak::pak("immunogenomics/presto")
```

![](/bioinformatics/assets/images/DAY10/DAY10-12.png)

### 2. 从 GSE 页面一步步链接到期刊文献页面

1. 打开 **GSE 页面**
2. 查 **Citation / PubMed / DOI**
3. 如果没有，复制 **GSE 标题**
4. 去 **PubMed** 搜标题
5. 确认作者、方法、疾病是否匹配
6. 进入 **PubMed 记录**
7. 点 **Full text links**
8. 进入 **出版社页面**（如 MDPI）

#### e.g. 以 GSE231920 为例

1. **打开 GEO 页面**

你会看到：

- 标题：

_Single-Cell RNA-Sequencing Reveals Peripheral T Helper Cells Promoting the Development of IgG4-Related Disease by Enhancing B Cell Activation and Differentiation_

- 同时 GEO 页面写着：**Citation missing**。

2. **复制标题去 PubMed 搜**

用这个标题检索后，可以找到对应文献

3. **在 PubMed 页面点 Full text links**

PubMed 页面给出了：

- MDPI
- Free PMC article。

4. **点 MDPI**

就进入 MDPI 的正式文章页面。

补充材料、Figures、Methods、Tables 都在这里。

### 3. marker气泡图生成报错

看看是不是这个报错：

![](/bioinformatics/assets/images/DAY10/DAY10-13.png)

解决办法在这里：[https://mp.weixin.qq.com/s/kTDG5xBGyxyYyrvKO8OCfg](https://mp.weixin.qq.com/s/kTDG5xBGyxyYyrvKO8OCfg)

### 4. 如何选择自动注释和手动注释

手动注释依赖于你**查找的marker基因**是否靠谱，如果是结合了背景知识认真查出来的，或者是出自数据的参考文献的，当然以手动注释的结果为准。手动注释比较容易犯的错误是拿一组marker注释全世界，即使不同组织的同一种细胞，他也是可能有不同的marker基因的

自动注释依赖于参考数据，切换不同的参考数据就会得出不同的结果，所以要**选择合适的参考数据**，BlueprintEncodeData和HumanPrimaryCellAtlasData是人类适配范围比较广的数据，可以多试试。看哪一个与背景知识更匹配。

不必选择困难症，可以以结果为导向，结合背景知识去判断注释的合理性。数据分析只有可用，很少说有标准答案，否则其他的方法还有什么必要存在嘞。

**e.g. HumanPrimaryCellAtlasData**

![](/bioinformatics/assets/images/DAY10/DAY10-14.png)

很明显这个并不太合适,连平滑肌都来了(

## 概念解释

### 1. 关于"cluster"

1. **测序层面的 cluster（物理/化学概念）**

出现在 Illumina sequencing 测序中

测序cluster = 流动池（flow cell）上由一个DNA分子扩增形成的一小片DNA拷贝区域

**过程（简化）:**

DNA片段固定在 flow cell 上 -> 经过 桥式扩增（bridge amplification） **->** 形成一堆相同DNA（一个cluster） -> 每个cluster发出荧光信号

一个光点 = 一个DNA片段的信号

2. **单细胞分析里的 cluster（数据分析概念）**

出现在 Seurat 等分析中

定义: cluster（细胞簇） = 一组表达模式相似的细胞集合

**UMAP图中：**

- 一团点 → 一个cluster
- 每个点 → 一个细胞

一个cluster = 很多细胞的集合（可能上千个）

- **从细胞 → 数据 → cluster**

```
细胞
 ↓
mRNA
 ↓
cDNA
 ↓
测序cluster（光点）
 ↓
reads（序列）
 ↓
根据barcode归属到细胞
 ↓
得到表达矩阵（gene × cell）
 ↓
降维 + 聚类
 ↓
细胞簇（cluster）
```

### 2. 测序精度

1. **单细胞测序（scRNA-seq）**

一个样本 = 很多细胞（上千～上万）的测序数据

> “单细胞（single-cell）”不是指一次只测一个细胞，而是指“分辨率达到单个细胞层面（single-cell resolution）”

**结构是:**

```
sample（样本）
 ├── cell1
 ├── cell2
 ├── cell3
 └── ...
```

能得到每个细胞的表达谱（expression profile）

- 单位：cell
- 矩阵：gene × cell
- cluster：cell grouping

**核心技术:10x Genomics -> barcode（条形码）**

每个细胞会被打上：cell barcode（细胞条形码）和 UMI（唯一分子标识）

即使所有RNA混在一起测序,也能在数据中“拆回去”：

`read → barcode → 属于哪个细胞`

2. **常规转录组（bulk RNA-seq）**

一个样本 = 多个细胞混在一起的“平均表达”

sample（样本） = tissue RNA混合

看不到单个细胞

`sample = cell1 + cell2 + cell3 + ...`

结果 = 混合平均(只能得到平均表达)

- 单位：GSM（样本）
- 矩阵：gene × sample

3. **两者用法**

标准多组学策略:

Step 1：bulk（发现）

- 差异基因
- 生存模型

Step 2：scRNA（解释）

- 这个基因在哪种细胞表达？
- 哪个细胞群在变化？

Step 3：空间转录组（加分）

- 在组织哪里表达？

> **这就是：bulk → scRNA → 空间 的三层验证体系**

### 3. GEO里的三个层级

1. **Series（GSE）——最高层**

定义:一个完整研究（study / project）或一篇论文的数据集合

**里面包含：**

- 多个样本（GSM）
- 实验设计
- 分组信息

**e.g.**

```
GSEXXXXX
 ├── GSM1（样本1）
 ├── GSM2（样本2）
 ├── GSM3（样本3）
```

2. **Sample（GSM）——中间层**

定义: 一个独立的生物样本

在不同数据类型中的含义：

| **类型** | **含义**                 |
| -------- | ------------------------ |
| bulk RNA | 一个组织样本             |
| scRNA    | 一个样本（包含很多细胞） |

3. **Platform（GPL）——技术层**

定义:测序或芯片所使用的技术平台

本质:“用什么工具测的？”

**e.g.**

| **类型** | **平台**       |
| -------- | -------------- |
| RNA-seq  | Illumina HiSeq |
| 单细胞   | 10x Genomics   |
| 芯片     | Affymetrix     |

4. **三者关系**

```
GSE（一个研究）
 ├── GSM（样本1）
 │     └── 使用 GPL（平台）
 ├── GSM（样本2）
 │     └── 使用 GPL（平台）
```

---

```
GSE
 ├── GSM（样本）
 │     ├── cell1
 │     ├── cell2
 │     ├── cell3
 │     └── ...
```
