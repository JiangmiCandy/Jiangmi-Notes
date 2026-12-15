---
title: "DAY11-江米糖"
date: 2026-03-30
tags:
  - 生信学习
  - 单细胞转录组
  - R语言
source: https://www.kdocs.cn/l/co46pLOHxzuj
publish: true
---

> multisamples
> 有多个样本的和有分组的单细胞数据分析

数据来自GEO的GSE231920，有3个treat，3个control样本

## 1. 下载并整理数据

### 1.1 解压文件

因为数据组织的不是每个样本一个文件夹的形式，所以需要自行整理，样本数量多了就不要手动操作了，用代码：

```r
untar("GSE231920_RAW.tar",exdir = "GSE231920_RAW")#解包
library(stringr)
fs = paste0("GSE231920_RAW/",dir("GSE231920_RAW/"))
fs#每个样本的数据文件

samples = dir("GSE231920_RAW/") %>% str_split_i(pattern = "_",i = 2) %>% unique();samples
```

samples是从文件名中提取到样本名，不同的数据样本名字在哪个部分是不一定的。

我们这个例子是：用str_split_i把文件名称按照"_"作为分隔符(pattern = "_")分成多个部分(比如GSM7306054_sample1_barcodes.tsv.gz被分成GSM7306054、sample1、barcodes.tsv.gz三个部分)，我们需要的是第2个部分（i=2）,即sample1。

### 1.2 整理成Read10X要求的格式

有多个样本，就要每个样本**单独**一个文件夹，每个文件夹里3个固定名称的文件，不可以有前缀的。

所以接下来需要：

1.为每个样本创建单独的文件夹

2.把每个样本的三个文件复制进去

3.所有文件改名，去掉前缀

#### 1.2.1 为每个样本创建单独的文件夹

这里用到lapply套自定义函数实现了批量操作。

```r
ctr = function(s){
  ns = paste0("01_data/",s)
  if(!file.exists(ns))dir.create(ns,recursive = T)
}
lapply(samples, ctr)
```

#### 1.2.2 每个样本的三个文件复制到单独的文件夹

懒于再给函数起个名字了，直接放在lapply第二个参数的位置上也是可以的。

```r
lapply(fs, function(s){
  #s = fs[1]
  for(i in 1:length(samples)){
    #i = 1
    if(str_detect(s,samples[[i]])){
      file.copy(s,paste0("01_data/",samples[[i]]))
    }
  }
})
```

无需理会NULL，这里是在操纵文件，没有产生任何数据结果，所以就NULL(NULL就是什么都没有的意思)

> 代码里面有#s = fs[1]和#i = 1是因为写函数的过程是需要调试的，**不是一遍写成功的**。所以**先把一个具体的值代入进去**，把函数的代码调试成功再批量操作。代数调试的操作只在写函数时用到，用完打上#变成注释，函数在运行时就不会执行#号后面的代码了。

#### 1.2.3 所有文件改名，去掉前缀。

```r
on = paste0("01_data/",dir("01_data/",recursive = T));on

n1 = str_extract(on,"barcodes.tsv.gz|features.tsv.gz|matrix.mtx.gz")
nn <- paste(dirname(on), n1, sep = "/");nn

file.rename(on,nn)
```

修改文件名时，路径时要从**工作目录之下**开始写的，比如01_data/sample5/GSM7306058_sample5_barcodes.tsv.gz可以，只写GSM7306058_sample5_barcodes.tsv.gz就不行。

## 2. 批量读取

**创建Seurat对象:**

```r
rm(list = ls())
library(Seurat)
rdaf = "sce.all.Rdata"
if(!file.exists(rdaf)){
  f = dir("01_data/")
  scelist = list() #创建空的列表，下面的for循环每执行一次，scelist里面就会多一个元素。
  for(i in 1:length(f)){
    pda <- Read10X(paste0("01_data/",f[[i]]))
    scelist[[i]] <- CreateSeuratObject(counts = pda,
                                       project = f[[i]],
                                       min.cells = 3,
                                       min.features = 200)
    print(dim(scelist[[i]]))#输出每个文件的基因数和细胞数
  }
  sce.all = merge(scelist[[1]],scelist[-1]) #合并多个对象
  sce.all = JoinLayers(sce.all)
  #merge后，每个样本的表达矩阵是一个独立的的layer，JoinLayers是合并为一个表达矩阵
  set.seed(335)
  sce.all = subset(sce.all,downsample=700)#每个样本抽700个细胞
  save(sce.all,file = rdaf)
}
load(rdaf)
head(sce.all@meta.data)

##                      orig.ident nCount_RNA nFeature_RNA
## AAAGAACAGTCTGTAC-1_1    sample1       3884         1377
## AAAGGGCTCTCGCGTT-1_1    sample1       1615          721
## AAAGGTACAATTGGTC-1_1    sample1       3806         1215
## AAAGTGAGTATCGAAA-1_1    sample1       5554         1456
## AAAGTGATCTCAACCC-1_1    sample1       3111         1328
## AACAAAGGTAAGGTCG-1_1    sample1       3658         1243

table(sce.all$orig.ident) #每个样本多少细胞

##
## sample1 sample2 sample3 sample4 sample5 sample6
##     700     700     700     700     700     700

sum(table(Idents(sce.all)))#细胞总数

## [1] 4200
```

## 3. 指控指标

除了线粒体基因，核糖体和红细胞基因也是常见的过滤指标，也可以画画看，如果有离群值，也可以过滤掉。

还是正则表达式来匹配基因名字，这里不用改动，想了解具体的意思仍然是可以让AI来解读。

```r
sce.all[["percent.mt"]] <- PercentageFeatureSet(sce.all, pattern = "^MT-")
sce.all[["percent.rp"]] <- PercentageFeatureSet(sce.all, pattern = "^RP[SL]")
sce.all[["percent.hb"]] <- PercentageFeatureSet(sce.all, pattern = "^HB[^(P)]")

head(sce.all@meta.data, 3)

##                      orig.ident nCount_RNA nFeature_RNA percent.mt percent.rp
## AAAGAACAGTCTGTAC-1_1    sample1       3884         1377   4.763131   23.09475
## AAAGGGCTCTCGCGTT-1_1    sample1       1615          721   0.619195   35.85139
## AAAGGTACAATTGGTC-1_1    sample1       3806         1215   7.777194   37.12559
##                      percent.hb
## AAAGAACAGTCTGTAC-1_1          0
## AAAGGGCTCTCGCGTT-1_1          0
## AAAGGTACAATTGGTC-1_1          0

VlnPlot(sce.all,
        features = c("nFeature_RNA",
                     "nCount_RNA",
                     "percent.mt",
                     "percent.rp",
                     "percent.hb"),
        ncol = 3,pt.size = 0.5, group.by = "orig.ident")
```

---

```r
#根据小提琴图指定指标去掉离群值
sce.all = subset(sce.all,percent.mt < 20&
                   nCount_RNA < 40000 &
                   nFeature_RNA < 6000)
table(sce.all@meta.data$orig.ident)

##
## sample1 sample2 sample3 sample4 sample5 sample6
##     687     622     683     686     678     675
```

![](/bioinformatics/assets/images/DAY11/DAY11-01.png)

多样本的小提琴图横坐标就是样本名称了。这里我们虽然化了核糖体和红细胞基因，但因为没有多少离群值，就没有用到它来过滤，如果你的例子里有较多的离群值那就用，仿写上面的代码多写几个条件。

## 4. 整合降维聚类分群

多样本的整合，使用harmony，它需要的计算资源少，且准确程度高，是最受欢迎的方法。

> 记得换工作目录,不然容易有坏蛋用同名文件爆破你(

---

```r
f = "obj.Rdata"
library(harmony)
if(!file.exists(f)){
  sce.all = sce.all %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData(features = rownames(.)) %>%
    RunPCA(pc.genes = VariableFeatures(.))  %>%
    RunHarmony("orig.ident") %>%
    FindNeighbors(dims = 1:15, reduction = "harmony") %>%
    FindClusters(resolution = 0.5) %>%
    RunUMAP(dims = 1:15,reduction = "harmony") %>%
    RunTSNE(dims = 1:15,reduction = "harmony")
  save(sce.all,file = f)
}
load(f)
ElbowPlot(sce.all)
```

---

```r
p1 =  DimPlot(sce.all, reduction = "umap",label = T,pt.size = 0.5)+ NoLegend();p1
```

---

```r
DimPlot(sce.all, reduction = "umap",pt.size = 0.5,group.by = "orig.ident")
```

---

| ![](/bioinformatics/assets/images/DAY11/DAY11-02.png) | ![](/bioinformatics/assets/images/DAY11/DAY11-03.png) |
| ----------------------------------------------------- | ----------------------------------------------------- |

`group.by = "orig.ident"`就会按照样本来分配颜色。检查一下去除样本间批次效应的效果如何，在umap图上面看，糊在一起，没有每个样本自成一簇，就说明效果还可以。如果效果不太好，可以比较一下其他的去除批次效应的方法(一般没啥必要)。

[![](/bioinformatics/assets/images/DAY11/DAY11-04.ico)Integrative analysis in Seurat v5](https://satijalab.org/seurat/articles/seurat5_integration)

## 5. 细胞类型注释

多样本的注释和单样本的是一样的。

```r
library(celldex)
library(SingleR)
ls("package:celldex")

## [1] "BlueprintEncodeData"              "DatabaseImmuneCellExpressionData"
## [3] "HumanPrimaryCellAtlasData"        "ImmGenData"
## [5] "MonacoImmuneData"                 "MouseRNAseqData"
## [7] "NovershternHematopoieticData"

f = "../day6/ref_BlueprintEncode.RData"
#用了昨天文件夹里的数据，day6是昨天的文件夹名，按需修改
if(!file.exists(f)){
  ref <- celldex::BlueprintEncodeData()
  save(ref,file = f)
}
ref <- get(load(f))
library(BiocParallel)
scRNA = sce.all
test = scRNA@assays$RNA$data
pred.scRNA <- SingleR(test = test,
                      ref = ref,
                      labels = ref$label.main,
                      clusters = scRNA@active.ident)
pred.scRNA$pruned.labels

##  [1] "CD4+ T-cells"      "Fibroblasts"       "B-cells"
##  [4] "CD8+ T-cells"      "Neutrophils"       "Monocytes"
##  [7] "Adipocytes"        "CD4+ T-cells"      "B-cells"
## [10] "NK cells"          "Fibroblasts"       "Adipocytes"
## [13] "Monocytes"         "Endothelial cells" "Monocytes"

new.cluster.ids <- pred.scRNA$pruned.labels
names(new.cluster.ids) <- levels(scRNA)
scRNA <- RenameIdents(scRNA,new.cluster.ids)
save(scRNA,file = "scRNA.Rdata")
p2 <- DimPlot(scRNA, reduction = "umap",label = T,pt.size = 0.5) + NoLegend()
p1+p2
```

![](/bioinformatics/assets/images/DAY11/DAY11-05.png)

如果是**没有分组**的多样本数据，到这里就结束了。下面是有分组的多样本数据

## 6. 分组可视化及组间细胞比例比较

### 6.1 准备分组数据：

```r
scRNA$seurat_annotations = Idents(scRNA)
#把细胞类型设置为meta.data中的一列
```

从GSE页面上可以看到，前3个样本是IgG4-RD组，后3个样本是control组。有的数据GSE页面上看不到这样的分组信息，需要自己去下载和提取。

一个简单的方法：

```r
library(tinyarray)
edat = geo_download("GSE231920")
pd = edat$pd
```

忽略warning，只有基因表达芯片数据的表达矩阵才不是空的。我们只需要临床信息，表达矩阵空的没事。

从右边点pd可以看到pd的内容。(是点pd或者pd后面的空白，不是点pd前面的三角符号)

### 6.2 添加分组信息

这里写`scRNA$group`和`scRNA@meta.data``$group`其实是一样的，都会给`meta.data`添加一列，名为`group`

```r
scRNA$group = ifelse(scRNA$orig.ident %in% c("sample1","sample2","sample3"), "treat","control")
DimPlot(scRNA, reduction = "umap", group.by = "group")
```

![](/bioinformatics/assets/images/DAY11/DAY11-06.png)

### 6.3 计算每个亚群的细胞数量和占全部细胞的比例

```r
# 每种细胞的数量和比例
cell_counts <- table(Idents(scRNA))
cell.all <- cbind(cell_counts = cell_counts,
                  cell_Freq = round(prop.table(cell_counts)*100,2))
#各组中每种细胞的数量和比例
cell.num.group <- table(Idents(scRNA), scRNA$group)
cell.freq.group <- round(prop.table(cell.num.group, margin = 2) *100,2)
cell.all = cbind(cell.all,cell.num.group,cell.freq.group)
cell.all = cell.all[,c(1,3,4,2,5,6)]
colnames(cell.all) = paste(rep(c("all","control","treat"),times = 2),
      rep(c("count","freq"),each = 3),sep = "_")
cell.all
```

![](/bioinformatics/assets/images/DAY11/DAY11-07.png)

## 7. 差异分析

### 7.1 找某一细胞内部的组间差异基因

例如下面的代码就是找NK细胞中treat和control组之间的差异基因。

```r
sub.obj = subset(scRNA,idents = "NK cells")
dfmarkers <- FindMarkers(sub.obj, ident.1 = "treat", group.by = "group",min.pct = 0.25, logfc.threshold = 0.25,verbose = F)
head(dfmarkers)
##               p_val avg_log2FC pct.1 pct.2    p_val_adj
## RPS4Y1 2.063866e-16  7.4534990 0.872 0.000 5.026958e-12
## XIST   1.328540e-10 -7.1340389 0.000 0.698 3.235925e-06
## IGHG4  1.570288e-09  4.6251211 0.590 0.019 3.824750e-05
## RPS26  1.996275e-09  1.4182572 0.974 0.887 4.862326e-05
## DDX3Y  5.447257e-08  6.5251834 0.462 0.000 1.326788e-03
## RPS4X  1.148346e-07 -0.8113432 1.000 1.000 2.797026e-03
```

![](/bioinformatics/assets/images/DAY11/DAY11-08.png)

### 7.2 找conserved marker基因

初次运行也是会提示安装两个包，没有提示就是已经安装过了。

```r
if(!require("multtest"))BiocManager::install('multtest')
if(!require("metap"))install.packages('metap')
sub.markers <- FindConservedMarkers(scRNA, ident.1 = "NK cells", grouping.var = "group", min.pct = 0.25, logfc.threshold = 0.25,verbose = F)
head(sub.markers)

##          treat_p_val treat_avg_log2FC treat_pct.1 treat_pct.2 treat_p_val_adj
## KLRF1  5.454392e-296         9.360606       0.846       0.004   1.328526e-291
## FGFBP2 1.356608e-202         8.119942       0.718       0.008   3.304290e-198
## GNLY   9.252867e-169         6.899279       1.000       0.033   2.253721e-164
## PRF1   5.638174e-116         5.844525       0.949       0.050   1.373290e-111
## GZMB   3.110764e-131         5.908379       0.897       0.036   7.576888e-127
## KLRD1  1.051950e-168         6.520990       0.949       0.028   2.562234e-164
##        control_p_val control_avg_log2FC control_pct.1 control_pct.2
## KLRF1  1.264491e-170           7.409307         0.623         0.010
## FGFBP2 1.209849e-248           7.235852         0.830         0.011
## GNLY   6.254569e-197           6.753235         0.906         0.026
## PRF1   1.944913e-175           5.993380         0.943         0.035
## GZMB   4.016007e-174           5.615018         0.868         0.028
## KLRD1  4.448412e-169           5.595753         0.943         0.037
##        control_p_val_adj      max_pval minimump_p_val
## KLRF1      3.079920e-166 1.264491e-170  1.090878e-295
## FGFBP2     2.946830e-244 1.356608e-202  2.419699e-248
## GNLY       1.523425e-192 9.252867e-169  1.250914e-196
## PRF1       4.737225e-171 5.638174e-116  3.889827e-175
## GZMB       9.781787e-170 3.110764e-131  8.032013e-174
## KLRD1      1.083500e-164 1.051950e-168  8.896824e-169
```

![](/bioinformatics/assets/images/DAY11/DAY11-09.png)

`FindConservedMarkers`和前面的`FindMarkers` 不大一样。它结合了**“分组”**和**“细胞类型”**，是找出不同细胞类型之间在不同条件（treat和control）下都有差异的基因。结合上面的代码来看，就是找出在control组内部**NK和其他细胞的差异基因**，再找出treat组内部**NK和其他细胞的差异基因**，二者取交集，就是NK和其他细胞的差异保守的基因，即conservedmarkers。

### 7.3 组间比较的气泡图

```r
markers.to.plot = c("CD3D", "CREM", "HSPH1", "SELL", "GIMAP5", "CACYBP", "GNLY", "NKG7", "CCL5",
    "CD8A", "MS4A1", "CD79A", "MIR155HG", "NME1", "FCGR3A", "VMO1", "CCL2", "S100A9", "HLA-DQA1",
    "GPR183", "PPBP", "GNG11", "HBA2", "HBB", "TSPAN13", "IL3RA", "PRSS57") #一组感兴趣的基因
#如果idents有NA会报错https://github.com/satijalab/seurat/issues/8772
#scRNA <- subset(scRNA, seurat_annotations %in% na.omit(scRNA$seurat_annotations))
DotPlot(scRNA, features = markers.to.plot, cols = c("blue", "red"),
        dot.scale = 8, split.by = "group") +
    RotatedAxis()
```

![](/bioinformatics/assets/images/DAY11/DAY11-10.png)

组间比较的气泡图可以直观地展示不同组之间的基因表达差异。通过气泡的大小和颜色，可以清晰地看到基因在不同组中的表达情况以及差异程度。

### 7.4 FeaturePlot

一行是一个基因，一列是一个分组，可以很直观的对比。

```r
FeaturePlot(scRNA, features = c("CD3D", "GNLY", "IFI6"), split.by = "group", max.cutoff = 3, cols = c("grey",
    "red"), reduction = "umap")
```

![](/bioinformatics/assets/images/DAY11/DAY11-11.png)

### 7.5 VlnPlot

还是小提琴图，只是把每种细胞类型分成两组来展示

```r
plots <- VlnPlot(scRNA, features = c("LYZ", "ISG15", "MS4A1"), split.by = "group", group.by = "seurat_annotations",
    pt.size = 0, combine = FALSE)
library(patchwork)
wrap_plots(plots = plots, ncol = 1)
```

![](/bioinformatics/assets/images/DAY11/DAY11-12.png)

## 8. 伪bulk 转录组差异分析

bulk转录组就是常规转录组。只有和单细胞转录组相提并论时，它才会叫bulk转录组。就好比人平常就叫”人”，和残疾人相提并论时才会叫”正常人”

### 8.1 单细胞样本整合为伪bulk转录组样本

每个组要有多个样本才能做。

`AggregateExpression`是把单细胞数据整合为常规转录组数据的方式。`group.by = c("seurat_annotations","orig.ident", "group")`就是同一细胞类型、同一样本、同一分组的细胞汇总在一起成为一个“样本”。

```r
bulk <- AggregateExpression(scRNA, return.seurat = T, slot = "counts", assays = "RNA", group.by = c("seurat_annotations","orig.ident", "group"))
colnames(bulk)#整合成了多个“样本”
```

![](/bioinformatics/assets/images/DAY11/DAY11-13.png)

可以只取出一种细胞，然后找treat和control之间的差异基因,这和常规转录组的差异分析是一样的。

```r
sub <- subset(bulk, seurat_annotations == "CD8+ T-cells")
colnames(sub)

Idents(sub) <- "group"
de_markers <- FindMarkers(sub, ident.1 = "treat", ident.2 = "control", slot = "counts", test.use = "DESeq2",
    verbose = F)
de_markers$gene <- rownames(de_markers)
```

![](/bioinformatics/assets/images/DAY11/DAY11-14.png)

### 8.2 火山图

```r
k1 = de_markers$avg_log2FC< -1 & de_markers$p_val <0.01
k2 = de_markers$avg_log2FC> 1 & de_markers$p_val <0.01
de_markers$change <- ifelse(k1,"down",ifelse(k2,"up","not"))
#满足k1就是down，不满足的话再看是否满足k2，满足k2就是up，不满足就是not。
```

火山图的本质是一个ggplot2点图，ggplot2是一个非常值得系统学习的R包，推荐资料：[https://r4ds.hadley.nz/data-visualize](https://r4ds.hadley.nz/data-visualize)

```r
library(ggplot2)
ggplot(de_markers, aes(avg_log2FC, -log10(p_val),color = change)) +
  geom_point(size = 2, alpha = 0.5) +
  geom_vline(xintercept = c(1,-1),linetype = 4)+
  geom_hline(yintercept = -log10(0.01),linetype = 4)+
  scale_color_manual(values = c("#2874C5", "grey", "#f87669"))+
  theme_bw() +
  ylab("-log10(unadjusted p-value)")
```

![](/bioinformatics/assets/images/DAY11/DAY11-15.png)

NK cells:

![](/bioinformatics/assets/images/DAY11/DAY11-16.png)

代码主要参考：

[https://satijalab.org/seurat/articles/integration_introduction](https://satijalab.org/seurat/articles/integration_introduction)

[https://satijalab.org/seurat/articles/parsebio_sketch_integration](https://satijalab.org/seurat/articles/parsebio_sketch_integration)

## 实用技巧

### 1. R常用函数

#### 1.1 字符串处理的函数

字符串处理的函数是很有必要学习的，再推荐几个stringr包里的函数：

str_sub()

str_remove()

str_detect()

str_replace()

#### 1.2 文件处理函数

```r
dir() # 列出工作目录下的文件

##  [1] "day7.Rproj"                     "GSE221646"
##  [3] "GSE231920_eSet.Rdata"           "GSE231920_RAW"
##  [5] "GSE231920_RAW.tar"              "GSE231920_series_matrix.txt.gz"
##  [7] "multisamples.html"              "multisamples.rmd"
##  [9] "obj.Rdata"                      "p1.png"
## [11] "p2.png"                         "p3.png"
## [13] "p4.png"                         "sce.all.Rdata"

dir(pattern = ".R$") #列出工作目录下以.R结尾的文件 $表示以……结尾

## character(0)

dir(pattern = ".R")

## [1] "day7.Rproj"           "GSE231920_eSet.Rdata" "GSE231920_RAW"
## [4] "GSE231920_RAW.tar"    "obj.Rdata"            "sce.all.Rdata"

file.create("douhua.txt") #用代码创建文件

## [1] TRUE

file.exists("douhua.txt") #某文件在工作目录下是否存在

## [1] TRUE

file.remove("douhua.txt") #用代码删除文件

## [1] TRUE

file.exists("douhua.txt") #删掉了就不存在啦

## [1] FALSE

## 可以批量的新建和删除
f = paste0("douhua",1:10,".txt")
file.create(f)

##  [1] TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE

file.remove(f)

##  [1] TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE
```

#### 1.3 lappy

```r
lapply(1:4, print)

## [1] 1
## [1] 2
## [1] 3
## [1] 4

## [[1]]
## [1] 1
##
## [[2]]
## [1] 2
##
## [[3]]
## [1] 3
##
## [[4]]
## [1] 4
```

就是把1、2、3、4依次代入print这个函数里，相当于是

```r
print(1)

## [1] 1

print(2)

## [1] 2

print(3)

## [1] 3

print(4)

## [1] 4
```

`lapply` 的输出结果里面有 `[[1]]`、`[[2]]`，是因为把结果放进了一个列表里。`[[1]]` 表示列表的第一个元素，`[[2]]` 是第二个元素，以此类推。

#### 1.4 自定义函数

写自定义函数是为了多次重复操作时**少复制粘贴**代码。**函数的本质也是代数**。比如之前学的分情况讨论装包，我们可以写成一个函数：

```r
my_install = function(pkg){
  if (!require(pkg,character.only = T))install.packages(pkg,update = F,ask = F)
}
```

函数和参数的名字是由函数作者自定义的，比如现在这个函数的名字叫my_install，参数的名字是pkg。

这个函数的使用方法就是：

```
my_install("tidyr")
```

就会把”tidyr”代入到大括号里的pkg位置，相当于运行了：

```r
if (!require("tidyr",character.only = T))install.packages("tidyr",update = F,ask = F)
```

当要装的包数量多了，可以让代码变得简洁。

```
my_install("tidyr")
my_install("dplyr")
my_install("stringr")
```

还可以更简洁，套上lapply！

```bash
ps = c("tidyr","dplyr","stringr")
lapply(ps, my_install)

## [[1]]
## NULL
##
## [[2]]
## NULL
##
## [[3]]
## NULL
```

无需理会NULL，这里是在装包，没有产生任何数据结果，所以就NULL(NULL就是什么都没有的意思)。

三个包的名字就会依次代入my_install，实现分情况讨论装包。

#### 1.5 ==和%in%

- == 表示判断是否相等，会把x和y一一比较，相等返回TRUE，不相等返回FALSE。

```r
x <- c('a','b','c')
y <- c('c','b','a')
x == y

## [1] FALSE  TRUE FALSE
```

会看到，虽然x和y内容是相同的，只是顺序不同，但==只会把x的第一个位置和y的第一个位置比较，x的第二个位置和y的第二个位置比较，**不会错位来比较**。

- %in%就可以实现错位比较, 只要x里面的元素在y里面是**有的**，就可以返回TRUE，**不受位置限制**。

```r
x %in% y #x里的每个元素在y里面有没有

## [1] TRUE TRUE TRUE

y %in% x #y里的每个元素在x里面有没有

## [1] TRUE TRUE TRUE
```

产生出来的逻辑值会和%in% **前面**的那个数据一一对应。

当x和y的长度（也就是元素个数）不一样时，%in%也同样好用（这时候就不考虑==了）。

```r
a = c(1,4,6,2,5)
b = c(2,5,7)
a %in% b #5个逻辑值，和a一一对应，a里的每个元素在b里面有没有

## [1] FALSE FALSE FALSE  TRUE  TRUE

b %in% a #3个逻辑值，和b一一对应，b里的每个元素在a里面有没有

## [1]  TRUE  TRUE FALSE
```

#### 1.6 ifelse

可以**根据逻辑值是T还是F产生不同的值**

```r
age <- 0:28
age

##  [1]  0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24
## [26] 25 26 27 28

ifelse(age>18,'+','-')

##  [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
## [20] "+" "+" "+" "+" "+" "+" "+" "+" "+" "+"
```

这就表示如果age>18就产生+，否则就产生-。加号和减号只是例子，可以按需换成别的值

```r
ifelse(age>18,"adult","child")

##  [1] "child" "child" "child" "child" "child" "child" "child" "child" "child"
## [10] "child" "child" "child" "child" "child" "child" "child" "child" "child"
## [19] "child" "adult" "adult" "adult" "adult" "adult" "adult" "adult" "adult"
## [28] "adult" "adult"

#结合前面的%in%
ifelse(a %in% b,"在","不在")

## [1] "不在" "不在" "不在" "在"   "在"
```

也支持多个条件，代码就要嵌套起来了。

```r
ifelse(age>18,"adult",ifelse(age<=1,"baby","child"))

##  [1] "baby"  "baby"  "child" "child" "child" "child" "child" "child" "child"
## [10] "child" "child" "child" "child" "child" "child" "child" "child" "child"
## [19] "child" "adult" "adult" "adult" "adult" "adult" "adult" "adult" "adult"
## [28] "adult" "adult"
```

这个是：大于18，就产生”adult”，否则再.次用`ifesle`进行判断，如果小于1，就产生”baby”，否则就产生”child”。

#### 1.7 逻辑值连接符号

`&`(shift+7)是并且，用`&`连接的两个或多个条件都是T才返回T；

`|`(shift+回车上方的)是或者，用`|`连接的两个或多个条件只要有一个T就返回T。

```r
T&T

## [1] TRUE

T&F

## [1] FALSE

F&F

## [1] FALSE

T|T

## [1] TRUE

T|F

## [1] TRUE

F|F

## [1] FALSE
```
