---
title: "DAY6-江米糖"
date: 2026-03-30
tags:
  - 生信学习
  - R语言
source: https://www.kdocs.cn/l/ch9D3iY0K1sz
publish: true
---

## 1. 安装包

![](/bioinformatics/assets/images/DAY06/DAY06-01.png)

## 2. dplyr五个基础函数

### 1. mutate()新增列并不实际对原参数进行改变，如果一定要改变，有以下两种情况：

- in-place风格：`df$y <- df$x * 2`
- 管道风格：`df <- df %>% mutate(y = x * 2)`

> 如果像我一样用codeserver，没有％>％快捷键，可以`ctrl + shift + P`修r.json,并在花括号内加入以下代码：

---

```r
"pipe":{
    "prefix":"pipe",
    "body":["%>%"],
    "description":"magrittr pipe"
},
"mutate":{
    "prefix":"mut",
    "body":["mutate($1)"],
    "description":"mutate"
},
"filter":{
    "prefix":"fil",
    "body":["filter($1)"],
    "description":"filter"
}
```

![](/bioinformatics/assets/images/DAY06/DAY06-02.jpeg)

### 2. select()选择列：

| ![](/bioinformatics/assets/images/DAY06/DAY06-03.jpeg) | ![](/bioinformatics/assets/images/DAY06/DAY06-04.jpeg) | ![](/bioinformatics/assets/images/DAY06/DAY06-05.jpeg) |
| ------------------------------------------------------ | ------------------------------------------------------ | ------------------------------------------------------ |

---

| ![](/bioinformatics/assets/images/DAY06/DAY06-06.jpeg) | ![](/bioinformatics/assets/images/DAY06/DAY06-07.jpeg) |
| ------------------------------------------------------ | ------------------------------------------------------ |

### 3. filter()筛选行：

![](/bioinformatics/assets/images/DAY06/DAY06-08.jpeg)

> %in% : 判断左边的每个元素，是否出现在右边集合中

### 4. arrange()排序：

默认从小到大，若要从大到小排序，可使用`desc()`函数，如`arrange(df, desc(x))`.

![](/bioinformatics/assets/images/DAY06/DAY06-09.jpeg)

### 5. summarise()，mean(), sd()等函数用于对数据进行汇总统计

summarise() = 把一组数据“压缩”为统计结果（通常一组 → 一行）

mean() = 计算一组数据的平均值

sd() = 计算一组数据的标准差

![](/bioinformatics/assets/images/DAY06/DAY06-10.jpeg)

## 3. dplyr其他常用功能及注意事项

### 1. 管道操作

上面讲过了，有`％>％`,`|>`两种用法，一般建议用前者，因为可以用`.`代替本体。

### 2. count()

`count()`函数用于对数据进行计数，它可以统计某列中每个唯一值的出现次数，例如`count(df, column_name)`会统计`df`数据框中`column_name`列每个值的出现次数。

## 4. 处理关系数据

关系数据通常包含多个数据表,通过函数将两个表进行连接，处理关系数据时，dplyr提供了一系列函数来进行表连接操作，如 `inner_join()`、`left_join()`、`right_join()`和`full_join()`等，这些函数可以根据指定的键（key）将不同的数据表连接在一起，以合并相关信息。还能通过`bind_rows()`和`bind_cols()`按位置拼接数据，前者用于按行拼接，后者用于按列拼接，使得数据整合更加灵活。

> 简单来说，join 是“按键合并信息”，bind 是“按位置拼接数据”

### 1. join

| ![](/bioinformatics/assets/images/DAY06/DAY06-11.jpeg) | ![](/bioinformatics/assets/images/DAY06/DAY06-12.jpeg) |
| ------------------------------------------------------ | ------------------------------------------------------ |

---

| ![](/bioinformatics/assets/images/DAY06/DAY06-13.jpeg) | ![](/bioinformatics/assets/images/DAY06/DAY06-14.jpeg) | ![](/bioinformatics/assets/images/DAY06/DAY06-15.jpeg) |
| ------------------------------------------------------ | ------------------------------------------------------ | ------------------------------------------------------ |

### 2. bind

| ![](/bioinformatics/assets/images/DAY06/DAY06-16.jpeg) | ![](/bioinformatics/assets/images/DAY06/DAY06-17.jpeg) |
| ------------------------------------------------------ | ------------------------------------------------------ |

---

| ![](/bioinformatics/assets/images/DAY06/DAY06-18.jpeg) | ![](/bioinformatics/assets/images/DAY06/DAY06-19.jpeg) |
| ------------------------------------------------------ | ------------------------------------------------------ |

## 5. 看不懂函数怎么办

- `?函数名` ：在R语言中，在函数名前加上问号可以查看该函数的帮助文档，了解函数的用法、参数等信息。
- 浏览器搜索R包名称
- Vignettes：有些R包会有Vignette文档，它通常是详细介绍包的使用方法和示例的文档，可以帮助你更好地理解函数的使用，例如`browseVignettes("limma")`
