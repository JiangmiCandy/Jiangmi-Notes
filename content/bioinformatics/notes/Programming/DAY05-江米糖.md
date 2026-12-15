---
title: "DAY5-江米糖"
date: 2026-03-28
tags:
  - 生信学习
  - R语言
source: https://www.kdocs.cn/l/cnoMZCngqt6M
publish: true
---

## R中的相对路径的使用

`./` 当前目录

`../` 上级目录

### 数据类型

![](/bioinformatics/assets/images/DAY05/DAY05-01.png)

### 选修部分

![](/bioinformatics/assets/images/DAY05/DAY05-02.png)

### 最近的实验报告

![](/bioinformatics/assets/images/DAY05/DAY05-03.png)

![](/bioinformatics/assets/images/DAY05/DAY05-04.png)

### Q&A：

Q：

save(a,file="test.RData")这句代码如果报错object a not found，是为什么，应该怎么解决？

A：

一般来说优先考虑a未被定义，可以通过`ls()`查看已定义的变量，，没有就重新读取文件给a赋值。如果还不行建议检查一下拼写尤其是大小写。也有可能是脚本文件没有从头开始运行。
