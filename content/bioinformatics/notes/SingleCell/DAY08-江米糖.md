---
title: "DAY8-江米糖"
date: 2026-03-28
tags:
  - 生信学习
  - 单细胞转录组
  - R语言
source: https://www.kdocs.cn/l/cqE5Oi5sNgCD
publish: true
---

## 安装R包

之前windows安装过Rtools，所以直接运行一遍过就好了。

但是平板上用的是阉割版Debian，所以安装起来比较麻烦，需要额外安装一些运行库，以我目前的学识似乎还无法解决这些问题，于是决定无脑问AI。

| ![](/bioinformatics/assets/images/DAY08/DAY08-01.png) | ![](/bioinformatics/assets/images/DAY08/DAY08-02.png) |
| ----------------------------------------------------- | ----------------------------------------------------- |

## 一些语法

### require和library

一般用library()

### if和for循环

非常简单，只要注意for的参数长得像蟒蛇，结构体比较像C艹就行了

### 安装时用到的一些参数

用到了再说，而且一般用的不多，直接查文档就行了

## 查找单细胞数据

编号：[**GSE294252**](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294252)

样本数量：8

数据格式：10X标准文件

文件大小：89.1 Mb
