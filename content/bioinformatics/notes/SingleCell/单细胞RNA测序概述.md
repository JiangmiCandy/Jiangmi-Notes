---
title: "单细胞RNA测序概述"
date: 2026-03-28
tags:
  - 生信学习
  - 单细胞转录组
  - 思维导图
source: https://www.kdocs.cn/view/l/cePBK8V6BAZe
publish: true
---

## 思维导图总览（生信星球）

![](/bioinformatics/assets/images/MindMap/单细胞RNA测序概述.svg)

> [!note] 说明
> 原文件为金山文档内嵌 ProcessOn 思维导图，包含两个画布：`生信星球`（下方完整大纲与导图）和 `江米糖`（目前仅含根节点「单细胞测序」）。因原导图使用了会员专属样式无法直接点击导出，已完整提取大纲内容并重绘为高清矢量思维导图（同时在 `pdf/单细胞RNA测序概述.png` 附带了高清 PNG 版本）。

## 结构化大纲

### 1. 引言

- 单细胞RNA测序（scRNA-seq）揭示单细胞水平上的RNA转录异质性
- 用于健康、疾病研究以及细胞图谱的构建
- 2009年Tang等人首次实现单细胞RNA测序

### 2. 技术与方法

- **高通量技术进展**
  - FACS、微流控技术、激光微切割
  - Illumina、BGISEQ
  - 关键方法
    - 使用UMI减少偏差
    - 基于IVT（体外转录）的方法：CEL-seq、MARS-seq
    - 基于PCR的方法：Smart-seq、Smart-seq2、Fluidigm C1、Drop-seq、10x Genomics...
- **实验流程**
  - 避免转录应激反应
  - cDNA合成与扩增
  - 文库构建与测序

### 3. 数据分析

- **数据预处理**
  - 质量控制：FastQC、Cell Ranger
  - 比对：STAR、Tophat
  - 定量：cellranger
- **常规分析**
  - 过滤：Seurat、scran、scanpy
  - 归一化：scran、SCnorm
  - 检测高变基因：Seurat、scran
  - 批次效应处理：deepMNN(新)、Harmony、Seurat
  - 降维：PCA、Umap、tSNE
  - 聚类：Seurat、SC3
  - 细胞类型注释
    - 自动注释
    - 手动注释
    - 湿实验验证
      - 免疫荧光和免疫组化
- **探索性分析**
  - 差异表达分析
  - 富集分析：GO、KEGG
  - GSVA
  - 转录因子分析：pySCENIC、IRIS3（网页工具）
  - 拟时序分析：Monocle
  - 细胞通讯分析：CellChat、CellPhoneDB
  - 细胞周期：Seurat的CellCycleScoring 函数
- **可选分析**
  - scRNA-seq 和 CRISPR 筛选的联合应用
  - scRNAseq 和多组学的综合分析
    - scATAC-sEquation（单细胞染色质可及性和转录组测序）
    - scMT-sEquation（单细胞甲基化组和转录组测序）
    - CITE-sEquation（通过测序对转录组和表位进行细胞索引）
    - 空间转录组

### 4. 应用

- （A）发育，（B）免疫学，（C）糖尿病，（D）微生物学，（E）SARS-CoV-2，（F）癌症生物学，（G）血管生物学，（H）神经生物学和（I）临床诊断
- **生物医学研究**
  - 肿瘤
    - 免疫细胞的改变
    - 细胞通讯
    - 异质性与进化
    - 耐药性
  - 糖尿病的 β 细胞发育和病理学
  - COVID-19
    - 诱导了一种独特的免疫细胞信号传导
- **植物研究**
  - 模式物种：拟南芥、水稻
  - 植物细胞图谱计划
- **新兴方向**
  - 多组学整合：scATAC-seq、空间转录组学
  - CRISPR结合：Perturb-seq

### 5. 挑战与未来方向

- **挑战**
  - 高成本
  - 数据复杂性与批次效应
- **未来**
  - 空间转录组学
  - 临床诊断的整合
