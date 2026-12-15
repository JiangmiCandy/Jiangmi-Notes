---
title: "DAY3-江米糖"
date: 2026-03-25
tags:
  - 生信学习
  - Linux
  - Conda
source: https://www.kdocs.cn/l/cccuFo5vsKUB
publish: true
---

> 平板截图好麻烦（
> 不要在root环境下装软件！！！！！

## 1. 了解和下载conda

### 1. 了解conda

conda相当于一个“应用商店”，而小而美的miniconda则是生信首选。

### 2.下载conda

1. 下载之前建议先看看自己的架构，知道自己需要什么包
2. 选择合适的源，国内清华就行，挂梯子的话建议官方

![](/bioinformatics/assets/images/DAY03/DAY03-01.jpeg)

## 2. 安装conda

1. 找到你下载的包，然后输入`bash + 包名`，之后该按回车按回车，该输yes就输yes，出现`Thank you for installing Miniconda3!`则是安装完成。

![](/bioinformatics/assets/images/DAY03/DAY03-02.jpeg)

2. 激活conda，键入

```bash
source ~/.bashrc
conda
```

![](/bioinformatics/assets/images/DAY03/DAY03-03.jpeg)

> 要是激活不了或者报错就rm -rf ~~/miniconda* (*指版本号)重新安装试试，记得确认架构匹配后再操作哦~~

## 3. 配置conda镜像并下载内容

> 配置conda镜像主要是为了提升下载速度，建议优先选择国内清华源（TUNA），后续安装生信工具包时会更顺畅。

1. 先同意一下使用条款

```bash
conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main
conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r
```

2. 一键安装清华，北外，国际镜像：

```bash
conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/free/
conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/main/
conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge/
conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/pytorch/
conda config --add channels https://mirrors.bfsu.edu.cn/anaconda/cloud/bioconda/
conda config --add channels https://mirrors.bfsu.edu.cn/anaconda/cloud/conda-forge/
conda config --add channels https://mirrors.bfsu.edu.cn/anaconda/pkgs/free/
conda config --add channels https://mirrors.bfsu.edu.cn/anaconda/pkgs/main/
conda config --add channels conda-forge
conda config --add channels bioconda
conda config --set channel_priority strict
conda config --set show_channel_urls yes
```

3. 查看已安装的软件，键入`conda list`
4. 安装软件（以fastqc为例）：

![](/bioinformatics/assets/images/DAY03/DAY03-04.jpeg)

## 4. 创建conda环境（可选）

### 1. 环境的定义及查看

conda环境简单来说就像系统分身，每个环境可以独立安装不同版本的软件包，互不干扰，避免因版本冲突导致的运行问题。可以通过 `conda env list`或是`conda info -envs` 命令查看当前已创建的所有环境。

![](/bioinformatics/assets/images/DAY03/DAY03-05.jpeg)

### 2. 创建新环境

创建新环境时需指定环境名称和所需Python版本（若有需求），示例命令为 `conda create -n env_name python=3.9`（其中`-n`是`-name` 的意思, `env_name` 替换为自定义环境名，Python版本可根据需求调整）。输入命令后按提示输入 `y` 确认安装，等待依赖包下载完成即可创建成功。若需同时安装特定软件包（如fastqc），可在命令后追加参数，例如：`conda create -n env_name python=3.9 fastqc`，这样创建环境时会自动安装指定工具包，无需后续单独安装。

![](/bioinformatics/assets/images/DAY03/DAY03-06.jpeg)

### 3. 激活新环境

激活新环境的命令格式为 `conda activate env_name`（需将`env_name`替换为你创建的环境名称）。激活后终端提示符会显示环境名称前缀，表明当前处于该环境中。若需退出环境，可输入 `conda deactivate` 命令返回基础环境。

![](/bioinformatics/assets/images/DAY03/DAY03-07.jpeg)
