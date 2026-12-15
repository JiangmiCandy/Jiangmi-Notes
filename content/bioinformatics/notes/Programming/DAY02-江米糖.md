---
title: "DAY2-江米糖"
date: 2026-03-25
tags:
  - 生信学习
  - Linux
  - Ubuntu
source: https://www.kdocs.cn/l/ceFdvlbJIb5j
publish: true
---

## Ubuntu常用指令

### 1. pwd

显示当前路径

![](/bioinformatics/assets/images/DAY02/DAY02-01.jpeg)

### 2. mkdir

创建文件夹

1. 平行创建

![](/bioinformatics/assets/images/DAY02/DAY02-02.jpeg)

2. 多级创建

![](/bioinformatics/assets/images/DAY02/DAY02-03.jpeg)

![](/bioinformatics/assets/images/DAY02/DAY02-04.jpeg)

### 3. ls

显示列表，前面展示了普通横向列表以及ls的兄弟tree（树形展示）

以下是显示详细信息的纵向列表：

![](/bioinformatics/assets/images/DAY02/DAY02-05.jpeg)

### 4. cd

打开目录

![](/bioinformatics/assets/images/DAY02/DAY02-06.jpeg)

### 5. vi

建议直接用vi的升级版vim，一个操作怪怪的编辑器，如果工作简单的话建议nano，工作复杂的话建议直接vscode

顺便搞了一个vim学习笔记（

vim后面直接写文件名就能打开，没有文件也会创一个新的给你

![](/bioinformatics/assets/images/DAY02/DAY02-07.jpeg)

### 6. cat/head/tail

cat上面展示过了

head展示前十行

tail展示后十行

head -n 行数 文件名 来自定义显示前几行

### 7. cp

能复制文件和文件夹

具体操作如下（截图太麻烦了下面都直接放代码吧）：

```
cp file1.txt file2.txt    #复制文件
cp -r tmp1 tmp2    #复制文件夹
```

### 8. mv

很厉害，包含了移动文件和重命名的功能

```
mv file1.txt ..    #移动文件到上一级目录
mv file1.txt file2.txt    #重命名
```

### 9. rm

删除文件

```
rm -rf tmp    #递归+强制删除目录（数据珍贵，慎用！）
rm -i file.txt    #删之前问一下你
```

### 10. uname/free/lsblk

分别查看系统信息，内存信息以及磁盘信息

![](/bioinformatics/assets/images/DAY02/DAY02-08.jpeg)

![](/bioinformatics/assets/images/DAY02/DAY02-09.jpeg)
