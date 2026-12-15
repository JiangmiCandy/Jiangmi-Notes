---
title: "Android连接远程服务器"
date: 2026-03-25
tags:
  - 生信学习
  - Linux
  - SSH
  - 远程服务器
source: https://www.kdocs.cn/l/cuLJH2t7pn7U
publish: true
---

> 如果有谁像我一样想拿外接键盘+平板的可以试试

## Step 1 安装termux

从F-Droid下载termux:

[https://f-droid.org/zh_Hans/packages/com.termux/](https://f-droid.org/zh_Hans/packages/com.termux/)

## Step 2 安装SSH客户端

1. 打开你的termux
2. 输入以下内容

```bash
pkg update && pkg upgrade
pkg install openssh -y
```

3. 然后使用你的ssh魔法就可以辣：

```bash
ssh 用户名@服务器IP
```
