---
name: seurat-scrna
description: 用 R 和 Seurat 实跑公开 PBMC 3k 单细胞 RNA 教程，以中文临床语言讲解 QC、标准化、高变基因、PCA、图聚类、UMAP、marker 和候选注释。适用于 Seurat 入门、官方教程复现和阈值敏感性练习。
---

# Seurat · PBMC 3k

对照 [Seurat 教程](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html)，只使用校验过的公开 10x 示例。其他数据另行设计，先核实平台、物种、实验分组和 QC，不沿用这里的教学阈值、群号或细胞标签。

## 运行

以本目录为起点，使用新的结果目录。参考环境为 R 4.5.0、Seurat 5.2.1、Matrix 1.7-3。核查 Seurat、Matrix、ggplot2、patchwork、dplyr、digest、ggrepel、uwot，按需在隔离库安装。presto 可加速 Wilcoxon，记录是否启用及版本。用 Python 3 标准库下载或在 cache/data.tar.gz 放入同一原包。保留运行日志和警告。
 
```sh
python scripts/input10x.py cache
Rscript scripts/run.R cache seurat_run
Rscript scripts/annotate.R seurat_run references/checked.csv
```

每次控制台出现图名，打开对应 PNG，按照 references/lesson.md 用中文讲目的、图形、改一个参数的代价及结论边界。逐步教学时可在同一 R 会话中分块运行，先设绝对路径参数并跳过 commandArgs 行。先读 markers.csv、top10.csv 与 11 至 15 号图，展示反证和备选标签，再运行注释。

## 核验

- 核对原矩阵 32,738 × 2,700，建对象后 13,714 × 2,700，QC 后 13,714 × 2,638。核实 MT- 的大小写与百分数单位。查看 thresholds.csv。
- LogNormalize 至一万并取对数，vst 选 2,000 个变异基因，全部基因缩放，不额外回归线粒体比例。使用 1 至 10 PC 建邻域图和 UMAP。主分辨率 0.5，对照 0.3 和 0.8，参考群数依次为 7、9、11（按分辨率从低到高）。固定 UMAP 比较分群。
- 分别解释 2 对其余、5 对 0 加 3、逐群阳性 marker 以及 0 群 ROC。先核实编号含义。检查两个 CD4 候选的 CCR7、S100A4 相对强弱，避免单基因定性。
- annotate.R 用每群排序条码摘要校验后添加 candidate 列，保留原 Idents。若输出 review.csv，人工核实 marker 后填入 candidate，不明确写 Unresolved，再用该表替代第二参数运行。禁止绕过摘要或按参考群号硬贴标签。
- 回读 final.rds，核对 counts、坐标、人数与标签，交付图表、版本、偏差与输出路径。运行失败需明确说明，未经授权不上传。
