# PBMC 3k · 两条单细胞分析路线，一份临床读图练习

**Seurat in R · Scanpy in Python · public 10x PBMC 3k**

先看图，预测改动后的结果，再打开实测数字。两个可独立运行的 Codex 技能都从 10x 的同一份公开过滤矩阵开始。无需上传自己的数据。

| 路线 | 入口 | 这次运行的参数 | 结果 |
|---|---|---|---|
| R | [Seurat 单细胞临床读图课](skills/seurat-scrna/SKILL.md) | LogNormalize，10 PCs，Louvain 0.5 | [9 群](results/Seurat.csv) |
| Python | [Scanpy PBMC 3k 临床读图课](skills/scanpy-pbmc3k/SKILL.md) | log1p，回归总量与 MT，40 PCs，10 邻居，Leiden 0.7 | [8 群](results/Scanpy.csv) |

| Seurat | Scanpy |
|:--:|:--:|
| ![Seurat PBMC candidate labels](results/Seurat.png) | ![Scanpy PBMC candidate labels](results/Scanpy.png) |

两幅图各用自己的坐标、颜色和注释体系。对比时看条码对应关系和 marker。不要按颜色、位置或 cluster 数字直接配对。

## 三个读图问题

1. 线粒体比例上限从 5% 降至 3%，预计少保留多少条码？先想想哪些细胞可能被误伤。
2. 两套流程的 CD4 T 群如何对应？可否仅凭群数判断哪个流程更好？
3. 为什么一边写 Platelet，另一边写 Megakaryocytes？先核对 PPBP、PF4。

<details><summary>展开实测答案</summary>

- [阈值实验](results/thresholds.csv)固定每个条码检出基因数大于 200、小于 2,500。MT 上限取 3%、5%、10% 时分别保留 2,257、2,638、2,689 个条码。3% 比 5% 少 381 个。这不能证明这 381 个都是损伤细胞。
- [按条码交叉计数](results/cross.csv)显示，Seurat 的 0、2 群共 1,160 条，其中 678 加 460 条落入 Scanpy 的 1 群。原始分区 ARI 为 0.669，仅在对照时合并这两个 CD4 标签后为 0.928。这是解释粒度差异的事后检查，保留原分群。ARI 衡量分区相似度，不能代表准确率。
- 两个流程找到相同的 13 个条码，均检出 PPBP 和 PF4。读作血小板相关信号更稳妥，仅凭这两个基因不能确认完整巨核细胞。教程标签用于练习，不用于临床诊断。

</details>

## 用 Codex 学习

可将 skills 下任一个完整子目录复制到新项目的 .agents/skills/ 中，或直接让 Codex 读取对应的 SKILL.md。使用已安装的技能时可以这样问。

> 用 $seurat-scrna 实跑 PBMC 3k。每一步先告诉我在筛什么，再展示真实图和异常信号。让我预测修改一个阈值的后果，随后展示实际数字。先遮住细胞名让我读 marker。

> 用 $scanpy-pbmc3k 复现公开教程。固定同一 UMAP 比较 counts、log 表达和 scaled 三个图层，再对比三档 Leiden 分辨率。逐群解释支持和矛盾证据。

## 从仓库根目录运行

准备隔离的 Python 3.12 环境和 R 包库。测试环境为 Linux、R 4.5.0、Seurat 5.2.1、SeuratObject 5.0.2、Matrix 1.7-3、ggplot2 3.5.1、patchwork 1.3.0、dplyr 1.1.4、Python 3.12.16、Scanpy 1.11.5。R 还需 digest、ggrepel、uwot，可选 presto 1.1.0。Python 主依赖见 requirements.txt。不同底层库或近邻计算会影响分群。

在已激活的环境中按顺序运行，每次使用新的输出目录。先检查 marker 证据再执行各自的 annotate 步骤。

```sh
python -m pip install -r skills/scanpy-pbmc3k/scripts/requirements.txt
python skills/seurat-scrna/scripts/input10x.py cache
Rscript skills/seurat-scrna/scripts/run.R cache seurat_run
Rscript skills/seurat-scrna/scripts/annotate.R seurat_run skills/seurat-scrna/references/checked.csv
python -u skills/scanpy-pbmc3k/scripts/run.py cache scanpy_run
python skills/scanpy-pbmc3k/scripts/annotate.py scanpy_run skills/scanpy-pbmc3k/references/checked.csv
python compare.py seurat_run scanpy_run comparison
```

若分区成员变化，注释程序会停止并生成 review.csv。核对各群 marker，填好 candidate 后用该 CSV 代替 checked.csv 再跑注释。条码集合摘要仅用于识别同一分区，不能代替生物学验证。Scanpy 官方页的分群表和重命名列表有顺序差异，本实现用实际 marker 查证再命名。

每次复现可得到 16 组 Seurat 图和 23 组 Scanpy 图（含附加敏感性与验证图）、对象及 marker 表。比较脚本只输出群级结果。不要把本地分析目录加入版本控制。

## 来源与范围

- [10x Genomics PBMC 3k · 1.1.0 · hg19](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz) · 原包 SHA-256 为 `847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5`。
- [Seurat Guided Clustering Tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html) 与 [Scanpy 3k PBMCs legacy workflow](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering-2017.html)。
- 本仓库为独立教学复现。筛选、绘图与比较脚本针对这份公开数据。对新的组织、疾病、物种或平台，应重新验证质控、分组和参考注释。
