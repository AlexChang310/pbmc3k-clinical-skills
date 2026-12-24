---
name: scanpy-pbmc3k
description: 用 Python 和 Scanpy 实跑公开 10x PBMC 3k 教程并做中文临床读图教学。适用于练习 AnnData 分层、QC 阈值、PCA、Leiden、UMAP、marker 排名与候选注释，也可与同一批条码的 Seurat 结果对照。
---

# Scanpy · PBMC 3k

使用 [Scanpy 教程](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering-2017.html)。只分析固定的公开示例。若要求换成其他数据，先另开任务核对平台、物种、样本和独立重复，不把教学数字或标签带过去。默认中文，图内英文。

## 运行

在本目录解析绝对路径。使用独立 Python 3.12 虚拟环境和空的新结果路径，以下命令在已激活环境中执行。input10x.py 仅下载并校验指定公开压缩包，也可将已核验的原包存为 cache/data.tar.gz 离线运行。保留标准输出、警告、版本与命令。
 
```sh
python -m pip install -r scripts/requirements.txt
python -u scripts/run.py cache scanpy_run
python scripts/annotate.py scanpy_run references/checked.csv
```

每当控制台出现图名，打开对应 PNG，按 references/lesson.md 解释本步的目的、实测图形、改变一个参数的后果及不能得出的结论。逐步模式可在脚本副本中按阶段分段执行，保持同一解释器和随机状态。在执行注释前检查 11 至 15 号图与 wilcoxon.csv，先让学习者预测群名。atlas.pdf 只含注释前图，16 至 18 号为独立注释图。

## 核验

- 检查 2,700 × 32,738 到 2,638 × 13,714 的细胞×基因尺寸。确认 counts 为原始非负计数，X 是对数标准化值，scaled 已回归 total_counts 和 pct_counts_mt 并缩放。比较同一位置的三种着色。不要把负的 scaled 值解读成负表达。
- 用 counts 选 seurat_v3 高变基因 2,000 个。PCA 从 scaled 计算，40 PCs 和 10 邻居建图。igraph Leiden 两轮，主分辨率 0.7。复核 0.4、0.7、1.0 的群数，参考值 6、8、9。对数 X 上比较高变基因的 t-test、Wilcoxon 和 logistic regression 排名。0 对 1 与 0 对其余分开讲，先核实本轮编号。
- 仅在条码集合摘要完全一致时使用已审标签。分区变化会写出 review.csv 并停止。结合多个 marker 与反证填写 candidate，无法判断写 Unresolved，再以此 CSV 作为 annotate.py 第二参数。不要修改摘要或为了符合参考而调参。
- 回读 final.h5ad，检查 X、counts、scaled 维度、标签无缺失、坐标有限、群人数守恒。报告与教程的软件差异、阈值表、图和输出路径。无法运行则给出具体阻塞点。未经授权不上传文件。
