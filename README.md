# 大数据驱动的肠道乳酸菌伴生菌发现框架

**A data-driven framework for identifying gut bacteria that co-occur with lactic acid bacteria**

本仓库对应中文版《科学通报》投稿稿件，提供图 1–4、补充表 S1–S3 的绘图、制表与统计分析代码。研究在人群中筛查乳酸菌的候选伴生菌，再利用恒河猴分段宏基因组数据考察空间分布，并用菌株代谢模型分析潜在的营养联系。示例菌对为瘤胃乳杆菌（*Ligilactobacillus ruminis*）和肠道氨基酸球菌（*Acidaminococcus intestini*）。

## 从随稿输入重绘图表

推荐使用 Python 3.13。以下命令在仓库根目录运行。将取得的随稿源数据包放入本地 `data/`。源码仓库与随稿数据分别分发，仓库中不含参与者资料、原始问卷、稿件或字体。尚未获得数据包的读者可向通讯作者索取，并按各数据提供方的条件取得研究输入。

```sh
python -m pip install -r requirements.txt
python reproduce.py data/AGP_Source_1_Data_and_code.zip runs/paper
python check_outputs.py runs/paper data/AGP_Figures1-4.zip
```

第一条复现命令在 `runs/paper/figures/` 生成 4 份单页 PDF，在 `runs/paper/tables/` 生成 3 份 UTF-8 TSV。请指定空目录。绘图使用幼圆与 Arial 的常规、粗体、斜体四个字体文件。在其他系统可向 `reproduce.py` 传入 `--font-dir /path/to/fonts`，文件名见 `--help`。第二条命令逐格核对补充表，并以 144 dpi 比较重绘图与投稿 PDF。

## 图表与代码

| 图表 | 复现入口 | 输入与输出内容 |
|---|---|---|
| 图 1 | [figure1.py](figure1.py) | 六个目标属的模型指标和按参与者统计的两菌共同存在人数 |
| 图 2 | [prepare_figure2.py](prepare_figure2.py)、[figure2.py](figure2.py) | 模型输入示例、微生物特征排名、留出集 ROC、训练集特征分布，以及 39 名共同存在者的丰度散点 |
| 图 3 | [prepare_macaque.py](prepare_macaque.py)、[figure3.py](figure3.py) | 从公开的 Bracken 物种表提取 66 份分段样本，绘制两菌的空间分布；逐只动物计算大肠七个位置的精确置换结果 |
| 图 4 | [figure4/figure4.py](figure4/figure4.py) | 厌氧 UDM 下的候选尿嘧啶交换、代表菌株基因位置，以及 450 个菌株配对中两株都达到的生长增幅 |
| 表 S1 | [prepare_summary.py](prepare_summary.py)、[tables.py](tables.py) | 从六属分类和回归输出汇总训练集、测试集、AUROC 与 R² |
| 表 S2 | [screening/](screening/)、[prepare_summary.py](prepare_summary.py)、[tables.py](tables.py) | 从 89 组属–种和 336 组种–种比较提取两组入选候选的筛选结果和追溯人数 |
| 表 S3 | [screening/focal_pair.py](screening/focal_pair.py)、[tables.py](tables.py) | 两菌存在人数、两种调整模型的 OR 和置信区间、共同存在者的 Spearman 秩相关 |

## 从上游数据重算

**AGP。** 数据来源为 [Qiita 研究 10317](https://qiita.ucsd.edu/study/description/10317) 及 [ENA PRJEB11419](https://www.ebi.ac.uk/ena/browser/view/PRJEB11419)。物种追溯使用 [GTDB R06-RS202](https://data.gtdb.ecogenomic.org/releases/release202/)。准备工作矩阵需要本研究采用的 BIOM 表、按分类汇总的特征表、样本元数据、清洗后的粪便样本资料和已匹配的 VioScreen 饮食表。字段与文件名见 [prepare_inputs.py](methods/prepare_inputs.py) 及 [diet_fields.tsv](methods/diet_fields.tsv)。取得这些输入后可运行下列命令。下文大写参数均为本地输入路径；`MODELS` 对应 `runs/fit/sample`。

```sh
python methods/prepare_inputs.py RAW METADATA_TSV STOOL_TSV DIET_DIR runs/inputs
python methods/fit_presence.py runs/inputs runs/fit methods sample 20261123
python methods/fit_abundance.py runs/inputs runs/fit/sample runs/abundance
python prepare_figure2.py runs/inputs runs/fit/sample runs/fit/sample/diet_presence_ranks.tsv runs/fig2
python screening/screen_genera.py runs/inputs MODELS BIOM TAXONOMY_QZA SSU_R202_TAR_GZ runs/screen
python screening/screen_species.py runs/inputs MODELS BIOM TAXONOMY_QZA SSU_R202_TAR_GZ runs/screen
python screening/focal_pair.py runs/inputs MODELS BIOM TAXONOMY_QZA SSU_R202_TAR_GZ runs/screen
python screening/reference_asvs.py runs/inputs MODELS BIOM TAXONOMY_QZA SSU_R202_TAR_GZ runs/screen
python prepare_summary.py MODELS runs/abundance runs/screen runs/screen
python tables.py runs/screen runs/tables
```

每个目标属分别划分训练和测试集，同一人的样本分在同一组。物种筛选保留原划分，逐人分析每人一份样本。表 S3 的丰度相关从 39 名共同存在者的原始相对丰度计算。

**恒河猴。** 下载 Hou 等公开数据中的 `monkey_species_abundance_bracken.tsv`，执行 `python prepare_macaque.py BRACKEN_TSV runs/macaque`。输出包括两菌逐样本丰度和四只动物各自的双侧置换检验结果。[原始数据](https://doi.org/10.5281/zenodo.17597478)

**代谢模拟。** 模型计算从随稿数据包 2 的 59 个归档 SBML 文件开始。程序为张靖宜等开发的 [fast-mic 1.0.0](https://github.com/Zhangjyfree/fast-mic)。培养基配方见 [Molina Ortiz 等](https://doi.org/10.1080/19490976.2022.2118831)。要重新汇总原始交换与生长输出、核对模型和代表株位点，并重绘图表，请运行：

```sh
python reproduce.py data/AGP_Source_1_Data_and_code.zip runs/with-models --models data/AGP_Source_2_Metabolic_models.zip
```

要重新运行代谢求解，在安装 fast-mic 的系统中运行以下命令。程序按清单核对 59 个模型的 SHA-256，再将 9 个肠道氨基酸球菌模型与 50 个瘤胃乳杆菌模型配对。新结果写入指定的新目录。

```sh
python runs/with-models/work/figure4/run_fastmic.py --executable /path/to/fast-mic --out runs/new-fastmic
```

[生长与交换汇总](figure4/summarize_native.py)按净释放和净摄取方向整理候选物质。[位点核对](figure4/locus_audit.py)核对代表株基因位置及蛋白序列，[模型基因核对](figure4/audit_uracil_genes.py)检查尿嘧啶交换记录和胞内反应的基因注释。图 4(c) 的每个点代表一个菌株配对，横坐标取两株各自相对于单独生长的百分比增幅中较小的一个。

## 本次代码核对

在 Windows 上用随稿输入重绘了 4 幅图，与投稿 PDF 在 144 dpi 下逐像素一致。表 S1、S2、S3 分别有 49、12、39 个单元格，均与提交的 Word 补充材料逐格一致。从 AGP 工作矩阵重跑了六属分类与回归；训练和测试集对应的 178 行属–种、672 行种–种筛选结果与归档值一致。恒河猴 66 条记录、4 个置换结果及 59 个模型的尿嘧啶相关注释也已复核。图 4 由归档 fast-mic 输出重绘，本次核对未重新从基因组重建 SBML 或运行 450 对通量求解。

