# LipidIsoQ

[![Release downloads](https://img.shields.io/github/downloads/YaoChen-2021/LipidIsoQ/total?label=Release%20downloads)](https://github.com/YaoChen-2021/LipidIsoQ/releases)

LipidIsoQ is a Python analysis tool for processing EAD-MS lipid data. This tool enables the qualitative and quantitative analysis of lipid isomers.

## Download the entire folder

**[Download LipidIsoQ.zip](https://github.com/YaoChen-2021/LipidIsoQ/releases/latest/download/LipidIsoQ.zip)**

The compressed file contains the program source code, index tables, sample mzML data, standard sample data, existing sample results, and project images. After extracting the file, navigate to the 'LipidIsoQ' folder.

The badge above displays the cumulative number of downloads for all Release attachments in this repository. To be included in the statistics, please use the complete compressed file download link above.

## Environment and Execution

It is recommended to use a standalone Python 3.10 environment (the root directory contains Python 3.10 cache files). Dependency versions have not yet been locked down; after installation, you will need to verify compatibility based on your actual environment.

Please run the program from the 'main' directory; the program uses relative paths to read the index table and input data. By default, it reads mzML files from 'main/input-mzml/' and writes results to `main/output/`, which may overwrite existing results with the same filename.

## 文件说明

| 路径 | 内容 |
| --- | --- |
| `main/Summary.py` | 主分析流程与 Excel 输出 |
| `main/config.py` | 输入输出目录、响应因子和流程参数 |
| `main/step1.py` 至 `main/step4.py` | 数据处理与分析步骤 |
| `main/ECN_models.py` | 可选 ECN 模型处理 |
| `main/stepF.py` | 标准品响应因子计算 |
| `main/index1.xlsx`、`main/index2.xlsx`、`main/index3.xlsx` | 分析索引表 |
| `main/input-mzml/test.mzML` | 示例输入数据 |
| `main/Standards_mzml/standards.mzML`、`main/Standards.xlsx` | 标准品数据和索引 |
| `main/output/test_output.xlsx` | 原目录中的示例结果 |
| `lipidisoq.tif` | 项目图像 |

在 `main/config.py` 中可调整 `input_folder`、`output_folder`、`mz_tolerance`、`min_peak_height`、`snr_threshold` 和响应因子。`run_ecn` 与 `run_stepF` 默认均为 `False`；启用 `run_stepF` 时使用标准品数据计算响应因子。

## 下载统计说明

- 徽章服务：[Shields.io GitHub Downloads](https://shields.io/badges/git-hub-downloads-all-assets-all-releases)。
- 数据来源：[GitHub Releases API](https://docs.github.com/en/rest/releases/releases) 中 Release 附件的 `download_count`。
- 仓库中保留原始程序与数据，Python 缓存和 IDE 配置不纳入发布包。

本仓库尚未指定开源许可证。
