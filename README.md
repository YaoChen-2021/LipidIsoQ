# LipidIsoQ

[![Release downloads](https://img.shields.io/github/downloads/YaoChen-2021/LipidIsoQ/total?label=Release%20downloads)](https://github.com/YaoChen-2021/LipidIsoQ/releases)

LipidIsoQ 是用于处理 mzML 脂质质谱数据的 Python 分析程序，包含数据读取、谱图匹配、异构体分析、可选 ECN 处理和 Excel 结果导出流程。

## 下载完整文件夹

**[下载 LipidIsoQ.zip](https://github.com/YaoChen-2021/LipidIsoQ/releases/latest/download/LipidIsoQ.zip)**

压缩包包含程序源码、索引表、示例 mzML 数据、标准品数据、现有示例结果和项目图像。解压后进入 `LipidIsoQ` 文件夹。

上方徽章显示本仓库所有 Release 附件的累计下载次数，由 GitHub Release 下载数据生成，可能存在缓存延迟。此数值不包含 `git clone` 或 GitHub 的 **Code → Download ZIP** 下载，也不代表独立下载人数。为了计入统计，请使用上面的完整压缩包下载链接。

## 环境与运行

建议使用独立的 Python 3.10 环境（原目录包含 Python 3.10 的缓存文件）。依赖版本尚未锁定，安装后需要根据实际环境验证兼容性。

```bash
python -m pip install -r requirements.txt
cd main
python Summary.py
```

请从 `main` 目录启动，程序使用相对路径读取索引表和输入数据。默认读取 `main/input-mzml/` 中的 mzML 文件，结果写入 `main/output/`，可能覆盖同名已有结果。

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
