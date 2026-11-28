![LipidIsoQ logo](lipidisoq.png)

[![Release downloads](https://img.shields.io/github/downloads/YaoChen-2021/LipidIsoQ/total?label=Release%20downloads)](https://github.com/YaoChen-2021/LipidIsoQ/releases)

[![GitHub License](https://img.shields.io/github/license/YaoChen-2021/LipidIsoQ?v=agpl-3.0)](LICENSE)
[![GitHub watchers](https://img.shields.io/github/watchers/YaoChen-2021/LipidIsoQ?logoColor=%231c9099&color=1c9099)](https://github.com/YaoChen-2021/LipidIsoQ/watchers)

LipidIsoQ is a Python analysis tool for processing EAD-MS lipid data. This tool enables the qualitative and quantitative analysis of lipid isomers.
Lipidisoq includes the functionality of the “EIEIO-Annotation-Tool” repository.
## Download the entire folder

**[Download LipidIsoQ.zip](https://github.com/YaoChen-2021/LipidIsoQ/releases/latest/download/LipidIsoQ.zip)**

The compressed file contains the program source code, index tables, sample mzML data, standard sample data, existing sample results, and project images. After extracting the file, navigate to the 'LipidIsoQ' folder.

The badge above displays the cumulative number of downloads for all Release attachments in this repository. To be included in the statistics, please use the complete compressed file download link above.

## Environment and Execution

It is recommended to use a standalone Python 3.10 environment (the root directory contains Python 3.10 cache files). Dependency versions have not yet been locked down; after installation, you will need to verify compatibility based on your actual environment.

Please run the program from the 'main' directory; the program uses relative paths to read the index table and input data. By default, it reads mzML files from 'main/input-mzml/' and writes results to `main/output/`, which may overwrite existing results with the same filename.

## File Description
| Path | Content |
| --- | --- |
| `main/Summary.py` | Main Analysis Workflow and Excel Output |
| `main/config.py` | Input and Output Directories, Response Factors and Process Parameters choose|
| `main/step1.py` to `main/step4.py` | Data Process and Analysis |
| `main/ECN_models.py` | Optional ECN Model Processing |
| `main/stepF.py` | Calculation of Response Factors for Reference Standards |
| `main/index1.xlsx`、`main/index2.xlsx`、`main/index3.xlsx` | Index tables |
| `main/input-mzml/test.mzML` | Sample Input Data |
| `main/Standards_mzml/standards.mzML`、`main/Standards.xlsx` | Reference Standards Data and Indexes |
| `main/output/test_output.xlsx` | Sample results from the original directory |
| `lipidisoq.tif`, `lipidisoq.png` | Original project image and PNG version for README display |

In `main/config.py`, you can adjust `input_folder`, `output_folder`, `mz_tolerance`, `min_peak_height`, `snr_threshold`, and the response factor. `run_ecn` and `run_stepF` are both set to `False` by default; when `run_stepF` is enabled, the response factor is calculated using standard sample data.

## Download Statistics

- Badge service: [Shields.io GitHub Downloads](https://shields.io/badges/git-hub-downloads-all-assets-all-releases).
- Data source: the `download_count` field for release assets in the [GitHub Releases API](https://docs.github.com/en/rest/releases/releases).
- The repository retains the original source code and data. Python cache files and IDE configuration files are excluded from the release package.

This repository is licensed under the [GNU Affero General Public License v3.0 (AGPL-3.0)](LICENSE).
