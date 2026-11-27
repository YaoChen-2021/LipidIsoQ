import os
import numpy as np
import pandas as pd
from typing import List, Dict
from pyopenms import MzMLFile, MSExperiment
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from config import Config
# MS2 Spectrum
class MS2Spectrum:
    def __init__(self, ms1_mz, RT, ms2_mz, ms2_intensity):
        self.ms1_mz = ms1_mz
        self.RT = RT
        self.ms2_mz = ms2_mz
        self.ms2_intensity = ms2_intensity
        # ms1 match
        self.Class: List[str] = []
        self.Subclass: List[str] = []
        self.ID: List[str] = []
        self.Formula: List[str] = []
        self.Mass: List[float] = []
        self.TheoMz: List[float] = []
        self.Adduction: List[str] = []
        self.C_number: List[str] = []
        self.DB_number: List[str] = []
        # chromatogram
        self.RT_left: List[float] = []
        self.RT_top: List[float] = []
        self.RT_right: List[float] = []
        self.Height: List[float] = []
        self.Area: List[float] = []
        self.SN: List[float] = []
    def __repr__(self):
        return (
            f"MS2Spectrum(mz={self.ms1_mz:.4f}, "
            f"rt={self.RT:.2f} min, "
            f"peaks={len(self.ms2_mz)})" )

def align_ms2_length(ms2):
    n = len(ms2.TheoMz)
    def fix(lst):
        if lst is None:
            lst = []
        if len(lst) > n:
            return lst[:n]
        return lst + [np.nan] * (n - len(lst))
    ms2.Class = fix(ms2.Class)
    ms2.Subclass = fix(ms2.Subclass)
    ms2.ID = fix(ms2.ID)
    ms2.Formula = fix(ms2.Formula)
    ms2.Mass = fix(ms2.Mass)
    ms2.TheoMz = fix(ms2.TheoMz)
    ms2.Adduction = fix(ms2.Adduction)
    ms2.C_number = fix(ms2.C_number)
    ms2.DB_number = fix(ms2.DB_number)
    ms2.RT_left = fix(ms2.RT_left)
    ms2.RT_top = fix(ms2.RT_top)
    ms2.RT_right = fix(ms2.RT_right)
    ms2.Height = fix(ms2.Height)
    ms2.Area = fix(ms2.Area)
    ms2.SN = fix(ms2.SN)
    return ms2
# Step1_1
def step1_1(input_path: str):
    dataset = {}
    if os.path.isdir(input_path):
        mzml_files = [
            f for f in os.listdir(input_path)
            if f.lower().endswith(".mzml")
        ]
    elif os.path.isfile(input_path) and input_path.lower().endswith(".mzml"):
        mzml_files = [os.path.basename(input_path)]
        input_path = os.path.dirname(input_path)
    else:
        raise FileNotFoundError(f"Invalid input path: {input_path}")
    for file in mzml_files:
        file_path = os.path.join(input_path, file)
        experiment = MSExperiment()
        MzMLFile().load(file_path, experiment)
        ms2_spectra = extract_ms2_spectra(experiment)
        dataset[file] = {
            "ms2_spectra": ms2_spectra,
            "ms1_data": extract_ms1_data(experiment),
            "file_path": file_path, }
        print(f"[Step1_1] Loaded {file}: {len(ms2_spectra)} MS2 spectra")
    return dataset
# extract ms2
def extract_ms2_spectra(experiment):
    ms2_list = []
    for scan in experiment:
        if scan.getMSLevel() != 2:
            continue
        precursors = scan.getPrecursors()
        if not precursors:
            continue
        ms1_mz = float(precursors[0].getMZ())
        RT = float(scan.getRT() / 60.0)
        mzs, intensities = scan.get_peaks()
        mask = intensities > 0
        mzs = np.asarray(mzs, dtype=np.float32)[mask]
        intensities = np.asarray(intensities, dtype=np.float32)[mask]
        ms2_list.append(MS2Spectrum(ms1_mz, RT, mzs, intensities))
    return ms2_list

def extract_ms1_data(experiment):
    data = []
    for scan in experiment:
        if scan.getMSLevel() != 1:
            continue
        rt = scan.getRT() / 60.0
        mzs, intensities = scan.get_peaks()
        for mz, inten in zip(mzs, intensities):
            data.append((rt, mz, inten))
    return pd.DataFrame( data,columns=["RT", "mz", "intensity"])
#  subclass
FRAGMENTS = { "184": 184.073,"224": 224.107,"226": 226.085,
              "142": 142.026,"182": 182.058,"225": 225.100, "253": 253.085,}
def has_fragment(mz_array,target,mz_tol=Config.mz_tolerance):
    return np.any(np.abs(mz_array - target) <= mz_tol)
def step1_2(dataset):
    for file_data in dataset.values():
        for ms2 in file_data["ms2_spectra"]:
            mzs = ms2.ms2_mz
            lipid_classes = []
            if (has_fragment(mzs, FRAGMENTS["184"])
                and (
                    has_fragment(mzs, FRAGMENTS["224"])
                    or has_fragment(mzs, FRAGMENTS["226"]))
                and not has_fragment(mzs, FRAGMENTS["142"])):
                lipid_classes.append("PC")
            elif (has_fragment(mzs, FRAGMENTS["142"])
                and has_fragment(mzs, FRAGMENTS["182"])):
                lipid_classes.append("PE")
            elif (has_fragment(mzs, FRAGMENTS["184"])
                and (has_fragment(mzs, FRAGMENTS["225"])
                    or has_fragment(mzs, FRAGMENTS["253"]))):
                lipid_classes.append("SM")
            ms2.Class = [lipid_classes[0]] if lipid_classes else []
# Step1_3
def step1_3(dataset, index_file="index1.xlsx"):
    sheets = pd.ExcelFile(index_file)
    uncertain = pd.read_excel(sheets, sheet_name="Uncertain")
    others = pd.read_excel(sheets, sheet_name="Others")
    uncertain_theo = (
        uncertain["TheoMz"].to_numpy(dtype=float)
        if "TheoMz" in uncertain.columns
        else np.array([]))
    class_map = {
        cls: df
        for cls, df in others.groupby("Class")}
    for file_data in dataset.values():
        for ms2 in file_data["ms2_spectra"]:
            mz = float(ms2.ms1_mz)
            matched = False
            if not ms2.Class:
                if uncertain_theo.size:
                    diff = np.abs(uncertain_theo - mz)
                    idx = np.argmin(diff)
                    if diff[idx] <= 0.03:
                        assign_best_metadata(ms2,uncertain.iloc[idx])
                        matched = True
            else:
                cls = ms2.Class[0]
                sub = class_map.get(cls, pd.DataFrame())
                if not sub.empty:
                    theo = sub["TheoMz"].to_numpy(dtype=float)
                    diff = np.abs(theo - mz)
                    idx = np.argmin(diff)
                    if diff[idx] <= 0.03:
                        assign_best_metadata(ms2,sub.iloc[idx])
                        matched = True
            if not matched:
                ms2.Subclass = []
                ms2.ID = []
                ms2.Formula = []
                ms2.Mass = []
                ms2.TheoMz = []
                ms2.Adduction = []
                ms2.C_number = []
                ms2.DB_number = []
                align_ms2_length(ms2)
def assign_best_metadata(ms2, row):
    ms2.Subclass = [row.get("Subclass")] if pd.notna(row.get("Subclass")) else []
    ms2.ID = [row.get("ID")] if pd.notna(row.get("ID")) else []
    ms2.Formula = [row.get("Formula")] if pd.notna(row.get("Formula")) else []
    ms2.Mass = [row.get("Mass")] if pd.notna(row.get("Mass")) else []
    ms2.TheoMz = [row.get("TheoMz")] if pd.notna(row.get("TheoMz")) else []
    ms2.Adduction = [row.get("Adduction type")] if pd.notna(row.get("Adduction type")) else []
    ms2.C_number = [row.get("c_number")] if pd.notna(row.get("c_number")) else []
    ms2.DB_number = [row.get("db_number")] if pd.notna(row.get("db_number")) else []
# EIC
def extract_eic_full(ms1_df, target_mz, mz_tol):
    sub = ms1_df[(ms1_df["mz"] >= target_mz - mz_tol) &
        (ms1_df["mz"] <= target_mz + mz_tol)]
    if sub.empty:
        return None, None
    grouped = sub.groupby("RT")["intensity"].sum()
    rt_full = np.sort(ms1_df["RT"].unique())
    intensity_full = np.zeros_like(rt_full, dtype=float)
    rt_index = {rt: i for i, rt in enumerate(rt_full)}
    for rt, val in grouped.items():
        if rt in rt_index:
            intensity_full[rt_index[rt]] = val
    return rt_full, intensity_full
def detect_all_peaks(rt, intensity):
    if len(intensity) < 5:
        return np.array([])
    peak_idx, _ = find_peaks(
        intensity,
        prominence=np.max(intensity) * 0.01,distance=3)
    return peak_idx
def smooth_signal(x):
    if len(x) < 5:
        return x
    sigma = np.clip(len(x) / 200, 0.8, 2.0)
    return gaussian_filter1d(x, sigma=sigma)
def find_peak_boundary(rt, intensity, apex_idx):
    grad = np.gradient(intensity, rt)
    apex_int = intensity[apex_idx]
    min_int = apex_int * 0.01
    n = len(intensity)
    left = apex_idx
    stable = 0
    while left > 1:
        cond1 = grad[left] <= 0
        cond2 = intensity[left] <= min_int
        if cond1:
            stable += 1
        else:
            stable = 0
        if stable >= 3 and cond2:
            break
        left -= 1
    right = apex_idx
    stable = 0
    while right < n - 2:
        cond1 = grad[right] >= 0
        cond2 = intensity[right] <= min_int
        if cond1:
            stable += 1
        else:
            stable = 0
        if stable >= 3 and cond2:
            break
        right += 1
    return left, apex_idx, right

def integrate_peak(rt, intensity, apex):
    left = apex
    while left > 1:
        if intensity[left] <= intensity[left - 1]:
            break
        left -= 1
    right = apex
    while right < len(intensity) - 2:
        if intensity[right] <= intensity[right + 1]:
            break
        right += 1
    area = np.trapz(intensity[left:right + 1], rt[left:right + 1]) * 60
    return left, right, area
def group_peaks_by_ms2(rt, peaks, window=0.3):
    groups = []
    used = set()
    for i, p1 in enumerate(peaks):
        if i in used:
            continue
        group = [p1]
        used.add(i)
        for j, p2 in enumerate(peaks):
            if j in used:
                continue
            if abs(rt[p1] - rt[p2]) <= window:
                group.append(p2)
                used.add(j)
        groups.append(group)
    return groups

def targeted_peak_extraction(dataset, debug=True):
    for file_name, file_data in dataset.items():
        print(f"\n=== {file_name} ===")
        ms1_df = file_data["ms1_data"]
        for ms2_idx, ms2 in enumerate(file_data["ms2_spectra"]):
            if not ms2.TheoMz:
                continue
            n = len(ms2.TheoMz)
            ms2.RT_left = [np.nan] * n
            ms2.RT_top = [np.nan] * n
            ms2.RT_right = [np.nan] * n
            ms2.Height = [np.nan] * n
            ms2.Area = [np.nan] * n
            ms2.SN = [np.nan] * n
            for i, theo_mz in enumerate(ms2.TheoMz):
                if np.isnan(theo_mz):
                    continue
                rt, intensity = extract_eic_full( ms1_df, theo_mz, Config.mz_tolerance )
                if rt is None:
                    continue
                int_s = smooth_signal(intensity)
                peaks = detect_all_peaks(rt, int_s)
                if len(peaks) == 0:
                    continue
                groups = group_peaks_by_ms2( rt,peaks,window=0.3 )
                if len(groups) == 0:
                    continue
                best_group = min(groups,key=lambda g: abs(np.mean(rt[g]) - ms2.RT))
                total_area = 0
                best_peak = None
                for p in best_group:
                    left, right, area = integrate_peak(rt,int_s,p)
                    total_area += area
                    if best_peak is None:
                        best_peak = p
                    else:
                        if abs(rt[p] - ms2.RT) < abs(rt[best_peak] - ms2.RT ):
                            best_peak = p

                if best_peak is None:
                    continue
                if i < n:
                    ms2.RT_left[i] = rt[best_peak]
                    ms2.RT_top[i] = rt[best_peak]
                    ms2.RT_right[i] = rt[best_peak]
                    ms2.Height[i] = float(int_s[best_peak])
                    ms2.Area[i] = float(total_area)
                    left, right, _ = integrate_peak(rt,int_s, best_peak)
                    baseline = np.concatenate([
                        int_s[max(0, left - 20):left],
                        int_s[right:min( len(int_s),right + 20 )]
                    ])
                    noise = (
                        np.std(baseline) + 1e-6
                        if len(baseline) > 5
                        else 1.0)
                    ms2.SN[i] = float( int_s[best_peak] / noise)
    return dataset

def process(input_folder,index_file="index1.xlsx", debug=True):
    dataset_full = step1_1(input_folder)
    step1_2(dataset_full)
    step1_3(dataset_full, index_file)
    targeted_peak_extraction(dataset_full,debug=debug)
    ms2_dataset = {file_name: file_data.get("ms2_spectra", None) for file_name, file_data in dataset_full.items()}
    return ms2_dataset

if __name__ == "__main__":
    input_folder = Config.input_folder
    ms2_dataset = process(input_folder, "index1.xlsx", debug=True)