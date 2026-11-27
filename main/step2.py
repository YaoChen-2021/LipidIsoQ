import pandas as pd
import numpy as np
import bisect
from typing import Optional, Tuple, List
from config import Config

def _first_int_like(v) -> Optional[int]:
    if isinstance(v, list):
        v = v[0] if v else None
    if v is None:
        return None
    try:
        return int(v)
    except Exception:
        try:
            return int(float(v))
        except Exception:
            return None
def _parse_chain(s: str) -> Optional[Tuple[int, int]]:
    if s is None:
        return None
    try:
        a, b = s.split(':')
        return int(a), int(b)
    except Exception:
        return None
def _find_peak(ms2_mz: List[float],ms2_intensity: List[float],target: float, tol: float = Config.mz_tolerance) -> Optional[Tuple[int, float]]:
    i = bisect.bisect_left(ms2_mz, target - tol)
    j = bisect.bisect_right(ms2_mz, target + tol)
    if i >= j:
        return None
    sub_int = ms2_intensity[i:j]
    if len(sub_int) == 0:
        return None
    k = int(np.argmax(sub_int))
    return i + k, float(sub_int[k])
def fmt_float(value, digits=4):
    if value is None:
        return None
    try:
        return round(float(value), digits)
    except Exception:
        return None
def _safe_append(obj, attr_name, value, digits=4):
    if not hasattr(obj, attr_name):
        setattr(obj, attr_name, [])
    getattr(obj, attr_name).append(fmt_float(value, digits))
def process_PC(spectrum, index_data: pd.DataFrame):
    candidates_sn1, candidates_sn2, candidates_sn2C = [], [], []
    # internal？
    if not hasattr(spectrum, "_internal"):
        spectrum._internal = {}
    for attr in [
        "sn_1_match", "sn_1_chain", "sn_1_intensity",
        "sn_2_match", "sn_2_chain", "sn_2_intensity",
        "sn_2_C_match", "sn_2_C_chain", "sn_2_C_intensity",
        "sn_composition"]:
        if not hasattr(spectrum, attr):
            setattr(spectrum, attr, [])
    order = sorted(range(len(spectrum.ms2_mz)), key=lambda i: spectrum.ms2_mz[i])
    spectrum.ms2_mz = [spectrum.ms2_mz[i] for i in order]
    spectrum.ms2_intensity = [spectrum.ms2_intensity[i] for i in order]
    sn2_dict = {}
    sn2C_dict = {}
    for _, row in index_data.iterrows():
        # sn2
        sn2_mz = row.get('sn-2 diagnostic ions')
        sn2_chain = row.get('sn-2 chains')
        if pd.notna(sn2_mz) and pd.notna(sn2_chain):
            hit = _find_peak(spectrum.ms2_mz,spectrum.ms2_intensity,float(sn2_mz),Config.mz_tolerance)
            if hit is not None:
                idx2, inten2 = hit
                p = _parse_chain(sn2_chain)
                if p:
                    c, d = p
                    sn2_dict[str(sn2_chain)] = (c, d, str(sn2_chain),float(sn2_mz), float(inten2), idx2 )
                    spectrum._internal.setdefault("sn_2_chain_d", []).append(d)
        # sn2C
        sn2C_mz = row.get('sn-2C diagnostic ions')
        sn2C_chain = row.get('sn-2C chains')
        if pd.notna(sn2C_mz) and pd.notna(sn2C_chain):
            hit = _find_peak(spectrum.ms2_mz,spectrum.ms2_intensity,float(sn2C_mz),Config.mz_tolerance)
            if hit is not None:
                idx2C, inten2C = hit
                sn2C_dict[str(sn2C_chain)] = ( float(sn2C_mz), str(sn2C_chain), float(inten2C), idx2C)
    for chain in sn2_dict:
        if chain in sn2C_dict:
            c, d, ch2, mz2, inten2, idx2 = sn2_dict[chain]
            mz2C, ch2C, inten2C, idx2C = sn2C_dict[chain]
            candidates_sn2.append(( c, d, ch2, mz2, inten2, idx2, mz2C, ch2C, inten2C))
    #sn-1
    for _, row in index_data.iterrows():
        sn1_mz = row.get('sn-1 diagnostic ions')
        sn1_chain = row.get('sn-1 chains')
        if pd.notna(sn1_mz):
            hit1 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity,float(sn1_mz),Config.mz_tolerance)
            if hit1 is not None:
                idx1, inten1 = hit1
                p = _parse_chain(sn1_chain)
                if p:
                    a, b = p
                    candidates_sn1.append((a, b, str(sn1_chain), float(sn1_mz), float(inten1), idx1))
                    spectrum._internal.setdefault("sn_1_chain_b", []).append(b)
    c_total = _first_int_like(spectrum.C_number)
    db_total = _first_int_like(spectrum.DB_number)
    if c_total is None or db_total is None:
        return
    for (a, b, ch1, mz1, inten1, idx1) in candidates_sn1:
        for candidate in candidates_sn2:
            c, d, ch2, mz2, inten2, idx2, mz2C, ch2C, inten2C = candidate
            if (a + c) == c_total and (b + d) == db_total:
                spectrum.sn_1_match.append(round(mz1, 4))
                spectrum.sn_1_intensity.append(round(inten1, 4))
                spectrum.sn_1_chain.append(ch1)
                spectrum.sn_2_match.append(round(mz2, 4))
                spectrum.sn_2_intensity.append(round(inten2, 4))
                spectrum.sn_2_chain.append(ch2)
                spectrum.sn_2_C_match.append(round(mz2C, 4))
                spectrum.sn_2_C_intensity.append(round(inten2C, 4))
                spectrum.sn_2_C_chain.append(ch2C)
                spectrum.sn_composition.append(f"PC({ch1}/{ch2})")
def _process_common(spectrum, index_data: pd.DataFrame, lipid_prefix: str):
    candidates_sn1, candidates_sn2, candidates_sn2C = [], [], []
    if not hasattr(spectrum, "_internal"):
        spectrum._internal = {}
    for attr in ["sn_1_match", "sn_1_chain", "sn_1_intensity",
        "sn_2_match", "sn_2_chain", "sn_2_intensity",
        "sn_2_C_match", "sn_2_C_chain", "sn_2_C_intensity",
        "sn_composition"]:
        if not hasattr(spectrum, attr):
            setattr(spectrum, attr, [])
    for _, row in index_data.iterrows():
        sn2C_mz = row.get('sn-2C diagnostic ions') or row.get('sn-2C diagnostic ions')
        sn2C_chain = row.get('sn-2C chains')
        if pd.notna(sn2C_mz):
            hit = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn2C_mz), Config.mz_tolerance)
            if hit:
                idx2C, inten2C = hit
                candidates_sn2C.append((float(sn2C_mz), str(sn2C_chain), float(inten2C), idx2C))
        sn2_mz = row.get('sn-2 diagnostic ions')
        sn2_chain = row.get('sn-2 chains')
        if pd.notna(sn2_mz):
            hit = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn2_mz), Config.mz_tolerance)
            if hit:
                idx2, inten2 = hit
                keep_pair = False
                idx2C = len(candidates_sn2C) - 1
                if idx2C >= 0 and candidates_sn2C[idx2C][2] is not None:
                    if float(inten2) > candidates_sn2C[idx2C][2]:
                        keep_pair = True
                    else:
                        candidates_sn2C[idx2C] = (None, None, None, candidates_sn2C[idx2C][3])
                if keep_pair:
                    p = _parse_chain(sn2_chain)
                    if p:
                        c, d = p
                        candidates_sn2.append((c, d, str(sn2_chain), float(sn2_mz), float(inten2), idx2))
                        spectrum._internal.setdefault(f"{lipid_prefix}_sn2_chain_d", []).append(d)
    for _, row in index_data.iterrows():
        sn1_mz = row.get('sn-1 diagnostic ions')
        sn1_chain = row.get('sn-1 chains')
        if pd.notna(sn1_mz):
            hit1 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn1_mz), Config.mz_tolerance)
            if hit1:
                idx1, inten1 = hit1
                p = _parse_chain(sn1_chain)
                if p:
                    a, b = p
                    candidates_sn1.append((a, b, str(sn1_chain), float(sn1_mz), float(inten1), idx1))
                    spectrum._internal[f"{lipid_prefix}_sn1_chain_b"] = b
    c_total = _first_int_like(spectrum.C_number)
    db_total = _first_int_like(spectrum.DB_number)
    if c_total is None or db_total is None:
        return
    for (a, b, ch1, mz1, inten1, idx1) in candidates_sn1:
        for (c, d, ch2, mz2, inten2, idx2) in candidates_sn2:
            if (a + c) == c_total and (b + d) == db_total:
                matched_sn2C = None
                for mz2C, ch2C, inten2C, idx2C in candidates_sn2C:
                    if idx2C == idx2 and mz2C is not None:
                        matched_sn2C = (mz2C, ch2C, inten2C)
                        break
                if matched_sn2C is None:
                    continue
                mz2C, ch2C, inten2C = matched_sn2C
                spectrum.sn_1_match.append(round(mz1, 4))
                spectrum.sn_1_chain.append(ch1)
                spectrum.sn_1_intensity.append(round(inten1, 4))
                spectrum.sn_2_match.append(round(mz2, 4))
                spectrum.sn_2_chain.append(ch2)
                spectrum.sn_2_intensity.append(round(inten2, 4))
                spectrum.sn_2_C_match.append(round(mz2C, 4))
                spectrum.sn_2_C_chain.append(ch2C)
                spectrum.sn_2_C_intensity.append(round(inten2C, 4))
                spectrum.sn_composition.append(f"{lipid_prefix}({ch1}/{ch2})")
def _process_general(spectrum, index_data: pd.DataFrame, lipid_prefix: str):
    candidates_sn1, candidates_sn2 = [], []
    if not hasattr(spectrum, "_internal"):
        spectrum._internal = {}
    for attr in ["sn_1_match", "sn_1_chain", "sn_1_intensity",
        "sn_2_match", "sn_2_chain", "sn_2_intensity",
        "sn_composition"]:
        if not hasattr(spectrum, attr):
            setattr(spectrum, attr, [])
    for _, row in index_data.iterrows():
        sn2_mz = row.get('sn-2 diagnostic ions')
        sn2_chain = row.get('sn-2 chains')
        if pd.notna(sn2_mz):
            hit = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn2_mz), Config.mz_tolerance)
            if hit is not None:
                idx2, inten_2 = hit
                p = _parse_chain(sn2_chain)
                if p:
                    c, d = p
                    candidates_sn2.append((c, d, str(sn2_chain), float(sn2_mz), float(inten_2), idx2))
                    spectrum._internal[f"{lipid_prefix}_sn2_chain_d"] = d
    for _, row in index_data.iterrows():
        sn1_mz = row.get('sn-1 diagnostic ions')
        sn1_chain = row.get('sn-1 chains')
        if pd.notna(sn1_mz):
            hit1 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn1_mz), Config.mz_tolerance)
            if hit1 is not None:
                idx1, inten1 = hit1
                p = _parse_chain(sn1_chain)
                if p:
                    a, b = p
                    candidates_sn1.append((a, b, str(sn1_chain), float(sn1_mz), float(inten1), idx1))
                    spectrum._internal[f"{lipid_prefix}_sn1_chain_b"] = b
    c_total = _first_int_like(spectrum.C_number)
    db_total = _first_int_like(spectrum.DB_number)
    if c_total is None or db_total is None:
        return
    for (a, b, ch1, mz1, inten1, idx1) in candidates_sn1:
        for (c, d, ch2, mz2, inten2, idx2) in candidates_sn2:
            if a + c == c_total and b + d == db_total:
                spectrum.sn_1_match.append(round(mz1, 4))
                spectrum.sn_1_chain.append(ch1)
                spectrum.sn_1_intensity.append(round(inten1, 4))
                spectrum.sn_2_match.append(round(mz2, 4))
                spectrum.sn_2_chain.append(ch2)
                spectrum.sn_2_intensity.append(round(inten2, 4))
                spectrum.sn_composition.append(f"{lipid_prefix}({ch1}/{ch2})")
def process_SM(spectrum, index_data: pd.DataFrame):
    candidates_sn1, candidates_sn2 = [], []
    if not hasattr(spectrum, "_internal"):
        spectrum._internal = {}
    for attr in [
        "sn_1_match", "sn_1_chain", "sn_1_intensity",
        "sn_2_match", "sn_2_chain", "sn_2_intensity",
        "sn_1_o_match", "sn_1_o_chain", "sn_1_o_intensity",
        "sn_composition"]:
        if not hasattr(spectrum, attr):
            setattr(spectrum, attr, [])
    for _, row in index_data.iterrows():
        sn1_mz = row.get('sn-1 diagnostic ions')
        sn1_chain = row.get('sn-1 chains')
        sn1o_mz = row.get('sn-1O diagnostic ions')
        sn1o_chain = row.get('sn-1O chains')
        if pd.notna(sn1o_mz) and pd.notna(sn1_mz):
            hit1 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn1_mz), Config.mz_tolerance)
            hit1o = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn1o_mz), Config.mz_tolerance)
            if hit1 and hit1o:
                idx1, inten1 = hit1
                idx1o, inten1o = hit1o
                p = _parse_chain(sn1_chain)
                if p:
                    a, b = p
                    candidates_sn1.append(
                        (a, b, str(sn1_chain), float(sn1_mz), float(inten1), idx1,
                         str(sn1o_chain), float(sn1o_mz), float(inten1o), idx1o))
                    spectrum._internal[f"SM_sn1_chain_b"] = b
    for _, row in index_data.iterrows():
        sn2_mz = row.get('sn-2 diagnostic ions')
        sn2_chain = row.get('sn-2 chains')
        if pd.notna(sn2_mz):
            hit2 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn2_mz), Config.mz_tolerance)
            if hit2:
                idx2, inten2 = hit2
                p = _parse_chain(sn2_chain)
                if p:
                    c, d = p
                    candidates_sn2.append((c, d, str(sn2_chain), float(sn2_mz), float(inten2), idx2))
                    spectrum._internal[f"SM_sn2_chain_d"] = d
    c_total = _first_int_like(spectrum.C_number)
    db_total = _first_int_like(spectrum.DB_number)
    if c_total is None or db_total is None:
        return
    for (a, b, ch1, mz1, inten1, idx1, ch1o, mz1o, inten1o, idx1o) in candidates_sn1:
        for (c, d, ch2, mz2, inten2, idx2) in candidates_sn2:
            if a + c == c_total and b + d == db_total:
                spectrum.sn_1_match.append(round(mz1, 4))
                spectrum.sn_1_chain.append(ch1)
                spectrum.sn_1_intensity.append(round(inten1, 4))
                spectrum.sn_2_match.append(round(mz2, 4))
                spectrum.sn_2_chain.append(ch2)
                spectrum.sn_2_intensity.append(round(inten2, 4))
                spectrum.sn_1_o_match.append(round(mz1o, 4))
                spectrum.sn_1_o_chain.append(ch1o)
                spectrum.sn_1_o_intensity.append(round(inten1o, 4))
                spectrum.sn_composition.append(f"SM(d{ch1}/{ch2})")

def process_Cer(spectrum, index_data: pd.DataFrame):
    candidates_sn1, candidates_sn2 = [], []
    if not hasattr(spectrum, "_internal"):
        spectrum._internal = {}
    for attr in ["sn_1_match", "sn_1_chain", "sn_1_intensity",
        "sn_2_match", "sn_2_chain", "sn_2_intensity",
        "sn_2_o_match", "sn_2_o_chain", "sn_2_o_intensity",
        "sn_composition"]:
        if not hasattr(spectrum, attr):
            setattr(spectrum, attr, [])
    for _, row in index_data.iterrows():
        sn2_mz = row.get('sn-2 diagnostic ions')
        sn2_chain = row.get('sn-2 chains')
        sn2o_mz = row.get('sn-2O diagnostic ions')
        sn2o_chain = row.get('sn-2O chains')
        if pd.notna(sn2o_mz) and pd.notna(sn2_mz):
            hit2 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn2_mz), Config.mz_tolerance)
            hit2o = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn2o_mz), Config.mz_tolerance)
            if hit2 and hit2o:
                idx2, inten2 = hit2
                idx2o, inten2o = hit2o
                p = _parse_chain(sn2_chain)
                if p:
                    c, d = p
                    candidates_sn2.append((
                        c, d, str(sn2_chain), float(sn2_mz), float(inten2), idx2,
                        str(sn2o_chain), float(sn2o_mz), float(inten2o), idx2o))
                    spectrum._internal[f"Cer_sn2_chain_d"] = d
    for _, row in index_data.iterrows():
        sn1_mz = row.get('sn-1 diagnostic ions')
        sn1_chain = row.get('sn-1 chains')
        if pd.notna(sn1_mz):
            hit1 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn1_mz), Config.mz_tolerance)
            if hit1:
                idx1, inten1 = hit1
                p = _parse_chain(sn1_chain)
                if p:
                    a, b = p
                    candidates_sn1.append((a, b, str(sn1_chain), float(sn1_mz), float(inten1), idx1))
                    spectrum._internal[f"Cer_sn1_chain_b"] = b
    c_total = _first_int_like(spectrum.C_number)
    db_total = _first_int_like(spectrum.DB_number)
    if c_total is None or db_total is None:
        return
    for (c, d, ch2, mz2, inten2, idx2, ch2o, mz2o, inten2o, idx2o) in candidates_sn2:
        for (a, b, ch1, mz1, inten1, idx1) in candidates_sn1:
            if a + c == c_total and b + d == db_total:
                spectrum.sn_1_match.append(round(mz1, 4))
                spectrum.sn_1_chain.append(ch1)
                spectrum.sn_1_intensity.append(round(inten1, 4))
                spectrum.sn_2_match.append(round(mz2, 4))
                spectrum.sn_2_chain.append(ch2)
                spectrum.sn_2_intensity.append(round(inten2, 4))
                spectrum.sn_2_o_match.append(round(mz2o, 4))
                spectrum.sn_2_o_chain.append(ch2o)
                spectrum.sn_2_o_intensity.append(round(inten2o, 4))
                spectrum.sn_composition.append(f"Cer(d{ch1}/{ch2})")

def process_Cer2OH(spectrum, index_data: pd.DataFrame):
    candidates_sn1, candidates_sn2 = [], []
    if not hasattr(spectrum, "_internal"):
        spectrum._internal = {}
    for attr in [
        "sn_1_match", "sn_1_chain", "sn_1_intensity",
        "sn_2_match", "sn_2_chain", "sn_2_intensity",
        "sn_composition"]:
        if not hasattr(spectrum, attr):
            setattr(spectrum, attr, [])
    for _, row in index_data.iterrows():
        sn2_mz = row.get('sn-2 diagnostic ions')
        sn2_chain = row.get('sn-2 chains')
        if pd.notna(sn2_mz):
            hit = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn2_mz), Config.mz_tolerance)
            if hit:
                idx2, inten_2 = hit
                p = _parse_chain(sn2_chain)
                if p:
                    c, d = p
                    candidates_sn2.append((c, d, str(sn2_chain), float(sn2_mz), float(inten_2), idx2))
                    spectrum._internal[f"Cer2OH_sn2_chain_d"] = d
    for _, row in index_data.iterrows():
        sn1_mz = row.get('sn-1 diagnostic ions')
        sn1_chain = row.get('sn-1 chains')
        if pd.notna(sn1_mz):
            hit1 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn1_mz), Config.mz_tolerance)
            if hit1:
                idx1, inten1 = hit1
                p = _parse_chain(sn1_chain)
                if p:
                    a, b = p
                    candidates_sn1.append((a, b, str(sn1_chain), float(sn1_mz), float(inten1), idx1))
                    spectrum._internal[f"Cer2OH_sn1_chain_b"] = b
    c_total = _first_int_like(spectrum.C_number)
    db_total = _first_int_like(spectrum.DB_number)
    if c_total is None or db_total is None:
        return
    for (a, b, ch1, mz1, inten1, idx1) in candidates_sn1:
        for (c, d, ch2, mz2, inten2, idx2) in candidates_sn2:
            if a + c == c_total and b + d == db_total:
                spectrum.sn_1_match.append(round(mz1, 4))
                spectrum.sn_1_chain.append(ch1)
                spectrum.sn_1_intensity.append(round(inten1, 4))
                spectrum.sn_2_match.append(round(mz2, 4))
                spectrum.sn_2_chain.append(ch2)
                spectrum.sn_2_intensity.append(round(inten2, 4))
                spectrum.sn_composition.append(f"Cer(d{ch1}/{ch2}(2OH))")

def process_TG(spectrum, index_data: pd.DataFrame):
    candidates_sn1 = []
    candidates_sn2 = []
    candidates_sn3 = []
    if not hasattr(spectrum, "_internal"):
        spectrum._internal = {}
    for attr in ["sn_1_chain", "sn_2_chain", "sn_3_chain","sn_1_match","sn_1C_match", "sn_2_match", "sn_3_match","sn_3C_match",
                 "sn_1_intensity","sn_1C_intensity", "sn_2_intensity", "sn_3_intensity","sn_3C_intensity","sn_composition"]:
        if not hasattr(spectrum, attr):
            setattr(spectrum, attr, [])
    for _, row in index_data.iterrows():
        sn1_mz = row.get('sn-1 diagnostic ions')
        sn1_chain = row.get('sn-1 chains')
        sn1C_mz = row.get('sn-1C diagnostic ions')
        if pd.notna(sn1_mz) and pd.notna(sn1C_mz):
            hit1 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity,float(sn1_mz), Config.mz_tolerance)
            hit1C = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity,float(sn1C_mz), Config.mz_tolerance)
            if hit1 and hit1C:
                idx1, inten1 = hit1
                idx1C, inten1C = hit1C
                #Constraints on TG Annotation Recommendations
                #if inten1 <= inten1C / 10:
                    #continue
                p = _parse_chain(sn1_chain)
                if p:
                    a, b = p
                    candidates_sn1.append((a, b, str(sn1_chain),float(sn1_mz), float(inten1), idx1,
                                           float(sn1C_mz), float(inten1C), idx1C))
                    spectrum._internal["TG_sn1_chain_b"] = b
    # sn-2
    for _, row in index_data.iterrows():
        sn2_mz = row.get('sn-2 diagnostic ions')
        sn2_chain = row.get('sn-2 chains')
        if pd.notna(sn2_mz):
            hit2 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity,
                              float(sn2_mz), Config.mz_tolerance)
            if hit2:
                idx2, inten2 = hit2
                p = _parse_chain(sn2_chain)
                if p:
                    c, d = p
                    candidates_sn2.append((c, d, str(sn2_chain),float(sn2_mz), float(inten2), idx2))
                    spectrum._internal["TG_sn2_chain_d"] = d
    # sn-3（sn3 + sn3C）
    for _, row in index_data.iterrows():
        sn3_mz = row.get('sn-3 diagnostic ions')
        sn3_chain = row.get('sn-3 chains')
        sn3C_mz = row.get('sn-3C diagnostic ions')
        if pd.notna(sn3_mz) and pd.notna(sn3C_mz):
            hit3 = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity,float(sn3_mz), Config.mz_tolerance)
            hit3C = _find_peak(spectrum.ms2_mz, spectrum.ms2_intensity, float(sn3C_mz), Config.mz_tolerance)
            if hit3 and hit3C:
                idx3, inten3 = hit3
                idx3C, inten3C = hit3C
                #Constraints on TG Annotation Recommendations
                #if inten1 <= inten1C / 10:
                    #continue
                p = _parse_chain(sn3_chain)
                if p:
                    e, f = p
                    candidates_sn3.append((e, f, str(sn3_chain),float(sn3_mz), float(inten3), idx3,
                                           float(sn3C_mz), float(inten3C), idx3C))
                    spectrum._internal["TG_sn3_chain_f"] = f
    c_total = _first_int_like(spectrum.C_number)
    db_total = _first_int_like(spectrum.DB_number)
    if c_total is None or db_total is None:
        return
    def _chain_key(chain):
        c, db = map(int, chain.split(":"))
        return (c, db)
    for (a, b, ch1, mz1, inten1, idx1,mz1C,inten1C, idx1C) in candidates_sn1:
        for (c, d, ch2, mz2, inten2, idx2) in candidates_sn2:
            for (e, f, ch3, mz3, inten3, idx3,mz3C, inten3C, idx3C) in candidates_sn3:
                if (a + c + e == c_total) and (b + d + f == db_total):
                    #sn1 ≤ sn3
                    if _chain_key(ch1) > _chain_key(ch3):
                        ch1, ch3 = ch3, ch1
                        a, e = e, a
                        b, f = f, b
                        mz1, mz3 = mz3, mz1
                        inten1, inten3 = inten3, inten1
                        mz1C, mz3C = mz3C, mz1C
                        inten1C, inten3C = inten3C, inten1C
                        idx1, idx3 = idx3, idx1
                        idx1C, idx3C = idx3C, idx1C
                    spectrum.sn_1_chain.append(ch1)
                    spectrum.sn_2_chain.append(ch2)
                    spectrum.sn_3_chain.append(ch3)
                    spectrum.sn_1_match.append(round(mz1, 4))
                    spectrum.sn_1C_match.append(round(mz1C, 4))
                    spectrum.sn_2_match.append(round(mz2, 4))
                    spectrum.sn_3_match.append(round(mz3, 4))
                    spectrum.sn_3C_match.append(round(mz3C, 4))
                    spectrum.sn_1_intensity.append(round(inten1, 4))
                    spectrum.sn_1C_intensity.append(round(inten1C, 4))
                    spectrum.sn_2_intensity.append(round(inten2, 4))
                    spectrum.sn_3_intensity.append(round(inten3, 4))
                    spectrum.sn_3C_intensity.append(round(inten3C, 4))
                    comp = f"TG({ch1}_/{ch2}/_{ch3})"
                    spectrum.sn_composition.append(comp)
    keep_idx = []
    seen = {}
    for i in range(len(spectrum.sn_composition)):
        sn1 = spectrum.sn_1_chain[i]
        sn2 = spectrum.sn_2_chain[i]
        sn3 = spectrum.sn_3_chain[i]
        key = (sn1, sn2, sn3)
        if key not in seen:
            seen[key] = i
            keep_idx.append(i)
    def take(lst):
        return [lst[i] for i in keep_idx]
    spectrum.sn_composition = take(spectrum.sn_composition)
    spectrum.sn_1_chain = take(spectrum.sn_1_chain)
    spectrum.sn_2_chain = take(spectrum.sn_2_chain)
    spectrum.sn_3_chain = take(spectrum.sn_3_chain)
    spectrum.sn_1_match = take(spectrum.sn_1_match)
    spectrum.sn_1C_match = take(spectrum.sn_1C_match)
    spectrum.sn_2_match = take(spectrum.sn_2_match)
    spectrum.sn_3_match = take(spectrum.sn_3_match)
    spectrum.sn_3C_match = take(spectrum.sn_3C_match)
    spectrum.sn_1_intensity = take(spectrum.sn_1_intensity)
    spectrum.sn_1C_intensity = take(spectrum.sn_1C_intensity)
    spectrum.sn_2_intensity = take(spectrum.sn_2_intensity)
    spectrum.sn_3_intensity = take(spectrum.sn_3_intensity)
    spectrum.sn_3C_intensity = take(spectrum.sn_3C_intensity)
    n_comp = len(getattr(spectrum, "sn_composition", []))
    def pad_to_length_dyn(obj, attr, n, fill=0.0):
        lst = getattr(obj, attr, [])
        lst = [fmt_float(v) for v in lst]
        if len(lst) < n:
            lst = lst + [fmt_float(fill)] * (n - len(lst))
        setattr(obj, attr, lst)
    pad_to_length_dyn(spectrum, "sn_1_intensity", n_comp)
    pad_to_length_dyn(spectrum, "sn_2_intensity", n_comp)
    pad_to_length_dyn(spectrum, "sn_3_intensity", n_comp)
    pad_to_length_dyn(spectrum, "sn_1C_intensity", n_comp)
    pad_to_length_dyn(spectrum, "sn_3C_intensity", n_comp)

def process(ms2_dataset: dict, index_file='index2.xlsx'):
    sheets_needed = {'PC', 'PC-O', 'PC-P', 'PE', 'PE-O', 'PE-P', 'SM', 'Cer', 'Cer-2OH', 'DG', 'TG'}
    xls = pd.ExcelFile(index_file)
    index_cache = {name: pd.read_excel(xls, sheet_name=name) for name in sheets_needed if name in xls.sheet_names}
    for _, spectrum_list in ms2_dataset.items():
        for spectrum in spectrum_list:
            if not spectrum.Subclass:
                continue
            sub = str(spectrum.Subclass[0])
            if sub == ['LPC', 'LPC-O', 'LPC-P', 'LPE', 'LPE-O', 'LPE-P']:
                continue
            if sub == 'PC' and 'PC' in index_cache:
                process_PC(spectrum, index_cache['PC'])
            elif sub == 'PC-O' and 'PC-O' in index_cache:
                _process_common(spectrum, index_cache['PC-O'], "PC-O")
            elif sub == 'PC-P' and 'PC-P' in index_cache:
                _process_common(spectrum, index_cache['PC-P'], "PC-P")
            elif sub == 'PE' and 'PE' in index_cache:
                _process_common(spectrum, index_cache['PE'], "PE")
            elif sub == 'PE-O' and 'PE-O' in index_cache:
                _process_general(spectrum, index_cache['PE-O'], "PE-O")
            elif sub == 'PE-P' and 'PE-P' in index_cache:
                _process_general(spectrum, index_cache['PE-P'], "PE-P")
            elif sub == 'SM' and 'SM' in index_cache:
                process_SM(spectrum, index_cache['SM'])
            elif sub == 'Cer' and 'Cer' in index_cache:
                process_Cer(spectrum, index_cache['Cer'])
            elif sub == 'Cer-2OH' and 'Cer-2OH' in index_cache:
                process_Cer2OH(spectrum, index_cache['Cer-2OH'])
            elif sub == 'DG' and 'DG' in index_cache:
                _process_common(spectrum, index_cache['DG'], "DG")
            elif sub == 'TG' and 'TG' in index_cache:
                process_TG(spectrum, index_cache['TG'])
    return ms2_dataset
