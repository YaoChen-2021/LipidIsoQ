import os
import re
import logging
from collections import defaultdict
import numpy as np
import pandas as pd
import pymzml
from config import Config

D_MASS_SHIFT = 1.006276746
KEYS = {s: ('sn1', 'sn2', 'sn2C') for s in ('PC', 'PE', 'DG')}
KEYS['TG'] = ('sn1', 'sn2', 'sn3', 'sn1C', 'sn3C')
LOGGER = logging.getLogger(__name__)

def _number(value, positive=False):
    try:
        x = float(value)
        return x if np.isfinite(x) and (x > 0 if positive else x >= 0) else None
    except (TypeError, ValueError, OverflowError):
        return None

def _settings():
    # 兼容旧版配置，独立设置母离子及碎片容差
    defaults = {'is_precursor_mz_tol': Config.mz_tolerance, 'is_fragment_mz_tol': 0.01,
                'is_min_peak_height': Config.min_peak_height, 'is_min_fragment_intensity': 10.,
                'is_min_fragment_sn': 10., 'is_noise_fraction': 0.2}
    out = {}
    for key, default in defaults.items():
        value = _number(getattr(Config, key, default), positive=key in ('is_precursor_mz_tol', 'is_fragment_mz_tol', 'is_noise_fraction'))
        if value is None or (key == 'is_noise_fraction' and value > 1):
            raise ValueError(f'Invalid Config parameter: {key}')
        out[key] = value
    return out

def parse_chain(chain):
    text = str(chain).strip().strip('_').strip()
    match = re.fullmatch(r'(\d+:\d+)(?:\(d(\d+)\))?', text, re.I)
    if not match:
        return None, 0
    return match.group(1), int(match.group(2) or 0)

def parse_sn(sn_comp, subclass):
    sub = str(subclass).strip().upper()
    if sub not in KEYS:
        return {}
    text = str(sn_comp).strip()
    prefix = re.match(r'^([A-Za-z]+)\s*\(', text)
    if prefix:
        if prefix.group(1).upper() != sub or not text.endswith(')'):
            return {}
        text = text[prefix.end():-1]
    else:
        prefix = re.match(r'^([A-Za-z]+)\s+', text)
        if prefix:
            if prefix.group(1).upper() != sub:
                return {}
            text = text[prefix.end():]
    parts = [p.strip().strip('_').strip() for p in text.split('/')]
    if len(parts) != (3 if sub == 'TG' else 2) or any(parse_chain(p)[0] is None for p in parts):
        return {}
    if sub == 'TG':
        return dict(zip(KEYS[sub], (parts[0], parts[1], parts[2], parts[0], parts[2])))
    return dict(zip(KEYS[sub], (parts[0], parts[1], parts[1])))

def _column(name):
    return re.sub(r'\s+', ' ', str(name).strip()).lower()

def _index_lookup(index2_dict, qc):
    # 重复相同质量允许使用，冲突质量不任意选择
    lookup = {}
    seen = set()
    for name, frame in index2_dict.items():
        sub = str(name).strip().upper()
        if sub not in KEYS:
            continue
        if sub in seen:
            raise ValueError(f'Duplicate normalized index2 sheet: {sub}')
        seen.add(sub)
        df = frame.copy()
        df.columns = [_column(c) for c in df.columns]
        if df.columns.duplicated().any():
            raise ValueError(f'Duplicate normalized columns: {sub}')
        for tag in KEYS[sub]:
            prefix = tag.replace('sn', 'sn-').lower()
            chain_col, mz_col = prefix+' chains', prefix+' diagnostic ions'
            if not {chain_col, mz_col}.issubset(df.columns):
                qc['missing_columns'].append(f'{sub}:{tag}')
                continue
            values = defaultdict(list)
            for chain, mz in zip(df[chain_col], pd.to_numeric(df[mz_col], errors='coerce')):
                base, d = parse_chain(chain)
                mass = _number(mz, True)
                if base is not None and d == 0 and mass is not None:
                    values[base].append(mass)
            for base, masses in values.items():
                if len(masses) > 1:
                    qc['duplicate_records'] += len(masses)-1
                if len(set(masses)) > 1:
                    qc['conflicts'].append((sub, tag, base))
                    continue
                lookup[sub, tag, base] = masses[0]
    qc['missing_sheets'] = sorted(set(KEYS)-seen)
    return lookup

def _index_qc():
    return dict(missing_columns=[], missing_sheets=[], duplicate_records=0, conflicts=[])

def _diag(chain, tag, sub, lookup):
    base, d = parse_chain(chain)
    mass = lookup.get((sub, tag, base))
    return None if mass is None else mass + d * D_MASS_SHIFT

def get_diag_mz_from_index2(chain, sn_label, subclass, index2_dict, debug=False):
    qc = _index_qc()
    lookup = _index_lookup(index2_dict, qc)
    return _diag(chain, sn_label, str(subclass).strip().upper(), lookup)

def _prepare(mz_array, int_array, settings):
    try:
        mz, intensity = np.asarray(mz_array, dtype=float), np.asarray(int_array, dtype=float)
    except (ValueError, TypeError):
        return None
    if mz.ndim != 1 or intensity.ndim != 1 or mz.size != intensity.size or not mz.size:
        return None
    # 无效峰不参与匹配及噪声估计，保留原始峰索引
    ids = np.flatnonzero(np.isfinite(mz) & np.isfinite(intensity) & (mz > 0) & (intensity > 0))
    if not ids.size:
        return None
    ids = ids[np.argsort(mz[ids], kind='stable')]
    mz, intensity = mz[ids], intensity[ids]
    count = max(1, int(np.ceil(intensity.size * settings['is_noise_fraction'])))
    noise = float(np.median(np.partition(intensity, count-1)[:count]))
    return mz, intensity, ids, float(np.max(intensity)), noise

def _read_file(path, settings, qc):
    # 每个文件仅创建一次 Reader；单谱图错误不影响后续谱图
    reader = pymzml.run.Reader(str(path))
    try:
        for spectrum in reader:
            try:
                if spectrum.ms_level != 2:
                    continue
                precursor = spectrum.selected_precursors
                mass = _number(precursor[0]['mz'], True) if precursor else None
                peaks = np.asarray(spectrum.peaks('raw'), dtype=float)
                if mass is None or peaks.ndim != 2 or peaks.shape[1] != 2:
                    raise ValueError('Invalid precursor or peak array')
                prepared = _prepare(peaks[:, 0], peaks[:, 1], settings)
                if prepared is None:
                    raise ValueError('Empty or invalid MS2')
                yield mass, prepared
            except Exception as exc:
                qc['invalid_spectra'] += 1
                LOGGER.debug('Invalid spectrum in %s: %s', path, exc)
    finally:
        close = getattr(reader, 'close', None)
        if callable(close):
            close()

def extract_ms2_for_theo(mzml_file, theo_mz, mz_tolerance=0.01, debug=False):
    settings = _settings()
    theo, tol = _number(theo_mz, True), _number(mz_tolerance, True)
    if theo is None or tol is None:
        raise ValueError('Invalid TheoMz or mz_tolerance')
    qc = {'invalid_spectra': 0}
    return [(mass, p[0], p[1]) for mass, p in _read_file(mzml_file, settings, qc) if abs(mass-theo) <= tol]

def _match(diag_map, prepared, settings):
    mz, intensity, ids, base, noise = prepared
    result, details = {}, {}
    if base < settings['is_min_peak_height']:
        return result, details
    tol = settings['is_fragment_mz_tol']
    for tag, target in diag_map.items():
        target = _number(target, True)
        if target is None:
            continue
        lo, hi = np.searchsorted(mz, [target-tol, target+tol], side='left')
        hi = np.searchsorted(mz, target+tol, side='right')
        if lo == hi:
            continue
        candidates = np.arange(lo, hi)
        candidates = candidates[np.abs(mz[candidates]-target) <= tol]
        if not candidates.size:
            continue
        # 最大强度峰；同强度时保持原始峰顺序
        best = min(candidates, key=lambda i: (-intensity[i], ids[i]))
        signal = float(intensity[best])
        sn = signal/noise
        if signal < settings['is_min_fragment_intensity'] or sn < settings['is_min_fragment_sn']:
            continue
        result[tag] = signal/base
        details[tag] = dict(peak_index=int(ids[best]), target_mz=target, matched_mz=float(mz[best]), mass_error_da=float(mz[best]-target), mass_error_ppm=float((mz[best]-target)/target*1e6), intensity=signal, sn=sn)
    return result, details

def process_single_ms2(theo_mz, diag_map, precursor_mz, mz_array, int_array, debug=False):
    settings = _settings()
    process_single_ms2.last_matches = {}
    if _number(theo_mz, True) is None or _number(precursor_mz, True) is None:
        return None
    prepared = _prepare(mz_array, int_array, settings)
    if prepared is None:
        return None
    result, details = _match(diag_map, prepared, settings)
    process_single_ms2.last_matches = details
    if debug:
        LOGGER.info('MS2 %s: %s', precursor_mz, result)
    return result or None

def _default(sub):
    values = getattr(Config, sub.lower()+'_resp_default', None)
    if not isinstance(values, dict) or any(k not in values for k in KEYS[sub]):
        raise ValueError(f'Incomplete default response: {sub}')
    result = {k: _number(values[k]) for k in KEYS[sub]}
    if any(v is None for v in result.values()) or not np.isfinite(sum(result.values())) or sum(result.values()) <= 0:
        raise ValueError(f'Invalid default response: {sub}')
    return result

def process_resp(input_folder, index_file='IS.xlsx', index2_file='index2.xlsx', debug=False):
    # QC 单独存储，保持 resp_lib 仅含响应系数
    qc = dict(index=_index_qc(), invalid_spectra=0, invalid_standards=[], file_errors={}, files_read=0, subclasses={}, matches=[])
    process_resp.last_qc = qc
    settings = _settings()
    defaults = {sub: _default(sub) for sub in KEYS}
    if not os.path.isdir(input_folder):
        raise NotADirectoryError(input_folder)
    for path in (index_file, index2_file):
        if not os.path.isfile(path):
            raise FileNotFoundError(path)
    files = sorted(f for f in os.listdir(input_folder) if f.lower().endswith('.mzml') and os.path.isfile(os.path.join(input_folder, f)))
    if not files:
        raise ValueError('No mzML files found')
    df = pd.read_excel(index_file)
    df.columns = [_column(c) for c in df.columns]
    if df.columns.duplicated().any() or not {'theomz', 'sn_composition', 'subclass'}.issubset(df.columns):
        raise ValueError('IS.xlsx requires unique TheoMz, sn_composition, Subclass columns')
    lookup = _index_lookup(pd.read_excel(index2_file, sheet_name=None), qc['index'])
    standards = []
    for idx, row in df.iterrows():
        sub = str(row['subclass']).strip().upper()
        theo = _number(row['theomz'], True)
        chains = parse_sn(row['sn_composition'], sub)
        if theo is None or not chains:
            qc['invalid_standards'].append(int(idx))
            continue
        diag = {k: m for k, c in chains.items() if (m := _diag(c, k, sub, lookup)) is not None}
        standards.append((theo, sub, diag, int(idx)))
    standards.sort(key=lambda x: x[0])
    masses = np.array([s[0] for s in standards])
    ratios = defaultdict(lambda: defaultdict(list))
    eligible = defaultdict(int)
    opportunities = defaultdict(lambda: defaultdict(int))
    for file in files:
        # 文件读取失败时丢弃该文件的部分学习结果，避免截断文件造成偏差
        local = defaultdict(lambda: defaultdict(list))
        local_eligible = defaultdict(int)
        local_opportunities = defaultdict(lambda: defaultdict(int))
        local_matches = []
        try:
            for precursor, prepared in _read_file(os.path.join(input_folder, file), settings, qc):
                tol = settings['is_precursor_mz_tol']
                lo = np.searchsorted(masses, precursor-tol, side='left')
                hi = np.searchsorted(masses, precursor+tol, side='right')
                for theo, sub, diag, idx in standards[lo:hi]:
                    if abs(precursor-theo) > tol or prepared[3] < settings['is_min_peak_height']:
                        continue
                    local_eligible[sub] += 1
                    for tag in diag:
                        local_opportunities[sub][tag] += 1
                    result, details = _match(diag, prepared, settings)
                    for tag, value in result.items():
                        local[sub][tag].append(value)
                    if details:
                        local_matches.append(dict(file=file, standard_row=idx, precursor_mz=precursor, matches=details))
            qc['files_read'] += 1
        except Exception as exc:
            qc['file_errors'][file] = f'{type(exc).__name__}: {exc}'
            LOGGER.warning('Failed mzML file %s: %s', file, exc)
            continue
        for sub, count in local_eligible.items():
            eligible[sub] += count
        for sub, tags in local_opportunities.items():
            for tag, count in tags.items():
                opportunities[sub][tag] += count
        for sub, tags in local.items():
            for tag, vals in tags.items():
                ratios[sub][tag].extend(vals)
        qc['matches'].extend(local_matches)
    resp_lib = {}
    for sub, keys in KEYS.items():
        stats, means = {}, {}
        for tag in keys:
            vals = ratios[sub][tag]
            mean = float(np.mean(vals)) if vals else None
            sd = float(np.std(vals, ddof=1)) if len(vals) > 1 else None
            if mean is not None:
                means[tag] = mean
            n = opportunities[sub][tag]
            stats[tag] = dict(n=len(vals), opportunities=n, detection_rate=len(vals)/n if n else None, mean=mean, sd=sd, cv=sd/mean if sd is not None and mean else None)
        missing = [k for k in keys if k not in means or _number(means[k]) is None]
        total = sum(means.values())
        reason = None
        if missing or not np.isfinite(total) or total <= 0:
            reason = 'missing_or_invalid_coefficients: '+','.join(missing) if missing else 'invalid_total'
            resp = defaults[sub].copy()
        else:
            resp = {k: float(means[k]/total) for k in keys}
            # 保留未选择修改的 TG 原有覆盖规则
            if sub == 'TG':
                resp['sn1'] = resp['sn3']
                resp['sn1C'] = resp['sn3C']
        resp_lib[sub] = resp
        qc['subclasses'][sub] = dict(status='default' if reason else 'learned', fallback_reason=reason, eligible_spectra=eligible[sub], diagnostics=stats, response=resp.copy(), tg_legacy_override=(sub == 'TG' and reason is None))
        if debug:
            print(f'{sub}: {qc["subclasses"][sub]["status"]}, {resp}')
    return resp_lib

process_resp.last_qc = {}
process_single_ms2.last_matches = {}
if __name__ == '__main__':
    resp_lib = process_resp(input_folder='Standards_mzml', index_file='Standards.xlsx', index2_file='index2.xlsx')
