import re
import warnings
import numpy as np
import pandas as pd

# 可选参数：强度单位与原始谱图一致，S/N 为经验估计值
MZ_TOL = 0.01
MIN_DB_FRAGMENT_INTENSITY = 10.0
MIN_DB_FRAGMENT_SN = 10.0
NL_DB_FACTOR = 2.0
NOISE_FRACTION = 0.2
REQUIRED_COLUMNS = ('db_number', 'double bond position', 'NL-1', 'NL-2')


def _items(value):
    # 保留输入顺序，兼容常见容器及分号字符串
    if isinstance(value, np.ndarray):
        value = value.reshape(-1).tolist()
    if isinstance(value, (list, tuple)):
        return [item for v in value for item in _items(v)]
    if isinstance(value, str):
        return value.split(';')
    return [] if value is None else [value]


def _number(value):
    try:
        if isinstance(value, (bool, np.bool_)):
            return None
        x = float(value)
        return x if np.isfinite(x) else None
    except (TypeError, ValueError, OverflowError):
        return None


def _integer(value):
    x = _number(value)
    return int(x) if x is not None and x >= 0 and x.is_integer() else None


def extract_db_from_sn_composition(sn_composition_list):
    # 直接识别链结构，避免氘标记嵌套括号截断；不额外计入 P- 乙烯基醚双键
    result = set()
    for comp in _items(sn_composition_list):
        if not isinstance(comp, str):
            continue
        for match in re.finditer(r'(?<!\d)\d+:(\d+)', comp):
            result.add(int(match.group(1)))
    return result


def _settings(mz_tol):
    values = [_number(v) for v in (mz_tol, MIN_DB_FRAGMENT_INTENSITY, MIN_DB_FRAGMENT_SN, NL_DB_FACTOR, NOISE_FRACTION)]
    if any(v is None for v in values):
        raise ValueError('Invalid Step4 settings')
    tol, intensity, sn, factor, fraction = values
    if tol <= 0 or min(intensity, sn, factor) < 0 or not 0 < fraction <= 1:
        raise ValueError('Invalid Step4 settings')
    return tuple(values)


def _prepare_index(index_df, require_db=True):
    required = REQUIRED_COLUMNS if require_db else REQUIRED_COLUMNS[1:]
    missing = set(required) - set(index_df.columns)
    if missing:
        raise ValueError(f'Missing index columns: {sorted(missing)}')
    df = index_df.copy()
    cols = [c for c in df.columns if isinstance(c, str) and c.startswith('NL-')]
    for c in cols:
        df[c] = pd.to_numeric(df[c], errors='coerce')
        df[c] = df[c].where(np.isfinite(df[c]) & (df[c] > 0))
    valid = df['NL-1'].notna() & df['NL-2'].notna()
    valid &= df['double bond position'].map(lambda x: pd.notna(x) and str(x).strip().lower() not in ('', 'nan', 'none', 'null', 'inf', '-inf'))
    if 'db_number' in df:
        db = df['db_number'].map(_integer)
        valid &= db.notna()
        df['db_number'] = db
    invalid = int((~valid).sum())
    df = df.loc[valid].copy()
    if 'db_number' in df:
        df['db_number'] = df['db_number'].astype(int)
    subset = [c for c in ('db_number', 'double bond position') if c in df] + cols
    duplicates = int(df.duplicated(subset=subset).sum())
    # 仅删除完全相同的匹配记录，不跨双键数组去重
    df = df.drop_duplicates(subset=subset)
    stats = {'input_rows': len(index_df), 'invalid_rows': invalid, 'duplicate_rows': duplicates, 'valid_rows': len(df)}
    return df, cols, stats


def _prepare_spectrum(sp, fraction):
    precursor = _number(getattr(sp, 'ms1_mz', None))
    if precursor is None or precursor <= 0:
        raise ValueError('invalid_precursor')
    mz = np.array([_number(v) for v in _items(getattr(sp, 'ms2_mz', None))], dtype=float)
    intensity = np.array([_number(v) for v in _items(getattr(sp, 'ms2_intensity', None))], dtype=float)
    if len(mz) != len(intensity):
        raise ValueError('ms2_length_mismatch')
    valid = np.isfinite(mz) & np.isfinite(intensity) & (mz > 0) & (intensity > 0)
    indices = np.flatnonzero(valid)
    if not len(indices):
        raise ValueError('invalid_ms2')
    # 使用全谱最低 fraction 比例的正强度峰中位数估计背景
    positive = intensity[indices]
    count = max(1, int(np.ceil(len(positive) * fraction)))
    noise = float(np.median(np.partition(positive, count - 1)[:count]))
    order = indices[np.argsort(mz[indices], kind='stable')]
    sp.db_noise = noise
    sp.db_valid_ms2_peaks = len(indices)
    sp.db_invalid_ms2_peaks = len(mz) - len(indices)
    return precursor, mz[order], intensity[order], order, noise


def _reset(sp):
    sp.db_composition = []
    sp.nl_matches = []
    sp.average_db = ''
    sp.average_db_raw = []
    sp.db_annotation_status = 'not_run'
    sp.db_quant_status = 'not_run'
    sp.db_error = ''
    sp.db_noise = None
    sp.db_valid_ms2_peaks = 0
    sp.db_invalid_ms2_peaks = 0
    sp.db_valid_diagnostic_ions = 0
    sp.db_match_stats = dict(candidate_rows=0, matched_pairs=0, rejected_same_peak=0, rejected_signal=0, rejected_interference=0, accepted_rows=0, retained_positions=0)


def _match_group(sp, rows, cols, prepared, settings):
    precursor, mz, intensity, original, noise = prepared
    tol, min_intensity, min_sn, factor, _ = settings
    stats = sp.db_match_stats
    best = {}
    for row in rows:
        stats['candidate_rows'] += 1
        pos = row['double bond position']
        db = row.get('db_number')
        matches = {}
        interference = []
        for col in cols:
            nl = row[col]
            if not np.isfinite(nl):
                continue
            target = precursor - nl
            if target <= 0:
                continue
            # 保留原始严格小于容差及最大强度规则；并列时选原始谱图首峰
            left = np.searchsorted(mz, target - tol, side='left')
            right = np.searchsorted(mz, target + tol, side='right')
            candidates = np.arange(left, right)
            candidates = candidates[np.abs(mz[candidates] - target) < tol]
            if not len(candidates):
                continue
            tied = candidates[intensity[candidates] == intensity[candidates].max()]
            j = tied[np.argmin(original[tied])]
            signal = float(intensity[j])
            error = float(mz[j] - target)
            matches[col] = {'target_mz': float(target), 'matched_mz': float(mz[j]), 'intensity': signal, 'C=C position': pos, 'peak_index': int(original[j]), 'mass_error_da': error, 'mass_error_ppm': error / target * 1e6, 'sn': signal / noise, 'db_number': db}
            if col.startswith('NL-db'):
                interference.append(signal)
        if not all(c in matches for c in ('NL-1', 'NL-2')):
            continue
        stats['matched_pairs'] += 1
        a, b = matches['NL-1'], matches['NL-2']
        if a['peak_index'] == b['peak_index']:
            stats['rejected_same_peak'] += 1
            continue
        # 仅筛选诊断离子，不过滤干扰离子，避免削弱原有排除规则
        if any(v['intensity'] < min_intensity or v['sn'] < min_sn for v in (a, b)):
            stats['rejected_signal'] += 1
            continue
        combined = a['intensity'] + b['intensity']
        if not combined > factor * max(interference, default=0.0):
            stats['rejected_interference'] += 1
            continue
        stats['accepted_rows'] += 1
        matches['NL12_intensity'] = combined
        if pos not in best or combined > best[pos][0]:
            best[pos] = (combined, matches)
    for pos, (_, match) in best.items():
        sp.db_composition.append(pos)
        sp.nl_matches.append(match)
    stats['retained_positions'] = len(sp.db_composition)
    sp.db_valid_diagnostic_ions = len({m[c]['peak_index'] for m in sp.nl_matches for c in ('NL-1', 'NL-2')})
    sp.db_annotation_status = 'annotated' if sp.db_composition else 'no_match'


def process_DU(ms2_spectrum, index_df, mz_tol=0.01):
    # 独立调用处理一个索引分组；不保留上一次调用的历史结果
    settings = _settings(mz_tol)
    df, cols, stats = _prepare_index(index_df, require_db=False)
    _reset(ms2_spectrum)
    ms2_spectrum.db_index_stats = stats
    try:
        prepared = _prepare_spectrum(ms2_spectrum, settings[-1])
        _match_group(ms2_spectrum, df.to_dict('records'), cols, prepared, settings)
    except (ValueError, TypeError, AttributeError, OverflowError) as exc:
        ms2_spectrum.db_annotation_status = 'invalid_spectrum'
        ms2_spectrum.db_error = str(exc)


def compute_relative_intensity(ms2_spectrum):
    sp = ms2_spectrum
    sp.average_db = ''
    sp.average_db_raw = []
    positions = getattr(sp, 'db_composition', [])
    matches = getattr(sp, 'nl_matches', [])
    if len(positions) != len(matches):
        sp.db_quant_status = 'alignment_error'
        return
    if not len(matches):
        sp.db_quant_status = 'no_match'
        return
    signals = []
    for pos, match in zip(positions, matches):
        a, b = match.get('NL-1', {}), match.get('NL-2', {})
        if any(v.get('C=C position') != pos for v in (a, b)):
            sp.db_quant_status = 'alignment_error'
            return
        values = [_number(v.get('intensity')) for v in (a, b)]
        if any(v is None or v <= 0 for v in values):
            sp.db_quant_status = 'invalid_intensity'
            return
        signals.append(sum(values))
    total = sum(signals)
    if not np.isfinite(total) or total <= 0:
        sp.db_quant_status = 'invalid_intensity'
        return
    sp.average_db_raw = [v / total * 100 for v in signals]
    sp.average_db = ';'.join(f'{v:.3g}%' for v in sp.average_db_raw)
    sp.db_quant_status = 'quantified'


def process(ms2_dataset: dict, index_file='index3.xlsx', calculate_RI=True):
    settings = _settings(MZ_TOL)
    df, cols, stats = _prepare_index(pd.read_excel(index_file))
    if stats['invalid_rows'] or stats['duplicate_rows']:
        warnings.warn(f'Step4 index QC: {stats}', RuntimeWarning, stacklevel=2)
    grouped = {int(db): group.to_dict('records') for db, group in df.groupby('db_number') if db > 0}
    for spectrum_list in ms2_dataset.values():
        for sp in spectrum_list:
            _reset(sp)
            sp.db_index_stats = stats.copy()
            try:
                if not hasattr(sp, '_internal') or sp._internal is None:
                    sp._internal = {}
                for attr in ('sn_1_chain_b', 'sn_2_chain_d', 'sn_3_chain_f'):
                    sp._internal.setdefault(attr, [])
                dbs = extract_db_from_sn_composition(getattr(sp, 'sn_composition', [])) - {0}
                if not dbs:
                    sp.db_annotation_status = 'no_unsaturated_chain'
                else:
                    prepared = _prepare_spectrum(sp, settings[-1])
                    for db in sorted(dbs):
                        if db in grouped:
                            _match_group(sp, grouped[db], cols, prepared, settings)
                    if sp.db_annotation_status == 'not_run':
                        sp.db_annotation_status = 'no_index_group'
                if not calculate_RI:
                    sp.db_quant_status = 'disabled'
                else:
                    values = _items(getattr(sp, 'DB_number', None))
                    total_db = _integer(values[0]) if values else None
                    if total_db == 1:
                        compute_relative_intensity(sp)
                    else:
                        sp.db_quant_status = 'invalid_db_number' if total_db is None else 'not_single_db'
            except (ValueError, TypeError, AttributeError, OverflowError, IndexError, KeyError) as exc:
                sp.db_composition = []
                sp.nl_matches = []
                sp.average_db = ''
                sp.average_db_raw = []
                sp.db_valid_diagnostic_ions = 0
                sp.db_match_stats['retained_positions'] = 0
                sp.db_annotation_status = 'invalid_spectrum'
                sp.db_quant_status = 'invalid_spectrum' if calculate_RI else 'disabled'
                sp.db_error = str(exc)
    return ms2_dataset
