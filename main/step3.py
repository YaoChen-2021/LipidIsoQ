import os
os.environ["NUMBA_DISABLE_JIT"] = "1"
try:
    import numba
except ImportError:
    pass
import numpy as np
from collections import defaultdict
from scipy.optimize import nnls
from config import Config

# 保留原有字段名，兼容常见上下游命名差异
_FIELDS = {
    'sn1': ('sn_1', 'sn1'), 'sn2': ('sn_2', 'sn2'), 'sn3': ('sn_3', 'sn3'),
    'sn2C': ('sn_2_C', 'sn_2C', 'sn2C', 'sn_2_c'),
    'sn1C': ('sn_1C', 'sn_1_C', 'sn1C', 'sn_1_c'),
    'sn3C': ('sn_3C', 'sn_3_C', 'sn3C', 'sn_3_c'),
    'sn1o': ('sn_1_o', 'sn_1_O', 'sn_1O', 'sn_1O', 'sn1O')}
_KEYS = {k: ('sn1', 'sn2', 'sn2C') for k in ('PC', 'PE', 'DG')}
_KEYS['TG'] = ('sn2', 'sn1', 'sn3', 'sn1C', 'sn3C')

def _list(value):
    # 保留内部空位，不删除未匹配离子
    if value is None:
        return []
    if isinstance(value, str):
        return value.split(';') if value.strip() else []
    if isinstance(value, np.ndarray):
        return value.tolist() if value.ndim else [value.item()]
    if isinstance(value, (list, tuple)):
        return list(value)
    return [value]

def _number(value, positive=False):
    try:
        x = float(value)
        return x if np.isfinite(x) and (x > 0 if positive else x >= 0) else None
    except (TypeError, ValueError, OverflowError):
        return None

def _composition(spectrum):
    values = _list(getattr(spectrum, 'sn_composition', None))
    # 不压缩中间空位，异常组合交由质量控制处理
    return [str(v).strip() if v is not None and not (isinstance(v, (float, np.floating)) and not np.isfinite(v)) else '' for v in values]

def _field(spectrum, tag, suffix):
    for prefix in _FIELDS[tag]:
        values = _list(getattr(spectrum, prefix + '_' + suffix, None))
        if values:
            return values
    return []

def _response(sub, override=None):
    keys = _KEYS[sub]
    source = override if override is not None else getattr(Config, sub.lower() + '_resp_default')
    if not isinstance(source, dict):
        raise TypeError(f'{sub} response must be dict')
    values = []
    for key in keys:
        if key not in source:
            raise KeyError(f'{sub} response missing {key}')
        value = source[key]
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) or _number(value) is None:
            raise ValueError(f'{sub} invalid response {key}: {value}')
        values.append(float(value))
    arr = np.asarray(values)
    if arr.max() <= 0:
        raise ValueError(f'{sub} response sum must be positive')
    arr = arr / arr.max()
    return arr / arr.sum()

def validate_config():
    # 显式调用时检查全部默认响应系数及新增配置
    for sub in _KEYS:
        _response(sub)
    for name in ('sn_quant_debug',):
        if not isinstance(getattr(Config, name, False), (bool, np.bool_)):
            raise TypeError(f'{name} must be bool')

def _start(spectrum):
    # 仅初始化进入定量函数的谱图，不改变未处理亚类
    spectrum.intensity_sn = ''
    spectrum.intensity_sn_raw = []
    spectrum.sn_quant_status = 'not_quantified'
    spectrum.sn_quant_rank = None
    spectrum.sn_quant_condition = None
    spectrum.sn_quant_identifiable = None
    spectrum.sn_quant_relative_residual = None
    spectrum.sn_quant_valid_ions = 0
    spectrum.sn_quant_valid_slots = 0
    spectrum.sn_quant_expected_slots = 0
    spectrum.sn_quant_coverage = None
    spectrum.sn_quant_optimizer_status = 'not_run'  # 兼容旧版输出字段
    spectrum.resp_optimized = None
    spectrum.resp_residual_min = None
    for sub in _KEYS:
        for suffix in ('A', 'b', 'fragments', 'resid'):
            name = f'_{sub.lower()}_quant_{suffix}'
            if hasattr(spectrum, name):
                setattr(spectrum, name, None)
    comp = _composition(spectrum)
    if not comp or not any(comp):
        spectrum.sn_quant_status = 'no_composition'
        return None
    if not all(comp):
        spectrum.sn_quant_status = 'invalid_composition_alignment'
        return None
    try:
        arr = np.asarray(getattr(spectrum, 'ms2_intensity', None), dtype=float)
        valid = arr[np.isfinite(arr) & (arr > 0)]
        if not valid.size:
            raise ValueError('no positive MS2 intensity')
        spectrum.intensity_max = float(valid.max())
    except (TypeError, ValueError, OverflowError):
        spectrum.sn_quant_status = 'invalid_ms2'
        return None
    return comp

def _aligned(spectrum, tags, n, with_mz=True):
    result = {}
    for tag in tags:
        intensities = _field(spectrum, tag, 'intensity')
        masses = _field(spectrum, tag, 'match') if with_mz else []
        # 整列缺失可补空位；部分缺失不能推断原来的位置
        if (intensities and len(intensities) != n) or (masses and len(masses) != n):
            spectrum.sn_quant_status = 'alignment_error'
            return None
        result[tag] = (masses or [None] * n, intensities or [None] * n)
    return result

def _output(spectrum, values, digits, simple=False):
    spectrum.intensity_sn_raw = [float(v) for v in values]
    if simple:
        spectrum.intensity_sn = ';'.join(str(int(v)) if float(v).is_integer() else f'{v:.{digits}f}' for v in values)
    else:
        spectrum.intensity_sn = ';'.join((f'{v:.{digits}f}'.rstrip('0').rstrip('.') or '0') if digits else f'{v:.0f}' for v in values)

def _matrix_quantitation(spectrum, sub, float_digits=4, resp_override=None):
    comp = _start(spectrum)
    if comp is None:
        return
    n = len(comp)
    keys = _KEYS[sub]
    spectrum.sn_quant_expected_slots = n * len(keys)
    aligned = _aligned(spectrum, keys, n)
    if aligned is None:
        return
    intensities = {}
    contribs = defaultdict(list)
    # 保留原有按 m/z 小数位去重及最后一次强度写入规则
    for idx in range(n):
        for tag in ('sn1', 'sn2', 'sn3', 'sn1C', 'sn3C') if sub == 'TG' else keys:
            mzs, ints = aligned[tag]
            mz, val = _number(mzs[idx], True), _number(ints[idx])
            if mz is None or val is None:
                continue
            mz = round(mz, int(float_digits))
            intensities[mz] = val
            contribs[mz].append((idx, tag))
            if val > 0:
                spectrum.sn_quant_valid_slots += 1
    spectrum.sn_quant_coverage = spectrum.sn_quant_valid_slots / spectrum.sn_quant_expected_slots
    fragments = sorted(intensities)
    spectrum.sn_quant_valid_ions = sum(intensities[mz] > 0 for mz in fragments)
    if not fragments or not spectrum.sn_quant_valid_ions:
        spectrum.sn_quant_status = 'no_valid_diagnostic_ions'
        return
    matrices = {tag: np.zeros((len(fragments), n)) for tag in keys}
    b = np.array([intensities[mz] for mz in fragments], dtype=float)
    b /= b.max()
    b /= b.sum()
    for i, mz in enumerate(fragments):
        for idx, tag in contribs[mz]:
            matrices[tag][i, idx] += 1
    try:
        response = _response(sub, resp_override)
    except (AttributeError, TypeError, ValueError, KeyError):
        spectrum.sn_quant_status = 'invalid_response_config'
        return
    # 直接使用固定响应系数构建矩阵，不进行动态优化
    A = sum(response[i] * matrices[tag] for i, tag in enumerate(keys))
    spectrum.sn_quant_optimizer_status = 'fixed'  # 兼容旧版输出字段
    spectrum.resp_optimized = dict(zip(keys, map(float, response)))
    try:
        rank = int(np.linalg.matrix_rank(A))
        condition = float(np.linalg.cond(A)) if rank == n else float('inf')
        spectrum.sn_quant_rank = rank
        spectrum.sn_quant_condition = condition
        spectrum.sn_quant_identifiable = rank == n
        x, residual = nnls(A, b)
        if not np.all(np.isfinite(x)) or not np.isfinite(residual):
            raise ValueError('invalid NNLS result')
    except (RuntimeError, ValueError, FloatingPointError, np.linalg.LinAlgError):
        spectrum.sn_quant_status = 'nnls_failed'
        return
    spectrum.sn_quant_relative_residual = float(residual / np.linalg.norm(b))
    # 保留旧字段，现仅记录固定矩阵的残差平方和
    spectrum.resp_residual_min = float(residual ** 2)
    # 秩不足仅标记，不删除定量值；不设未经验证的残差阈值
    spectrum.sn_quant_status = 'rank_deficient' if rank < n else ('zero_solution' if not np.any(x > 0) else 'solved')
    _output(spectrum, x, float_digits)
    if getattr(Config, 'sn_quant_debug', False):
        for suffix, value in [('A', A), ('b', b), ('fragments', fragments), ('resid', residual)]:
            setattr(spectrum, f'_{sub.lower()}_quant_{suffix}', value)

def pc_sn_quantitation(spectrum, float_digits=4, resp_override=None):
    return _matrix_quantitation(spectrum, 'PC', float_digits, resp_override)

def pe_sn_quantitation(spectrum, float_digits=4, resp_override=None):
    return _matrix_quantitation(spectrum, 'PE', float_digits, resp_override)

def dg_sn_quantitation(spectrum, float_digits=4, resp_override=None):
    return _matrix_quantitation(spectrum, 'DG', float_digits, resp_override)

def tg_sn_quantitation(spectrum, float_digits=4, resp_override=None):
    return _matrix_quantitation(spectrum, 'TG', float_digits, resp_override)

def _simple_quantitation(spectrum, tags, float_digits):
    comp = _start(spectrum)
    if comp is None:
        return
    n = len(comp)
    spectrum.sn_quant_expected_slots = n * len(tags)
    aligned = _aligned(spectrum, tags, n, with_mz=False)
    if aligned is None:
        return
    totals = np.zeros(n)
    for tag in tags:
        _, intensities = aligned[tag]
        for i, entry in enumerate(intensities):
            values = [_number(v) for v in _list(entry)]
            values = [v for v in values if v is not None and v > 0]
            if values:
                spectrum.sn_quant_valid_slots += 1
                totals[i] += sum(values)
    spectrum.sn_quant_coverage = spectrum.sn_quant_valid_slots / spectrum.sn_quant_expected_slots
    # 简单求和模型没有实测峰去重信息，不能声称获得独立离子数量
    spectrum.sn_quant_valid_ions = None
    if not np.all(np.isfinite(totals)) or totals.max() <= 0:
        spectrum.sn_quant_status = 'no_valid_diagnostic_ions'
        return
    totals /= totals.max()
    totals /= totals.sum()
    _output(spectrum, totals, float_digits, simple=True)
    spectrum.sn_quant_status = 'signal_sum_only'

def pco_sn_quantitation(spectrum, float_digits=4):
    return _simple_quantitation(spectrum, ('sn1', 'sn2'), float_digits)

def sm_sn_quantitation(spectrum, float_digits=4):
    return _simple_quantitation(spectrum, ('sn1o', 'sn2'), float_digits)

def process(ms2_dataset: dict, resp_lib: dict = None):
    handlers = {'PC': pc_sn_quantitation, 'PE': pe_sn_quantitation, 'DG': dg_sn_quantitation, 'TG': tg_sn_quantitation}
    for _, spectrum_list in ms2_dataset.items():
        for spectrum in spectrum_list:
            subclasses = _list(getattr(spectrum, 'Subclass', None))
            if not subclasses:
                continue
            sub = str(subclasses[0]).strip().upper()
            if sub in handlers:
                handlers[sub](spectrum, resp_override=resp_lib[sub] if resp_lib and sub in resp_lib else None)
            elif sub in ('PC-O', 'PC-P', 'PE-O', 'PE-P', 'CER', 'CER(2OH)', 'CER-2OH', 'CER-2-OH'):
                pco_sn_quantitation(spectrum)
            elif sub == 'SM':
                sm_sn_quantitation(spectrum)
    return ms2_dataset
