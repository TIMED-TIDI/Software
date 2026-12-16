"""S0704/D011 brightness status and supplied-coefficient wind update.

Input is a mapping of preliminary LOS fields, suitable for a Python retrieval
output. This module never reads a final LOS product or fits coefficients.
"""

from collections import defaultdict

import numpy as np
from scipy.io import netcdf_file

TELESCOPES = (45, 135, 225, 315)
COMPARISONS = ((45, 135, 18, .5), (45, 225, 9, .5), (45, 315, 10, .5), (135, 45, 19, .5), (135, 225, 11, .5), (135, 315, 12, .5), (225, 45, 20, .5), (225, 135, 21, .5), (225, 315, 22, .5), (315, 45, 23, .25), (315, 135, 24, .25), (315, 225, 25, .25))
RAW_FIELDS = ('time', 'tel_id', 'fw_config', 'ut_date', 'b', 'tp_sza', 'shut_position', 'p_status', 's', 'zero_wind', 'sc_track')
COEF_FIELDS = ('date', 'tele', 'fwc', 'a0', 'a1', 'a2')
PSTAT_FIELDS = ('time', 'tel_id', 'fw_config', 'spec_index', 'init_p_status', 'p_status')


def _fields(path, names):
    with netcdf_file(path, mmap=False) as dataset:
        return {name: dataset.variables[name][:].copy() for name in names}


def _date_numbers(value):
    value = np.asarray(value)
    if value.ndim == 2 and value.dtype.kind == 'S': return np.array([int(row.tobytes().decode('ascii').strip()) for row in value], dtype=np.int64)
    return value.astype(np.int64)


def _shutter_open(value):
    value = np.asarray(value)
    if value.ndim == 2: value = value[:, 0]
    return value == b'O' if value.dtype.kind == 'S' else value == 'O'


def _check_raw(raw):
    missing = set(RAW_FIELDS) - set(raw)
    if missing: raise ValueError(f'preliminary fields missing: {sorted(missing)}')
    lengths = {name: len(np.asarray(raw[name])) for name in RAW_FIELDS}
    if len(set(lengths.values())) != 1: raise ValueError(f'preliminary row lengths differ: {lengths}')
    if 'ms_time' in raw:
        if len(raw['ms_time']) != lengths['time']: raise ValueError('preliminary ms_time length differs')
        keys = ((int(t), int(ms), int(tel)) for t, ms, tel in zip(raw['time'], raw['ms_time'], raw['tel_id']))
    else: keys = ((int(t), int(tel)) for t, tel in zip(raw['time'], raw['tel_id']))
    if len(set(keys)) != lengths['time']: raise ValueError('duplicate preliminary exposure/telescope keys')


def generate_pstatus(raw):
    """Return brightness-stage statuses and per-row branch labels.

    The archived IDL procedure exits the whole comparison loop at the first
    incomplete group and sets bit 28 at the *unique-time index*. That odd
    placement is retained for source fidelity and explicitly labelled.
    """
    _check_raw(raw)
    n = len(raw['time'])
    status = np.asarray(raw['p_status'], dtype=np.int64).copy()
    branch = np.full(n, 'outside_f03_f04', dtype='<U32')
    groups = defaultdict(list)
    times = np.asarray(raw['time'])
    tel = np.asarray(raw['tel_id'])
    fwc = np.asarray(raw['fw_config'])
    brightness = np.asarray(raw['b'])
    shutter = _shutter_open(raw['shut_position'])
    for i in range(n):
        if int(fwc[i]) in (3, 4) and int(tel[i]) != 405: groups[int(times[i])].append(i)
    for time_index, timestamp in enumerate(dict.fromkeys(int(t) for t in times)):
        indices = groups.get(timestamp, ())
        if not indices: continue
        if len(indices) != 4:
            status[time_index] |= 1 << 28
            branch[list(indices)] = 'incomplete_group'
            break
        by_tel = {int(tel[i]): i for i in indices}
        if set(by_tel) != set(TELESCOPES):
            raise ValueError(f'four-row brightness group has unexpected telescopes at time {timestamp}')
        if not any(float(raw['tp_sza'][i]) < 105 for i in indices):
            branch[list(indices)] = 'night_gate_closed'
            continue
        branch[list(indices)] = 'day_compared'
        for target, reference, bit, ratio in COMPARISONS:
            i, j = by_tel[target], by_tel[reference]
            if brightness[j] > 0 and shutter[j] and brightness[i] < ratio*brightness[j]: status[i] |= 1 << bit
    return {'p_status': status.astype(np.int32), 'brightness_branch': branch}


def load_coefficients(path):
    """Load ordered supplied calibration rows; duplicate keys retain file order."""
    return _fields(path, COEF_FIELDS)


def load_pstat(path, raw):
    """Load archived p-status only after strict positional key and initial-status checks."""
    table = _fields(path, PSTAT_FIELDS)
    for field in ('time', 'tel_id', 'fw_config', 'spec_index'):
        if field not in raw: raise ValueError(f'{field} required to verify p-status alignment')
        if not np.array_equal(np.asarray(raw[field]), table[field]): raise ValueError(f'p-status {field} rows do not align')
    if not np.array_equal(np.asarray(raw['p_status']), table['init_p_status']): raise ValueError('p-status initial statuses do not align')
    return table['p_status'].astype(np.int32)


def postprocess(raw, coefficients, pstatus=None):
    """Apply S0704 brightness/status and wind update to preliminary rows.

    `pstatus`, if supplied, is a prevalidated status vector (for example from
    load_pstat); otherwise it is generated from preliminary brightness.
    Uncorrected zero_wind is unknown. Its values are NaN here even though the
    archived IDL writes an implementation-initialized zero in those branches.
    """
    _check_raw(raw)
    n = len(raw['time'])
    generated = generate_pstatus(raw)
    status = generated['p_status'].astype(np.int64) if pstatus is None else np.asarray(pstatus, dtype=np.int64).copy()
    if len(status) != n: raise ValueError('p-status length differs from preliminary rows')
    if np.any(status < 0): raise ValueError('p-status contains negative values')
    for field in COEF_FIELDS:
        if field not in coefficients: raise ValueError(f'coefficient field missing: {field}')
    count = len(coefficients['date'])
    if any(len(coefficients[field]) != count for field in COEF_FIELDS): raise ValueError('coefficient row lengths differ')
    last = {}
    for j in range(count): last[int(coefficients['date'][j]), int(coefficients['tele'][j]), int(coefficients['fwc'][j])] = j
    wind = np.asarray(raw['s'], dtype=np.float32).copy()
    zero_wind = np.full(n, np.nan, dtype=np.float32)
    correction = np.full(n, -9999., dtype=np.float32)
    branch = np.full(n, 'no_coefficient', dtype='<U24')
    coef_index = np.full(n, -1, dtype=np.int32)
    dates = _date_numbers(raw['ut_date'])
    tele = np.asarray(raw['tel_id'])
    fwcs = np.asarray(raw['fw_config'])
    tracks = np.asarray(raw['sc_track'], dtype=np.float32)
    source_zero = np.asarray(raw['zero_wind'], dtype=np.float32)
    for i in range(n):
        telescope = int(tele[i])
        j = last.get((int(dates[i]), TELESCOPES.index(telescope)+1, int(fwcs[i]))) if telescope in TELESCOPES else None
        if j is None:
            status[i] |= 1 << 16
            continue
        coef_index[i] = j
        if wind[i] == -9999.:
            branch[i] = 'missing_wind'
            status[i] |= 1 << 1
            continue
        if not all(np.isfinite(value) for value in (wind[i], tracks[i], source_zero[i], coefficients['a0'][j], coefficients['a1'][j], coefficients['a2'][j])):
            raise ValueError(f'nonfinite correction input at preliminary row {i}, coefficient row {j}')
        angle = np.float32(np.pi)*tracks[i]/np.float32(180.)
        corr = np.float32(coefficients['a0'][j] + coefficients['a1'][j]*np.cos(angle) + coefficients['a2'][j]*np.sin(angle))
        correction[i] = corr
        wind[i] = np.float32(wind[i] - corr)
        zero_wind[i] = np.float32(source_zero[i] + corr)
        branch[i] = 'corrected'
        limit = 250 if fwcs[i] in (3, 4) else 1500 if fwcs[i] in (5, 6) else None
        if limit is not None and abs(wind[i]) > limit: status[i] |= 1 << 14
    return {'s': wind, 'p_status': status.astype(np.int32), 'zero_wind': zero_wind, 'zero_corr': correction, 'branch': branch, 'brightness_branch': generated['brightness_branch'], 'coefficient_index': coef_index}
