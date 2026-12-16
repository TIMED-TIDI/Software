"""Pinned AC telemetry definition and source-timed housekeeping, native inputs only."""
from pathlib import Path
import hashlib
import numpy as np
from telemetry.reader import load_definition, decode_payload, read_directory, select_housekeeping

ROOT = Path(__file__).resolve().parents[1]
DEFINITION = ROOT/'3519AC_InstParam.txt'
DEFINITION_SHA256 = 'd6063f74a34fb097636f47eca0fa25cc90968765101f20935c77c5efb89d45c0'
TEMPERATURE_TAGS = dict(temp_ccd='CCD_Temp', temp_preamp='Profiler_Sens_Preamp_Temp', temp_window='Profiler_Sens_Window_Temp', temp_fw_hsg='FW_Housing_Temp', temp_etl_leaf='Profiler_Etal_Leaf_Temp', temp_etl_post='Profiler_Etal_Post_Temp', temp_etl_rod='Profiler_Etal_Rod_Temp', temp_base='Profiler_House_Base_Temp', temp_pwr_sup='Power_Sup_Deck_Temp', temp_processor='DA_Deck_AD_Conv_Temp', temp_1553='FC_Deck_Hybrid_1553_Temp')
BARREL_TAGS = tuple(f'Tel_{i}_Mir_Barrel_Temp' for i in range(1, 5))
PEDESTAL_TAGS = tuple(f'Tel_{i}_Pedestal_Temp' for i in range(1, 5))
OVERCURRENT_TAGS = tuple(f'Tel_{i}_Overcurrent' for i in range(1, 5))
RAM_TAG = 'Spacecraft_Ram_Dir_Status'
AUXILIARY_TAGS = ('CCD_H_Dump_2', 'Power_Sup_SC_Input_Volts', 'Power_Sup_SC_Inst_Curr', 'CCD_Htr_Dut_Cy', 'FPA_Htr_Dut_Cy')
REQUIRED_TAGS = (*TEMPERATURE_TAGS.values(), *BARREL_TAGS, *PEDESTAL_TAGS, RAM_TAG, *AUXILIARY_TAGS, *OVERCURRENT_TAGS)
TEMPERATURE_NAMES = (*TEMPERATURE_TAGS, 'temp_barrel', 'temp_pedestal')


def definition_fields(path=DEFINITION):
    """Pin the supplied AC revision; an unnoticed definition edit fails closed."""
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != DEFINITION_SHA256: raise ValueError('AC definition SHA256 mismatch')
    fields = load_definition(path); lookup = {f.mnemonic: f for f in fields}
    for tag in REQUIRED_TAGS:
        if tag not in lookup: raise ValueError(f'Missing required AC tag: {tag}')
    for tag in OVERCURRENT_TAGS:
        f = lookup[tag]
        if (f.width, f.false_label, f.true_label) != (1, 'OK', 'Overcurrent'): raise ValueError('Unsupported overcurrent polarity')
    f = lookup[RAM_TAG]
    if (f.width, f.false_label, f.true_label) != (1, 'Backwards', 'Forwards'): raise ValueError('Unsupported ram polarity')
    return fields


def decode_housekeeping_payload(payload, fields=None):
    """Decode only the 29 source-requested fields, not trailing table-only fields."""
    values = decode_payload(payload, definition_fields() if fields is None else fields, REQUIRED_TAGS)
    result = {name: values[tag]['engineering'] for name, tag in TEMPERATURE_TAGS.items()}
    result['temp_barrel'] = np.array([values[tag]['engineering'] for tag in BARREL_TAGS], np.float32)
    result['temp_pedestal'] = np.array([values[tag]['engineering'] for tag in PEDESTAL_TAGS], np.float32)
    result['overcurrent'] = np.array([bool(values[tag]['raw']) for tag in OVERCURRENT_TAGS])
    result['flight_direction'] = 'F' if values[RAM_TAG]['raw'] else 'B'
    result['engineering_values'] = np.array([values[tag]['engineering'] for tag in REQUIRED_TAGS], float)
    return result


def read_housekeeping(path):
    """Read native TL0 directory/header-verified HK packets with AC conversions.

    Offsets are accumulated table widths; packet and directory CRC are not certified.
    Malformed required fields fail closed. The complete table is longer than the
    historical packet, so unsupported trailing control-program fields are not read.
    """
    fields = definition_fields(); directory, info = read_directory(path)
    rows = np.flatnonzero(directory['packet_type'] == 4)
    clock = directory['seconds'][rows]*1000+directory['centisecond'][rows]*10
    rows = rows[np.argsort(clock, kind='stable')]
    decoded = []
    with Path(path).open('rb') as stream:
        for row in rows:
            length = int(directory['packet_length'][row])-10
            stream.seek(int(directory['file_offset'][row])+10); payload = stream.read(length)
            if len(payload) != length: raise ValueError('Truncated housekeeping payload')
            decoded.append(decode_housekeeping_payload(payload, fields))
    output = {}
    for name in (*TEMPERATURE_NAMES, 'overcurrent', 'flight_direction', 'engineering_values'):
        dtype = bool if name == 'overcurrent' else 'U1' if name == 'flight_direction' else np.float32 if name.startswith('temp_') else float
        shape = (0, 4) if name in ('temp_barrel', 'temp_pedestal', 'overcurrent') else (0, len(REQUIRED_TAGS)) if name == 'engineering_values' else (0,)
        output[name] = np.asarray([d[name] for d in decoded], dtype=dtype) if decoded else np.empty(shape, dtype=dtype)
    output.update(gps_seconds=directory['seconds'][rows], centisecond=directory['centisecond'][rows], file_offset=directory['file_offset'][rows], directory_index=rows)
    output['packet_time'] = output['gps_seconds']+output['centisecond']/100.
    output['definition_sha256'] = DEFINITION_SHA256
    output['directory_info'] = info
    return output


def sample_housekeeping(housekeeping, science_time, *, max_age_s=90., max_gap_s=90.):
    """Select earliest HK >= (integer science seconds - 1, 0 ms), as l0_file.F.

    coverage/engineering_known mean a source selection exists. Safety gates remain
    separate: age_seconds is FORWARD delay from the source query to selected HK;
    gap_seconds is its preceding interval (next interval for the first packet).
    Missing selection never clamps to a boundary packet. Unknown overcurrent's
    bool storage is False but MUST be used with overcurrent_known, never alone.
    """
    if max_age_s < 0 or max_gap_s < 0: raise ValueError('Negative housekeeping limit')
    time = np.asarray(science_time, float)
    if time.ndim != 1: raise ValueError('Science times must be one-dimensional')
    sec = np.asarray(housekeeping['gps_seconds'], np.int64); cs = np.asarray(housekeeping['centisecond'], np.int64)
    clock = sec*1000+cs*10
    if len(clock) and np.any(np.diff(clock) < 0): raise ValueError('Housekeeping times must be sorted')
    finite = np.isfinite(time); integer = np.zeros(len(time), np.int64); integer[finite] = np.floor(time[finite]).astype(np.int64)
    directory = dict(packet_type=np.full(len(sec), 4), seconds=sec, centisecond=cs)
    selected, coverage = select_housekeeping(directory, integer)
    coverage &= finite; selected[~coverage] = -1
    output = {}
    for name in TEMPERATURE_NAMES:
        values = np.asarray(housekeeping[name]); target = np.full((len(time),)+values.shape[1:], np.nan, np.float32)
        target[coverage] = values[selected[coverage]]; output[name] = target
    output['overcurrent'] = np.zeros((len(time), 4), bool)
    output['overcurrent'][coverage] = housekeeping['overcurrent'][selected[coverage]]
    output['flight_direction'] = np.full(len(time), '?', dtype='U1')
    output['flight_direction'][coverage] = housekeeping['flight_direction'][selected[coverage]]
    age = np.full(len(time), np.inf); gap = np.full(len(time), np.inf)
    age[coverage] = (clock[selected[coverage]]-(integer[coverage]-1)*1000)/1000.
    intervals = np.diff(clock)/1000.
    if len(intervals): gap[coverage] = intervals[np.maximum(selected[coverage]-1, 0)]
    source_index = np.full(len(time), -1, np.int64)
    source_index[coverage] = np.asarray(housekeeping.get('directory_index', np.arange(len(sec))))[selected[coverage]]
    output.update(housekeeping_index=selected, source_directory_index=source_index, coverage=coverage, engineering_known=coverage.copy(), overcurrent_known=coverage.copy(), ram_known=coverage.copy(), age_seconds=age, gap_seconds=gap, fresh=coverage & (age >= 0) & (age <= max_age_s), gap_ok=coverage & (gap <= max_gap_s))
    return output
