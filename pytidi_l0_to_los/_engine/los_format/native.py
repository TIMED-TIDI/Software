"""Native TL0 enrichment for the official LOS storage contract (no LOS reads)."""
from __future__ import annotations

import numpy as np

FIELDS = ((405, 52), (45, 63), (135, 48), (225, 41), (315, 51))
TEMPERATURES = ('temp_ccd', 'temp_preamp', 'temp_window', 'temp_fw_hsg', 'temp_etl_leaf', 'temp_etl_post', 'temp_etl_rod', 'temp_base', 'temp_pwr_sup', 'temp_processor', 'temp_1553', 'temp_barrel', 'temp_pedestal')


def packet_order(fields):
    """Unique native packets in first-appearance order, matching spec_index."""
    packets = np.asarray(fields['packet_index'])
    if packets.ndim != 1 or not np.issubdtype(packets.dtype, np.integer): raise ValueError('packet_index must be a one-dimensional integer array')
    return np.asarray(list(dict.fromkeys(map(int, packets))), dtype=int)


def enrich(fields, tl0_path):
    """Return (official-name arrays, field provenance); never mutate input rows.

    The caller installs the isolated v2 code directory on sys.path. Native
    packet indices are zero-based; binning_id and table_index are one-based.
    Unknown bin tables fail closed because their channel layout is unverified.
    """
    from tidi_geometry import corrected_elevation
    from tidi_los_inputs import sample_housekeeping, target_binning_table
    from tidi_tl0_reader import TL0FormatError, read_housekeeping, read_science

    science = read_science(tl0_path)
    packets = np.asarray(fields['packet_index'], int)
    unique = packet_order(fields)
    if np.any((packets < 0) | (packets >= len(science['gps_seconds']))): raise IndexError('packet index outside native TL0')
    for name, native in (('time', science['gps_seconds'][packets]), ('ms_time', science['centisecond'][packets]*10)):
        if name in fields and not np.array_equal(np.asarray(fields[name]), native): raise ValueError(f'{name}: saved rows disagree with native packet keys')
    telescopes = np.asarray(fields['tel_id'], int)
    if telescopes.shape != packets.shape or not np.all(np.isin(telescopes, [45, 135, 225, 315, 405])): raise ValueError('invalid telescope rows')
    out, provenance = {}, {}

    def save(name, value, source):
        out[name] = np.asarray(value)
        provenance[name] = {'source': source, 'method': 'native TL0; no official LOS observations'}

    for name, source in (('fw_error', 'filter_wheel_error'), ('fw1_pos_error', 'fw1_position_error'), ('fw2_pos_error', 'fw2_position_error'), ('in_saa', 'in_saa')):
        save(name, np.where(science[source][packets], b'T', b'F').astype('S1')[:, None], f'TL0 science state: {source}')
    save('table_index', science['exposure_count'][packets].astype(np.int32)+1, 'store_l0_data.F: exposurecount + 1')
    table_ids = list(dict.fromkeys(map(int, science['binning_table_id'][unique])))
    if len(table_ids) > 10: raise ValueError('official nb=10 bin-table capacity exceeded')
    out['bin_table_id'] = np.full(10, -99, np.int32)
    for name in ('initial_pixel', 'final_pixel', 'gain_values'): out[name] = np.full((10, 75, 5), -99, np.int32)
    out['field_size'] = np.full((10, 5), -1, np.int32)
    for slot, table_id in enumerate(table_ids):
        table = target_binning_table(table_id)
        out['bin_table_id'][slot] = table_id
        for name in ('initial_pixel', 'final_pixel', 'gain_values', 'field_size'): out[name][slot] = getattr(table, name)
    for name in ('bin_table_id', 'initial_pixel', 'final_pixel', 'gain_values', 'field_size'):
        provenance[name] = {'source': 'target_binning_table; native first-appearance table order', 'method': 'unused nb slots carry official missing values'}
    slots = {table_id: slot+1 for slot, table_id in enumerate(table_ids)}
    save('binning_id', np.asarray([slots[int(value)] for value in science['binning_table_id'][packets]], np.int32), 'one-based slot in bin_table_id, not numeric table identifier')
    elevation = np.full(len(packets), -99., np.float32)
    for row, (packet, telescope) in enumerate(zip(packets, telescopes)):
        if telescope == 405: continue
        ispec = telescope//90+2
        elevation[row] = corrected_elevation(float(science['telescope_elevation_degrees'][packet, 5-ispec]), ispec)
    save('elevation', elevation, 'get_tp_sc_pos.F compensation of store_l0_data.F elevation; retrieve.F passes LOS_REC.elevation by reference')
    raw = science['counts'][unique, ::-1].astype(np.int32)+1
    start = 0
    for telescope, size in FIELDS:
        save(f'rawspec{telescope:03}', raw[:, start:start+size].astype(np.int16), 'native 255-channel vector reversed, +1 operational storage offset; first-appearance packet rows')
        start += size
    times = science['gps_seconds'][packets]+science['centisecond'][packets]/100.
    try: hk = sample_housekeeping(read_housekeeping(tl0_path), times)
    except TL0FormatError as error:
        if 'no 302-byte type-4 housekeeping records found' not in str(error): raise
        hk = None
    for name in TEMPERATURES:
        missing = -999. if name in ('temp_ccd', 'temp_preamp', 'temp_window') else -99.
        values = np.full(len(packets), missing, np.float32)
        if hk is not None:
            valid = hk['coverage'] & hk['fresh'] & hk['gap_ok']
            source = np.asarray(hk[name])
            if name in ('temp_barrel', 'temp_pedestal'):
                valid &= telescopes != 405
                source = source[np.arange(len(packets)), np.clip(telescopes//90, 0, 3)]
            valid &= np.isfinite(source)
            values[valid] = source[valid]
        save(name, values, 'TL0 housekeeping latest effective sample; coverage/freshness/gap <=90s; unavailable values use official missing sentinel')
    return out, provenance



def pack_flags(mask):
    """Official channel 1 -> bit 0 of signed int16 word 1, five words/FOV."""
    mask = np.asarray(mask, bool)
    if mask.ndim != 2 or mask.shape[1] > 80: raise ValueError('expected at most 80 channels per FOV')
    words = np.zeros((len(mask), 5), np.uint16)
    for channel in range(mask.shape[1]): words[:, channel//16] |= mask[:, channel].astype(np.uint16) << (channel % 16)
    return words.view(np.int16)

def enrich_spectra(fields, tl0_path, ancillary, *, chunk_size=256, progress=None):
    """Reconstruct saved-input calibrated diagnostics without fitting any LOS.

    Reuses the isolated v2 calibration and channel masks. These spectra include
    the native calibration field but generate no calibration products. Missing
    direction/background/calibration support yields explicit missing arrays.
    """
    from tidi_calibration import calibrate_spectra, fit_background_model, read_calibration_parameters, read_cross_talk_matrices
    from tidi_channel_quality import derive_channel_mask, seam_mask
    from tidi_los_inputs import target_binning_table, validate_binning_table
    from tidi_tl0_reader import read_science

    if chunk_size < 1: raise ValueError('chunk_size must be positive')
    science = read_science(tl0_path)
    selected = packet_order(fields)
    if np.any((selected < 0) | (selected >= len(science['gps_seconds']))): raise IndexError('packet index outside native TL0')
    calibration = read_calibration_parameters(ancillary.cpf)
    tables = {int(value): target_binning_table(int(value)) for value in np.unique(science['binning_table_id'][selected])}
    for table in tables.values(): validate_binning_table(table, calibration.gain)
    background = fit_background_model(ancillary.bgd, calibration, shape_path=ancillary.shp)
    xtk = read_cross_talk_matrices([ancillary.xtk[key] for key in sorted(ancillary.xtk)], required_configs=())
    wheel_fwc = {(8, 1): 3, (4, 1): 4, (5, 1): 5, (7, 1): 6}
    cpf_wheels = set(map(tuple, calibration.fw_combination))
    direction = {}
    row_directions = np.asarray(fields.get('flight_direction', np.full(len(fields['packet_index']), '?')))
    for packet, value in zip(fields['packet_index'], row_directions):
        value = np.asarray(value).tobytes().decode().strip('\x00') if isinstance(value, (bytes, np.bytes_)) else str(value)
        old = direction.setdefault(int(packet), value)
        if old != value: raise ValueError('inconsistent flight direction within native packet')
    spectrum = np.full((len(selected), 255), -99999., np.float32)
    variance = np.full((len(selected), 255), np.float32(-9e12), np.float32)
    all_cosmic = np.zeros((len(selected), 255), bool)
    all_saturation = np.zeros_like(all_cosmic)
    mask_known = np.zeros(len(selected), bool)
    eligible = []
    for row, packet in enumerate(selected):
        wheels = (int(science['fw1_position'][packet]), int(science['fw2_position'][packet]))
        fwc = wheel_fwc.get(wheels)
        if fwc in xtk and wheels in cpf_wheels and science['integration_time_s'][packet] > 0 and direction[int(packet)] in ('F', 'B'): eligible.append(row)
    for start in range(0, len(eligible), chunk_size):
        rows = np.asarray(eligible[start:start+chunk_size], int)
        packets = selected[rows]
        contaminated, cosmic, saturation = derive_channel_mask(science, packets, calibration, background, tables, True, True)
        all_cosmic[rows], all_saturation[rows], mask_known[rows] = cosmic, saturation, True
        times = science['gps_seconds'][packets]+science['centisecond'][packets]/100.
        result = calibrate_spectra(science['counts'][packets, ::-1].astype(np.int32)+1, times,
                                  science['integration_time_s'][packets], science['binning_table_id'][packets],
                                  science['fw1_position'][packets], science['fw2_position'][packets], calibration, background, xtk,
                                  scan_table_id=science['scan_table_id'][packets], binning_tables=tables, wheel_xtk_mapping=wheel_fwc,
                                  apply_cpf_norm=False, sensitivity_index='source_fwc', variance_scaling='s0704',
                                  contamination_mask=cosmic, source_photon_counts=True)
        for local, (row, packet) in enumerate(zip(rows, packets)):
            if result.background_status is not None and result.background_status[local] != 1: continue
            spec = np.asarray(result.spectrum[local]).copy()
            var = np.asarray(result.variance[local]).copy()
            fwc = wheel_fwc[int(science['fw1_position'][packet]), int(science['fw2_position'][packet])]
            offset = 0
            for telescope, size in FIELDS:
                mask = contaminated[local, offset:offset+size].copy()
                if telescope != 405: mask |= seam_mask(fwc, telescope, direction[int(packet)])[:size]
                var[offset:offset+size][mask] = 1e12
                offset += size
            valid = np.isfinite(spec) & np.isfinite(var) & (var >= 0)
            spectrum[row, valid] = spec[valid]
            variance[row, valid] = var[valid]
        if progress is not None and (start//chunk_size % 20 == 0 or start+chunk_size >= len(eligible)): progress(min(start+chunk_size, len(eligible)), len(eligible))
    out, provenance = {}, {}
    start = 0
    for telescope, size in FIELDS:
        for prefix, values in (('spec', spectrum), ('vspec', variance)):
            name = f'{prefix}{telescope:03}'
            out[name] = values[:, start:start+size]
            provenance[name] = {'source': 'native TL0 + existing CPF/BGD/SHP/XTK; v2 calibrate_spectra',
                                'method': 'no retrieval rerun; source FWC sensitivity, S0704 variance, cosmic interpolation and cosmic/saturation/seam high-variance masks; unsupported or non-success background rows missing'}
        start += size
    packet_rows = {int(packet): row for row, packet in enumerate(selected)}
    offsets = {}; offset = 0
    for telescope, size in FIELDS:
        offsets[telescope] = (offset, size); offset += size
    for name, flags in (('cr_contam', all_cosmic), ('sat_flag', all_saturation)):
        packed = np.zeros((len(fields['packet_index']), 5), np.int16)
        unavailable = []
        for row, (packet, telescope) in enumerate(zip(fields['packet_index'], fields['tel_id'])):
            source = packet_rows[int(packet)]
            if not mask_known[source]:
                unavailable.append(row)
                continue
            offset, size = offsets[int(telescope)]
            packed[row] = pack_flags(flags[source:source+1, offset:offset+size])[0]
        out[name] = packed
        provenance[name] = {'source': 'native v2 derive_channel_mask; retrieve.F bit packing', 'method': 'channel 1 is bit 0 of signed16 word1; unsupported packets official missing 0 (ambiguous with clean); unavailable_row_indices identifies these exact zero-based output rows', 'unavailable_row_indices': unavailable}
    return out, provenance
