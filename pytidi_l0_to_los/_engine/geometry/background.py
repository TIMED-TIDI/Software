"""Native average-dark metadata; source average precedes edge adjustments."""
from __future__ import annotations

import numpy as np

MISSING = np.float32(-9999.)


def source_average(background, gain_index, result):
    """Mean of 255 pre-adjustment model counts, as REMOVE_BACKGROUND line949.

    removed_counts includes the later edge adjustment and is deliberately unused.
    Source REAL*4 per-bin values are summed in REAL*8, then stored as REAL*4.
    Source status6 still computes the SHP mean; export it as documented fallback.
    """
    gain_index = np.asarray(gain_index, int)
    out = np.full(len(gain_index), MISSING, np.float32)
    for row, gain in enumerate(gain_index):
        if result.status[row] not in (1, 6): continue
        mean, kernel = background.mean[int(gain)+1], background.kernel[int(gain)+1]
        if mean.shape != (255,) or kernel.shape != (len(result.coefficients[row]), 255): raise ValueError('expected 255-channel SHP basis')
        counts = mean.astype(np.float32) + (result.coefficients[row] @ kernel).astype(np.float32)
        if np.all(np.isfinite(counts)) and np.all(abs(counts) <= 4096): out[row] = np.mean(counts, dtype=np.float64)
    return out


def enrich_background(fields, tl0_path, ancillary, *, science_day=2009001, chunk_size=256, progress=None):
    """Return (extras, provenance, availability) in unchanged supplied row order.

    Caller selects the isolated v2 code path. Uses existing CPF/BGD/SHP only;
    no official LOS reads, calibration generation, fitting winds or quality edits.
    """
    from tidi_calibration import fit_background_model, gain_indices, read_calibration_parameters
    from tidi_los_inputs import target_binning_table
    from tidi_tl0_reader import read_science
    from los_format.native import packet_order

    if chunk_size < 1: raise ValueError('chunk_size must be positive')
    science = read_science(tl0_path)
    packets = np.asarray(fields['packet_index'], int)
    selected = packet_order(fields)
    if np.any((packets < 0) | (packets >= len(science['gps_seconds']))): raise IndexError('packet index outside native TL0')
    for name, native in (('time', science['gps_seconds'][packets]), ('ms_time', science['centisecond'][packets]*10)):
        if name in fields and not np.array_equal(fields[name], native): raise ValueError(f'{name}: native packet keys disagree')
    calibration = read_calibration_parameters(ancillary.cpf)
    background = fit_background_model(ancillary.bgd, calibration, shape_path=ancillary.shp)
    tables = {int(value): target_binning_table(int(value)) for value in np.unique(science['binning_table_id'][selected])}
    gains = gain_indices(science['binning_table_id'][selected], calibration, tables)
    values = np.full(len(selected), MISSING, np.float32)
    fallback = np.zeros(len(selected), bool)
    for start in range(0, len(selected), chunk_size):
        rows = np.arange(start, min(start+chunk_size, len(selected)))
        rows = rows[science['integration_time_s'][selected[rows]] > 0]
        if not len(rows): continue
        native = selected[rows]
        result = background.evaluate(science['gps_seconds'][native]+science['centisecond'][native]/100., gains[rows],
                                     science['integration_time_s'][native], science['fw1_position'][native],
                                     science['fw2_position'][native], science['scan_table_id'][native],
                                     science['counts'][native, ::-1].astype(np.int32)+1)
        values[rows] = source_average(background, gains[rows], result)
        fallback[rows] = result.status == 6
        if progress is not None and (start//chunk_size % 20 == 0 or start+chunk_size >= len(selected)): progress(min(start+chunk_size, len(selected)), len(selected))
    lookup = {int(packet): value for packet, value in zip(selected, values)}
    fallback_lookup = {int(packet): value for packet, value in zip(selected, fallback)}
    out = np.asarray([lookup[int(packet)] for packet in packets], np.float32)
    boundary = np.asarray(fields['ut_date']) != science_day
    out[boundary] = MISSING
    fallback_rows = np.asarray([fallback_lookup[int(packet)] for packet in packets]) & (out != MISSING)
    provenance = {'ave_dark': {'source': 'native TL0 + supplied CPF/BGD/SHP; REMOVE_BACKGROUND.F:934-949',
                               'method': '255-bin pre-edge model average in counts; excludes unusual-state polynomial and edge adjustment; status6 uses supplied SHP mean and is identified in availability; invalid model, overflow or outside science-day missing'}}
    availability = {'available_rows': int(np.sum(out != MISSING)), 'missing_rows': int(np.sum(out == MISSING)),
                    'boundary_rows_missing': int(np.sum(boundary)), 'science_day': science_day,
                    'fallback_rows': int(np.sum(fallback_rows)), 'fallback_row_indices': np.flatnonzero(fallback_rows).tolist(),
                    'unavailable_row_indices': np.flatnonzero(out == MISSING).tolist()}
    return {'ave_dark': out}, provenance, availability
