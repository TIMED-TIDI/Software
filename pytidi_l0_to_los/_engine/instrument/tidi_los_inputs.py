#!/usr/bin/env python3
"""Target-day configuration and L0 inputs needed to construct a TIDI LOS file."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

SPECTRAL_FIELD_IDS = np.asarray([405, 45, 135, 225, 315], dtype=np.int16)
LOS_RECORD_FIELD_IDS = np.asarray([315, 225, 135, 45, 405], dtype=np.int16)
FIELD_PIXEL_LIMITS = np.asarray([[195, 298], [299, 424], [425, 520], [521, 602], [603, 704]], dtype=np.int16)
TARGET_BIN_TABLE_GAINS = {13003: 10, 13002: 40}
SUPPORTED_FIELD_SIZE = ((FIELD_PIXEL_LIMITS[:, 1]-FIELD_PIXEL_LIMITS[:, 0]+1)//2).astype(int)


@dataclass(frozen=True)
class BinningTable:
    table_id: int
    initial_pixel: np.ndarray
    final_pixel: np.ndarray
    gain_values: np.ndarray
    field_size: np.ndarray


def target_binning_table(table_id: int) -> BinningTable:
    """Return one of the two binning tables used by the 2009-001 LOS file."""

    if table_id not in TARGET_BIN_TABLE_GAINS: raise KeyError(f"unsupported target-day binning table {table_id}")
    initial = np.full((75, 5), -99, dtype=np.int32)
    final = np.full((75, 5), -99, dtype=np.int32)
    gains = np.full((75, 5), -99, dtype=np.int32)
    sizes = ((FIELD_PIXEL_LIMITS[:, 1] - FIELD_PIXEL_LIMITS[:, 0] + 1) // 2).astype(np.int32)
    for field, ((first, _), size) in enumerate(zip(FIELD_PIXEL_LIMITS, sizes)):
        initial[:size, field] = first + 2 * np.arange(size)
        final[:size, field] = initial[:size, field] + 1
        gains[:size, field] = TARGET_BIN_TABLE_GAINS[table_id]
    return BinningTable(table_id, initial, final, gains, sizes)


def validate_binning_table(table: BinningTable, cpf_gains: np.ndarray) -> int:
    """Validate the fixed 255-channel layout currently supported by calibration."""
    sizes = np.asarray(table.field_size)
    if sizes.shape != (5,) or not np.array_equal(sizes, SUPPORTED_FIELD_SIZE): raise ValueError(f'bin table {table.table_id}: unsupported field sizes')
    if any(np.asarray(value).ndim != 2 or np.asarray(value).shape[0] < max(sizes) or np.asarray(value).shape[1] != 5
           for value in (table.initial_pixel, table.final_pixel, table.gain_values)):
        raise ValueError(f'bin table {table.table_id}: incompatible bin array shape')
    gains = []
    for field, (first, _) in enumerate(FIELD_PIXEL_LIMITS):
        size = int(sizes[field]); expected = int(first)+2*np.arange(size)
        if not np.array_equal(table.initial_pixel[:size, field], expected) or not np.array_equal(table.final_pixel[:size, field], expected+1):
            raise ValueError(f'bin table {table.table_id}: unsupported pixel layout in field {field}')
        gains.extend(np.asarray(table.gain_values[:size, field], float))
    if not np.all(np.isfinite(gains)) or np.any(np.asarray(gains) <= 0) or not np.allclose(gains, gains[0], rtol=0, atol=0):
        raise ValueError(f'bin table {table.table_id}: nonuniform or invalid gain')
    matches = np.flatnonzero(np.isclose(np.asarray(cpf_gains, float), gains[0], rtol=1e-8, atol=0))
    if len(matches) != 1: raise ValueError(f'bin table {table.table_id}: gain absent or ambiguous in CPF')
    return int(matches[0])


def sample_housekeeping(housekeeping: dict[str, np.ndarray], science_time: np.ndarray, *, max_age_s: float = 90.0,
                        max_gap_s: float = 90.0) -> dict[str, np.ndarray]:
    """Associate science times with the latest effective housekeeping sample.

    Type-4 packets are one-minute collection blocks. The reader records each
    channel's empirically validated effective time 58 seconds before the packet
    header time. Boundary values are retained for diagnostics, while coverage,
    freshness, and interval flags mark them as unsuitable for candidate quality.
    """

    time = np.asarray(science_time, dtype=float)
    effective = np.asarray(housekeeping['effective_time'], float)
    if len(effective) and (not np.all(np.isfinite(effective)) or not np.all(np.diff(effective) > 0)):
        raise ValueError('invalid housekeeping effective times')
    indices = np.searchsorted(effective, time, side='right')-1
    coverage = (indices >= 0) & (time <= effective[-1]) if len(effective) else np.zeros(len(time), bool)
    indices = np.clip(indices, 0, len(effective)-1) if len(effective) else np.full(len(time), -1, int)
    names = (
        "temp_ccd", "temp_preamp", "temp_window", "temp_fw_hsg", "temp_etl_leaf", "temp_etl_post",
        "temp_etl_rod", "temp_base", "temp_pwr_sup", "temp_processor", "temp_1553", "temp_barrel", "temp_pedestal",
    )
    output = {name: housekeeping[name][indices] if len(effective) else np.full(len(time), np.nan) for name in names}
    output["housekeeping_index"] = indices
    age = time-effective[indices] if len(effective) else np.full(len(time), np.inf)
    gap = np.diff(effective) if len(effective) > 1 else np.asarray([])
    local_gap = gap[np.minimum(indices, len(gap)-1)] if len(gap) else np.full(len(time), np.inf)
    output['coverage'] = coverage
    output['age_seconds'] = age
    output['gap_seconds'] = local_gap
    output['fresh'] = coverage & (age >= 0) & (age <= max_age_s)
    output['gap_ok'] = local_gap <= max_gap_s
    return output


def housekeeping_to_los_records(sampled: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Expand per-spectrum housekeeping into target-day LOS record order."""

    n_spectra = len(sampled["temp_ccd"])
    common = (
        "temp_ccd", "temp_preamp", "temp_window", "temp_fw_hsg", "temp_etl_leaf", "temp_etl_post",
        "temp_etl_rod", "temp_base", "temp_pwr_sup", "temp_processor", "temp_1553",
    )
    output = {name: np.repeat(sampled[name], 5) for name in common}
    sensor_for_record = np.asarray([3, 2, 1, 0], dtype=np.int8)
    for name in ("temp_barrel", "temp_pedestal"):
        values = np.full((n_spectra, 5), -99.0)
        values[:, :4] = sampled[name][:, sensor_for_record]
        output[name] = values.ravel()
    return output
