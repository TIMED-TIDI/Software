#!/usr/bin/env python3
"""Target-day TIDI spectral calibration components.

The implemented path is deliberately limited to operations supported by the
available CPF and BGD files. Cross-talk removal accepts the operational matrix
when available; silently substituting an identity matrix is never allowed.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import re

import numpy as np
from scipy.io import netcdf_file

from tidi_los_inputs import SPECTRAL_FIELD_IDS, target_binning_table

N_CHANNELS = 255
FIELD_SIZES = np.asarray([52, 63, 48, 41, 51], dtype=np.int16)
FIELD_STARTS = np.cumsum(np.r_[0, FIELD_SIZES])


@dataclass(frozen=True)
class CalibrationParameters:
    gain: np.ndarray
    bias: np.ndarray
    dark: np.ndarray
    norm: np.ndarray
    sensitivity: np.ndarray
    fw_combination: np.ndarray


@dataclass(frozen=True)
class BackgroundModel:
    time_by_gain: dict[int, np.ndarray]
    coefficient_by_gain: dict[int, np.ndarray]
    shape_by_gain: dict[int, np.ndarray]
    order: int
    basis_includes_intercept: bool = False

    def rate(self, time: np.ndarray, gain_index: np.ndarray) -> np.ndarray:
        """Return bias-free background count rate in telemetry channel order."""

        time = np.asarray(time, dtype=float)
        gain_index = np.asarray(gain_index, dtype=int)
        output = np.empty((len(time), N_CHANNELS), dtype=float)
        for index in np.unique(gain_index):
            rows = np.flatnonzero(gain_index == index)
            source_time = self.time_by_gain[int(index)]
            source_coef = self.coefficient_by_gain[int(index)]
            upper = np.searchsorted(source_time, time[rows])
            lower = np.clip(upper - 1, 0, len(source_time) - 1)
            upper = np.clip(upper, 0, len(source_time) - 1)
            t0, t1 = source_time[lower], source_time[upper]
            weight = np.divide(time[rows] - t0, t1 - t0, out=np.zeros(len(rows)), where=t1 != t0)
            weight = np.clip(weight, 0.0, 1.0)
            coef = source_coef[lower] * (1.0 - weight[:, None]) + source_coef[upper] * weight[:, None]
            basis = coef if self.basis_includes_intercept else np.c_[np.ones(len(rows)), coef]
            output[rows] = basis @ self.shape_by_gain[int(index)]
        return output


@dataclass(frozen=True)
class CalibratedSpectra:
    spectrum: np.ndarray
    variance: np.ndarray
    background_rate: np.ndarray
    gain_index: np.ndarray
    cpf_config: np.ndarray
    cross_talk_config: np.ndarray
    cross_talk_applied: bool
    background_status: np.ndarray | None = None
    removed_background_counts: np.ndarray | None = None


@dataclass(frozen=True)
class ShiftCalibration:
    """Decoded legacy ASCII input used to generate one XTK model.

    The archive does not document names for every positional scalar, so the
    uninterpreted values are retained rather than assigned speculative physical
    meanings. Fields repeated in the filename and the two numeric data blocks
    are decoded explicitly.
    """

    measurement_date: int
    filter_wheel_config: int
    field_azimuth: int
    initial_date: int
    final_date: int
    header_values: np.ndarray
    header_terms: np.ndarray
    profile_channel: np.ndarray
    profile: np.ndarray
    profile_terms: np.ndarray
    channel: np.ndarray
    channel_terms: np.ndarray


def read_calibration_parameters(path: str | Path) -> CalibrationParameters:
    """Read the CPF arrays used by target-day spectral calibration."""

    with netcdf_file(path, "r", mmap=False) as dataset:
        gain = np.asarray(dataset.variables["gain"][:], dtype=float)
        bias = np.asarray(dataset.variables["bias"][:, 0], dtype=float)
        dark = np.asarray(dataset.variables["dark"][:, :, 0, :], dtype=float)
        norm = np.asarray(dataset.variables["norm"][:, :, :, 0, :], dtype=float)
        sensitivity = np.asarray(dataset.variables["sens"][:, :, 0], dtype=float)
        fw_combination = np.asarray(dataset.variables["fw_comb"][:], dtype=np.int16)
    if np.any(dark): raise ValueError("target calibration expects the supplied CPF dark arrays to be zero")
    return CalibrationParameters(gain, bias, dark, norm, sensitivity, fw_combination)


def read_cross_talk_matrices(paths: list[str | Path], required_configs: tuple[int, ...] = (3, 4, 5, 6)) -> dict[int, np.ndarray]:
    """Read operational XTK removal matrices keyed by F03--F06 number."""

    output = {}
    for path_value in paths:
        path = Path(path_value)
        match = re.search(r"_F(\d{2})_", path.name, flags=re.IGNORECASE)
        if not match: raise ValueError(f"cannot identify cross-talk configuration from {path.name}")
        key = int(match.group(1))
        if key in output: raise ValueError(f'duplicate XTK configuration {key}')
        with netcdf_file(path, "r", mmap=False) as dataset:
            matrix = np.asarray(dataset.variables["norm_matrix"][:], dtype=float)
        if matrix.shape != (N_CHANNELS, N_CHANNELS): raise ValueError(f"{path.name} norm_matrix has shape {matrix.shape}")
        if not np.all(np.isfinite(matrix)): raise ValueError(f'{path.name} contains nonfinite XTK values')
        output[key] = matrix
    missing = set(required_configs) - output.keys()
    if missing: raise ValueError(f"missing target-day cross-talk configurations: {sorted(missing)}")
    return output


def read_shift_calibration(path_value: str | Path) -> ShiftCalibration:
    """Decode a 317-line ``TIDI_shift_*.dat`` XTK-generation input.

    The layout is six header lines, an inclusive channel-profile block, then
    255 per-channel rows. Filename/header agreement and all row indices are
    checked so malformed or mismatched calibration inputs fail loudly.
    """

    path = Path(path_value)
    match = re.fullmatch(r"TIDI_shift_(\d{7})_(\d{7})_(\d{3})_FWC(\d+)_D\d+\.dat", path.name, flags=re.IGNORECASE)
    if not match: raise ValueError(f"unrecognized TIDI shift-calibration filename: {path.name}")
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    if len(rows) < 7: raise ValueError(f"{path.name} is truncated")
    if tuple(map(len, rows[:6])) != (10, 4, 4, 4, 4, 2): raise ValueError(f"{path.name} has an unexpected header layout")
    header = np.asarray(rows[0], dtype=float)
    start, stop = int(rows[2][0]), int(rows[2][1]); profile_count = stop - start + 1
    if profile_count <= 0 or len(rows) != 6 + profile_count + N_CHANNELS: raise ValueError(f"{path.name} has inconsistent profile bounds")
    profile_rows = np.asarray(rows[6:6 + profile_count], dtype=float)
    channel_rows = np.asarray(rows[6 + profile_count:], dtype=float)
    if not np.array_equal(profile_rows[:, 0].astype(int), np.arange(start, stop + 1)): raise ValueError(f"{path.name} profile indices are not contiguous")
    if not np.array_equal(channel_rows[:, 0].astype(int), np.arange(1, N_CHANNELS + 1)): raise ValueError(f"{path.name} channel indices are not 1--255")
    initial_date, final_date, azimuth, config = map(int, match.groups())
    expected = (config, azimuth, initial_date, final_date)
    actual = (int(header[5]), int(header[6]), int(header[8]), int(header[9]))
    if actual != expected: raise ValueError(f"{path.name} header identifiers {actual} do not match filename {expected}")
    header_terms = np.asarray([*map(float, rows[1]), *map(float, rows[2][2:]), *map(float, rows[3]), *map(float, rows[4]), *map(float, rows[5])])
    return ShiftCalibration(int(header[0]), config, azimuth, initial_date, final_date, header, header_terms,
                            profile_rows[:, 0].astype(np.int16), profile_rows[:, 1], profile_rows[:, 2:],
                            channel_rows[:, 0].astype(np.int16), channel_rows[:, 1:])


def fit_background_model(path: str | Path, calibration: CalibrationParameters, *, shape_path: str | Path | None = None,
                         require_status_zero: bool = True, method: str = 'source') -> BackgroundModel:
    """Read the operational SHP model or recover its shapes when unavailable.

    With ``shape_path``, the supplied mean and kernels are combined with each
    BGD record's integration-normalized basis before time interpolation. The
    fallback regresses bias-corrected BGD count rates on the stored amplitudes
    without using reference LOS spectra.
    """

    with netcdf_file(path, "r", mmap=False) as dataset:
        time = np.asarray(dataset.variables["time"][:], dtype=float) + np.asarray(dataset.variables["ms_time"][:], dtype=float) / 1000.0
        spectra = np.asarray(dataset.variables["spectra"][:], dtype=float)
        gain_number = np.asarray(dataset.variables["gain"][:], dtype=int)
        integration = np.asarray(dataset.variables["int_period"][:], dtype=float)
        status = np.asarray(dataset.variables["p_status"][:], dtype=int)
        cosmic_ray_count = np.asarray(dataset.variables["cr_cnt"][:], dtype=int)
        order = int(np.asarray(dataset.variables["norder"].data))
        coefficients = np.asarray(dataset.variables["coefs"][:, :order], dtype=float)
        shape_name = bytes(dataset.shapes_file).decode().strip()
    if shape_path is not None:
        shape_path = Path(shape_path)
        if shape_path.name != shape_name: raise ValueError(f"BGD requires {shape_name}, not {shape_path.name}")
        with netcdf_file(shape_path, "r", mmap=False) as dataset:
            shape_order = int(dataset.model_order)
            if shape_order != order: raise ValueError(f"BGD order {order} does not match SHP order {shape_order}")
            time_by_gain, coefficient_by_gain, shape_by_gain = {}, {}, {}
            for gain_number_value in np.unique(gain_number):
                gain_index = int(gain_number_value - 1)
                keep = gain_number == gain_number_value
                if require_status_zero: keep &= status == 0
                rows = np.flatnonzero(keep)
                mean = np.asarray(dataset.variables[f"bg0_G{gain_number_value}"][:], dtype=float)
                kernel = np.asarray(dataset.variables[f"bgKernal_G{gain_number_value}"][:], dtype=float)
                time_by_gain[gain_index] = time[rows]
                coefficient_by_gain[gain_index] = np.c_[np.ones(len(rows)), coefficients[rows]] / integration[rows, None]
                shape_by_gain[gain_index] = np.vstack([mean - calibration.bias[gain_index], kernel])
        legacy = BackgroundModel(time_by_gain, coefficient_by_gain, shape_by_gain, order, True)
        if method == 'legacy': return legacy
        if method != 'source': raise ValueError(f'unknown background method: {method}')
        if not require_status_zero: return legacy
        from tidi_s0702_background import S0702Background
        return S0702Background(path, shape_path, calibration.bias, calibration.gain, legacy)
    time_by_gain, coefficient_by_gain, shape_by_gain = {}, {}, {}
    for gain_number_value in np.unique(gain_number):
        gain_index = int(gain_number_value - 1)
        interpolation_keep = gain_number == gain_number_value
        if require_status_zero: interpolation_keep &= status == 0
        fit_keep = interpolation_keep & (cosmic_ray_count == 0)
        interpolation_rows, fit_rows = np.flatnonzero(interpolation_keep), np.flatnonzero(fit_keep)
        rate = (spectra[fit_rows] - 1.0 - calibration.bias[gain_index]) / integration[fit_rows, None]
        design = np.c_[np.ones(len(fit_rows)), coefficients[fit_rows]]
        shapes = np.linalg.lstsq(design, rate, rcond=None)[0]
        for _ in range(2):
            residual = rate - design @ shapes
            for channel in range(N_CHANNELS):
                center = np.median(residual[:, channel])
                sigma = 1.4826 * np.median(np.abs(residual[:, channel] - center))
                keep = np.abs(residual[:, channel] - center) <= 4.0 * max(sigma, np.finfo(float).eps)
                shapes[:, channel] = np.linalg.lstsq(design[keep], rate[keep, channel], rcond=None)[0]
        time_by_gain[gain_index] = time[interpolation_rows]
        coefficient_by_gain[gain_index] = coefficients[interpolation_rows]
        shape_by_gain[gain_index] = shapes
    return BackgroundModel(time_by_gain, coefficient_by_gain, shape_by_gain, order)


def gain_indices(table_id: np.ndarray, calibration: CalibrationParameters, binning_tables: dict | None = None) -> np.ndarray:
    physical_gain = np.asarray([(target_binning_table(int(value)) if binning_tables is None else binning_tables[int(value)]).gain_values[0, 0] for value in table_id])
    indices = np.asarray([np.flatnonzero(np.isclose(calibration.gain, value))[0] for value in physical_gain], dtype=np.int8)
    return indices


def filter_configurations(fw1: np.ndarray, fw2: np.ndarray, calibration: CalibrationParameters) -> np.ndarray:
    """Return zero-based CPF filter-configuration indices."""

    lookup = {tuple(pair): index for index, pair in enumerate(calibration.fw_combination)}
    try: return np.asarray([lookup[(int(a), int(b))] for a, b in zip(fw1, fw2)], dtype=np.int8)
    except KeyError as error: raise ValueError(f"filter-wheel combination is absent from CPF: {error.args[0]}") from error


def cross_talk_configurations(fw1: np.ndarray, fw2: np.ndarray, wheel_mapping: dict | None = None) -> np.ndarray:
    """Return target-day one-based cross-talk configuration numbers."""

    lookup = {(8, 1): 3, (4, 1): 4, (5, 1): 5, (7, 1): 6} if wheel_mapping is None else wheel_mapping
    try: return np.asarray([lookup[(int(a), int(b))] for a, b in zip(fw1, fw2)], dtype=np.int8)
    except KeyError as error: raise ValueError(f"no target-day cross-talk configuration for {error.args[0]}") from error


def _field_calibration_scale(config: np.ndarray, gain_index: np.ndarray, calibration: CalibrationParameters,
                             apply_cpf_norm: bool, norm_config: np.ndarray | None = None) -> np.ndarray:
    norm_config = config if norm_config is None else norm_config
    scale = np.empty((len(config), N_CHANNELS), dtype=float)
    for field, (start, stop) in enumerate(zip(FIELD_STARTS[:-1], FIELD_STARTS[1:])):
        size = stop - start
        normalization = calibration.norm[norm_config, gain_index, field, :size] if apply_cpf_norm else np.ones((len(config), size))
        normalization = np.where(normalization > 1e10, 1.0, normalization)
        if np.any(normalization <= 0): raise ValueError("nonpositive CPF normalization in an active spectral bin")
        scale[:, start:stop] = 1.0 / (calibration.sensitivity[config, field, None] * normalization)
    return scale


def calibrate_spectra(raw_spectral_order: np.ndarray, time: np.ndarray, integration: np.ndarray, table_id: np.ndarray,
                      fw1: np.ndarray, fw2: np.ndarray, calibration: CalibrationParameters, background: BackgroundModel,
                      cross_talk: dict[int, np.ndarray] | None = None, *, apply_cpf_norm: bool = False,
                      scan_table_id: np.ndarray | None = None, binning_tables: dict | None = None,
                      wheel_xtk_mapping: dict | None = None, sensitivity_index: str = "source_fwc", variance_scaling: str = "s0704",
                      contamination_mask: np.ndarray | None = None, source_photon_counts: bool = True) -> CalibratedSpectra:
    """Apply the available target-day raw-to-radiance calibration chain.

    ``raw_spectral_order`` uses the concatenated 405/45/135/225/315 LOS order
    and includes the operational +1 storage offset. XTK matrices use that same
    binned spectral order and are keyed by F03--F06 configuration. The legacy
    Python path optionally applies CPF per-channel ``norm`` at its original
    wheel-pair row. V2 defaults use S0704 FWC sensitivity indexing, omit norm,
    and reproduce the source variance gain²/(sens/sens) equation. Sensitivity
    indexing and variance scaling can be changed independently for ablations.
    INIT_FULL_VAR uses stored raw counts directly for photon variance; the
    signal normalization subtracts the storage offset in a separate operation.
    """

    raw = np.asarray(raw_spectral_order, dtype=float)
    if raw.ndim != 2 or raw.shape[1] != N_CHANNELS: raise ValueError(f"raw spectra must have shape (n, {N_CHANNELS})")
    time, integration, table_id = np.asarray(time, dtype=float), np.asarray(integration, dtype=float), np.asarray(table_id)
    gain_index = gain_indices(table_id, calibration, binning_tables)
    config = filter_configurations(fw1, fw2, calibration)
    if sensitivity_index not in ("source_fwc", "cpf_combination"): raise ValueError("unknown sensitivity indexing mode")
    if variance_scaling not in ("s0704", "radiance_squared"): raise ValueError("unknown variance scaling mode")
    cross_talk_config = cross_talk_configurations(fw1, fw2, wheel_xtk_mapping)
    background_status = None; removed_background_counts = None
    if hasattr(background, 'evaluate'):
        scan = np.zeros(len(raw), int) if scan_table_id is None else np.asarray(scan_table_id, int)
        result = background.evaluate(time, gain_index, integration, fw1, fw2, scan, raw)
        background_rate, background_status = result.rate, result.status
        removed_background_counts = result.removed_counts
    else:
        background_rate = background.rate(time, gain_index)[:, ::-1]
    signal_rate = (raw - 1.0 - calibration.bias[gain_index, None]) / integration[:, None] - background_rate
    electron_rate = signal_rate * calibration.gain[gain_index, None]
    photon_counts = raw - calibration.bias[gain_index, None] - (0.0 if source_photon_counts else 1.0)
    photon_variance = np.maximum(photon_counts, 0.0) * calibration.gain[gain_index, None] / integration[:, None] ** 2
    if contamination_mask is not None:
        mask = np.asarray(contamination_mask, bool)
        if mask.shape != electron_rate.shape: raise ValueError('contamination mask differs from spectra shape')
        channels = np.arange(N_CHANNELS)
        for row in range(len(mask)):
            if not np.any(mask[row]): continue
            clean = channels[~mask[row]]
            if not len(clean):
                electron_rate[row] = 0.0
                continue
            repaired = np.interp(channels[mask[row]], clean, electron_rate[row, clean])
            # The active Fortran uses its left neighbor when the right neighbor is MAXCHAN.
            positions = channels[mask[row]]
            right = np.searchsorted(clean, positions)
            edge = (right > 0) & (right == len(clean)-1) & (clean[-1] == N_CHANNELS-1)
            if np.any(edge):
                left = np.searchsorted(clean, positions[edge])-1
                repaired[edge] = electron_rate[row, clean[left]]
            electron_rate[row, mask[row]] = repaired
    cross_talk_applied = cross_talk is not None
    if cross_talk is not None:
        corrected, corrected_variance = np.empty_like(electron_rate), np.empty_like(photon_variance)
        for cross_talk_index in np.unique(cross_talk_config):
            matrix = np.asarray(cross_talk[int(cross_talk_index)], dtype=float)
            if matrix.shape != (N_CHANNELS, N_CHANNELS): raise ValueError("cross-talk matrices must have shape (255, 255)")
            rows = cross_talk_config == cross_talk_index
            corrected[rows] = electron_rate[rows] @ matrix
            # NORMALIZE_SPECTRA.F:236-239 retains only the diagonal XTK factor
            # for variance; it does not propagate off-diagonal covariance.
            corrected_variance[rows] = photon_variance[rows] * np.diag(matrix)**2
        electron_rate, photon_variance = corrected, corrected_variance
    sensitivity_config = cross_talk_config - 1 if sensitivity_index == "source_fwc" else config
    # S0704 CORRECT_SENSITIVITY uses LOS fw_config, independent of CPF wheel-pair row.
    scale = _field_calibration_scale(sensitivity_config, gain_index, calibration, apply_cpf_norm, norm_config=config)
    # Gain is already included above. S0704 variance multiplies by gain²/(sens/sens),
    # so there is no remaining sensitivity divisor; preserve negative-count clipping.
    variance_scale = 1.0 if variance_scaling == "s0704" else scale**2
    return CalibratedSpectra(electron_rate * scale, photon_variance * variance_scale, background_rate, gain_index, config + 1, cross_talk_config, cross_talk_applied, background_status, removed_background_counts)


def split_fields(array: np.ndarray) -> dict[int, np.ndarray]:
    return {int(field): array[:, start:stop] for field, start, stop in zip(SPECTRAL_FIELD_IDS, FIELD_STARTS[:-1], FIELD_STARTS[1:])}
