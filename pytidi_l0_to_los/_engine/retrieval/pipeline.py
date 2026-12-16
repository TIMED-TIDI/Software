"""Independent TL0-to-LOS retrieval for configured S0702 F03/F04 inputs."""
from __future__ import annotations

from dataclasses import dataclass
from datetime import date, datetime, timedelta
from pathlib import Path
from typing import Mapping
import re

import numpy as np
from scipy.io import netcdf_file

from tidi_calibration import calibrate_spectra, fit_background_model, read_calibration_parameters, read_cross_talk_matrices, split_fields
from tidi_channel_quality import derive_channel_mask, fit_quality_flags, s0702_f03_snr_limit, seam_mask, source_snr
from tidi_geometry import GeometryInputError, geometry_for_packet, read_azimuth, read_pos, source_mdc_flags
from tidi_filter_transmission import TransmissionError, atomic_transmission
from tidi_los_inputs import BinningTable, validate_binning_table
from retrieval.engineering import read_housekeeping, sample_housekeeping
from tidi_s0702_forward import make_forward
from tidi_tl0_reader import read_science
from tidi_wind_reference import reference_terms

TELESCOPES = (45, 135, 225, 315)
FIELD_START = {45: 52, 135: 115, 225: 163, 315: 204}
TELEMETRY_ERRORS = ('data_invalid', 'elevation_error', 'filter_wheel_error', 'fw1_position_error',
                    'fw2_position_error', 'shutter_timing_error', 'filter_wheel_timing_error', 'telescope_timing_error')
TARGET_WHEEL_FWC = {(8, 1): 3, (4, 1): 4, (5, 1): 5, (7, 1): 6}
UNAVAILABLE_CHECKS = ('cross_telescope_brightness', 'adjacent_day_input_coverage', 'absolute_zero_calibration',
                      's0702_final_wind_range_postprocessor')


@dataclass(frozen=True)
class Ancillary:
    cpf: str | Path
    bgd: str | Path
    shp: str | Path
    pos: str | Path
    xtk: Mapping[int, str | Path]


@dataclass(frozen=True)
class PipelineConfig:
    binning_tables: Mapping[int, BinningTable]
    gps_utc_offset_seconds: int
    allowed_utc_dates: tuple[date, ...]
    packet_indices: tuple[int, ...] | None = None
    telescopes: tuple[int, ...] = TELESCOPES
    max_packets: int | None = None
    sensitivity_index: str = "source_fwc"
    variance_scaling: str = "s0704"
    apply_cpf_norm: bool = False
    wheel_fwc: Mapping[tuple[int, int], int] | None = None
    max_pos_gap_s: float = 2.0
    max_hk_age_s: float = 90.0
    max_hk_gap_s: float = 90.0
    max_wind_variance: float = 1e6
    max_abs_wind_ms: float = 250.0  # Legacy v0 setting; final source bit 14 requires S0702 postprocessing.
    source_reset_width: bool = True
    source_fit_errors: bool = True
    active_mask_background: bool = True
    source_cosmic_normalization: bool = True
    source_qc_bits: bool = True
    minimum_usable_bins: int = 0
    source_photon_counts: bool = True
    atomic_state: object = None
    initial_brightness: float = 1e5


@dataclass(frozen=True)
class LOSRecord:
    packet_index: int
    gps_seconds: int
    centisecond: int
    utc_date: date
    telescope: int
    fw1_position: int
    fw2_position: int
    fwc: int | None
    cpf_row: int | None
    bin_table_id: int
    scan_table_id: int
    integration_s: float
    flight_direction: str
    geometry: dict[str, object] | None
    corrections: dict[str, float] | None
    wind_ms: float
    wind_variance: float
    brightness_r: float
    t_doppler_k: float
    t_rot_k: float
    snr: float
    converged: bool
    fit_error: int
    quality_bits: int
    quality_reasons: tuple[str, ...]
    unavailable_checks: tuple[str, ...]
    assessment_complete: bool
    supported: bool
    valid: bool
    tp_sza_deg: float = np.nan
    shutter_open: bool = False
    science_data_ok: bool = False
    fit_diagnostics: Mapping[str, float | int] | None = None
    fit_exception: str = ''
    native_quality_known: bool = False
    source_data_ok: str = 'U'

    @property
    def computation_succeeded(self) -> bool:
        return self.supported and self.fit_error == 0 and np.isfinite(self.wind_ms)

    @property
    def independent_checks_passed(self) -> bool:
        return self.valid

    @property
    def assessment_incomplete(self) -> bool:
        return not self.assessment_complete


@dataclass(frozen=True)
class LOSResult:
    records: tuple[LOSRecord, ...]
    provenance: dict[str, object]

    @property
    def supported_mask(self) -> np.ndarray: return np.asarray([row.supported for row in self.records], bool)

    @property
    def valid_mask(self) -> np.ndarray: return np.asarray([row.valid for row in self.records], bool)

    @property
    def science_ready_mask(self) -> np.ndarray: return np.asarray([row.valid and row.assessment_complete for row in self.records], bool)


def _utc_date(seconds: int, centisecond: int, leap_offset: int) -> date:
    return (datetime(1980, 1, 6)+timedelta(seconds=seconds+centisecond/100-leap_offset)).date()


def _empty_fit() -> dict[str, float | bool]:
    return dict(wind=np.nan, var_wind=np.inf, brightness=np.nan, t_doppler=np.nan, t_rot=np.nan, converged=False)


def source_fit_error(fit):
    """Preserve fitter failures and source RETRIEVE objective-overflow override."""
    if float(fit['chi_square']) > 1e30:
        fit['chi_square'] = 1e20
        return 2
    return int(fit['error_code'])


def _geometry_finite(field: dict[str, object]) -> bool:
    values = np.r_[field['view_vector'], field['tp_lat'], field['tp_alt'], field['los_direction'],
                   field['sc_vlos'], field['earth_rot']]
    return bool(np.all(np.isfinite(values)) and .99 <= np.linalg.norm(field['view_vector']) <= 1.01)


def native_quality(hk, row, telescope, telemetry):
    """Source data_ok is science flags plus telescope overcurrent, independent of shutter.

    Timing safeguards cannot assert good quality outside known engineering coverage.
    No invented processing-status bits represent these independent safeguards.
    """
    timely = all(bool(hk[name][row]) for name in ('coverage', 'fresh', 'gap_ok'))
    known = timely and bool(hk['overcurrent_known'][row])
    overcurrent = known and bool(hk['overcurrent'][row, TELESCOPES.index(telescope)])
    data_ok = 'F' if telemetry or overcurrent else 'T' if known else 'U'
    return known, data_ok, overcurrent


def retrieve_los(tl0_path: str | Path, *, ancillary: Ancillary, config: PipelineConfig) -> LOSResult:
    """Return every selected atmospheric record; configured F03–F06 are fit.

    UTC dates and tables are declared by the caller. The returned validity mask
    applies essential independent checks; unavailable checks remain explicit.
    """
    science = read_science(tl0_path, max_packets=config.max_packets)
    count = len(science['gps_seconds'])
    selected = np.arange(count) if config.packet_indices is None else np.asarray(config.packet_indices, int)
    if np.any((selected < 0) | (selected >= count)): raise IndexError('packet index outside TL0')
    if len(np.unique(selected)) != len(selected): raise ValueError('duplicate packet index')
    if any(telescope not in TELESCOPES for telescope in config.telescopes): raise ValueError('invalid telescope')
    thresholds = (config.max_pos_gap_s, config.max_hk_age_s, config.max_hk_gap_s,
                  config.max_wind_variance, config.max_abs_wind_ms)
    if any(not np.isfinite(value) or value <= 0 for value in thresholds): raise ValueError('quality thresholds must be positive and finite')
    for table_id, table in config.binning_tables.items():
        if table.table_id != table_id: raise ValueError('binning table key differs from ID')
    times = science['gps_seconds'][selected]+science['centisecond'][selected]/100
    dates = [_utc_date(int(science['gps_seconds'][p]), int(science['centisecond'][p]), config.gps_utc_offset_seconds) for p in selected]
    if any(day not in config.allowed_utc_dates for day in dates): raise ValueError('TL0 packet date outside declared UTC scope')
    housekeeping = read_housekeeping(tl0_path)
    hk = sample_housekeeping(housekeeping, times, max_age_s=config.max_hk_age_s, max_gap_s=config.max_hk_gap_s)
    calibration = read_calibration_parameters(ancillary.cpf)
    for table in config.binning_tables.values(): validate_binning_table(table, calibration.gain)
    background = fit_background_model(ancillary.bgd, calibration, shape_path=ancillary.shp)
    for key, path in ancillary.xtk.items():
        match = re.search(r'_F(\d{2})_', Path(path).name, flags=re.IGNORECASE)
        if match is None or int(match.group(1)) != key: raise ValueError(f'XTK key {key} disagrees with file {Path(path).name}')
    xtk = read_cross_talk_matrices([ancillary.xtk[k] for k in sorted(ancillary.xtk)], required_configs=())
    pos, azimuth = read_pos(ancillary.pos), read_azimuth(ancillary.cpf)
    with netcdf_file(ancillary.cpf, 'r', mmap=False) as dataset:
        thermal = np.asarray(dataset.variables['thermal_drift_coeff'][:], float)
    cpf_lookup = {tuple(map(int, pair)): i+1 for i, pair in enumerate(calibration.fw_combination)}
    wheel_fwc = dict(TARGET_WHEEL_FWC if config.wheel_fwc is None else config.wheel_fwc)
    if any(not isinstance(key, tuple) or len(key) != 2 or not isinstance(value, int) or value <= 0
           for key, value in wheel_fwc.items()): raise ValueError('invalid wheel/FWC mapping')
    mask_packets = np.asarray([int(packet) for packet in selected if
                               int(science['binning_table_id'][packet]) in config.binning_tables and
                               wheel_fwc.get((int(science['fw1_position'][packet]), int(science['fw2_position'][packet]))) in (3, 4, 5, 6) and
                               (int(science['fw1_position'][packet]), int(science['fw2_position'][packet])) in cpf_lookup and
                               float(science['integration_time_s'][packet]) > 0 and
                               wheel_fwc.get((int(science['fw1_position'][packet]), int(science['fw2_position'][packet]))) in xtk], int)
    contaminated = np.zeros((len(selected), 255), bool)
    cosmic = np.zeros_like(contaminated); background_info = {}
    if len(mask_packets):
        subset_mask, subset_cosmic, _ = derive_channel_mask(science, mask_packets, calibration, background, config.binning_tables, config.active_mask_background, config.source_cosmic_normalization, background_info)
        row_lookup = {int(packet): row for row, packet in enumerate(selected)}
        for index, packet in enumerate(mask_packets):
            contaminated[row_lookup[int(packet)]] = subset_mask[index]
            cosmic[row_lookup[int(packet)]] = subset_cosmic[index]
    records = []; models = {}; transmissions = {}
    for row, packet in enumerate(selected):
        packet = int(packet); wheels = (int(science['fw1_position'][packet]), int(science['fw2_position'][packet]))
        fwc, cpf_row = wheel_fwc.get(wheels), cpf_lookup.get(wheels)
        table_id = int(science['binning_table_id'][packet]); scan_id = int(science['scan_table_id'][packet])
        integration = float(science['integration_time_s'][packet])
        geo_error = None
        try:
            if config.source_qc_bits:
                _, mdc_failed = source_mdc_flags(pos, int(science['gps_seconds'][packet]), int(science['centisecond'][packet]))
                if mdc_failed: raise GeometryInputError('source_mdc_failure')
            geo = geometry_for_packet(pos, azimuth, science, packet, config.max_pos_gap_s)
        except GeometryInputError as error: geo, geo_error = None, error.reason
        except (ValueError, IndexError, FloatingPointError): geo, geo_error = None, 'geometry_invalid'
        direction = str(hk['flight_direction'][row]) if all(bool(hk[name][row]) for name in ('engineering_known', 'coverage', 'fresh', 'gap_ok')) else '?'
        telemetry = tuple(name for name in TELEMETRY_ERRORS if bool(science[name][packet]))
        for telescope in config.telescopes:
            reasons = list(telemetry); unavailable = list(UNAVAILABLE_CHECKS)
            native_known, source_ok, overcurrent = native_quality(hk, row, telescope, telemetry)
            if overcurrent: reasons.append('telescope_overcurrent')
            if not native_known:
                reasons.append('native_quality_unknown'); unavailable.append('source_overcurrent_telemetry')
            if direction not in ('F', 'B'): unavailable.append('native_flight_direction_mapping')
            if fwc == 4: unavailable.append('source_snr_f04_unavailable')
            if fwc in (5, 6): unavailable.extend(('source_snr_atomic_unavailable', 'atomic_quality_thresholds_unassessed'))
            shutter = bool(science[f'shutter{telescope//90+1}_open'][packet]) if telescope != 45 else bool(science['shutter1_open'][packet])
            if not shutter: reasons.append('shutter_closed')
            if not np.isfinite(integration) or integration <= 0: reasons.append('invalid_integration')
            if geo is None: reasons.append(geo_error or 'pos_coverage')
            elif direction == '?': reasons.append('direction_ambiguous')
            if geo is not None and not _geometry_finite(geo['fields'][telescope]): reasons.append('geometry_invalid')
            if geo is None or not np.isfinite(float(geo['fields'][telescope]['tp_sza_deg'])): unavailable.append('tp_sza')
            if not bool(hk['coverage'][row]): reasons.append('housekeeping_coverage')
            if not bool(hk['fresh'][row]) and bool(hk['coverage'][row]): reasons.append('housekeeping_stale')
            if not bool(hk['gap_ok'][row]): reasons.append('housekeeping_gap')
            if not np.isfinite(float(hk['temp_etl_leaf'][row])): reasons.append('housekeeping_invalid')
            if fwc is None: reasons.append('wheel_mapping_unresolved')
            if cpf_row is None: reasons.append('cpf_wheel_row_unresolved')
            if fwc in (5, 6) and cpf_row != fwc: reasons.append('atomic_wheel_cpf_mismatch')
            if table_id not in config.binning_tables: reasons.append('bin_table_unresolved')
            if fwc is not None and fwc not in xtk: reasons.append('xtk_unavailable')
            if fwc is not None and fwc not in (3, 4, 5, 6): reasons.append('source_mode_unsupported')
            if fwc in (5, 6) and not np.isfinite(float(hk['temp_fw_hsg'][row])): reasons.append('transmission_unavailable')
            supported = (fwc in (3, 4, 5, 6) and cpf_row is not None and (fwc not in (5, 6) or cpf_row == fwc) and
                         fwc in xtk and table_id in config.binning_tables and
                         direction in ('F', 'B') and np.isfinite(integration) and integration > 0 and geo is not None and
                         'geometry_invalid' not in reasons and np.isfinite(float(hk['temp_etl_leaf'][row])) and
                         (fwc not in (5, 6) or np.isfinite(float(hk['temp_fw_hsg'][row]))) and
                         cpf_row <= len(thermal))
            if cpf_row is not None and cpf_row > len(thermal): reasons.append('thermal_coefficient_unavailable')
            fit = _empty_fit(); correction = None; snr = 0.0; fit_error = 2; fit_exception = ''
            bits = (1 << 26) if packet and bool(science['filter_wheel_error'][packet-1]) else 0
            if bits: reasons.append('prior_filter_wheel_error')
            if config.source_qc_bits:
                past_pair = (int(science['fw1_position'][packet-1]), int(science['fw2_position'][packet-1])) if packet else None
                if cpf_lookup.get(past_pair, -1) != cpf_lookup.get(wheels, -1): bits |= 1 << 17
                if cpf_row is None: bits |= 1 << 4
                if packet in background_info:
                    bg_status, removed_first = background_info[packet]
                    if bg_status == 6: bits |= 1 << 0
                    if bg_status == 7: bits |= 1 << 15
                    if abs(removed_first[TELESCOPES.index(telescope)]) > 2*(float(science['counts'][packet, 254-FIELD_START[telescope]])+1): bits |= 1 << 6
                if geo_error == 'source_mdc_failure': bits |= 1 << 8
                if not shutter: bits |= 1 << 13
                elif geo is not None and fwc not in (3, 4, 5, 6): bits |= 1 << 3
            if supported:
                if fwc in (5, 6):
                    trans_key = (fwc, float(hk['temp_fw_hsg'][row]))
                    try:
                        if trans_key not in transmissions: transmissions[trans_key] = atomic_transmission(ancillary.cpf, *trans_key)
                        transmission = float(transmissions[trans_key][TELESCOPES.index(telescope)+1])
                        if transmission < 0: raise TransmissionError(5, 'negative telescope transmission')
                    except (TransmissionError, OSError, KeyError, ValueError):
                        reasons.append('transmission_unavailable'); supported = False
            if supported and (shutter or not config.source_qc_bits):
                field_geo = geo['fields'][telescope]
                coefficient = float(thermal[cpf_row-1])
                correction = reference_terms(fwc, telescope//90+1 if telescope != 45 else 1, direction, dates[row],
                                             field_geo['sc_vlos'], field_geo['earth_rot'], float(hk['temp_etl_leaf'][row]), coefficient)
                raw = science['counts'][packet:packet+1, ::-1].astype(np.int32)+1
                try:
                    calibrated = calibrate_spectra(raw, times[row:row+1], np.array([integration]), np.array([table_id]),
                                                     np.array([wheels[0]]), np.array([wheels[1]]), calibration, background,
                                                     xtk, scan_table_id=np.array([scan_id]), binning_tables=config.binning_tables,
                                                     wheel_xtk_mapping=wheel_fwc, apply_cpf_norm=(config.apply_cpf_norm and fwc == 3),
                                                     sensitivity_index=config.sensitivity_index, variance_scaling=config.variance_scaling,
                                                     source_photon_counts=config.source_photon_counts,
                                                     contamination_mask=cosmic[row:row+1])
                    if calibrated.background_status is not None and calibrated.background_status[0] != 1: reasons.append('background_status')
                    spectrum = split_fields(calibrated.spectrum)[telescope][0]
                    variance = split_fields(calibrated.variance)[telescope][0]
                    key = (fwc, telescope, direction, table_id) if fwc in (3, 4) else (fwc, telescope, direction, table_id, trans_key)
                    if key not in models:
                        models[key] = make_forward(ancillary.cpf, fwc, telescope, direction, table_id,
                                                   binning_table=config.binning_tables[table_id],
                                                   transmission=transmission if fwc in (5, 6) else None)
                    model = models[key]; n = model.an.shape[1]; start = FIELD_START[telescope]
                    excluded = contaminated[row, start:start+n] | seam_mask(fwc, telescope, direction)[:n]
                    variance = np.where(excluded, 1e12, variance[:n])
                    spectrum = spectrum[:n]
                    data_ok = source_ok == 'T'
                    snr = source_snr(spectrum, variance, telescope, direction, bits, data_ok) if fwc == 3 else -1.0
                    if config.atomic_state is not None and fwc in config.atomic_state.streams:
                        stream = config.atomic_state.streams[fwc]
                        before = stream.count
                        stream.fits += 1
                        if fwc in (3,4):
                            from oxygen_fitter.fitter import _fit_o2
                            from functools import partial
                            fit_method = partial(_fit_o2, initial_brightness=config.initial_brightness)
                        else:
                            from spectral_fit.fitter import fit_spectrum as fit_method
                        fit = fit_method(model, spectrum, variance, correction['zero_wind'], source_reset_width=config.source_reset_width, minimum_usable_bins=config.minimum_usable_bins, stream=stream)
                        stream.restarted_fits += int(stream.count != before)
                    else:
                        fit = model.fit(spectrum, variance, correction['zero_wind'], source_reset_width=config.source_reset_width, minimum_usable_bins=config.minimum_usable_bins)
                    fit_error = source_fit_error(fit) if config.source_fit_errors else 0 if fit['converged'] else 1
                except (ValueError, KeyError, IndexError, np.linalg.LinAlgError) as error:
                    fit_exception = f'{type(error).__name__}: {error}'
                    reasons.append(f'calibration_or_fit_error:{type(error).__name__}')
                bits |= fit_quality_flags(fwc, snr, s0702_f03_snr_limit(telescope, direction), fit_error,
                                          float(fit['brightness']), float(fit['var_wind']), 2000.0)
                if not np.isfinite(snr): reasons.append('snr_nonfinite')
                elif fwc == 3 and snr <= s0702_f03_snr_limit(telescope, direction): reasons.append('low_snr')
                if fit_error: reasons.append('fit_failed' if fit_error >= 2 else 'fit_not_converged')
                if not np.isfinite(float(fit['wind'])): reasons.append('wind_nonfinite')
                if not np.isfinite(float(fit['var_wind'])) or fit['var_wind'] <= 0 or fit['var_wind'] > config.max_wind_variance: reasons.append('wind_variance')
                if not np.isfinite(float(fit['brightness'])) or fit['brightness'] <= 0: reasons.append('brightness')
            valid = supported and not reasons
            records.append(LOSRecord(packet, int(science['gps_seconds'][packet]), int(science['centisecond'][packet]), dates[row],
                                     telescope, *wheels, fwc, cpf_row, table_id, scan_id, integration, direction,
                                     None if geo is None else geo['fields'][telescope], correction, float(fit['wind']),
                                     float(fit['var_wind']), float(fit['brightness']), float(fit['t_doppler']),
                                     float(fit['t_rot']), snr, bool(fit['converged']), fit_error, bits,
                                     tuple(reasons), tuple(unavailable), False, supported, valid,
                                     np.nan if geo is None else float(geo['fields'][telescope]['tp_sza_deg']),
                                     shutter, not telemetry,
                                     {k:fit[k] for k in ('background', 'chi_square', 'iterations', 'var_brightness', 'var_t_doppler', 'var_t_rot', 'var_background', 'usable_bins') if k in fit},
                                     fit_exception, native_known, source_ok))
    provenance = dict(tl0=str(tl0_path), cpf=str(ancillary.cpf), bgd=str(ancillary.bgd), shp=str(ancillary.shp),
                      pos=str(ancillary.pos), xtk={k: str(v) for k, v in ancillary.xtk.items()},
                      binning_tables=tuple(config.binning_tables), gps_utc_offset_seconds=config.gps_utc_offset_seconds,
                      allowed_utc_dates=tuple(map(str, config.allowed_utc_dates)), model='S0702 F03/F04/F05/F06 source Python',
                      sensitivity_index=config.sensitivity_index, variance_scaling=config.variance_scaling, apply_cpf_norm=config.apply_cpf_norm, source_qc_bits=config.source_qc_bits, source_cosmic_normalization=config.source_cosmic_normalization, minimum_usable_bins=config.minimum_usable_bins, source_photon_counts=config.source_photon_counts,
                      wheel_fwc=wheel_fwc, wheel_mapping_provenance='caller supplied' if config.wheel_fwc is not None else 'target-day fixture',
                      layout='fixed 255-channel paired-pixel layout, validated against CPF gains',
                      contamination_repair='TL0-neighbor cosmic-ray mask; interpolate before XTK; retain high-variance exclusion',
                      thresholds=dict(max_pos_gap_s=config.max_pos_gap_s, max_hk_age_s=config.max_hk_age_s,
                                      max_hk_gap_s=config.max_hk_gap_s, max_wind_variance=config.max_wind_variance,
                                      inactive_legacy_max_abs_wind_ms=config.max_abs_wind_ms, snr='F03 source table; F04/F05/F06 source sentinel -1, no SNR cutoff',
                                      bit27_wind_variance='source 2000 m/s prior, > 1e6 (m/s)^2'),
                      engineering_definition='3519AC InstParam; tmReader collection timing; native overcurrent and ram',
                      unavailable_checks=UNAVAILABLE_CHECKS, selection='essential independent checks; assessment incomplete')
    return LOSResult(tuple(records), provenance)
