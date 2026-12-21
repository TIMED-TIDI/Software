"""S0702 channel contamination from L0 spectra, independent of archived LOS."""

from __future__ import annotations

import numpy as np

N_CHANNELS = 255
NORM_RANGES = ((1, 52), (52, 116), (116, 164), (164, 205), (205, 254))
FIELD_SIZES = {45: 63, 135: 48, 225: 41, 315: 51}
SEAM_BOUNDS = {
    'F': {45: ((3, 18, 53), (4, 8, 50), (5, 8, 56), (6, 8, 58)),
          135: ((3, 6, 35), (4, 5, 43), (5, 14, 39), (6, 5, 41)),
          225: ((3, 10, 34), (4, 4, 37), (5, 6, 30), (6, 11, 36)),
          315: ((3, 10, 24), (4, 4, 32), (5, 8, 25), (6, 12, 27))},
    'B': {45: ((3, 8, 56), (4, 15, 52), (5, 22, 53), (6, 12, 57)),
          135: ((3, 5, 43), (4, 16, 42), (5, 5, 35), (6, 12, 43)),
          225: ((3, 7, 31), (4, 17, 37), (5, 5, 30), (6, 5, 35)),
          315: ((3, 6, 27), (4, 5, 24), (5, 8, 24), (6, 6, 30))},
}
SNR_PEAK_RANGES = {'F': {45: (36, 53), 135: (7, 24), 225: (11, 28), 315: (11, 25)},
                   'B': {45: (40, 57), 135: (28, 45), 225: (8, 25), 315: (10, 27)}}
# retrieveS0702-orig/retrieve.F:318-325, Fortran telescope order 45/135/225/315.
S0702_F03_SNR_LIMITS = {'F': {45: 25.0, 135: 30.0, 225: 30.0, 315: 25.0},
                         'B': {45: 25.0, 135: 25.0, 225: 27.0, 315: 30.0}}


def s0702_f03_snr_limit(telescope: int, direction: str) -> float:
    """Select the source-initialized S0702 F03 threshold by telescope and flight direction."""

    try: return S0702_F03_SNR_LIMITS[direction.upper()][telescope]
    except KeyError as error: raise ValueError(f'unsupported telescope {telescope} or direction {direction}') from error


def neighbor_validity(science: dict[str, np.ndarray], gain_index: np.ndarray, config: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Port CHECK_L0_RECORDS neighbor tests for consecutive science packets."""

    count = len(config)
    shutters = np.stack([science[f'shutter{k}_open'] for k in range(1, 5)], axis=1)
    open_shutter = shutters.any(axis=1)
    same = ((shutters[1:] == shutters[:-1]).all(axis=1) & (config[1:] == config[:-1]) &
            (science['integration_time_raw'][1:] == science['integration_time_raw'][:-1]) &
            (gain_index[1:] == gain_index[:-1]))
    past = np.zeros(count, dtype=bool); next_ = np.zeros(count, dtype=bool)
    past[1:] = same & open_shutter[:-1] & (science['gps_seconds'][1:] != science['gps_seconds'][:-1])
    next_[:-1] = same & open_shutter[1:]
    return past, next_


def channel_contamination(corrected_rate: np.ndarray, raw_counts: np.ndarray, integration: np.ndarray,
                          past_valid: np.ndarray, next_valid: np.ndarray, source_normalization: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """Port active VALIDATE_FULL_SPECTRA cosmic-ray and saturation tests.

    Arrays have all consecutive L0 science packets in reversed (LOS) channel
    order. ``corrected_rate`` is the background-corrected count rate before
    cross-talk removal. Channel zero is the first channel of field 405.
    """

    rate = np.asarray(corrected_rate, dtype=float)
    raw = np.asarray(raw_counts)
    integration = np.asarray(integration, dtype=float)
    past_valid = np.asarray(past_valid, dtype=bool)
    next_valid = np.asarray(next_valid, dtype=bool)
    if rate.ndim != 2 or rate.shape[1] != N_CHANNELS or raw.shape != rate.shape: raise ValueError('spectra must have shape (packet, 255)')
    if integration.shape != (len(rate),) or past_valid.shape != (len(rate),) or next_valid.shape != (len(rate),): raise ValueError('packet metadata shape mismatch')
    if np.any(integration <= 0): raise ValueError('integration must be positive')
    if past_valid[0] or next_valid[-1]: raise ValueError('neighbor validity extends beyond packet array')
    saturation = raw > 4095
    cosmic = np.zeros_like(saturation)
    for record in np.flatnonzero(past_valid | next_valid):
        current = rate[record] - np.min(rate[record])
        past = rate[record - 1].copy() - np.min(rate[record - 1]) if past_valid[record] else None
        next_ = rate[record + 1].copy() - np.min(rate[record + 1]) if next_valid[record] else None
        reference = np.zeros(N_CHANNELS)
        for first, last in NORM_RANGES:
            full_sum = 0.0; full_count = 0
            # Exact zero-based forms of chanii/chanff in VALIDATE_FULL_SPECTRA.
            for channel in range(first, last):
                if source_normalization:
                    acceptable = current[channel] < 3*(past if past is not None else next_)[channel] + 10
                    if past is not None and next_ is not None: acceptable &= current[channel] < 3*next_[channel] + 10
                    if acceptable: full_sum += current[channel]; full_count += 1
                if past is not None and next_ is not None:
                    if next_[channel] > 3*past[channel] + 10 and next_[channel] > 3*current[channel] + 10 or next_[channel] > 10*min(past[channel], current[channel]) + 10 or next_[channel] > 10*next_[channel - 1] + 10:
                        next_[channel] = _replace_spike(next_, current, past, channel, True)
                    if past[channel] > 3*next_[channel] + 10 and past[channel] > 3*current[channel] + 10 or past[channel] > 10*min(next_[channel], current[channel]) + 10 or past[channel] > 10*past[channel - 1] + 10:
                        past[channel] = _replace_spike(past, current, next_, channel, True)
                    reference[channel] = (past[channel] + next_[channel])/2
                else:
                    neighbor = past if past is not None else next_
                    if neighbor[channel] > 3*current[channel] + 10 or neighbor[channel] > 10*neighbor[channel - 1] + 10:
                        neighbor[channel] = _replace_spike(neighbor, current, None, channel, False)
                    reference[channel] = neighbor[channel]
            use = np.arange(first, last)
            if past is not None and next_ is not None: acceptable = (current[use] < 3*past[use] + 10) & (current[use] < 3*next_[use] + 10)
            else: acceptable = current[use] < 3*(past if past is not None else next_)[use] + 10
            full_norm = full_sum/full_count if full_count else 1.0
            if not source_normalization: full_norm = np.mean(current[use][acceptable]) if acceptable.any() else 1.0
            reference_norm = np.mean(reference[use])
            if reference_norm == 0: reference_norm = 1000.0
            reference[use] *= full_norm/reference_norm
        cosmic[record] = current > 1.15*reference + 30/integration[record]
    return cosmic, saturation


def _replace_spike(neighbor: np.ndarray, current: np.ndarray, other: np.ndarray | None, channel: int, two_neighbors: bool) -> float:
    for right in range(channel + 1, N_CHANNELS):
        good = neighbor[right] < 3*current[right] + 10
        if two_neighbors: good &= neighbor[right] < 10*other[right] + 10
        if good: return neighbor[channel - 1] + (neighbor[right] - neighbor[channel - 1])/(right - channel + 1)
    return neighbor[channel - 1]


def apply_contamination_variance(variance: np.ndarray, cosmic: np.ndarray, saturation: np.ndarray) -> np.ndarray:
    """Use the S0702 NORMALIZE_SPECTRA excluded-channel sentinel."""

    if variance.shape != cosmic.shape or variance.shape != saturation.shape: raise ValueError('channel shapes differ')
    return np.where(cosmic | saturation, 1e12, variance)


def seam_mask(config: int, telescope: int, direction: str) -> np.ndarray:
    """Source ``retrieve.F`` chani/chanf bounds for a F03--F06 LOS field."""

    direction = direction.upper()
    try: _, first_excluded, last_included = next(row for row in SEAM_BOUNDS[direction][telescope] if row[0] == config)
    except (KeyError, StopIteration) as error: raise ValueError(f'unsupported F{config:02} telescope {telescope} direction {direction}') from error
    channel = np.arange(FIELD_SIZES[telescope])
    return (channel < first_excluded) | (channel > last_included)


def source_snr(spectrum: np.ndarray, variance: np.ndarray, telescope: int, direction: str,
               prior_status: int = 0, data_ok: bool = True) -> float:
    """Port F03 SNR, including the early return for prior status or invalid L0 data."""

    if prior_status or not data_ok: return 0.0
    first, last = SNR_PEAK_RANGES[direction.upper()][telescope]
    channel = np.arange(first - 1, last)
    good = channel[variance[channel] < 1e10]
    if len(good) <= 8: return 0.0
    background = np.sort(spectrum[good])[3]
    total = np.sum(spectrum[good])
    if abs(total) < 1: return 0.0
    peak = int(np.sum((good + 1)*spectrum[good])/total)
    if peak < first or peak > last: return 0.0
    around = np.arange(peak - 7, peak + 6)
    around = around[(around >= 0) & (around < len(spectrum))]
    around = around[variance[around] < 1e10]
    if not len(around): return 0.0
    noise = np.mean(np.sqrt(variance[around]))
    if noise <= 0: return 0.0
    return float((np.sum(spectrum[around]) - background*len(around))/noise)


def brightness_comparison_flags(brightness: dict[int, float], sza: dict[int, float], shutter_open: dict[int, bool]) -> dict[int, int]:
    """Port daytime inter-telescope tests from archived modpstat IDL source."""

    telescopes = (45, 135, 225, 315)
    flags = {telescope: 0 for telescope in telescopes}
    if any(telescope not in brightness or telescope not in sza or telescope not in shutter_open for telescope in telescopes):
        return flags
    if not any(sza[telescope] < 105 for telescope in telescopes): return flags
    comparisons = ((45, 135, 18, .5), (45, 225, 9, .5), (45, 315, 10, .5),
                   (135, 45, 19, .5), (135, 225, 11, .5), (135, 315, 12, .5),
                   (225, 45, 20, .5), (225, 135, 21, .5), (225, 315, 22, .5),
                   (315, 45, 23, .25), (315, 135, 24, .25), (315, 225, 25, .25))
    for target, reference, bit, ratio in comparisons:
        if brightness[reference] > 0 and shutter_open[reference] and brightness[target] < ratio*brightness[reference]:
            flags[target] |= 1 << bit
    return flags


def wind_range_flag(wind: float, limit: float = 250.0) -> int:
    """Return postprocessing bit 14 for a corrected LOS wind."""

    return (1 << 14) if np.isfinite(wind) and abs(wind) > limit else 0


def fit_quality_flags(config: int, snr: float, snr_limit: float, fit_error: int, brightness: float,
                      wind_variance: float, wind_constraint_std: float) -> int:
    """Source RETRIEVE bits set after SNR and FIT_SPECTRUM.

    ``snr_limit`` is explicit so callers select the retrieval version and the
    source table's telescope/flight-direction entry. No LOS value is used.
    """

    flags = 0
    if config == 3 and snr <= snr_limit: flags |= 1 << 27
    if fit_error == 1: flags |= 1 << 1
    if fit_error >= 2: flags |= 1 << 2
    if brightness < 0: flags |= 1 << 7
    if wind_variance > .25*wind_constraint_std**2: flags |= 1 << 27
    return flags


def derive_channel_mask(science: dict[str, np.ndarray], packet_indices: np.ndarray, calibration, background,
                        binning_tables: dict | None = None, active_background: bool = True, source_normalization: bool = True, background_info: dict | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Derive selected packets' channel mask using only TL0, CPF, and BGD.

    The background model and calibration parameters are the same inputs used
    by ``calibrate_spectra``. Neighbor packets are taken from the TL0 sequence.
    """

    from tidi_calibration import gain_indices

    selected = np.asarray(packet_indices, dtype=int)
    count = len(science['counts'])
    if np.any((selected < 0) | (selected >= count)): raise IndexError('packet index outside science data')
    gain = np.full(count, -1, dtype=np.int16)
    candidate = np.unique(np.clip(np.concatenate((selected, selected-1, selected+1)), 0, count-1))
    known = np.asarray([binning_tables is None or int(science['binning_table_id'][p]) in binning_tables for p in candidate])
    candidate = candidate[known]
    if len(candidate): gain[candidate] = gain_indices(science['binning_table_id'][candidate], calibration, binning_tables)
    lookup = {tuple(pair): index for index, pair in enumerate(calibration.fw_combination)}
    config = np.asarray([lookup.get((int(a), int(b)), -1) for a, b in zip(science['fw1_position'], science['fw2_position'])])
    past_valid, next_valid = neighbor_validity(science, gain, config)
    past_valid &= gain >= 0
    next_valid &= gain >= 0
    needed = np.unique(np.concatenate((selected, selected[past_valid[selected]] - 1, selected[next_valid[selected]] + 1)))
    time = science['gps_seconds'][needed] + science['centisecond'][needed]/100
    integration = science['integration_time_s'][needed]
    raw = science['counts'][needed, ::-1].astype(float) + 1
    # Source REMOVE_BACKGROUND precedes VALIDATE_FULL_SPECTRA for every neighbor.
    # evaluate returns LOS channel order, matching calibrate_spectra; the legacy
    # rate-only model returns native order and is retained for historical ablation.
    if active_background and hasattr(background, 'evaluate'):
        result = background.evaluate(time, gain[needed], integration, science['fw1_position'][needed],
                                     science['fw2_position'][needed], science['scan_table_id'][needed], raw)
        background_rate = result.rate
        if background_info is not None and getattr(result,'removed_counts',None) is not None:
            for pos, packet in enumerate(needed):
                background_info[int(packet)] = (int(result.status[pos]), np.asarray(result.removed_counts[pos, [52,115,163,204]]).copy())
    else: background_rate = background.rate(time, gain[needed])[:, ::-1]
    corrected = (raw - 1 - calibration.bias[gain[needed], None])/integration[:, None] - background_rate
    locations = {int(packet): position for position, packet in enumerate(needed)}
    cosmic = np.zeros((len(selected), N_CHANNELS), dtype=bool)
    saturation = raw[[locations[int(packet)] for packet in selected]] > 4095
    for row, packet in enumerate(selected):
        past = past_valid[packet]; next_ = next_valid[packet]
        if not (past or next_): continue
        window = np.zeros((3, N_CHANNELS)); window[1] = corrected[locations[int(packet)]]
        if past: window[0] = corrected[locations[int(packet - 1)]]
        if next_: window[2] = corrected[locations[int(packet + 1)]]
        flags, _ = channel_contamination(window, np.zeros_like(window), np.full(3, integration[locations[int(packet)]]),
                                         np.array([False, past, False]), np.array([False, next_, False]), source_normalization=source_normalization)
        cosmic[row] = flags[1]
    return cosmic | saturation, cosmic, saturation
