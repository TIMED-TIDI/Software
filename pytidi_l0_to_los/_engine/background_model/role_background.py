"""Isolated source-faithful neighbor background candidate; current edge fits unchanged."""
import numpy as np
from tidi_channel_quality import N_CHANNELS, neighbor_validity, channel_contamination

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
    # Source passes sentinel variances to neighbors, so their edge adjustment is zero.
    # A packet's current-record background remains independently adjusted.
    neighbor_corrected = corrected.copy()
    if active_background and hasattr(background, 'evaluate'):
        for index, packet in enumerate(needed):
            kernel = background.kernel[int(gain[packet])+1]
            neighbor_corrected[index] += (result.adjustment[index] @ kernel)[::-1]/integration[index]
    locations = {int(packet): position for position, packet in enumerate(needed)}
    cosmic = np.zeros((len(selected), N_CHANNELS), dtype=bool)
    saturation = raw[[locations[int(packet)] for packet in selected]] > 4095
    for row, packet in enumerate(selected):
        past = past_valid[packet]; next_ = next_valid[packet]
        if not (past or next_): continue
        window = np.zeros((3, N_CHANNELS)); window[1] = corrected[locations[int(packet)]]
        if past: window[0] = neighbor_corrected[locations[int(packet - 1)]]
        if next_: window[2] = neighbor_corrected[locations[int(packet + 1)]]
        flags, _ = channel_contamination(window, np.zeros_like(window), np.full(3, integration[locations[int(packet)]]),
                                         np.array([False, past, False]), np.array([False, next_, False]), source_normalization=source_normalization)
        cosmic[row] = flags[1]
    return cosmic | saturation, cosmic, saturation
