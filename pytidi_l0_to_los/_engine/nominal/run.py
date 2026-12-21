"""Run one explicitly configured nominal TL0 day, preserving its UTC spillover."""
import csv
from pathlib import Path
import numpy as np
from nominal.inputs import ROOT, FWC, utc
import tidi_s0702_forward
from oxygen_fitter.fitter import fit_spectrum
from retrieval import pipeline, stage
from retrieval.engineering import sample_housekeeping
from background_model.role_background import derive_channel_mask
from tidi_los_inputs import target_binning_table



def select_packets(science, owners, target, days, selection, scope='nominal-file'):
    if scope not in ('nominal-file', 'utc-day'): raise ValueError('Unknown day scope')
    candidates = np.array([i for i, row in enumerate(owners) if (days[row[2]]['date'] == target if scope == 'nominal-file' else utc(row[0], row[1], days[row[2]]['gps_utc_offset_seconds']).date().isoformat() == target)], int)
    if not len(candidates): raise ValueError('No packets owned by requested nominal day')
    if selection == 'all': return candidates
    if isinstance(selection, Path):
        if scope != 'nominal-file': raise ValueError('Fixed local packet CSV requires nominal-file scope')
        with selection.open() as stream: local = {int(r['packet_index']) for r in csv.DictReader(stream)}
        selected = np.array([i for i in candidates if owners[i][3] in local], int)
        if len(selected) != len(local): raise ValueError('Fixed selection does not map one-to-one')
        return selected
    # Native-only deterministic pilot: 12 open + 4 closed exposures/filter, plus file/UTC edges.
    chosen = set(candidates[:2]) | set(candidates[-2:])
    filters = np.array([FWC.get((int(a), int(b)), -1) for a, b in zip(science['fw1_position'], science['fw2_position'])])
    for f in (3, 4, 5, 6):
        group = candidates[filters[candidates] == f]
        opened = np.zeros(len(group), bool)
        for t in range(1, 5): opened |= science[f'shutter{t}_open'][group]
        for subset, count in ((group[opened], 12), (group[~opened], 4)):
            if len(subset): chosen.update(subset[np.linspace(0, len(subset)-1, min(count, len(subset))).astype(int)])
    offset = next(d['gps_utc_offset_seconds'] for d in days if d['date'] == target)
    dates = [utc(science['gps_seconds'][i], science['centisecond'][i], offset).date() for i in candidates]
    for j in range(1, len(candidates)):
        if dates[j] != dates[j-1]: chosen.update(candidates[max(0, j-1):j+1])
    return np.array(sorted(chosen), int)


def adapt(records, days, owner_day, merged_pos):
    # Each UTC date uses its declared POS element set; a missing date stays on the
    # nominal file's element set, with state coverage still checked independently.
    stage.read_pos = lambda path: merged_pos
    by_date = {d['date']: d for d in days}; pieces = []; order = []
    for day in sorted({r.utc_date.isoformat() for r in records}):
        rows = [i for i, r in enumerate(records) if r.utc_date.isoformat() == day]
        selected_pos = by_date.get(day, owner_day)['pos']
        pieces.append(stage.preliminary([records[i] for i in rows], selected_pos)); order.extend(rows)
    inverse = np.argsort(order)
    return {n: np.concatenate([p[n] for p in pieces])[inverse] for n in pieces[0]}
