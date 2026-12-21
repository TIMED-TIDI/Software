"""Explicit input manifests and native context; no official observations."""
import hashlib, json, sys
from datetime import datetime, timedelta
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file

ROOT = Path(__file__).resolve().parents[1]
CODE = ROOT/'instrument'
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(CODE))
from tidi_tl0_reader import read_science
from tidi_geometry import read_pos, POS_NAMES
from retrieval.engineering import read_housekeeping
from telemetry.reader import read_directory

COORDS = {'spectral_channel', 'spectral_bin', 'telescope'}
ROLES = ('tl0', 'pos', 'bgd', 'cpf', 'shp', 'coefficients')
FWC = {(8, 1): 3, (4, 1): 4, (5, 1): 5, (7, 1): 6}

def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''): h.update(block)
    return h.hexdigest()

def save(path, value): Path(path).write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')

def utc(seconds, cs, offset): return datetime(1980, 1, 6)+timedelta(seconds=int(seconds)+int(cs)/100-int(offset))

def deny_official(event, args):
    if event != 'open': return
    p = str(args[0]); upper = p.upper()
    if upper.endswith(('.LOS', '.LOS-TMP', '.LOS-TMP-SPEC', '.PSTAT')) or any(s in upper for s in ('/PSTAT/', '0704_DATA', 'BENCHMARK_ROWS.NPZ', 'INPUT_VALIDATION.JSON')):
        raise PermissionError('Official LOS/TMP/PSTAT and saved validation denied in native production')

def packet_rows(path):
    directory, info = read_directory(path); rows = []
    with Path(path).open('rb') as stream:
        for i in range(len(directory['seconds'])):
            kind, sec, cs, pos, size = (int(directory[n][i]) for n in ('packet_type', 'seconds', 'centisecond', 'file_offset', 'packet_length'))
            stream.seek(pos); payload = stream.read(size)
            rows.append((kind, sec, cs, hashlib.sha256(payload).hexdigest()))
    return directory, info, rows

def merge_science(days, production_dates=None):
    """Keep one byte-identical packet; conflicting same-clock packets fail closed."""
    loaded = []; owners = []; index = []; seen = {}; duplicates = []; directory_reports = []
    for source, day in enumerate(days):
        directory, info, packets = packet_rows(day['tl0'])
        identities = [p for i, p in enumerate(packets) if p[0] == 0 and directory['packet_length'][i] == 475]
        science = read_science(day['tl0'])
        if len(identities) != len(science['gps_seconds']): raise ValueError('Directory/science count mismatch')
        loaded.append(science); directory_reports.append(info)
        for local, packet in enumerate(identities):
            key = packet[:3]
            if key in seen:
                old_digest, old_source, old_local = seen[key]
                if old_digest != packet[3]: raise ValueError(f'Conflicting science packet: {key}')
                # Prefer a declared production file over support-only ownership.
                if production_dates is not None and days[source]['date'] in production_dates and days[old_source]['date'] not in production_dates:
                    duplicates.append(dict(source=old_source, local=old_local, retained_source=source, retained_local=local))
                    owners = [r for r in owners if r[2:] != (old_source, old_local, old_digest)]
                    seen[key] = packet[3], source, local
                    owners.append((packet[1], packet[2], source, local, packet[3]))
                else: duplicates.append(dict(source=source, local=local, retained_source=old_source, retained_local=old_local))
                continue
            seen[key] = packet[3], source, local
            owners.append((packet[1], packet[2], source, local, packet[3]))
    owners.sort(key=lambda x: x[:2])
    merged = {k: v.copy() for k, v in loaded[0].items() if k in COORDS}
    for name in loaded[0]:
        if name in COORDS: continue
        merged[name] = np.concatenate([s[name] for s in loaded])
    offsets = np.cumsum([0]+[len(s['gps_seconds']) for s in loaded[:-1]])
    index = np.array([offsets[source]+local for _, _, source, local, _ in owners], int)
    for name in merged:
        if name not in COORDS: merged[name] = merged[name][index]
    return merged, owners, duplicates, directory_reports

def merge_housekeeping(days):
    values = [read_housekeeping(d['tl0']) for d in days]; rows = []; seen = {}; duplicates = 0
    digests = []
    for day in days:
        directory, _, packets = packet_rows(day['tl0'])
        digests.append({int(directory['file_offset'][i]): packet[3] for i, packet in enumerate(packets) if packet[0] == 4})
    for source, value in enumerate(values):
        for local, key in enumerate(zip(value['gps_seconds'], value['centisecond'])):
            key = tuple(map(int, key))
            if key in seen:
                a, b = seen[key]
                if digests[source][int(value['file_offset'][local])] != digests[a][int(values[a]['file_offset'][b])]: raise ValueError(f'Conflicting housekeeping at {key}')
                duplicates += 1; continue
            seen[key] = source, local; rows.append((*key, source, local))
    rows.sort(); row_names = [n for n, v in values[0].items() if isinstance(v, np.ndarray)]
    merged = {n: np.array([values[s][n][i] for _, _, s, i in rows]) for n in row_names}
    merged['directory_index'] = np.arange(len(rows))
    return merged, duplicates

def merge_pos(days):
    """Merge nonoverlapping native POS clocks; differing overlap requires a decision."""
    values = [read_pos(d['pos']) for d in days]; seen = {}; rows = []; offsets = set()
    for source, (day, value) in enumerate(zip(days, values)):
        with netcdf_file(day['pos'], mmap=False) as ds: leap = np.unique(ds.variables['LEAP_SECONDS'].data).tolist()
        if leap != [day['gps_utc_offset_seconds']]: raise ValueError('Declared GPS–UTC offset differs from POS')
        offsets.update(leap)
        for local, clock in enumerate(value['SPACECRAFT_TIME']):
            key = int(clock)
            if key in seen:
                a, b = seen[key]
                if any(not np.array_equal(value[n][local], values[a][n][b], equal_nan=True) for n in POS_NAMES): raise ValueError(f'Conflicting POS at {key}')
                continue
            seen[key] = source, local; rows.append((key, source, local))
    rows.sort()
    return {n: np.array([values[s][n][i] for _, s, i in rows]) for n in POS_NAMES}, sorted(offsets)
