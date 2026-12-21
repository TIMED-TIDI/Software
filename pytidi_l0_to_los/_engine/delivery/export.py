"""LOS export context and round-trip checks."""
import json
from contextlib import contextmanager
from datetime import date

import numpy as np
from scipy.io import netcdf_file

from retrieval.engineering import sample_housekeeping
from los_format import geometry
from los_format.writer import adapt, _storage, SCHEMA
from spacecraft.position import spacecraft_geodetic
from spectral_fit.tracks import tracks
from background_model.role_background import derive_channel_mask


@contextmanager
def native_context(science, housekeeping, pos):
    import tidi_tl0_reader, tidi_los_inputs, tidi_channel_quality
    updates = [(tidi_tl0_reader, 'read_science', lambda *a, **k: science), (tidi_tl0_reader, 'read_housekeeping', lambda *a, **k: housekeeping),
               (tidi_los_inputs, 'sample_housekeeping', sample_housekeeping), (geometry.geo, 'read_pos', lambda *a, **k: pos),
               (tidi_channel_quality, 'derive_channel_mask', derive_channel_mask)]
    old = [(module, name, getattr(module, name)) for module, name, value in updates]
    try:
        for module, name, value in updates: setattr(module, name, value)
        yield
    finally:
        for module, name, value in old: setattr(module, name, value)


def encoded_geometry(raw, extras, offset):
    fields, _, layout = adapt(raw, offset); fields.update(extras)
    schema = json.loads(SCHEMA.read_text()); dims = dict(schema['dimensions'], nlos=layout['rows'], nrecs_size=layout['packets'])
    # Only geometry inputs are needed here; avoid copying calibrated matrices.
    names = ('time', 'ms_time', 'tel_id', 'tp_lat', 'tp_alt', 'flight_dir', 'elevation', 'sc_eci_pos', 'sc_eci_vel', 'tp_eci', 'view_vector')
    return {k: _storage(fields[k], schema['variables'][k], tuple(dims[d] for d in schema['variables'][k]['dimensions']), k) for k in names}


def date_geometry(fields, raw, days):
    n = len(raw['time']); out = {name: np.full(n, np.nan) for name in ('sc_lat', 'sc_lon', 'sc_alt', 'sc_track', 'tp_track')}; reports = {}
    by_date = {int(d['date'][:4])*1000+date.fromisoformat(d['date']).timetuple().tm_yday: d for d in days}
    for day in sorted(set(map(int, raw['ut_date']))):
        ix = np.flatnonzero(raw['ut_date'] == day)
        if day not in by_date:
            reports[str(day)] = dict(rows=len(ix), state='missing_utc_pos'); continue
        d = by_date[day]; selected = {k: v[ix] for k, v in fields.items()}
        values, coverage = spacecraft_geodetic(selected, d['pos'])
        for name, value in values.items(): out[name][ix] = value
        try:
            values, track = tracks(selected, d['pos'], d['cpf'])
            for name, value in values.items(): out[name][ix] = value
        except ValueError as error: track = dict(state='unavailable', reason=str(error))
        reports[str(day)] = dict(rows=len(ix), pos=d['pos'].name, geodetic=coverage, track=track)
    return out, reports


def verify_file(path, fields, extras, offset):
    """Check the complete schema and every provided array after serialization."""
    expected, _, layout = adapt(fields, offset); expected.update(extras)
    schema = json.loads(SCHEMA.read_text()); dims = dict(schema['dimensions'], nlos=layout['rows'], nrecs_size=layout['packets'])
    with path.open('rb') as stream:
        if stream.read(4) != b'CDF\x01': raise ValueError('Expected classic NetCDF')
    with netcdf_file(path, mmap=False) as ds:
        if set(ds.variables) != set(schema['variables']) or set(ds.dimensions) != set(dims): raise ValueError('LOS schema changed')
        for name, spec in schema['variables'].items():
            var = ds.variables[name]; shape = tuple(dims[d] for d in spec['dimensions'])
            if var.typecode() != spec['typecode'] or var.dimensions != tuple(spec['dimensions']) or var.shape != shape: raise ValueError(f'Invalid variable contract: {name}')
            for key, value in spec['attributes'].items():
                dtype = spec['attribute_types'][key]; wanted = value.encode() if dtype == 'char' else np.asarray(value, dtype=dtype)
                np.testing.assert_array_equal(getattr(var, key), wanted, err_msg=f'{name}:{key}')
            wanted = _storage(expected[name], spec, shape, name) if name in expected else np.full(shape, spec['attributes']['missing_value'], dtype=var.data.dtype)
            np.testing.assert_array_equal(var.data, wanted, err_msg=f'LOS roundtrip: {name}')
        good = ds.variables['p_status'].data == 0
        np.testing.assert_array_equal(good, fields['independent_final_good'])
    return dict(variables=len(schema['variables']), rows=layout['rows'], packets=layout['packets'], all_provided_arrays_exact=True, status_only_good_matches_native=True, format='NetCDF classic CDF1')
