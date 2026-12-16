"""Write the static official LOS contract without opening reference observations."""
import json
from io import BytesIO
from datetime import datetime, timedelta, timezone
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file

SCHEMA = Path(__file__).with_name('schema.json')
DTYPES = {'i': np.int32, 'h': np.int16, 'b': np.int8, 'f': np.float32, 'c': 'S1'}
DIRECT = ('time ms_time tel_id fw_config b tp_sza shut_position p_status s zero_wind table_id table_index '
          'int_period var_s snr t_doppler t_rot tp_alt tp_lat fw1_position fw2_position los_direction '
          'sc_vlos earth_rot temp_drift back chi_square fit_niters var_b var_t_doppler var_t_rot var_back zero_corr').split()


class _OutputBuffer(BytesIO):
    # SciPy closes borrowed file objects; retain one immutable encoded payload.
    def close(self):
        if not self.closed: self.payload = self.getvalue()
        super().close()


def packet_layout(fields):
    packets = np.asarray(fields['packet_index'])
    if packets.ndim != 1 or packets.dtype.kind not in 'iu' or np.any(packets < 0): raise ValueError('invalid native packet indices')
    unique = np.asarray(list(dict.fromkeys(map(int, packets))), dtype=np.int64)
    lookup = {p: i for i, p in enumerate(unique)}
    return unique, np.asarray([lookup[int(p)] for p in packets], np.int32)


def adapt(fields, gps_utc_offset=15):
    """Adapt saved native results; retain canonical flags in the diagnostic product."""
    n = len(fields['time'])
    if not n: raise ValueError('empty products are not supported by fixed spectrum dimensions')
    for key, values in fields.items():
        if np.asarray(values).ndim != 1 or len(values) != n: raise ValueError(f'{key}: expected equal-length row vector')
    keys = list(zip(fields['time'], fields['ms_time'], fields['tel_id']))
    if len(set(keys)) != n: raise ValueError('duplicate observation key')
    if not np.isin(fields['tel_id'], [45, 135, 225, 315]).all(): raise ValueError('outside atmospheric telescope domain')
    ms = np.asarray(fields['ms_time'])
    if np.any((ms < 0) | (ms >= 1000)): raise ValueError('ms_time outside one second')
    packets, inverse = packet_layout(fields)
    out = {key: np.asarray(fields[key]).copy() for key in DIRECT if key in fields}
    dates = [datetime(1980, 1, 6)+timedelta(seconds=int(t)-gps_utc_offset, milliseconds=int(m)) for t, m in zip(fields['time'], ms)]
    date_strings = np.asarray([d.strftime('%Y%j') for d in dates], dtype='S7')
    if not np.array_equal(date_strings.astype(int), fields['ut_date']): raise ValueError('declared UTC dates disagree with explicit GPS/UTC offset')
    out.update(ut_date=date_strings, ut_time=np.asarray([(d.hour*3600+d.minute*60+d.second)*1000+d.microsecond//1000 for d in dates]),
               rec_index=np.arange(1, n+1), spec_index=inverse+1)
    known = np.asarray(fields['data_ok_known'], bool)
    data_ok = np.asarray(fields['data_ok'], dtype='S1')
    out['data_ok'] = np.where(known & np.isin(data_ok, [b'T', b'F']), data_ok, b'?')
    if 'flight_direction' in fields:
        direction = np.asarray(fields['flight_direction'], dtype='S1')
        out['flight_dir'] = np.where(np.isin(direction, [b'F', b'B']), direction, b'?')
    # Legacy readers frequently use p_status alone. Unknown source quality or a
    # failed independent safeguard must not be promoted to good by serialization.
    usable = np.isfinite(fields['s']) & (np.asarray(fields['s']) > -9000)
    usable &= np.asarray(fields.get('final_wind_available', np.ones(n, bool)), bool)
    safe_good = known & (data_ok == b'T') & np.asarray(fields['independent_valid'], bool) & usable
    status = np.asarray(fields['p_status'])
    limits = np.iinfo(np.int32)
    if np.any(~np.isfinite(status) | (status < limits.min) | (status > limits.max) | (status != np.trunc(status))): raise ValueError('p_status: invalid integer bitmap')
    status = status.astype(np.int32)
    withheld = (status == 0) & ~safe_good
    status[withheld] = -99
    out['p_status'] = status
    if 'zero_corr' in out: out['zero_corr'] = np.where(np.asarray(fields.get('branch', '')) == 'corrected', out['zero_corr'], np.nan)
    # Wrapped phase is intentionally not exported as cumulative official sc_track.
    provenance = {key: 'Existing independent Python retrieval; cast to official storage type' for key in out}
    provenance.update(flight_dir='Native POS ram-direction inference used by retrieval; engineering telemetry mapping remains unverified', ut_date='GPS seconds minus explicitly declared offset; fixed seven-character YYYYDDD',
                      ut_time='UTC milliseconds since midnight from native GPS plus milliseconds', rec_index='1-based local LOS row number',
                      spec_index='1-based stable native packet slot in all five spectral matrices',
                      data_ok='Known native failure F; unknown maps U to official missing ?',
                      p_status='Canonical nonzero bitmap preserved; zero withheld as official missing -99 unless native quality and independent validity known good')
    return out, provenance, {'rows': n, 'packets': len(packets), 'quality_withheld_rows': int(withheld.sum())}


def _storage(values, spec, shape, name):
    code = spec['typecode']; missing = spec['attributes']['missing_value']
    a = np.asarray(values)
    if code == 'c':
        if a.shape == shape: return a.astype('S1')
        if len(shape) == 2 and a.shape == (shape[0],):
            encoded = np.asarray(a, dtype=f'S{shape[1]}')
            if any(len(str(v.decode() if isinstance(v, bytes) else v)) > shape[1] for v in a): raise ValueError(f'{name}: string too long')
            return encoded.view('S1').reshape(shape)
        raise ValueError(f'{name}: expected {shape}, got {a.shape}')
    if a.shape != shape: raise ValueError(f'{name}: expected {shape}, got {a.shape}')
    a = np.where(np.isfinite(a), a, missing)
    if code in 'ihb':
        limits = np.iinfo(DTYPES[code])
        if np.any((a < limits.min) | (a > limits.max) | (a != np.trunc(a))): raise ValueError(f'{name}: integer overflow or fractional value')
    elif np.any(np.abs(a) > np.finfo(np.float32).max): raise ValueError(f'{name}: float32 overflow')
    return a.astype(DTYPES[code])


def write_compatible(path, fields, *, extras=None, provenance=None, metadata=None, stage='final', gps_utc_offset=15):
    """Write all official variables; return an explicit availability/provenance report.

    extras contains independently computed official-shaped fields, never values
    from an official LOS. The writer has no reference-file argument or dependency.
    """
    schema = json.loads(SCHEMA.read_text()); values, sources, report = adapt(fields, gps_utc_offset)
    extras = {} if extras is None else extras
    forbidden = set(extras) & {'time', 'ms_time', 'tel_id', 'ut_date', 'ut_time', 'rec_index', 'spec_index', 's', 'p_status', 'data_ok'}
    if forbidden: raise ValueError(f'extras cannot replace protected row/science fields: {sorted(forbidden)}')
    if set(extras)-set(schema['variables']): raise ValueError('extras contain unknown official variables')
    values.update(extras); sources.update(provenance or {})
    dimensions = dict(schema['dimensions']); dimensions.update(nlos=report['rows'], nrecs_size=report['packets'])
    path = Path(path); metadata = dict(metadata or {}); availability = {}
    metadata.update(filename=path.name, software_name='RETRIEVE', software_version='PYTHON-V2-COMPAT-1', data_product_version='PYTHON-V2-D011',
                    source='Independent Python retrieval; RETRIEVE name retained solely for legacy reader dispatch',
                    date_created=datetime.now(timezone.utc).isoformat(), fit_variables='b s t_doppler t_rot back')
    # Validate everything before creating output, so invalid input never leaves a partial file.
    arrays = {}
    for name, spec in schema['variables'].items():
        shape = tuple(dimensions[d] for d in spec['dimensions']); missing = spec['attributes']['missing_value']
        arrays[name] = _storage(values[name], spec, shape, name) if name in values else np.full(shape, missing, dtype=DTYPES[spec['typecode']])
        a = arrays[name]; available = a != missing
        if spec['typecode'] == 'c':
            available = np.any(a != np.frombuffer(str(missing).encode(), dtype='S1'), axis=-1) if a.ndim == 2 else a != missing.encode()
        availability[name] = dict(source=sources.get(name, 'Unavailable in this export; official compatible missing placeholder'),
                                  provided=name in values, available_elements=None if name in ('cr_contam', 'sat_flag') else int(np.count_nonzero(available)), total_elements=int(available.size), missing_value=missing)
    buffer = _OutputBuffer()
    with netcdf_file(buffer, 'w', version=1) as ds:
        ds.createDimension('nlos', None)
        for name, size in dimensions.items():
            if name != 'nlos': ds.createDimension(name, size)
        for name, entry in schema['global_attributes'].items():
            value = entry['value'] if entry['policy'] == 'static' else metadata.get(name, 'unavailable' if entry['type'] == 'char' else np.full(entry['shape'], -99.))
            setattr(ds, name, value if entry['type'] == 'char' else np.asarray(value, dtype=entry['type']))
        ds.python_producer = 'Independent Python v2; official observations never used as production inputs'
        ds.python_processing_stage = stage; ds.python_schema_version = schema['schema_version']
        ds.python_quality_policy = 'p_status=-99 withholds unknown quality or independent failures from status-only readers; canonical flags in diagnostic product'
        ds.python_gps_utc_offset_seconds = np.int32(gps_utc_offset)
        ds.python_missing_policy = 'Official sentinels; cr_contam/sat_flag zero placeholders are NOT known-clean unless python_availability says computed'
        for name, spec in schema['variables'].items():
            variable = ds.createVariable(name, spec['typecode'], tuple(spec['dimensions']))
            for attr, value in spec['attributes'].items():
                dtype = spec['attribute_types'][attr]
                setattr(variable, attr, value if dtype == 'char' else np.asarray(value, dtype=dtype))
            variable.python_availability = sources.get(name, 'Unavailable: official missing placeholder; not a valid observation')
            variable[:] = arrays[name]
    path.write_bytes(buffer.payload)
    report.update(schema_version=schema['schema_version'], variables=len(arrays), stage=stage, fields=availability,
                  quality_policy='Conservative compatibility gate; canonical retrieval flags unchanged in diagnostic sidecar',
                  missing_channel_masks='Zero is the official missing value as well as clean; consult availability and p_status; never interpret placeholder zeros as measured clean',
                  gps_utc_offset_seconds=gps_utc_offset)
    return report
