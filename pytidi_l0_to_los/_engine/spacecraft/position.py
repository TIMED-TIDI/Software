"""PVAT_INTERP geodetic inputs, retaining circular longitude and coverage guards."""
import numpy as np
from scipy.io import netcdf_file


def spacecraft_geodetic(fields, pos_path):
    with netcdf_file(pos_path, mmap=False) as ds:
        clock = ds.variables['SPACECRAFT_TIME'][:].astype(np.int64)
        vernier = ds.variables['POSITION_TIME_VERNIER'][:].astype(float)
        llh = ds.variables['POSITION_LAT_LON_HGT'][:].astype(float)
    if len(clock) < 2 or np.any(np.diff(clock) <= 0): raise ValueError('POS clock must increase with at least two samples')
    if llh.shape != (len(clock), 3) or vernier.shape != clock.shape: raise ValueError('Invalid native POS dimensions')
    seconds = np.asarray(fields['time'], np.int64); ms = np.asarray(fields['ms_time'], float)
    position = np.asarray(fields['sc_eci_pos'], float)
    if seconds.ndim != 1 or ms.shape != seconds.shape or position.shape != (len(seconds), 3): raise ValueError('Invalid row dimensions')
    j = np.searchsorted(clock, seconds, side='right')-1
    valid = (j >= 0) & (j+1 < len(clock)); j = np.clip(j, 0, len(clock)-2)
    t0 = clock[j]+np.trunc(vernier[j]/1000.)/1000.
    t1 = clock[j+1]+np.trunc(vernier[j+1]/1000.)/1000.
    valid &= np.isfinite(t0) & np.isfinite(t1) & (t1 > t0) & (t1-t0 <= 2.)
    valid &= np.isfinite(ms) & (ms >= 0) & (ms < 1000)
    valid &= np.isfinite(position).all(axis=1) & ~(position == -99999).all(axis=1) & ~(position == -99).all(axis=1) & (np.linalg.norm(position, axis=1) > 0)
    for sample in (llh[j], llh[j+1]):
        valid &= np.isfinite(sample).all(axis=1) & (abs(sample[:, 0]) <= 90) & (abs(sample[:, 1]) <= 360) & (sample[:, 2] >= 0) & (sample[:, 2] <= 2000)
    weight = np.clip(np.divide(seconds+ms/1000.-t0, t1-t0, out=np.zeros_like(ms), where=t1>t0), 0., 1.)
    result = llh[j]*(1-weight[:, None])+llh[j+1]*weight[:, None]
    step = llh[j+1, 1]-llh[j, 1]
    result[:, 1] = (llh[j, 1]+weight*((step+180.) % 360.-180.)) % 360.
    result[~valid] = np.nan
    return {name: result[:, i] for i, name in enumerate(('sc_lat', 'sc_lon', 'sc_alt'))}, dict(available_rows=int(valid.sum()), missing_rows=int((~valid).sum()), native_wrap_rows=int((valid & (abs(step) > 180)).sum()))
