"""Source-derived cumulative tracks, with orbit counts reconstructed from native POS."""
from datetime import datetime, timedelta
import numpy as np
from scipy.io import netcdf_file


def phase(position, velocity, node):
    """GET_TRACK_ANGLE geometry, including its float32 intermediates."""
    p, v = np.asarray(position, np.float32), np.asarray(velocity, np.float32)
    if p.shape != v.shape or p.ndim != 2 or p.shape[1] != 3: raise ValueError('Expected N by 3 position and velocity')
    h = np.cross(p.astype(float), v.astype(float))
    with np.errstate(invalid='ignore', divide='ignore'):
        sineinc = np.sqrt(1-h[:, 2]**2/np.sum(h*h, axis=1)).astype(np.float32)
        ratio = (p[:, 2]/np.sqrt(np.sum(p*p, axis=1)))/sineinc
        angle = np.degrees(np.arcsin(np.clip(ratio, -1, 1))).astype(np.float32)
    angle = np.where(abs(ratio) >= .9999999, np.copysign(np.float32(90), ratio), angle)
    delta = (np.degrees(np.arctan2(p[:, 1], p[:, 0]))-np.float32(node)+np.float32(720)) % np.float32(360)
    angle = np.where((delta > 90) & (delta <= 270), 180-angle, angle)
    angle = np.where((delta > 270) & (delta <= 360), 360+angle, angle)
    angle = np.where(angle > 360, angle-360, angle)
    valid = np.isfinite(p).all(axis=1) & np.isfinite(v).all(axis=1) & (np.linalg.norm(p, axis=1) > 6000) & (np.linalg.norm(p, axis=1) < 8000) & (sineinc > 0)
    return np.where(valid, angle, np.nan).astype(np.float32)


def cumulative_phase(row_time, row_phase, native_time, native_phase):
    """Anchor orbit zero to native day start, then align each row's phase branch."""
    t, p = np.asarray(native_time, float), np.asarray(native_phase, float)
    if len(t) < 2 or t.shape != p.shape or not np.all(np.isfinite(p)): raise ValueError('Invalid native phase sequence')
    if np.any(np.diff(t) <= 0) or np.any(np.diff(t) > 2): raise ValueError('Cannot certify crossing count across native POS gaps')
    step = (np.diff(p)+180) % 360-180
    if np.any(step < -.1) or np.any(step > 2): raise ValueError('Native phase sequence is not a continuous forward orbit')
    unwrapped = np.rad2deg(np.unwrap(np.deg2rad(p)))+360
    rt, rp = np.asarray(row_time, float), np.asarray(row_phase, float)
    expected = np.interp(rt, t, unwrapped)
    result = rp+360*np.rint((expected-rp)/360)
    valid = np.isfinite(rt) & np.isfinite(rp) & (rt >= t[0]) & (rt <= t[-1])
    return np.where(valid, result, np.nan).astype(np.float32)


def tracks(fields, pos_path, cpf_path):
    """Return sc_track/tp_track additions and provenance/count report; no LOS reads."""
    with netcdf_file(pos_path, mmap=False) as ds:
        seconds = ds.variables['SPACECRAFT_TIME'][:].astype(float)
        native_time = seconds+np.trunc(ds.variables['POSITION_TIME_VERNIER'][:]/1000)/1000
        p = ds.variables['POSITION_ECI_CIS'][:].copy(); v = ds.variables['VELOCITY_ECI_CIS'][:].copy()
        leap = int(ds.variables['LEAP_SECONDS'][0])
        elements = ds.variables['ELEMENT_SET'][:].reshape(-1, 2, 69)
        if len(elements) != 1: raise ValueError('Multiple element sets need explicit time selection')
        node = float(elements[0, 1].tobytes().decode('ascii')[17:25])
    date = datetime(1980, 1, 6)+timedelta(seconds=float(seconds[0])-leap)
    midnight = (date.replace(hour=0, minute=0, second=0, microsecond=0)-datetime(1980, 1, 6)).total_seconds()+leap
    if not 0 <= native_time[0]-midnight <= 2: raise ValueError('Native POS must begin within two seconds of UTC midnight')
    native_phase = phase(p, v, node)
    # A crossing in the uncovered first seconds would make the midnight anchor ambiguous.
    if native_phase[0] < 1: raise ValueError('Ascending crossing too near uncovered midnight interval')
    rt = np.asarray(fields['time'], float)+np.asarray(fields['ms_time'], float)/1000
    rp = phase(fields['sc_eci_pos'], fields['sc_eci_vel'], node)
    sc = cumulative_phase(rt, rp, native_time, native_phase)
    with netcdf_file(cpf_path, mmap=False) as ds: azimuth = ds.variables['teleaz'][:].astype(np.float32)
    tel = np.asarray(fields['tel_id'], int); index = (tel//90+1) % 5
    elevation = np.asarray(fields['elevation'], np.float32)
    flight = np.asarray(fields['flight_dir']).astype('S1').reshape(-1)
    if flight.shape != sc.shape: raise ValueError('Flight direction must have one value per row')
    valid_tel = np.isin(tel, [45, 135, 225, 315, 405]); index = np.clip(index, 0, len(azimuth)-1)
    sign = np.where(flight == b'B', -1., 1.).astype(np.float32)
    delta = np.degrees(np.arctan(sign*np.cos(np.deg2rad(azimuth[index]))*np.tan(np.deg2rad(elevation)))).astype(np.float32)
    valid = valid_tel & np.isfinite(elevation) & (abs(elevation) < 90) & np.isin(flight, [b'F', b'B'])
    tp = np.where(valid, sc+delta, np.nan).astype(np.float32)
    report = dict(source='GET_TRACK_ANGLE phase and tangent formula; native POS cumulative ascending crossings replace canceling absolute orbit numbers; initial orbit contributes +360 degrees', sc_available=int(np.isfinite(sc).sum()), tp_available=int(np.isfinite(tp).sum()), native_crossings=int(np.sum(np.diff(native_phase) < -180)), midnight_gps_seconds=midnight, official_los_inputs=False, unknown_flight_tp_missing=int(np.sum(~np.isin(flight, [b'F', b'B']))))
    return dict(sc_track=sc, tp_track=tp), report
