"""Explicit target POS offsets and stable historical GPS-UTC calibration epochs."""
import datetime as dt
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from .trend import utc_noon_gps

HISTORY=((dt.date(1999,1,1),13),(dt.date(2006,1,1),14),(dt.date(2009,1,1),15),(dt.date(2012,7,1),16),(dt.date(2015,7,1),17),(dt.date(2017,1,1),18))
HISTORY_VALID_THROUGH=dt.date(2026,11,11)

def validate_offset(value):
    if isinstance(value,bool) or not isinstance(value,(int,np.integer)) or not 0<=value<100: raise ValueError('GPS-UTC offset must be an integer number of seconds')
    return int(value)

def historical_offset(day):
    day=dt.date.fromisoformat(day) if isinstance(day,str) else day
    if not HISTORY[0][0]<=day<=HISTORY_VALID_THROUGH: raise ValueError('Reference date outside verified GPS-UTC history; supply its offset explicitly')
    return next(offset for start,offset in reversed(HISTORY) if day>=start)

def offset_from_pos(path,day):
    """Find the POS offset applicable to target noon; refuse an unrelated file."""
    with netcdf_file(Path(path),mmap=False) as data:
        time=np.array(data.variables['SPACECRAFT_TIME'][:],'f8'); offsets=np.array(data.variables['LEAP_SECONDS'][:])
    if time.ndim!=1 or not len(time) or not np.all(np.isfinite(time)) or np.any(np.diff(time)<=0): raise ValueError('Invalid POS time axis')
    if offsets.ndim==0: offsets=np.full(len(time),offsets)
    if offsets.shape!=time.shape or not np.all(np.isfinite(offsets)) or np.any(offsets!=np.round(offsets)): raise ValueError('Invalid POS GPS-UTC offsets')
    candidates=[]
    for raw in np.unique(offsets):
        offset=validate_offset(int(raw)); query=utc_noon_gps(day,offset)
        if not time[0]<=query<=time[-1]: continue
        row=int(np.searchsorted(time,query,side='right')-1)
        if offsets[row]==offset: candidates.append(offset)
    if len(candidates)!=1: raise ValueError('POS does not uniquely cover the target day at noon')
    return candidates[0]
