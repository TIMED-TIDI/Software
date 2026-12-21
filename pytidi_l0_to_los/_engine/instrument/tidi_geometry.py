"""Independent S0702 pointing geometry from operational POS and CPF inputs."""
from __future__ import annotations
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from scipy.spatial.transform import Rotation
try:
    from astropy.coordinates import get_sun
    from astropy.time import Time
except ImportError:
    get_sun = Time = None

POS_NAMES = ("SPACECRAFT_TIME", "POSITION_TIME_VERNIER", "ATTITUDE_TIME_VERNIER", "POSITION_ECI_CIS", "VELOCITY_ECI_CIS", "QUATERNION", "MDC_FLAGS")
TELESCOPE_ISPEC = {45: 2, 135: 3, 225: 4, 315: 5}


class GeometryInputError(ValueError):
    def __init__(self, reason: str):
        super().__init__(reason); self.reason = reason


def read_pos(path: str | Path) -> dict[str, np.ndarray]:
    with netcdf_file(path, 'r', mmap=False) as dataset:
        pos = {name: np.asarray(dataset.variables[name][:]) for name in POS_NAMES}
    clock = pos['SPACECRAFT_TIME']
    if len(clock) < 2 or not np.all(np.diff(clock) > 0): raise GeometryInputError('pos_invalid_time')
    return pos


def source_mdc_flags(pos, seconds, centisecond=0):
    """Source PVAT fractional-time left brackets; low four bits reject, upper bits warn."""
    clock = np.asarray(pos['SPACECRAFT_TIME'], np.int64)
    time = seconds+centisecond/100.
    if time < clock[0] or time > clock[-1]: raise GeometryInputError('pos_coverage')
    j = int(np.clip(np.searchsorted(clock, time, side='left')-1,0,len(clock)-2))
    flags = np.asarray(pos['MDC_FLAGS'], np.int64)
    pair = tuple(int(x) for x in flags[j:j+2])
    return pair, bool((pair[0] | pair[1]) & 15)


def read_azimuth(cpf_path: str | Path) -> np.ndarray:
    with netcdf_file(cpf_path, 'r', mmap=False) as dataset:
        return np.asarray(dataset.variables['teleaz'][:], float)


def attitude_and_state(pos: dict[str, np.ndarray], seconds: int, centisecond: int, max_gap_s: float = 2.0) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float]:
    time = seconds + centisecond / 100.0
    clock = pos["SPACECRAFT_TIME"].astype(np.int64)
    if len(clock) < 2: raise GeometryInputError('pos_invalid_time')
    j = int(np.searchsorted(clock, seconds, side="right") - 1)
    if j < 0 or j + 1 >= len(clock): raise GeometryInputError('pos_coverage')
    if clock[j+1] <= clock[j]: raise GeometryInputError('pos_invalid_time')
    pv_ms = np.trunc(pos["POSITION_TIME_VERNIER"][j:j + 2] / 1000).astype(int)
    at_ms = np.trunc(pos["ATTITUDE_TIME_VERNIER"][j:j + 2] / 1000).astype(int)
    ptime = clock[j:j + 2] + pv_ms / 1000.0
    atime = clock[j:j + 2] + at_ms / 1000.0
    if not np.all(np.isfinite(np.r_[ptime, atime])): raise GeometryInputError('pos_invalid_time')
    if ptime[1] <= ptime[0] or atime[1] <= atime[0]: raise GeometryInputError('pos_invalid_time')
    if ptime[1]-ptime[0] > max_gap_s or atime[1]-atime[0] > max_gap_s: raise GeometryInputError('pos_gap')
    pw = float(np.clip((time - ptime[0]) / (ptime[1] - ptime[0]), 0, 1))
    aw = float((time - atime[0]) / (atime[1] - atime[0]))
    q = pos["QUATERNION"][j:j + 2].astype(float)
    if not np.all(np.isfinite(q)) or np.any(np.linalg.norm(q, axis=1) < 0.9): raise GeometryInputError('geometry_invalid')
    endpoints = Rotation.from_quat(q)
    relative = endpoints[0].inv() * endpoints[1]
    step_deg = float(np.degrees(relative.magnitude()))
    rotation = endpoints[0] * Rotation.from_rotvec(aw * relative.as_rotvec())
    position = (1 - pw) * pos["POSITION_ECI_CIS"][j] + pw * pos["POSITION_ECI_CIS"][j + 1]
    velocity = (1 - pw) * pos["VELOCITY_ECI_CIS"][j] + pw * pos["VELOCITY_ECI_CIS"][j + 1]
    if not np.all(np.isfinite(position)) or not np.all(np.isfinite(velocity)) or np.linalg.norm(velocity) <= 0: raise GeometryInputError('geometry_invalid')
    return rotation.as_matrix(), position, velocity, pw, aw, step_deg


def corrected_elevation(elevation: float, ispec: int) -> float:
    corrections = {2: (-.00001488, .001331, -.04409, .6329, -3.718), 3: (.00003903, -.00328, .09977, -1.3, 6.295), 4: (-.0000004037, .00008143, -.00383, .05148, .1075), 5: (.00003017, -.002301, .06275, -.721, 3.057)}
    return elevation if ispec == 1 else elevation + float(np.polyval(corrections[ispec], elevation))


def tangent_terms(position: np.ndarray, view: np.ndarray) -> tuple[float, float, float]:
    tp = tangent_position(position, view)
    x, y, z = tp
    r2 = float(tp @ tp)
    r = np.sqrt(r2)
    f = 1 / 298.257223563
    fab2 = 1 / (1 - f) ** 2
    fc = 4 - 2 * f - np.sqrt(16 / (1 + (fab2 - 1) / 2))
    lat = np.degrees(np.arctan(fab2 * z / np.hypot(x, y)))
    altitude = r - 6378.137 * (1 - (f + fc - fc * z * z / r2) * z * z / r2)
    east = -view[0] * y + view[1] * x
    north = -view[0] * x * z - view[1] * y * z + view[2] * (x * x + y * y)
    look = np.degrees(np.arctan2(r * east, north)) % 360
    return float(lat), float(altitude), float(look)


def tangent_position(position: np.ndarray, view: np.ndarray) -> np.ndarray:
    pdotv = float(position @ view)
    return position if pdotv >= 0 else position - pdotv * view


def sun_vector_gcrs(seconds: int, centisecond: int) -> np.ndarray | None:
    """Geocentric Sun direction at GPS mission time, in the J2000-like GCRS axes."""
    if get_sun is None or Time is None: return None
    vector = np.asarray(get_sun(Time(seconds + centisecond/100, format='gps')).cartesian.xyz.value, float)
    norm = np.linalg.norm(vector)
    return vector/norm if np.all(np.isfinite(vector)) and norm > 0 else None


def solar_zenith(position: np.ndarray, sun: np.ndarray) -> float:
    unit = position/np.linalg.norm(position)
    return float(np.degrees(np.arccos(np.clip(unit @ sun, -1, 1))))


def earth_rotation(lat: float, altitude: float, look: float) -> float:
    f = 1 / 298.257
    fab2 = 1 / (1 - f) ** 2
    fc = 1.689e-5
    geoc = np.arctan(np.tan(np.radians(lat)) / fab2)
    sph2 = np.sin(geoc) ** 2
    radius = 6378.140 * (1 - (f + fc - fc * sph2) * sph2)
    velocity = 2 * np.pi * np.cos(geoc) * (radius + altitude) * 1000 / 86164.1
    return float(velocity * np.sin(np.radians(look)))


def geometry_for_packet(pos: dict[str, np.ndarray], azimuth: np.ndarray, science: dict[str, np.ndarray], packet: int,
                        max_gap_s: float = 2.0) -> dict[str, object]:
    seconds, cs = int(science['gps_seconds'][packet]), int(science['centisecond'][packet])
    matrix, position, velocity, pw, aw, step_deg = attitude_and_state(pos, seconds, cs, max_gap_s)
    ram = float(matrix[:, 0] @ velocity / np.linalg.norm(velocity))
    direction = '?' if abs(ram) < .95 or step_deg > .5 else ('F' if ram > 0 else 'B')
    sun = sun_vector_gcrs(seconds, cs)
    fields = {}
    for telescope, ispec in TELESCOPE_ISPEC.items():
        elevation = corrected_elevation(float(science['telescope_elevation_degrees'][packet, 5-ispec]), ispec)
        az, el = np.radians([azimuth[ispec-1], elevation])
        instrument_view = np.array([np.cos(az)*np.cos(el), np.sin(az)*np.cos(el), np.sin(el)])
        view = matrix @ instrument_view; view /= np.linalg.norm(view)
        lat, alt, look = tangent_terms(position, view)
        tp_sza = solar_zenith(tangent_position(position, view), sun) if sun is not None else np.nan
        fields[telescope] = dict(view_vector=view, tp_lat=lat, tp_alt=alt, los_direction=look,
                                 sc_vlos=float(1000*view @ velocity), earth_rot=earth_rotation(lat, alt, look), tp_sza_deg=tp_sza)
        values = fields[telescope]
        if not np.all(np.isfinite(np.r_[view, values['tp_lat'], values['tp_alt'], values['los_direction'],
                                         values['sc_vlos'], values['earth_rot']])): raise GeometryInputError('geometry_invalid')
    return dict(flight_direction=direction, ram_cosine=ram, attitude_step_deg=step_deg,
                attitude_weight=aw, position_weight=pw, fields=fields)
