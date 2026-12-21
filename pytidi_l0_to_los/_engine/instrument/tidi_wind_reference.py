"""Source S0702 pre-empirical wind reference terms."""
from __future__ import annotations
from datetime import date

F03_BASE = {"F": (-1970., -1870., -1790., -1580.), "B": (-1980., -1970., -1840., -1553.)}
F03_LINEAR = {"F": ((9.0953, -.0294), (34.2055, -.0242), (39.5138, -.0136), (31.0346, -.0205)), "B": ((11.4397, -.0248), (28.1026, -.0129), (56.8313, -.0180), (96.4445, -.0418))}
F03_LATE = {"F": ((51.9002, -.0405), (-4.2477, -.0441), (76.5892, -.0631), (1.3354, -.0258)), "B": ((28.6424, -.0367), (13.7398, -.0336), (-2.3307, -.0302), (88.1994, -.0448))}
OTHER = {3: (), 4: {"F": (-1120., -980., -830., -640.), "B": (-1141., -1099., -830., -579.)}, 5: {"F": (-4209., -4069., -3850., 685.), "B": (220., 51., 271., 905.)}, 6: {"F": (3016., 2946., -481., -280.), "B": (2871., 2968., 3112., 3429.)}}


def initial_offset(config: int, telescope: int, direction: str, observation_date: date) -> float:
    if direction not in ('F', 'B') or telescope not in (1, 2, 3, 4): raise ValueError('invalid direction or telescope')
    if config in OTHER and config != 3: return OTHER[config][direction][telescope-1]
    if config not in range(1, 15): raise ValueError(f'unresolved initial offset for FWC {config}')
    ndays = (observation_date-date(2002, 1, 1)).days
    doy = (observation_date-date(observation_date.year, 1, 1)).days+1
    base = F03_BASE[direction][telescope-1]
    intercept, slope = F03_LINEAR[direction][telescope-1]
    value = base+intercept+slope*ndays
    if observation_date.year >= 2005 and doy >= 75:
        intercept, slope = F03_LATE[direction][telescope-1]
        value += intercept+slope*ndays
    return value


def reference_terms(config: int, telescope: int, direction: str, observation_date: date,
                    sc_vlos: float, earth_rot: float, temp_etl_leaf: float, thermal_coefficient: float) -> dict[str, float]:
    offset = initial_offset(config, telescope, direction, observation_date)
    drift = thermal_coefficient*temp_etl_leaf
    zero_wind = sc_vlos-earth_rot+offset+drift
    return dict(sc_vlos=sc_vlos, earth_rot=earth_rot, initial_offset=offset, temp_drift=drift,
                ref_velocity2=0.0, long_term_drift=0.0, zero_wind=zero_wind, zero_corr=0.0)
