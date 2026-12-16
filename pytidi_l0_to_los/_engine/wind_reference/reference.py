"""Source-derived reference repair, independent of official LOS observations."""
from datetime import date
from nominal import inputs  # Establish the preserved science import path.
import tidi_wind_reference as baseline

POLICIES = ('require_supported_year', 'calendar_elapsed', 'archived_s0704_fresh_process')
SOURCE = 'original_official_retrieve_dirs/retrieveS0704/set_init_values.F'
SOURCE_SHA256 = '4883d1ac6cb99a34cd207e64338524ee1d0062d7cd236f455dc201c06130e861'
BUILD_SHA256 = '7a572b10239827b4b0f63141364bc8b842f814f9b1643009e1311adf5f6029b6'


def initial_offset(config, telescope, direction, observation_date, policy='require_supported_year'):
    if policy not in POLICIES: raise ValueError(f'Unknown wind reference policy: {policy}')
    if direction not in ('F', 'B') or telescope not in (1, 2, 3, 4): raise ValueError('invalid direction or telescope')
    if config == 5 and telescope == 4 and direction == 'B': return -500.+400.+220.+120.+100.+85.
    if config in (4, 5, 6): return baseline.initial_offset(config, telescope, direction, observation_date)
    if config not in range(1, 15): raise ValueError(f'unresolved initial offset for FWC {config}')
    if 2002 <= observation_date.year <= 2014 or policy == 'calendar_elapsed':
        return baseline.initial_offset(config, telescope, direction, observation_date)
    if policy == 'require_supported_year':
        raise ValueError('Reference year outside archived 2002–2014 assignments; explicitly select calendar_elapsed or archived_s0704_fresh_process')
    # Archived Sun executable: live ndays in zero-filled .bss, one startup call.
    # This encodes that build's fresh-process behavior, not a new calibration.
    ndays = 0; i = telescope-1
    intercept, slope = baseline.F03_LINEAR[direction][i]
    value = baseline.F03_BASE[direction][i]+intercept+slope*ndays
    doy = (observation_date-date(observation_date.year, 1, 1)).days+1
    if observation_date.year >= 2005 and doy >= 75:
        intercept, slope = baseline.F03_LATE[direction][i]; value += intercept+slope*ndays
    return value


def reference_terms(config, telescope, direction, observation_date, sc_vlos, earth_rot, temp_etl_leaf, thermal_coefficient, *, policy='require_supported_year'):
    offset = initial_offset(config, telescope, direction, observation_date, policy)
    drift = thermal_coefficient*temp_etl_leaf
    zero_wind = sc_vlos-earth_rot+offset+drift
    return dict(sc_vlos=sc_vlos, earth_rot=earth_rot, initial_offset=offset, temp_drift=drift, ref_velocity2=0.0, long_term_drift=0.0, zero_wind=zero_wind, zero_corr=0.0)


def provenance(policy):
    return dict(version='source_reference_v2', policy=policy, f05_backward_t315=425., source=SOURCE, source_sha256=SOURCE_SHA256,
                supported_explicit_years=[2002, 2014], archived_executable_sha256=BUILD_SHA256 if policy == 'archived_s0704_fresh_process' else None,
                evidence='independent_day_validation/fixes_2020/source_history/README.md',
                limitation='Archived build startup behavior is not an approved post-2014 calibration rule; exact deployed 2020 build identity remains unverified.',
                fitter_policy_unchanged=True, reference_observations_used=False)
