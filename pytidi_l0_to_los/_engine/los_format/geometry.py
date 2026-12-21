"""Native POS/attitude geometry enrichment without reference LOS or solar calls."""
from collections import Counter
import numpy as np
from instrument import tidi_geometry as geo
from instrument.tidi_tl0_reader import read_science


def ascending_flag(position, velocity):
    """Sign of geocentric latitude derivative; axial Earth rotation cancels."""
    r2 = float(position @ position); rho2 = float(position[0]**2+position[1]**2)
    rate = r2*velocity[2]-position[2]*float(position @ velocity)
    scale = r2*float(np.linalg.norm(velocity))
    if rho2 <= np.finfo(float).eps*r2 or abs(rate) <= 1e-12*scale: return b'?'
    return b'T' if rate > 0 else b'F'


def enrich_geometry(fields, pos_path, cpf_path, tl0_path=None, *, science=None, max_gap_s=2.0):
    """Return extras, provenance and coverage without changing saved scalar fields.

    ``science`` may be a decoded full TL0 dictionary; packet_index indexes its
    original rows. POS coordinates remain in native POSITION_ECI_CIS axes; no
    longitude/terrestrial conversion or claimed higher frame precision is added.
    """
    if science is None:
        if tl0_path is None: raise ValueError('tl0_path or decoded science required')
        science = read_science(tl0_path)
    pos = geo.read_pos(pos_path); azimuth = geo.read_azimuth(cpf_path)
    packets = np.asarray(fields['packet_index']); n = len(packets)
    times = np.asarray(fields['time']); ms = np.asarray(fields['ms_time']); telescopes = np.asarray(fields['tel_id'])
    if any(a.shape != (n,) for a in (packets, times, ms, telescopes)): raise ValueError('geometry keys must be equal-length row vectors')
    if np.any((packets < 0) | (packets >= len(science['gps_seconds']))): raise ValueError('packet index outside native input')
    packets = packets.astype(int)
    if not np.array_equal(times, science['gps_seconds'][packets]) or not np.array_equal(ms, science['centisecond'][packets]*10):
        raise ValueError('saved/native observation time mismatch')
    if not np.isin(telescopes, list(geo.TELESCOPE_ISPEC)).all(): raise ValueError('unsupported telescope')
    out = {name: np.full((n,3), np.nan) for name in ('view_vector','tp_eci','sc_eci_pos','sc_eci_vel')}
    out['ascending'] = np.full(n, b'?', dtype='S1')
    out.update(sc_lat=np.full(n,np.nan), sc_alt=np.full(n,np.nan))
    groups = {}
    for row, packet in enumerate(packets): groups.setdefault(int(packet), []).append(row)
    failed = Counter(); good_packets = 0
    for packet, rows in groups.items():
        try:
            seconds = int(science['gps_seconds'][packet]); cs = int(science['centisecond'][packet])
            _, bad = geo.source_mdc_flags(pos, seconds, cs)
            if bad: raise geo.GeometryInputError('source_mdc_failure')
            matrix, position, velocity, *_ = geo.attitude_and_state(pos, seconds, cs, max_gap_s)
            if np.linalg.norm(position) <= 0: raise geo.GeometryInputError('geometry_invalid')
            sc_lat, sc_alt, _ = geo.tangent_terms(position, position/np.linalg.norm(position))
            if not np.all(np.isfinite([sc_lat,sc_alt])): raise geo.GeometryInputError('geometry_invalid')
            # Validate all atmospheric views, matching geometry_for_packet's
            # packet-level failure behavior before assigning any enriched row.
            views = {}
            for telescope, ispec in geo.TELESCOPE_ISPEC.items():
                elevation = geo.corrected_elevation(float(science['telescope_elevation_degrees'][packet,5-ispec]), ispec)
                az, el = np.radians([azimuth[ispec-1], elevation])
                view = matrix @ np.array([np.cos(az)*np.cos(el), np.sin(az)*np.cos(el), np.sin(el)])
                norm = np.linalg.norm(view)
                if not np.isfinite(norm) or norm <= 0: raise geo.GeometryInputError('geometry_invalid')
                view /= norm; tangent = geo.tangent_position(position, view)
                if not np.all(np.isfinite(tangent)): raise geo.GeometryInputError('geometry_invalid')
                views[telescope] = view, tangent
            for row in rows:
                out['view_vector'][row], out['tp_eci'][row] = views[int(telescopes[row])]
                out['sc_eci_pos'][row] = position; out['sc_eci_vel'][row] = velocity
                out['ascending'][row] = ascending_flag(position, velocity)
                out['sc_lat'][row] = sc_lat; out['sc_alt'][row] = sc_alt
            good_packets += 1
        except geo.GeometryInputError as error: failed[error.reason] += 1
        except (ValueError, IndexError, FloatingPointError): failed['geometry_invalid'] += 1
    provenance = {name: 'Native POS ECI_CIS axes and v2 attitude interpolation; source MDC low-four-bit failure, coverage and gap guards preserved' for name in out}
    provenance.update(view_vector=provenance['view_vector']+'; CPF teleaz and current corrected telescope elevation; unit vector',
                      tp_eci=provenance['tp_eci']+'; native tangent_position, km',
                      sc_eci_pos=provenance['sc_eci_pos']+'; POSITION_ECI_CIS, km',
                      sc_eci_vel=provenance['sc_eci_vel']+'; VELOCITY_ECI_CIS, km/s',
                      sc_lat=provenance['sc_lat']+'; existing tangent_terms ellipsoid latitude at spacecraft, outward radial view leaves position unchanged, degrees',
                      sc_alt=provenance['sc_alt']+'; existing tangent_terms ellipsoid altitude at spacecraft, km',
                      ascending=provenance['ascending']+'; analytic latitude derivative sign, not historical stateful z-history approximation; turning/polar ambiguity ?')
    report = dict(packets=len(groups), geometry_available_packets=good_packets, unavailable_packets_by_reason=dict(failed),
                  geometry_available_rows=int(np.isfinite(out['view_vector']).all(axis=1).sum()), ascending_unknown_rows=int((out['ascending']==b'?').sum()),
                  coordinate_frame='Native supplied POS ECI_CIS; no terrestrial longitude transform or additional frame precision claimed', max_pos_gap_s=max_gap_s)
    return out, provenance, report
