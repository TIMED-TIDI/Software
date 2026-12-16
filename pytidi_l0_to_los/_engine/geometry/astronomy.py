"""Offline Python solar/lunar geometry in the supplied source ECI convention."""
import numpy as np

FIELDS = ('tp_lon', 'sc_lon', 'tp_lst', 'sc_lst', 'sc_sza', 'tp_lza', 'sc_lza', 'tp_sscat', 'tp_lscat')


def unit(v):
    v = np.asarray(v, float); norm = np.linalg.norm(v, axis=-1)
    return np.divide(v, norm[..., None], out=np.full_like(v, np.nan), where=norm[..., None] > 0)


def angle(a, b):
    return np.degrees(np.arccos(np.clip(np.sum(unit(a)*unit(b), axis=-1), -1., 1.)))


def local_solar_time(position, sun):
    """Source viewing_geometry convention: noon points at the Sun's meridian."""
    p = np.asarray(position); s = np.asarray(sun)
    hour = 12.+np.arctan2(s[..., 0]*p[..., 1]-s[..., 1]*p[..., 0], s[..., 0]*p[..., 0]+s[..., 1]*p[..., 1])*12./np.pi
    return np.where(np.hypot(p[..., 0], p[..., 1]) > 0, hour % 24., np.nan)


def longitude(position, gast):
    """Source ECI right ascension minus Greenwich apparent sidereal angle.

    POS ECI_CIS coordinates are used as supplied, as in OA_LIMB_CALC. This
    preserves that source convention; it is not a claim that POS axes have
    independently been identified as modern GCRS or true-of-date coordinates.
    """
    p = np.asarray(position)
    return np.where(np.hypot(p[..., 0], p[..., 1]) > 0, (np.degrees(np.arctan2(p[..., 1], p[..., 0]))-gast) % 360., np.nan)


def from_vectors(spacecraft, tangent, view, sun, moon, gast):
    """Angles use Earth-centered body vectors, not observer-parallax corrections."""
    return dict(tp_lon=longitude(tangent, gast), sc_lon=longitude(spacecraft, gast),
                tp_lst=local_solar_time(tangent, sun), sc_lst=local_solar_time(spacecraft, sun), sc_sza=angle(spacecraft, sun),
                tp_lza=angle(tangent, moon), sc_lza=angle(spacecraft, moon), tp_sscat=angle(view, sun), tp_lscat=angle(view, moon))


def enrich_astronomy(fields):
    """Fill nine fields from independent saved ECI vectors; no external downloads."""
    from astropy import __version__ as astropy_version
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time
    from astropy.utils import iers
    iers.conf.auto_download = False
    seconds = np.asarray(fields['time'], np.int64)+np.asarray(fields['ms_time'], float)/1000.
    n = len(seconds); unique, inverse = np.unique(seconds, return_inverse=True)
    t = Time(unique, format='gps')
    # Explicit bundled table keeps execution offline and reproducible. Its
    # historical 2009 coverage is checked rather than extrapolated to tail days.
    table = iers.IERS_B.open(iers.IERS_B_FILE)
    if np.any((t.utc.mjd < table['MJD'][0].value) | (t.utc.mjd > table['MJD'][-1].value)): raise ValueError('time outside bundled IERS-B coverage')
    with iers.earth_orientation_table.set(table): gast = t.sidereal_time('apparent', 'greenwich').degree
    earth = get_body_barycentric('earth', t, ephemeris='builtin')
    sun = (get_body_barycentric('sun', t, ephemeris='builtin')-earth).xyz.value.T
    moon = (get_body_barycentric('moon', t, ephemeris='builtin')-earth).xyz.value.T
    vectors = [np.asarray(fields[name], float) for name in ('sc_eci_pos', 'tp_eci', 'view_vector')]
    if any(v.shape != (n, 3) for v in vectors): raise ValueError('expected ECI vectors with shape (rows, 3)')
    good = np.ones(n, bool)
    for v in vectors: good &= np.isfinite(v).all(axis=1) & ~(v == -99999).all(axis=1) & ~(v == -99).all(axis=1) & (np.linalg.norm(v, axis=1) > 0)
    result = from_vectors(*vectors, sun[inverse], moon[inverse], gast[inverse])
    for name in result: result[name][~good] = np.nan
    provenance = {name: 'Python Astropy builtin geometric Earth-centered Sun/Moon; GPS time; source viewing_geometry radial/LOS-angle and local-solar-time definitions; existing POS guards retained' for name in result}
    for name in ('tp_lon', 'sc_lon'): provenance[name] = 'Supplied POS ECI_CIS right ascension minus Astropy apparent Greenwich sidereal time with bundled IERS-B; source OA_LIMB_CALC axis convention; no longitude fitting or reference inputs'
    report = dict(astropy_version=astropy_version, ephemeris='Astropy builtin, geometric Earth-centered vectors', earth_orientation='Bundled IERS-B; no downloads or extrapolation',
                  epoch='GPS seconds from 1980-01-06 plus ms_time; Astropy handles GPS/UTC/TT/TDB conversions',
                  coordinate_convention='Supplied source POS ECI_CIS axes; RA minus GAST; no unverified additional precession rotation',
                  valid_rows=int(good.sum()), missing_rows=int((~good).sum()), fields=list(FIELDS), time_samples=len(unique))
    return result, provenance, report


def native_spacecraft_longitude(fields, pos_path):
    """Interpolate the native geodetic POS longitude along the short arc.

    Original PVAT_INTERP uses POSITION_LAT_LON_HGT, not ECI right ascension.
    Its scalar interpolation across 0/360 or -180/180 can create large false
    jumps; circular interpolation avoids those without consulting reference LOS.
    """
    from scipy.io import netcdf_file
    with netcdf_file(pos_path, mmap=False) as ds:
        clock = ds.variables['SPACECRAFT_TIME'][:].astype(np.int64)
        vernier = ds.variables['POSITION_TIME_VERNIER'][:].copy()
        lon = ds.variables['POSITION_LAT_LON_HGT'][:, 1].astype(float)
    seconds = np.asarray(fields['time'], np.int64); time = seconds+np.asarray(fields['ms_time'], float)/1000.
    j = np.searchsorted(clock, seconds, side='right')-1
    support = (j >= 0) & (j+1 < len(clock)); j = np.clip(j, 0, len(clock)-2)
    t0 = clock[j]+np.trunc(vernier[j]/1000.)/1000.
    t1 = clock[j+1]+np.trunc(vernier[j+1]/1000.)/1000.
    support &= (t1 > t0) & (t1-t0 <= 2.) & np.isfinite(lon[j]) & np.isfinite(lon[j+1])
    # The saved vectors already enforce source MDC, native coverage and gap guards.
    position = np.asarray(fields['sc_eci_pos'], float)
    support &= np.isfinite(position).all(axis=1) & ~(position == -99999).all(axis=1)
    weight = np.clip(np.divide(time-t0,t1-t0,out=np.zeros_like(time),where=t1>t0),0.,1.)
    step = lon[j+1]-lon[j]; shortest = (step+180.) % 360.-180.
    circular = (lon[j]+weight*shortest) % 360.
    scalar = lon[j]*(1-weight)+lon[j+1]*weight
    circular[~support] = np.nan; scalar[~support] = np.nan
    crossing = support & (np.abs(step) > 180)
    return circular, dict(native_scalar_longitude=scalar, native_wrap_crossing=crossing), dict(available_rows=int(support.sum()), wrap_crossing_rows=int(crossing.sum()),
              source='Native POS POSITION_LAT_LON_HGT longitude; existing millisecond position-vernier interpolation and MDC/coverage guards',
              policy='Shortest-arc longitude interpolation; intentionally does not reproduce legacy scalar wrap jumps')
