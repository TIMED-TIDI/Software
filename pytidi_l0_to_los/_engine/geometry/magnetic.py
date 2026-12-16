"""Python forward port of supplied AACGM v1.5 / IGRF-1995 geometry.

The historical model is retained for product compatibility, not advertised as
a contemporary geomagnetic model. Official LOS observations are never inputs.
"""

from functools import lru_cache
import hashlib
from pathlib import Path
import re

import numpy as np

SOURCE = Path(__file__).resolve().parents[1] / "original_official_retrieve_dirs/retrieveS0704/sfc_conv.F"
SOURCE_SHA256 = "ac7d85350c304a8770f1637b306673562c4e0033dfe5bfcd1241323e02b376dc"
MODEL = "AACGM v1.5, supplied IGRF-1995 coefficients"


@lru_cache(maxsize=1)
def load_coefficients():
    """Read immutable source DATA constants; no Fortran execution is needed."""
    raw = SOURCE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("Magnetic coefficient source changed; audit its provenance before use")
    coeff = np.full((121, 3, 3, 2), np.nan)
    pattern = r"DATA\s*\(D_COEF\(J,(\d),(\d),(\d)\),J=(\d+),(\d+)\)/(.*?)/"
    for a, h, d, start, stop, body in re.findall(pattern, raw.decode(), re.S):
        values = [float(v.replace("D", "E")) for v in re.findall(r"[+-]?\d+\.\d+D[+-]?\d+", body)]
        if len(values) != int(stop) - int(start) + 1:
            raise ValueError("Incomplete magnetic coefficient block")
        coeff[int(start) - 1:int(stop), int(a) - 1, int(h) - 1, int(d) - 1] = values
    if not np.isfinite(coeff).all():
        raise ValueError("Incomplete magnetic coefficient table")
    coeff.flags.writeable = False
    return coeff


def real_harmonics(colatitude, longitude, order=10):
    """Unnormalized real basis from rylm.F; angles are radians, index l(l+1)+m."""
    theta, phi = np.broadcast_arrays(colatitude, longitude)
    out = np.zeros(theta.shape + ((order + 1) ** 2,))
    out[..., 0] = 1
    if order == 0:
        return out
    c = np.cos(theta)
    out[..., 2] = c
    for l in range(1, order):
        out[..., (l + 1) * (l + 2)] = ((2 * l + 1) * c * out[..., l * (l + 1)] - l * out[..., (l - 1) * l]) / (l + 1)
    q_factor = -np.sin(theta) * np.exp(1j * phi)
    q = np.ones(theta.shape, dtype=complex)
    for m in range(1, order + 1):
        q = (2 * m - 1) * q_factor * q
        out[..., m * (m + 1) + m] = q.real
        out[..., m * (m + 1) - m] = -q.imag
        for l in range(m + 1, order + 1):
            for sign in (-1, 1):
                prior = out[..., (l - 1) * l + sign * m]
                second = out[..., (l - 2) * (l - 1) + sign * m] if l > m + 1 else 0
                out[..., l * (l + 1) + sign * m] = ((2 * l - 1) * c * prior - (l + m - 1) * second) / (l - m)
    return out


def _forward(latitude, longitude, altitude, coeff):
    basis = real_harmonics(np.deg2rad(90 - latitude), np.deg2rad(longitude))
    h = altitude / 1200
    xyz = basis @ coeff[:, :, 0, 0] + h[:, None] * (basis @ coeff[:, :, 1, 0]) + h[:, None] ** 2 * (basis @ coeff[:, :, 2, 0])
    radius = np.linalg.norm(xyz, axis=-1)
    good = np.isfinite(radius) & (radius >= .9) & (radius <= 1.1)
    unit = xyz / np.where(good, radius, 1)[:, None]
    dipole_lat = np.rad2deg(np.arcsin(np.clip(unit[:, 2], -1, 1)))
    # ALTITUDE_TO_CGM uses mean Earth radius, not the ellipsoid's local radius.
    ra = np.maximum(np.cos(np.deg2rad(dipole_lat)) ** 2, 1e-9)
    r0 = np.maximum((1 + altitude / 6371.2) / ra, .9999999)
    mlat = np.copysign(np.rad2deg(np.arccos(np.sqrt(1 / r0))), dipole_lat)
    mlon = np.rad2deg(np.arctan2(unit[:, 1], unit[:, 0]))
    mlon[(np.abs(unit[:, 0]) < 1e-8) & (np.abs(unit[:, 1]) < 1e-8)] = 0
    return np.where(good, mlat, np.nan), np.where(good, mlon, np.nan), good


def geographic_to_magnetic(latitude, longitude, altitude_km, chunk_size=8192):
    """Return (latitude, longitude, status), broadcasting numeric inputs.

    Input latitude is degrees and longitude is east-positive degrees in
    [-360, 360]; altitude is km. Output longitude is in [-180, 180]. Status
    follows source: -2 invalid height, -8 latitude, -16 longitude, -32 invalid
    unit-sphere fit. Non-finite inputs receive the corresponding input error.
    Invalid outputs are NaN for the writer to convert to its missing sentinel.
    The retrieval supplies its geographic latitude directly (no extra
    geodetic/geocentric conversion), matching retrieve.F's CNV$COORD calls.
    """
    if chunk_size < 1:
        raise ValueError("chunk_size must be positive")
    lat, lon, alt = np.broadcast_arrays(np.asarray(latitude, float), np.asarray(longitude, float), np.asarray(altitude_km, float))
    shape = lat.shape
    lat, lon, alt = lat.ravel(), lon.ravel(), alt.ravel()
    mlat, mlon = np.full(lat.size, np.nan), np.full(lat.size, np.nan)
    status = np.zeros(lat.size, dtype=np.int16)
    # Assign in reverse order to preserve the Fortran validation precedence.
    status[~np.isfinite(lon) | (np.abs(lon) > 360)] = -16
    status[~np.isfinite(lat) | (np.abs(lat) > 90)] = -8
    status[~np.isfinite(alt) | (alt < 0) | (alt > 2000)] = -2
    indices = np.flatnonzero(status == 0)
    coefficients = load_coefficients()
    for start in range(0, len(indices), chunk_size):
        ix = indices[start:start + chunk_size]
        mlat[ix], mlon[ix], good = _forward(lat[ix], lon[ix] % 360, alt[ix], coefficients)
        status[ix[~good]] = -32
    return mlat.reshape(shape), mlon.reshape(shape), status.reshape(shape)
