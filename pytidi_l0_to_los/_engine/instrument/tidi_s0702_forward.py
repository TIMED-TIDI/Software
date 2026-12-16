"""Source-grounded S0702 F03/F05/F06 single-spectrum forward model.

This is a separate diagnostic path. Values below are the active DATA arrays and
post-CPF overrides in retrieveS0702-orig/load_params.F.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file
from scipy.special import j1

from tidi_los_inputs import BinningTable, target_binning_table
from tidi_s0702_fit import fit_spectrum

REFWN = np.array([13126.0, 13126.0])
NU = np.array([13100.8109, 13098.8373, 13093.6453, 13091.6999, 13086.1152, 13084.1934,
               13078.2116, 13076.3118, 13069.9459, 13068.0662, 13061.3115, 13059.4512])
STR = np.array([.0442, .0524, .0424, .0485, .0356, .0398, .0267, .0293, .0180, .0195, .0110, .0118])
EPR = np.array([58.43, 58.43, 100.15, 100.15, 152.98, 152.98, 216.92, 216.92, 291.94, 291.94, 378.04, 378.04])
DOTRANS = np.array([
    [[.0203, .1202, .5248, .2202, .0019, 0], [.0155, .0921, .5519, .2686, .0026, 0]],
    [[.0446, .2635, .3991, .0973, .0009, 0], [.0334, .2026, .4539, .1342, .0011, 0]],
    [[.0711, .3611, .3107, .0626, .0007, 0], [.0485, .2813, .3825, .0889, .0009, 0]],
    [[.1108, .4564, .2302, .0453, .0004, 0], [.0868, .4039, .2744, .0537, .0006, 0]],
])
FILTRAN = np.array([
    [[7.37245e-5, .000491811, .225502, .640714, .0297792, .00623925],
     [6.04504e-5, .000404794, .191487, .599611, .0336405, .00790599]],
    [[9.93487e-5, .000660349, .283522, .688160, .0249097, .00448695],
     [9.93487e-5, .000660349, .283522, .688160, .0249097, .00448695]],
    [[.000223874, .00150626, .466860, .718857, .0142146, .00209158],
     [.000182784, .00122229, .420092, .721574, .0167649, .00254552]],
    [[.000542067, .00360569, .662035, .660169, .00531923, .000872261],
     [.000445943, .00299220, .624949, .680075, .00668994, .000972075]],
])
TELESCOPE_FIELD = {45: 1, 135: 2, 225: 3, 315: 4}
ATOMIC_LINES = {5: (15868., 15867.88, 1., 24), 6: (17925., 17924.74, 1., 25)}


def _scalar(dataset, name: str) -> float:
    return float(np.asarray(dataset.variables[name].data))


def _sinc(value: np.ndarray) -> np.ndarray:
    return np.sinc(value / np.pi)


@dataclass(frozen=True)
class S0702Forward:
    configuration: int
    telescope: int
    flight_dir: str
    an: np.ndarray  # harmonic, channel, local line
    bn: np.ndarray
    strength: np.ndarray
    energy: np.ndarray
    t0: float
    hck: float
    tau: np.ndarray
    q: float
    oxygen: bool = True

    def shape(self, velocity: float, t_doppler: float, t_rot: float) -> np.ndarray:
        """Unit-brightness spectrum in Rayleighs per Rayleigh; continuum excluded."""

        n = np.arange(self.an.shape[0], dtype=float)
        attenuation = np.exp(self.tau * t_doppler)
        phase = 2 * np.pi * n * self.q * velocity
        f, g = np.cos(phase) * attenuation, np.sin(phase) * attenuation
        response = np.einsum('ncl,n->cl', self.an, f) - np.einsum('ncl,n->cl', self.bn, g)
        correction = np.exp(self.hck * self.energy * (1 / self.t0 - 1 / t_rot)) * self.t0 / t_rot if self.oxygen else np.ones_like(self.energy)
        return response @ (self.strength * correction)

    def spectrum(self, velocity: float, t_doppler: float, t_rot: float, brightness: float, continuum: float) -> np.ndarray:
        return brightness * self.shape(velocity, t_doppler, t_rot) + continuum

    def spectrum_and_jacobian(self, brightness: float, velocity: float, t_doppler: float,
                              t_rot: float, continuum: float) -> tuple[np.ndarray, np.ndarray]:
        """Spectrum and analytic columns in source state order."""

        n = np.arange(self.an.shape[0], dtype=float)
        phase = 2*np.pi*n*self.q*velocity
        attenuation = np.exp(self.tau*t_doppler)
        f, g = np.cos(phase)*attenuation, np.sin(phase)*attenuation
        response = np.einsum('ncl,n->cl', self.an, f)-np.einsum('ncl,n->cl', self.bn, g)
        wind_response = np.einsum('ncl,n->cl', self.an, -g*2*np.pi*n*self.q)-np.einsum('ncl,n->cl', self.bn, f*2*np.pi*n*self.q)
        temp_response = np.einsum('ncl,n->cl', self.an, f*self.tau)-np.einsum('ncl,n->cl', self.bn, g*self.tau)
        correction = np.exp(self.hck*self.energy*(1/self.t0-1/t_rot))*self.t0/t_rot if self.oxygen else np.ones_like(self.energy)
        line = self.strength*correction
        shape = response @ line
        d_rot = response @ (line*(self.hck*self.energy/t_rot**2-1/t_rot)) if self.oxygen else np.zeros(self.an.shape[1])
        jacobian = np.column_stack((shape, brightness*(wind_response @ line),
                                    brightness*(temp_response @ line), brightness*d_rot,
                                    np.ones(self.an.shape[1])))
        return brightness*shape+continuum, jacobian

    def fit(self, spectrum: np.ndarray, variance: np.ndarray, zero_wind: float,
            trace: bool = False, source_reset_width: bool = True, minimum_usable_bins: int = 0) -> dict[str, float | bool]:
        """Active source-equation fitter; existing callers retain the same interface."""

        return fit_spectrum(self, spectrum, variance, zero_wind, trace=trace, source_reset_width=source_reset_width, minimum_usable_bins=minimum_usable_bins)


def make_forward(cpf_path: str | Path, configuration: int, telescope: int, flight_dir: str,
                 table_id: int, *, binning_table: BinningTable | None = None,
                 transmission: float | None = None) -> S0702Forward:
    """Compute INST_COEF; F05/F06 require caller-supplied trans_crv transmission."""

    if configuration not in (3, 4, 5, 6): raise ValueError('S0702 model supports FWC 3/4/5/6 only')
    if telescope not in TELESCOPE_FIELD or flight_dir not in ('F', 'B'): raise ValueError('invalid telescope/flight direction')
    if configuration in ATOMIC_LINES and (transmission is None or not np.isfinite(transmission) or transmission < 0):
        raise ValueError('F05/F06 require finite nonnegative caller-supplied trans_crv transmission')
    mode = configuration - 1; offset = {3: 12, 4: 18, 5: 24, 6: 25}[configuration]
    nlines = 1 if configuration in ATOMIC_LINES else 6
    line = slice(offset, offset + nlines); local = slice(0, 6) if configuration == 3 else slice(6, 12)
    with netcdf_file(cpf_path, 'r', mmap=False) as dataset:
        pi = _scalar(dataset, 'PI'); afac = _scalar(dataset, 'afac'); t0 = _scalar(dataset, 'line_str_ref_temp')
        hck = _scalar(dataset, 'hck'); cl = _scalar(dataset, 'light_speed')
        gap = 2.2036; fsr = .5 / gap; cfsr = cl * fsr
        reflectivity = float(np.asarray(dataset.variables['etrefl'][:])[mode])
        bow = np.asarray(dataset.variables['inv_bow_finesse'][:], dtype=float)[line]
        tilt = np.asarray(dataset.variables['inv_tilt_finesse'][:], dtype=float)[line]
        roughness = _scalar(dataset, 'etroughness'); azi = _scalar(dataset, 'avg_tele_azi')
        dazi = _scalar(dataset, 'fov_width'); vsat = _scalar(dataset, 'sat_velocity')
        rp = _scalar(dataset, 'ref_ellips_equat_rad'); sat_alt = _scalar(dataset, 'sat_alt')
        mode_alt = float(np.asarray(dataset.variables['mode_alt'][:])[mode])
        dx = _scalar(dataset, 'pixsiz') * 1e-4; flen = 57.3
    binning = target_binning_table(table_id) if binning_table is None else binning_table
    if binning.table_id != table_id: raise ValueError('binning table ID differs from requested ID')
    field = TELESCOPE_FIELD[telescope]
    count = int(binning.field_size[field]); initial = binning.initial_pixel[:count, field]
    final = binning.final_pixel[:count, field]
    theta = (initial + final + 1) * dx / (2 * flen)
    dtheta = (final + 1 - initial) * dx / flen
    nu0, nur = (ATOMIC_LINES[configuration][0], np.array([ATOMIC_LINES[configuration][1]])) if configuration in ATOMIC_LINES else (REFWN[configuration - 3], NU[local])
    dep = np.arccos((rp + mode_alt) / (rp + sat_alt))
    nfi = nu0 * np.cos(dep) * vsat * np.sin(np.deg2rad(azi)) * dazi * pi / (180 * cfsr)
    nai = nu0 * theta * dtheta / fsr
    dma = nu0 * gap * (theta**2 + dtheta**2 / 4)
    rr = (1 - reflectivity) / (1 + reflectivity)
    n = np.arange(1, 16, dtype=float)[:, None]
    x_tilt = pi * n * tilt[None, :]
    tilt_factor = np.ones_like(x_tilt); active = x_tilt != 0
    tilt_factor[active] = 2 * j1(x_tilt[active]) / x_tilt[active]
    amplitude = (2 * rr * reflectivity**n * _sinc(pi*n*nfi) * _sinc(pi*n*bow[None, :]) *
                 tilt_factor * np.exp(-8 * (pi*n*nu0*roughness)**2))
    amplitude = amplitude[:, None, :] * _sinc(pi*n[:, :, None]*nai[None, :, None])
    phase = 2*pi*n[:, :, None] * ((nur[None, None, :] - nu0)/fsr - dma[None, :, None] + bow[None, None, :]/2)
    an = np.concatenate((np.full((1, count, nlines), rr), amplitude * np.cos(phase)))
    bn = np.concatenate((np.zeros((1, count, nlines)), amplitude * np.sin(phase)))
    toward = (flight_dir == 'F' and telescope in (45, 315)) or (flight_dir == 'B' and telescope in (135, 225))
    trans = (DOTRANS if configuration == 3 else FILTRAN)[field - 1, int(toward)] if configuration in (3, 4) else np.array([transmission])
    harmonics = np.arange(16, dtype=float)
    tau = -(gap**2/t0) * (2*pi*harmonics)**2 * (afac**2*t0/(32 if configuration in (3, 4) else 16)) * nu0**2
    strength = STR[local]*trans if configuration in (3, 4) else np.array([ATOMIC_LINES[configuration][2]*transmission])
    energy = EPR[local] if configuration in (3, 4) else np.zeros(1)
    return S0702Forward(configuration, telescope, flight_dir, an, bn, strength, energy,
                        t0, hck, tau, nu0/cfsr, configuration in (3, 4))
