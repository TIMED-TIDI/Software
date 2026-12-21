"""Port of filterTransmission/trans_crv.F (revision 1.7) for the S0702 CPF."""
from __future__ import annotations

from pathlib import Path
import numpy as np
from scipy.io import netcdf_file

PRE_OVERRIDE_WAVENUMBER = {5: 15868.88, 6: 17924.74}
FWPOS_MAP = (1, 8, 7, 6, 5, 4, 3, 2)


class TransmissionError(ValueError):
    def __init__(self, status: int, message: str):
        self.status = status
        super().__init__(message)


def _read(dataset, name: str, size: int | None = None) -> np.ndarray:
    if name not in dataset.variables: raise TransmissionError(2, f'CPF variable {name} missing')
    value = np.asarray(dataset.variables[name].data, dtype=float).ravel().copy()
    if size is not None and len(value) != size: raise TransmissionError(5, f'CPF variable {name} has wrong size')
    if not np.all(np.isfinite(value)): raise TransmissionError(5, f'CPF variable {name} is nonfinite')
    return value


def _interpolate(wavenum: np.ndarray, transmission: np.ndarray, target: np.ndarray) -> np.ndarray:
    if len(wavenum) < 2 or len(wavenum) != len(transmission) or np.any(np.diff(wavenum) <= 0):
        raise TransmissionError(5, 'invalid CPF transmission curve')
    # Fortran searches 2..nvals-1 and uses the final pair if no point is greater.
    index = np.searchsorted(wavenum, target, side='right').clip(1, len(wavenum)-1)
    left = index-1
    return transmission[left]+(transmission[index]-transmission[left])*(target-wavenum[left])/(wavenum[index]-wavenum[left])


def transmission(cpf_path: str | Path, configuration: int, wavenumber: float, temperature_c: float) -> np.ndarray:
    """Return (cal, tel1, tel2, tel3, tel4); raise with source status 1–5."""
    if configuration not in (5, 6): raise TransmissionError(5, 'unsupported spectral filter configuration')
    if not np.isfinite(temperature_c) or abs(temperature_c) > 100: raise TransmissionError(4, 'filter housing temperature out of bounds')
    if not np.isfinite(wavenumber): raise TransmissionError(5, 'invalid wavenumber')
    with netcdf_file(cpf_path, 'r', mmap=False) as cpf:
        wheels = _read(cpf, 'fw_comb')
        if len(wheels) % 2: raise TransmissionError(5, 'invalid CPF wheel combinations')
        first, second = map(int, wheels.reshape(-1, 2)[configuration-1])
        wheel, command = (1, first) if second == 1 else (2, second)
        if wheel not in (1, 2) or command not in range(1, 9): raise TransmissionError(5, 'invalid filter wheel mapping')
        position = FWPOS_MAP[command-1]
        if (wheel, position) in ((1, 4), (2, 1)): raise TransmissionError(1, 'glass position requested')
        suffix = f'{wheel}{position}'
        pi = _read(cpf, 'PI', 1)[0]; deg2rad = _read(cpf, 'deg2rad', 1)[0]
        beam = _read(cpf, 'hw_beam_deg', 1)[0]*deg2rad
        start = _read(cpf, 'annurad_strt', 5); end = _read(cpf, 'annurad_end', 5)
        temp0 = _read(cpf, 'tempcoeff0', 1)[0]; temp1 = _read(cpf, 'tempcoeff1', 1)[0]
        refraction = _read(cpf, f'refract_idx{wheel}', 8)[position-1]
        center = _read(cpf, f'filtcent{wheel}', 8)[position-1]
        halfwidth = _read(cpf, f'filtwid_hm{wheel}', 8)[position-1]
        tilt = _read(cpf, f'filt_tilt{wheel}', 8)[position-1]
        wave = _read(cpf, f'wavenum_{suffix}')
        curve = _read(cpf, f'xmission_{suffix}', len(wave))
        if len(wave) > 2075 or len(wave) < 3 or wavenumber < wave[0]+10 or wavenumber > wave[-1]-10:
            raise TransmissionError(3, 'wavenumber outside filter curve interior')
        if refraction <= 0 or halfwidth <= 0 or np.any(end <= start): raise TransmissionError(5, 'invalid filter geometry')
        if suffix != '15':
            alpha = (beam/refraction)**2
            x = .5*alpha*center/halfwidth
            shift = .25*alpha*center
            wave = wave-shift; center -= shift
            wave = center+(wave-center)/np.sqrt(1+x*x)
            curve = curve/(np.arctan(x)/x)
        thermal = 1+temp1*(temperature_c-temp0)
        wave *= thermal; center *= thermal
        arg = ((tilt*deg2rad)/refraction)**2
        a = center/halfwidth*arg
        curve /= 1+(a/2)**2
        width = np.sqrt(1+a*a)
        wave = (center+(wave-center)*width)*(1+arg/2)
        center *= 1+arg/2
        scene_width = halfwidth*width/center
        x = deg2rad/refraction
        factor = np.mean(((end*x)**2-(start*x)**2)/scene_width/2)
        curve *= np.arctan(factor)/factor
        wave = center+(wave-center)*np.sqrt(1+factor*factor)
        field_shift = center*(start**2+end**2)*deg2rad**2/(4*refraction**2)
        field = _interpolate(wave, curve, wavenumber-field_shift)
        glass = '14' if wheel == 2 else '21'
        glass_wave = _read(cpf, f'wavenum_{glass}')
        glass_curve = _read(cpf, f'xmission_{glass}', len(glass_wave))
        if wavenumber < glass_wave[0] or wavenumber > glass_wave[-1]: raise TransmissionError(3, 'wavenumber outside glass curve')
        result = field*_interpolate(glass_wave, glass_curve, np.asarray(wavenumber))
    if not np.all(np.isfinite(result)): raise TransmissionError(5, 'nonfinite transmission')
    return result


def atomic_transmission(cpf_path: str | Path, configuration: int, temperature_c: float) -> np.ndarray:
    return transmission(cpf_path, configuration, PRE_OVERRIDE_WAVENUMBER[configuration], temperature_c)
