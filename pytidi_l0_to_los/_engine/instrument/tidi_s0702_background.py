"""Active S0702 REMOVE_BACKGROUND path for operational BGD/SHP inputs."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file


@dataclass(frozen=True)
class BackgroundResult:
    rate: np.ndarray
    status: np.ndarray
    coefficients: np.ndarray
    adjustment: np.ndarray
    local_count: np.ndarray
    overflow: np.ndarray
    removed_counts: np.ndarray | None = None


class S0702Background:
    """BGD state selection, local quadratic, SHP reconstruction and edge update."""

    def __init__(self, path: str | Path, shape_path: str | Path, bias: np.ndarray, gain: np.ndarray, legacy):
        self.legacy = legacy
        self.bias = np.asarray(bias, float)
        self.gain = np.asarray(gain, float)
        with netcdf_file(path, 'r', mmap=False) as dataset:
            shape_name = bytes(dataset.shapes_file).decode().strip()
            if Path(shape_path).name != shape_name: raise ValueError(f'BGD requires {shape_name}')
            self.order = int(np.asarray(dataset.variables['norder'].data))
            time = np.asarray(dataset.variables['time'][:], float)
            self.time = time.astype(np.int64)
            self.gain_number = np.asarray(dataset.variables['gain'][:], int)
            self.integration = np.asarray(dataset.variables['int_period'][:], float)
            self.wheels = np.asarray(dataset.variables['fw_positions'][:], int)
            self.coefficients = np.asarray(dataset.variables['coefs'][:, :self.order], float)
            status = np.asarray(dataset.variables['p_status'][:], int)
            spectra = np.asarray(dataset.variables['spectra'][:], float)
            # The linked read_bckgnd_rec rejects invalid records; saturation is
            # additionally rejected by REMOVE_BACKGROUND itself.
            good = (status == 0) & np.all(spectra <= 4090, axis=1)
            last = -np.inf
            for index in np.flatnonzero(good):
                if self.time[index] <= last: good[index] = False
                else: last = self.time[index]
            self.good = good
        with netcdf_file(shape_path, 'r', mmap=False) as dataset:
            if int(dataset.model_order) != self.order: raise ValueError('BGD/SHP order differs')
            self.mean = {}; self.kernel = {}
            for number in np.unique(self.gain_number):
                self.mean[int(number)] = np.asarray(dataset.variables[f'bg0_G{number}'][:], float)
                self.kernel[int(number)] = np.asarray(dataset.variables[f'bgKernal_G{number}'][:], float)

    def __getattr__(self, name):
        return getattr(self.legacy, name)

    @staticmethod
    def state(scan_table: int, fw1: int, fw2: int) -> tuple[int, int]:
        if scan_table == 14500 and fw2 == 1: return 1, 3
        if scan_table in (14700, 14710, 14720) and fw2 == 3: return 2, 1
        if scan_table == 14300 and fw1 == 8: return 3, fw2
        if scan_table == 14301 and fw1 in (7, 8): return 3, fw2
        return 0, fw2

    @staticmethod
    def quadratic(seconds: np.ndarray, values: np.ndarray, target: int) -> tuple[np.ndarray, int, bool]:
        dt = seconds.astype(np.float64)-int(target)
        keep = abs(dt) < 500
        dt = dt[keep]; values = values[keep]
        if len(dt) == 0: return np.zeros(values.shape[1]), 0, True
        weight = 1.0/(1.0+0.01*dt**8)
        basis = np.column_stack((np.ones(len(dt)), dt, dt*dt))
        gram = basis.T @ (weight[:, None]*basis) + np.eye(3)*1e-10
        rhs = basis.T @ (weight[:, None]*values)
        determinant = np.linalg.det(gram)
        if not np.isfinite(determinant) or determinant == 0: return np.zeros(values.shape[1]), len(dt), True
        return np.linalg.solve(gram, rhs)[0], len(dt), False

    @staticmethod
    def edge_mask(raw: np.ndarray, variance: np.ndarray) -> np.ndarray:
        mask = np.zeros(255, bool)
        for indices in (np.arange(10), np.arange(244, 255)):
            active = [int(index) for index in indices if 0 < variance[index] < 9e11]
            while len(active) > 2:
                values = raw[active]
                spread = float(np.std(values, ddof=1))
                snr = float(np.mean(values)/spread) if spread > 0 else 0.0
                if snr >= 30: break
                active.remove(active[int(np.argmax(abs(values)))])
            mask[active] = True
        return mask

    def evaluate(self, time: np.ndarray, gain_index: np.ndarray, integration: np.ndarray,
                 fw1: np.ndarray, fw2: np.ndarray, scan_table: np.ndarray,
                 raw_spectral_order: np.ndarray) -> BackgroundResult:
        time = np.asarray(time, float); gain_index = np.asarray(gain_index, int)
        integration = np.asarray(integration, float); fw1 = np.asarray(fw1, int)
        fw2 = np.asarray(fw2, int); scan_table = np.asarray(scan_table, int)
        raw = np.asarray(raw_spectral_order, float)
        if raw.shape != (len(time), 255): raise ValueError('expected 255 raw channels per record')
        output = np.empty_like(raw); removed_counts = np.empty_like(raw); status = np.ones(len(time), np.int8)
        coefficients = np.zeros((len(time), self.order)); adjustment = np.zeros_like(coefficients)
        local_count = np.zeros(len(time), int); overflow = np.zeros(len(time), bool)
        for row in range(len(time)):
            gain_number = int(gain_index[row])+1
            if gain_number not in self.mean: raise ValueError(f'missing SHP gain {gain_number}')
            branch, source_fw2 = self.state(int(scan_table[row]), int(fw1[row]), int(fw2[row]))
            keep = self.good & (self.gain_number == gain_number)
            # Both source records hold the integration period as REAL*4.
            keep &= self.integration.astype(np.float32) == np.float32(integration[row])
            if branch == 3: keep &= np.isin(self.wheels[:, 0], (7, 8))
            else: keep &= self.wheels[:, 1] == source_fw2
            coef, count, fallback = self.quadratic(self.time[keep], self.coefficients[keep], int(time[row]))
            coefficients[row] = coef; local_count[row] = count
            if fallback: status[row] = 6
            mean, kernel = self.mean[gain_number], self.kernel[gain_number]
            if mean.shape != (255,) or kernel.shape != (self.order, 255): raise ValueError('SHP basis shape differs')
            bg_counts = mean + coef @ kernel
            raw_counts = raw[row, ::-1]-1.0
            counts = raw_counts.copy()
            if branch in (1, 2):
                channel = np.arange(255, dtype=float)
                correction = -5.3392e-05*channel**2-0.16449*channel+56.75
                counts = counts + (-correction if branch == 1 else correction)
            variance = (raw_counts-self.bias[gain_index[row]])/(self.gain[gain_index[row]]*integration[row]**2)
            residual = counts-bg_counts
            edge = self.edge_mask(counts, variance)
            if np.any(edge):
                weighted = kernel[:, edge]/variance[edge]
                gram = weighted @ kernel[:, edge].T
                regularization = np.array([1e-8, 1e-8] + [1e8]*(self.order-2), float)
                gram.flat[::self.order+1] += regularization
                rhs = weighted @ residual[edge]
                update = np.linalg.solve(gram, rhs)
                proposed = residual-update @ kernel
                if np.all(np.isfinite(proposed)) and np.all(abs(proposed) <= 4096):
                    adjustment[row] = update; bg_counts += update @ kernel
                else: overflow[row] = True
            # Source removes background in counts before dividing by integration.
            # The outer Python calibration subtracts bias separately, so offset it here.
            removed_counts[row] = bg_counts[::-1]
            effective_bg = bg_counts + raw_counts-counts
            output[row] = ((effective_bg-self.bias[gain_index[row]])/integration[row])[::-1]
        return BackgroundResult(output, status, coefficients, adjustment, local_count, overflow, removed_counts)

    def rate(self, time: np.ndarray, gain_index: np.ndarray, **kwargs) -> np.ndarray:
        if not kwargs: return self.legacy.rate(time, gain_index)
        return self.evaluate(time, gain_index, **kwargs).rate
