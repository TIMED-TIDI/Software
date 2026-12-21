"""Isolated S0704 candidate: active source derives free spectral range from line frequency.

Only the UFSR assignment differs from the existing fitter. Per-fit deterministic
random resets remain unchanged to preserve subset/full reproducibility.
"""

from __future__ import annotations

import numpy as np


class _Ran1:
    """Per-fit version of ran1.F's Park–Miller shuffle, seeded as FIT_SPECTRUM."""

    def __init__(self):
        self.seed, self.iy, self.table = -4221954, 0, [0]*32

    def draw(self):
        ia, im, iq, ir, ndiv = 16807, 2147483647, 127773, 2836, 67108864
        if self.seed <= 0 or self.iy == 0:
            self.seed = max(-self.seed, 1)
            for j in range(40, 0, -1):
                k = self.seed // iq
                self.seed = ia*(self.seed-k*iq)-ir*k
                if self.seed < 0: self.seed += im
                if j <= 32: self.table[j-1] = self.seed
            self.iy = self.table[0]
        k = self.seed // iq
        self.seed = ia*(self.seed-k*iq)-ir*k
        if self.seed < 0: self.seed += im
        j = self.iy // ndiv
        self.iy, self.table[j] = self.table[j], self.seed
        return min(self.iy/im, 1-1.2e-7)


def guard_state(state, start_brightness, start_temp, zero_wind, ufsr, rng, configuration=3):
    """Apply active source reset/wrap branches; return guarded state and NOT_OK bits."""

    state = np.array(state, dtype=float, copy=True)
    not_ok = 0
    reset_fraction = .35 if configuration in (5, 6) else .15
    if state[2] < 25: state[2], not_ok = start_temp, not_ok+4
    if state[3] < 25: state[3], not_ok = start_temp, not_ok+8
    if state[0] < 0:
        state[0], not_ok = start_brightness, not_ok+2
        state[1] = rng.reset(zero_wind,ufsr) if hasattr(rng,'reset') else zero_wind + reset_fraction*ufsr*(2*rng.draw()-1)
    delta = state[1]-zero_wind
    if abs(delta) >= 10*ufsr:
        not_ok += 16
        state[1] = rng.reset(zero_wind,ufsr) if hasattr(rng,'reset') else zero_wind + reset_fraction*ufsr*(2*rng.draw()-1)
    delta = state[1]-zero_wind
    if .55*ufsr < abs(delta) < 10*ufsr:
        orders = int(delta/ufsr + (.5 if delta > 0 else -.5))
        state[1] -= orders*ufsr
    return state, not_ok


def fit_spectrum(model, spectrum, variance, zero_wind, trace=False, source_reset_width=True, minimum_usable_bins=0, stream=None):
    """Fit source state order (brightness, wind, kinetic T, rotational T, continuum)."""

    y, var = np.asarray(spectrum, float), np.asarray(variance, float)
    if len(y) != model.an.shape[1] or len(var) != len(y): raise ValueError('spectrum length differs from bin table')
    valid = np.isfinite(y) & np.isfinite(var) & (var > 0)
    usable_bins = int(np.count_nonzero(valid & (var < 5e11)))
    if usable_bins < minimum_usable_bins: raise ValueError('too few usable bins')
    weights = 1/var[valid]
    start_temp = 200. if model.configuration in (3, 4) else 800.
    shape = model.shape(zero_wind, start_temp, start_temp)[valid]
    design = np.column_stack((shape, np.ones_like(shape)))
    normal = design.T @ (weights[:, None]*design)
    rhs = design.T @ (weights*y[valid])
    initial = np.linalg.solve(normal, rhs)
    state = np.array([initial[0], zero_wind, start_temp, start_temp, initial[1]])
    start_brightness = abs(state[0]); rng = _Ran1() if stream is None else stream
    center = np.array([0., zero_wind, start_temp, start_temp, 0.])
    kc = np.zeros((5, 5)); kc[1, 1] = 1/2000.**2
    kc[2, 2] = kc[3, 3] = 2/10.**2
    kc[2, 3] = kc[3, 2] = -1/10.**2
    nfree = len(y)-5+3
    if nfree <= 0: raise ValueError('nonpositive NFREE')
    ufsr = 1/model.q
    history = []

    def evaluate(current):
        simulated, jacobian = model.spectrum_and_jacobian(*current)
        residual = y[valid]-simulated[valid]
        spectral = float(np.sum(weights*residual**2))
        prior = float((current-center) @ kc @ (current-center))
        return simulated, jacobian[valid], residual, spectral/nfree+prior, max(1., spectral/nfree)

    simulated, jacobian, residual, chi, chinorm = evaluate(state)
    initial_state, initial_chinorm = state.copy(), chinorm
    old_chi, has_old, converged, error_code = chi, False, False, 0
    covariance = np.full((5, 5), np.nan)
    for iteration in range(1, 31):
        kernel = jacobian.T @ (weights[:, None]*jacobian)
        gradient = jacobian.T @ (weights*residual)
        prior_gradient = kc @ (state-center)
        matrix = kernel/chinorm+kc
        try:
            update = np.linalg.solve(matrix, gradient/chinorm-prior_gradient)
            covariance = np.linalg.inv(kernel+kc)
        except np.linalg.LinAlgError:
            error_code = 100
            break
        if not np.all(np.isfinite(update)) or np.any(np.abs(update) > 1e30):
            error_code = 3
            break
        state, not_ok = guard_state(state+update, start_brightness, start_temp, zero_wind, ufsr, rng, model.configuration if source_reset_width else 3)
        simulated, jacobian, residual, new_chi, new_chinorm = evaluate(state)
        if trace:
            history.append(dict(iteration=iteration, chi_square=new_chi, chinorm=new_chinorm,
                                wind=float(state[1]-zero_wind), not_ok=not_ok, step_wind=float(update[1])))
        if new_chi < 1e-6 and not_ok == 0: converged = True; chi = new_chi; break
        if has_old and abs(new_chi-old_chi)/new_chi <= 1e-4 and not_ok == 0:
            converged = True; chi = new_chi; break
        if not_ok == 0: old_chi, has_old = new_chi, True
        chi, chinorm = new_chi, new_chinorm
    else: error_code = 1
    result = {'wind': float(state[1]-zero_wind), 'brightness': float(state[0]),
              't_doppler': float(state[2]), 't_rot': float(state[3]), 'background': float(state[4]),
              'var_wind': float(covariance[1, 1]), 'var_brightness': float(covariance[0, 0]),
              'var_t_doppler': float(covariance[2, 2]), 'var_t_rot': float(covariance[3, 3]),
              'var_background': float(covariance[4, 4]), 'chi_square': float(chi),
              'usable_bins': usable_bins, 'iterations': iteration, 'converged': converged, 'error_code': error_code}
    if trace:
        result['initial_state'] = initial_state.tolist()
        result['initial_chinorm'] = initial_chinorm
        result['nfree'] = nfree
        result['trace'] = history
    return result
