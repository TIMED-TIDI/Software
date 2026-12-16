"""Default science policy: source initial derivatives and first-step descent for O2 only.

The first-step safeguard is an intentional departure from the original source.
Atomic channels retain the frozen baseline fitter; strict reproduction is explicit.
"""
import copy
import numpy as np
from spectral_fit.fitter import fit_spectrum as baseline_fit, _Ran1, guard_state
from oxygen_source.fitter import fit_spectrum as source_fit

def _fit_o2(model, spectrum, variance, zero_wind, trace=False, source_reset_width=True, minimum_usable_bins=0, initial_brightness=1e5, stream=None):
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
    jacobian=model.spectrum_and_jacobian(initial_brightness,zero_wind,start_temp,start_temp,0.)[1][valid]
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
        pre_state=state.copy();raw_update=update.copy();pre_chi=chi;alpha=1.;trials=[]
        if iteration==1:
            for power in range(13):
                trial_alpha=2.**(-power);trial_rng=copy.deepcopy(rng)
                trial_state,trial_not_ok=guard_state(state+trial_alpha*update,start_brightness,start_temp,zero_wind,ufsr,trial_rng,model.configuration if source_reset_width else 3)
                _,_,_,trial_chi,_=evaluate(trial_state)
                trials.append(dict(alpha=trial_alpha,objective=trial_chi,not_ok=trial_not_ok,wind=float(trial_state[1]-zero_wind)))
                if trial_not_ok==0 and np.isfinite(trial_chi) and trial_chi<pre_chi:
                    alpha=trial_alpha;update=alpha*update;break
        state, not_ok = guard_state(state+update, start_brightness, start_temp, zero_wind, ufsr, rng, model.configuration if source_reset_width else 3)
        simulated, jacobian, residual, new_chi, new_chinorm = evaluate(state)
        if trace:
            history.append(dict(iteration=iteration, chi_square=new_chi, chinorm=new_chinorm,
                                wind=float(state[1]-zero_wind), not_ok=not_ok, step_wind=float(update[1]),pre_state=pre_state.tolist(),raw_update=raw_update.tolist(),pre_guard_state=(pre_state+update).tolist(),state=state.tolist(),alpha=alpha,pre_objective=pre_chi,spectral_reduced=float(np.sum(weights*residual**2)/nfree),prior=float((state-center)@kc@(state-center)),backtrack_trials=trials))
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

def fit_spectrum(model, spectrum, variance, zero_wind, trace=False, source_reset_width=True, minimum_usable_bins=0, initial_brightness=1e5, source_compatible=False):
    """Default F03/F04 safeguard, preserved F05/F06, or explicit strict-source mode."""
    options=dict(trace=trace,source_reset_width=source_reset_width,minimum_usable_bins=minimum_usable_bins)
    if source_compatible:return source_fit(model,spectrum,variance,zero_wind,initial_brightness=initial_brightness,**options)
    if model.configuration in (3,4):return _fit_o2(model,spectrum,variance,zero_wind,initial_brightness=initial_brightness,**options)
    if model.configuration in (5,6):return baseline_fit(model,spectrum,variance,zero_wind,**options)
    raise ValueError('Default policy supports F03/F04/F05/F06')
