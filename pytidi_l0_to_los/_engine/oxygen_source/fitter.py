"""Source first-step derivatives with the preserved S0704 fitting equations.

Fortran retains SIM_SPECTRA derivatives at BRIGHT_INI after the linear B/C fit.
Only the first derivative evaluation changes; covariance, guards and stopping
remain in the immutable baseline fitter. Supply a CPF override explicitly.
"""
from spectral_fit.fitter import fit_spectrum as baseline_fit

class _InitialDerivatives:
    def __init__(self,model,zero_wind,initial_brightness):
        self.model=model;self.zero_wind=zero_wind;self.initial_brightness=initial_brightness;self.first=True

    def __getattr__(self,name):return getattr(self.model,name)

    def spectrum_and_jacobian(self,*state):
        spectrum,jacobian=self.model.spectrum_and_jacobian(*state)
        if self.first:
            self.first=False;temperature=200. if self.model.configuration in (3,4) else 800.
            _,jacobian=self.model.spectrum_and_jacobian(self.initial_brightness,self.zero_wind,temperature,temperature,0.)
        return spectrum,jacobian

def fit_spectrum(model,spectrum,variance,zero_wind,trace=False,source_reset_width=True,minimum_usable_bins=0,initial_brightness=1e5):
    """Use the source first Jacobian, then refresh at every subsequent state."""
    wrapped=_InitialDerivatives(model,zero_wind,initial_brightness)
    return baseline_fit(wrapped,spectrum,variance,zero_wind,trace=trace,source_reset_width=source_reset_width,minimum_usable_bins=minimum_usable_bins)
