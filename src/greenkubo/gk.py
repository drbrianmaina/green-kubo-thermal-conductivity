"""Green-Kubo integration and run-to-run error estimates."""
from __future__ import annotations

import numpy as np

from .acf import autocorrelation

KB_EV = 8.617333262e-5  # eV/K


def running_integral(acf, dt):
    """Cumulative trapezoidal integral of the autocorrelation function."""
    out = np.zeros_like(acf)
    out[1:] = np.cumsum(0.5 * (acf[1:] + acf[:-1]) * dt)
    return out


def green_kubo(flux, dt, prefactor=1.0, t_cut=None, max_lag=None):
    """kappa = prefactor * integral_0^t_cut <J(0)J(t)> dt.

    prefactor is V / (kB T^2) in the units of your flux (pass 1.0 to get the bare integral).
    t_cut defaults to the first zero crossing of the ACF, a common, simple plateau choice.
    Returns dict with kappa, t_cut, the ACF and the running integral.
    """
    acf = autocorrelation(flux, max_lag)
    integral = running_integral(acf, dt)
    if t_cut is None:
        crossings = np.nonzero(acf <= 0)[0]
        idx = int(crossings[0]) if crossings.size else acf.size - 1
    else:
        idx = min(int(round(t_cut / dt)), acf.size - 1)
    return {"kappa": prefactor * integral[idx], "t_cut": idx * dt, "acf": acf, "integral": prefactor * integral}


def kappa_from_runs(fluxes, dt, prefactor=1.0, t_cut=None, max_lag=None):
    """Mean and standard error of kappa over independent trajectories."""
    values = np.array([green_kubo(f, dt, prefactor, t_cut, max_lag)["kappa"] for f in fluxes])
    return float(values.mean()), float(values.std(ddof=1) / np.sqrt(values.size)), values
