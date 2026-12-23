"""Heat flux with known statistics, for validating the analysis."""
from __future__ import annotations

import numpy as np


def ou_flux(n_steps, dt, sigma=1.0, tau=0.5, components=3, rng=None):
    """Ornstein-Uhlenbeck process: ACF = sigma^2 exp(-t/tau), so the exact Green-Kubo integral is sigma^2 tau.

    Uses the exact discrete update, so the statistics hold for any dt.
    """
    rng = np.random.default_rng(rng)
    decay = np.exp(-dt / tau)
    kick = sigma * np.sqrt(1 - decay**2)
    x = np.empty((n_steps, components))
    x[0] = rng.normal(0, sigma, components)
    noise = rng.normal(0, 1, (n_steps, components))
    for i in range(1, n_steps):
        x[i] = decay * x[i - 1] + kick * noise[i]
    return x
