"""Autocorrelation functions."""
from __future__ import annotations

import numpy as np


def autocorrelation(x, max_lag=None):
    """Unbiased autocorrelation <x(0) x(t)> by FFT, averaged over columns for multi-component input.

    x: shape (n,) or (n, components). The mean is not removed: heat flux has zero mean at equilibrium,
    and removing a sample mean biases the long-time tail.
    """
    a = np.asarray(x, float)
    if a.ndim == 1:
        a = a[:, None]
    n = a.shape[0]
    max_lag = n - 1 if max_lag is None else int(max_lag)
    size = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(a, size, axis=0)
    raw = np.fft.irfft(f * np.conj(f), size, axis=0)[: max_lag + 1]
    return (raw / (n - np.arange(max_lag + 1))[:, None]).mean(axis=1)
