import numpy as np
import pytest

from greenkubo import autocorrelation, green_kubo, kappa_from_runs, ou_flux, running_integral


def test_fft_acf_equals_direct_sum():
    x = np.random.default_rng(0).normal(size=200)
    direct = np.array([np.mean(x[: x.size - k] * x[k:]) for k in range(20)])
    assert np.allclose(autocorrelation(x, 19), direct)


def test_running_integral_of_known_function():
    t = np.linspace(0, 10, 2001)
    integral = running_integral(np.exp(-t), t[1] - t[0])
    assert integral[-1] == pytest.approx(1 - np.exp(-10), rel=1e-5)


def test_ou_acf_matches_theory():
    dt, tau, sigma = 0.01, 0.5, 2.0
    flux = ou_flux(200_000, dt, sigma, tau, rng=1)
    acf = autocorrelation(flux, max_lag=150)
    t = np.arange(151) * dt
    assert np.allclose(acf, sigma**2 * np.exp(-t / tau), atol=0.12 * sigma**2)


def test_green_kubo_recovers_exact_integral():
    dt, tau, sigma = 0.01, 0.5, 1.0
    fluxes = [ou_flux(50_000, dt, sigma, tau, rng=s) for s in range(8)]
    mean, sem, _ = kappa_from_runs(fluxes, dt, t_cut=5 * tau, max_lag=600)
    assert abs(mean - sigma**2 * tau) < 3 * sem + 0.02
    assert sem < 0.1 * sigma**2 * tau


def test_more_runs_shrink_the_error_bar():
    dt, tau = 0.01, 0.5
    fluxes = [ou_flux(20_000, dt, 1.0, tau, rng=s) for s in range(16)]
    _, sem4, _ = kappa_from_runs(fluxes[:4], dt, t_cut=2.5, max_lag=400)
    _, sem16, _ = kappa_from_runs(fluxes, dt, t_cut=2.5, max_lag=400)
    assert sem16 < sem4


def test_prefactor_and_default_cut():
    flux = ou_flux(20_000, 0.01, 1.0, 0.5, rng=3)
    a = green_kubo(flux, 0.01, prefactor=1.0, max_lag=500)
    b = green_kubo(flux, 0.01, prefactor=2.5, max_lag=500)
    assert b["kappa"] == pytest.approx(2.5 * a["kappa"])
    assert a["t_cut"] > 0
