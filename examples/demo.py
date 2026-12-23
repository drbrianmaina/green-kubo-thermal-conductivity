"""Produce docs/greenkubo_demo.png: heat-flux ACF and running Green-Kubo integral (synthetic flux)."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from greenkubo import green_kubo, kappa_from_runs, ou_flux

dt, tau, sigma = 0.01, 0.5, 1.0
fluxes = [ou_flux(50_000, dt, sigma, tau, rng=s) for s in range(10)]
mean, sem, values = kappa_from_runs(fluxes, dt, t_cut=5 * tau, max_lag=600)
t = np.arange(601) * dt
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))
for f in fluxes[:4]:
    r = green_kubo(f, dt, t_cut=5 * tau, max_lag=600)
    ax1.plot(t, r["acf"], color="#2f5fb3", alpha=0.35, lw=1)
    ax2.plot(t, r["integral"], color="#2f5fb3", alpha=0.35, lw=1)
ax1.plot(t, sigma**2 * np.exp(-t / tau), "k--", lw=1, label="exact ACF")
ax1.set(xlabel="lag time", ylabel="⟨J(0)·J(t)⟩", title="Heat-flux autocorrelation (4 of 10 runs)")
ax1.legend(fontsize=8)
ax2.axhline(sigma**2 * tau, color="k", ls="--", lw=1, label="exact integral")
ax2.axhspan(mean - sem, mean + sem, color="#d1772e", alpha=0.25, label=f"10-run mean ± SE: {mean:.3f} ± {sem:.3f}")
ax2.axvline(5 * tau, color="grey", ls=":", lw=1)
ax2.set(xlabel="upper limit of integral", ylabel="running integral", title="Green-Kubo integral and plateau")
ax2.legend(fontsize=8)
fig.suptitle("Synthetic Ornstein–Uhlenbeck flux with known answer", fontsize=9, color="#5b6474")
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "docs" / "greenkubo_demo.png"
fig.savefig(out, dpi=130)
print("saved", out)
