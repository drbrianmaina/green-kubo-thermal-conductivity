# Green-Kubo Thermal Conductivity

[![tests](https://github.com/dr-davismunene/green-kubo-thermal-conductivity/actions/workflows/tests.yml/badge.svg)](https://github.com/dr-davismunene/green-kubo-thermal-conductivity/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24863413.svg)](https://doi.org/10.5281/zenodo.24863413)
![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)
![Lint: ruff](https://img.shields.io/badge/lint-ruff-informational)

Computes thermal conductivity from equilibrium heat-flux time series by the Green–Kubo relation: an FFT autocorrelation, the running integral, a plateau cut-off and an error bar from independent runs. The analysis is validated on a synthetic flux whose exact answer is known.

**Origin.** This is an open reference implementation of the analysis approach from my doctoral research at the University of Nairobi (2021–2025), where I studied thermal properties of halide perovskites with molecular dynamics (LAMMPS) and reported every value with an uncertainty. It was written in 2026 and is validated on synthetic data; it contains no thesis data.

![Heat-flux autocorrelation and running Green-Kubo integral](docs/greenkubo_demo.png)

## What it does

- `autocorrelation`: unbiased ⟨J(0)·J(t)⟩ by FFT, averaged over x, y and z.
- `running_integral`: cumulative trapezoidal integral of the ACF.
- `green_kubo`: κ = V/(k_B T²) ∫⟨J(0)·J(t)⟩dt, cut at a chosen time or at the first zero crossing of the ACF; the prefactor is supplied in your units.
- `kappa_from_runs`: mean and standard error over independent trajectories, the reliable way to quote a Green–Kubo error bar.
- `ou_flux`: an Ornstein–Uhlenbeck flux with ACF σ²e^(−t/τ), so the exact integral σ²τ is known.

## What the tests check

| Test | Expectation |
|---|---|
| Autocorrelation | FFT result equals the direct sum |
| Integration | Running integral of e^(−t) is exact to 10⁻⁵ |
| Known process | OU autocorrelation follows σ²e^(−t/τ) |
| Recovery | Eight-run mean recovers σ²τ within three standard errors |
| Error bars | More independent runs give a smaller standard error |
| Units | Prefactor scales κ linearly |

## Installation

```bash
git clone https://github.com/dr-davismunene/green-kubo-thermal-conductivity.git
cd green-kubo-thermal-conductivity
pip install -e ".[dev]"      # package plus test and plotting tools
```

## Run it

```bash
pytest -q                     # run the test suite
ruff check .                  # lint
python examples/demo.py       # regenerate the figure in docs/
```

## Example

```python
import numpy as np
from greenkubo import kappa_from_runs, KB_EV

# fluxes: list of (n_steps, 3) heat-flux arrays from independent LAMMPS runs
prefactor = volume / (KB_EV * temperature**2)   # convert to your unit system
kappa, err, _ = kappa_from_runs(fluxes, dt, prefactor=prefactor, t_cut=20.0)
```

## Project structure

```
green-kubo-thermal-conductivity/
├── src/greenkubo/acf.py         FFT autocorrelation
├── src/greenkubo/gk.py          Green–Kubo integral and run statistics
├── src/greenkubo/synthetic.py   Ornstein–Uhlenbeck flux with known answer
├── tests/                       exactness and recovery tests
├── examples/demo.py             regenerates docs/greenkubo_demo.png
└── .github/workflows/           lint and tests on every push
```

## Scope and limitations

- The running integral drifts with noise at long times (visible in the figure); the cut-off choice dominates the result, so report it and test its effect.
- Error bars come from independent runs; time correlations within one long run are not used for error estimation here.
- Unit conversion is left to the caller: the prefactor must match the flux definition of your MD code.
- Classical MD heat flux has known pitfalls (many-body potentials, convective terms); this package analyses the flux, it does not compute it.

## Citation

If this code helps your work, please cite it using the metadata in [`CITATION.cff`](CITATION.cff), or use GitHub's **Cite this repository** button.

## Author

Dr. Davis Munene, PhD Physicist and Computational Researcher
[Portfolio](https://dr-davismunene.github.io) · [LinkedIn](https://www.linkedin.com/in/dr-davis-munene-449544447/)

Licence: MIT
