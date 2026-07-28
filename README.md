# LALWaveforms

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://pseudofractal.github.io/LALWaveforms.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://pseudofractal.github.io/LALWaveforms.jl/dev/)
[![Build Status](https://github.com/pseudofractal/LALWaveforms.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/pseudofractal/LALWaveforms.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl)

A Julia package for GW waveform generation and analysis built on top of [LALSuite](https://lscsoft.docs.ligo.org/lalsuite/7.26/index.html).

## Currently Implemented

- Generate time and frequency domain waveforms for a variety of waveform families.
- Compute detector response for a given detector configuration.
- Project gravitational wave polarizations onto detector strain.
- PSD estimation from strain data (Welch's method, periodogram).
- Interferometer noise modeling (quantum noise, thermal noise, suspension noise).
- Empirical PSD models for existing detectors (aLIGO, AdV, KAGRA, GEO, TAMA).
- Strain processing: filtering (Butterworth), windowing, detrending, whitening.
- Noise-weighted inner products, overlap, and mismatch.
- Matched-filter SNR, network SNR, and maximised match over time/phase offsets.
- Gaussian noise generation from PSD models.
- Q-transform spectrograms and time-frequency analysis.
- Cross-spectral density and coherence between detectors.
- Inject signals into noise and simulate complete observations.
- Time shifts via frequency-domain phase rotation.
- Plotting recipes for strain, spectra, SNR, Q-planes, and noise.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/pseudofractal/LALWaveforms.jl")
```

## Development Environment

[Nix flake](https://wiki.nixos.org/wiki/Flakes) provided along with the
 project is the recommended way to set up a development environment.
 To use it, you need to have [Nix](https://nixos.org/download.html)
 installed on your system.

You can enter the development environment by running:

```bash
nix develop
```

[direnv](https://direnv.net/) is also recommended to automatically
 load the development environment when you enter the project directory.

## LICENSE

MIT License. See [LICENSE](LICENSE) for details.
