# Changelog

All notable changes to this project are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the
project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Barker phase-coded pulses (lengths 2, 3, 4, 5, 7, 11 and 13), selected with `waveform = barker` and `barker_length`. Effective bandwidth is N/pulse width, so the range resolution is one chip and the time-bandwidth product is N.
- GO-CFAR and SO-CFAR (greatest-of / smallest-of cell averaging) with closed-form Pfa and Swerling 1 Pd, selectable as `go` and `so`.
- P4 polyphase pulses of any length from 2 chips, selected with `waveform = p4` and `p4_length`, and the `scenarios/p4.ini` scene.
- `radar_sim ambiguity` command and `ambiguity_function()`: normalised delay x Doppler ambiguity surface of the transmit pulse, exported as `ambiguity.csv`.

- Clutter-map CFAR, selected with `cfar = cmap`: each range-Doppler cell is compared with its own exponential average over earlier CPIs. `clutter_map_gain` and `clutter_map_warmup` set the averaging and the warm-up phase, and the threshold factor is solved for the design Pfa at every CPI. Available in `run`; `montecarlo` rejects it.
- Kalman and IMM trackers, selected with `[tracker] filter = kalman` or `imm`. The default remains `alpha_beta`. Kalman is a 2-state constant-velocity filter on range and closing velocity with white-noise acceleration process noise, Joseph-form covariance updates and a Mahalanobis gate. IMM mixes that quiet model with a constant-acceleration manoeuvre model. Optional `[target] accel_mps2` drives the signal model, and `scenarios/manoeuvre.ini` shows the three filters on a closing acceleration.
- Track-quality metrics: per-track hit ratio, mean NIS, 1-sigma and IMM manoeuvre probability, plus truth-referenced range/velocity RMSE, time to confirm, false confirmed tracks and track breaks. Written to `tracks.csv`, `track_quality.csv` and the run summary.

### Changed

- `ProcessingChain::cfar()` throws `std::logic_error` for a clutter-map scenario, and `ProcessingChain::process()` takes an optional `ClutterMapCfar*` that such a scenario requires.

### Fixed

- Barker samples that fall exactly on a chip boundary could round into the previous chip, for example every chip after the first with `barker_length = 11`, a 1.1 us pulse and 10 MHz sampling.

## [1.0.0] - 2026-11-04

### Added

- INI scenario format with radar, processing, clutter, tracker, Monte Carlo and repeated target sections; unknown keys and inconsistent parameters are rejected with line numbers.
- Signal model: baseband LFM chirp, stop-and-hop target motion, radar-range-equation amplitudes, Swerling 0/1 targets, complex white thermal noise and ground clutter with a Gaussian Doppler spectrum.
- Processing chain: FFT matched filter with Hamming/Hann/Taylor tapers, tiled corner turn, two- and three-pulse MTI cancellers, windowed Doppler FFT and a zero-velocity notch.
- 2-D CA-CFAR (summed-area table, O(1) per cell) and OS-CFAR with circular Doppler handling.
- Detection clustering with power-weighted centroids and an M-of-N track-before-display tracker.
- Monte Carlo mode for Pd vs SNR through the full chain and empirical Pfa, with closed-form Swerling 0/1 and CFAR references.
- Outputs: PPM range-Doppler image, CSV map/detections/tracks/timing/Pd curve and a self-contained HTML canvas viewer.
- Per-stage timing report and optional OpenMP parallelism with thread-count-independent results.
- Dependency-free unit tests (CTest), CI on GCC and Clang with ASan/UBSan, cppcheck, clang-tidy, CodeQL and coverage.
- Static Linux release archives for x86_64 and aarch64.

[Unreleased]: https://github.com/bekirhankarakurt/radar-signal-processing-sim/compare/v1.0.0...HEAD
[1.0.0]: https://github.com/bekirhankarakurt/radar-signal-processing-sim/releases/tag/v1.0.0
