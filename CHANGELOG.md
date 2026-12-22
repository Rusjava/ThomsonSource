# Changelog

All notable changes to TSourceNXE are documented in this file.

## [5.3.1] — 2026-12-22

### Bug fix

- Fixed SHADOW4 HDF5 column 5 name (`Z'` → `Y'`) to match Shadow4 0.2.7+. Ray sets
  written by previous versions could not be loaded by a recent Shadow4 (which now
  expects the `Y'` dataset) and were reported as an "empty beam".

## [5.3] — 2026-12-21

### Breaking change: input-parameter convention corrections

This release corrects two input conventions so the fields match the customary
definitions used in the field. **Review any saved parameter files and previously
entered values**, because a given number now describes a slightly different beam.

- **Emittance** — the X-/Y-emittance fields now specify the **rms normalized
  emittance** (`σ² = εβ/γ`). Previously the entered value was interpreted as
  twice the rms emittance, so the modelled beam size and divergence were ~√2
  smaller than the customary value. The defaults are halved (1 → 0.5 mm·mrad)
  so the default beam is unchanged.
- **Energy spread** — the *Spread* field now specifies the **rms relative energy
  spread** (`σ_γ/γ`) in percent. Previously a `/200` conversion silently halved
  the entered value, and the convention was ambiguous between the paper's 1/e
  half-width `Δγ/γ` and the rms. The default (0.25%) is unchanged.

### Bug fix

- Fixed the approximate geometric factor for **asymmetric** beams: it used a
  geometric-mean width product (`w_x·w_y`, via the removed `getWidth2`) instead
  of the correct per-axis squared width `w_e,y² + w_ph²` (the paper's Eq. q31).
  The `gammaDistribution` non-linear path was also brought onto the same rms
  energy-spread convention.

### Documentation

- The laser/electron transverse "width" is now documented as the **1/e intensity
  (density) radius** (`√2·σ`), with transverse profile `exp(-r²/w²)`.

## [5.2] — 2026-12-20

- Fixed background-thread leaks: all computation threads are now daemon, and an
  `Application.stop()` override cancels in-flight work on shutdown.
- Fixed the ray-generation box, which could not be reopened after being closed
  mid-generation.
- Converted the 4D brilliance Monte-Carlo to deterministic Sobol QMC (smooth,
  reproducible scans).
- Performance: fused single-pass Fourier-harmonic integrator (with the exact
  recurrence identity), cached quadrature nodes, and scratch-matrix reuse.

## [5.1]

- Initial JavaFX (TSourceNXE) release.
