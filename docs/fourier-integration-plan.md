# Fourier-harmonic integration: acceleration plan

- **Goal:** replace the six independent adaptive Gauss-Legendre Fourier quadratures
  (`NonLinearThomsonSource.directionFluxBasicAuxiliary` / `directionPolarizationBasicAuxiliary`)
  with a fused single-pass periodic trapezoidal integrator, and remove the redundant
  polarization-averaging work in `directionFluxBasic` / `directionPolarizationBasic`.
- **Driver:** these six integrals are the hot path behind every nonlinear quantity
  (flux/energy cross-section map, brilliance/polarization boxes, emittance MC, ray generation).
- **Constraint:** pure Java, EJML + Commons Math 3.5, no build/dependency changes.

## Current cost (per nonlinear flux evaluation)

For fixed `Φ(τ) = s·τ + a₁·sinτ − a₂·cosτ + a₃·sin2τ`, the code runs 6 separate
`AdaptiveLegendreGaussIntegrator(15, …)` calls (t = 2..7), each of which:

1. recursively subdivides `[-π, π]` independently (ignoring 2π-periodicity → only polynomial
   convergence, so subdivision is genuinely required);
2. calls `FACTORY.legendreHighPrecision(15, a, b)` on **every** sub-interval (Commons Math computes
   the 15 GL nodes/weights in BigDecimal and allocates a fresh `GaussIntegrator` + an anonymous
   `UnivariateFunction` per call);
3. evaluates a lambda that boxes a `Double[4]` and recomputes all trig from scratch.

The integrand is 2π-periodic and analytic, so a **periodic trapezoidal rule converges
exponentially** and makes the adaptive subdivision + BigDecimal entirely unnecessary.

## The fix: fused single-pass trapezoidal (with mandatory recurrence)

One pass over N uniform nodes on `[-π, π]` accumulates the **six** harmonics f₂..f₇ (Re/Im of
f₁..f₃) sharing one `Φ` and one set of trig per node. The two remaining coefficients f₀/f₁
(Re/Im of f₀ = ∫e^{iΦ}) **must be derived from the recurrence identity**, not integrated:

    s·f₀ + a₁·f₁ + a₂·f₂ + 2·a₃·f₃ = 0   (integrating d(e^{iΦ}) by parts over a 2π period)

i.e. `f[0] = −(a₁·f[2] + a₂·f[4] + 2·a₃·f[6])/s` (and the imaginary counterpart for `f[1]`).
This identity is a **necessary condition** for the downstream direction/time integrals to
converge: integrating f₀/f₁ independently leaves a machine-epsilon inconsistency in it, which the
ill-conditioned on-resonance brilliance integral amplifies catastrophically (verified: numerical
f₀/f₁ drove the 46 keV brilliance from +5.13×10²⁵ to −1.2×10⁸⁸; with the recurrence it is
bit-for-bit identical to the adaptive Gauss-Legendre path). The old Swing (Romberg) code and the
adaptive Gauss-Legendre code both respect it.

At the default weakly-nonlinear working point the integrand bandwidth ≈ `s` (`a₁≈0.05, a₂=0,
a₃≈0.0024` at the order-2 flux peak), so **N ≈ 32–64** already reaches ~1e-12; adaptive doubling
up to a `MAX_N` cap keeps the `getPrecision()`/`getPrecision()/100` tolerance semantics.

Expected speedup of the harmonic routine: **~20–100×**.

## Steps (ordered)

1. **Add `thomsonsource.FourierHarmonicIntegrator`** (drafted below / in this commit).
   - `integrate(s, a1, a2, a3, n)` → `double[8]` in the existing `f` layout
     (`[Re f0, Im f0, Re f1, Im f1, Re f2, Im f2, Re f3, Im f3]`), with `f[0]`/`f[1]`
     derived from the recurrence identity rather than integrated.
   - `integrateAdaptive(..., relAccuracy)` → doubling loop.
2. **Add `FourierHarmonicIntegratorTest`** (drafted below).
   - exact `a=0` closed forms (s=1, s=2);
   - Bessel cross-check `f0 = (−1)^s J_s(a)` for `a2=a3=0` (independent closed form, Appendix 2);
   - recurrence residual ≈ 0;
   - adaptive == fixed large-N;
   - fused == legacy 6× adaptive-GL path (regression).
3. **Swap into `directionFluxBasicAuxiliary`** (flux: tolerance `getPrecision()/100`) and
   **`directionPolarizationBasicAuxiliary`** (polarization: tolerance `getPrecision()`), replacing the
   `for (t = 2..7)` loop + `f[0]/f[1]` recurrence with a single `integrateAdaptive` call. Keep the
   final bracket / pol1·pol2 assembly unchanged. Delete `UnivariateFourierHarmonics` and the 6 lambdas
   of `generateFunctionList` once unused.
4. **Polarization averaging** (`directionFluxBasic` / `directionPolarizationBasic` else-branch):
   - `directionPolarizationBasic`: integrate the **full 4-vector** once over the phase μ instead of 4
     separate scalar integrals (≈4×).
   - Use a uniform trapezoidal over μ (2π-periodic) instead of adaptive GL for the outer loop.
5. **Early-out gating** (orthogonal, small): in `directionFrequencyFluxNoSpread` /
   `directionPolarizationBasic`, evaluate `γ_dist(gamma)/derivative` first and return 0 off-resonance
   before computing the six integrals.
6. **Validate** against `docs/model-fidelity.md` reference values and the existing `HarmCheck2` /
   `FullCheck` numbers (46 / 91.8 / 137.7 keV; order-2 flux peak 7.73e11) to ~1e-9. Confirm the
   energy-angle cross-section map, brilliance/polarization boxes, and `getRay` are bit-compatible
   within tolerance.

## Risk & rollback

- The integrator is a pure function of `(s, a1, a2, a3)` with an independent closed-form oracle
  (Bessel), so correctness is checkable without the rest of the app.
- The production swap (step 3) is localized to two private methods; reverting is a one-line change
  back to the adaptive loop.
- Highest risk is off-resonance / large-`a₁` accuracy; the adaptive doubling + `MAX_N` cap bounds it,
  and the recurrence residual + Bessel checks make regressions detectable.

## Not in scope (yet)

- `directionPolarizationBasic` "all 4 Stokes at once" is step 4, not part of the integrator draft.
- Caching GL nodes for the *remaining* adaptive integrals (spread/direction/time) — separate follow-up.
- Primitive-`double[]` rewrite of the 3-vector math — separate follow-up.
