# Model-fidelity report: TSourceNXE vs. LEXGPolarizationPreprint2CLS.tex

- **Date:** 2026-12-20
- **Source paper:** `…\Laser-electron source\Publications\Non-linear model\LPI_Preprint2\LEXGPolarizationPreprint2CLS.tex`
- **Code under review:** `src/main/java/thomsonsource/NonLinearThomsonSource.java`, `…/AbstractThomsonSource.java`, `…/laserpulse/AbstractLaserPulse.java`, `…/electronbunch/*`
- **Branch:** `non-linear-javafx-migration`

---

## 1. Verdict

The code **faithfully implements** the paper's non-linear single-electron model and its
bunch/laser integration (Sections 1–2 and Appendices 1–3). Every defining equation has a
matching implementation with correct structure, normalization and prefactors.

There are **two deliberate deviations**, both already known and accepted:

1. **Compton recoil is included.** The paper *explicitly neglects* the photon recoil
   (assumption #1: `E_e · ħω_l / m_e² ≪ 1`), whereas the code carries the Compton recoil
   everywhere. This is the "Compton-always" requirement of the migration.
2. **A sign convention for the laser direction** (self-consistent mirror; produces the
   correct numbers — see §4.3).

No structural modelling errors were found in the mapping.

---

## 2. Section 1 — single-electron model

### 2.1 Electron 4-velocity / trajectory (Eqs. 1a–1e)

The paper solves the Lorentz equation in a plane wave and expands velocity/trajectory in
`cos τ`, `sin τ`, `cos 2τ`. This is **not** coded directly: the code works in the
harmonic / Bessel-function representation of Eqs. 1m–1u. This is a faithful *equivalent*
formulation (the paper itself switches to the same representation at Eq. 1o), not a
discrepancy.

### 2.2 Harmonic energy — `NonLinearThomsonSource.directionEnergyBasic` (Eq. 1q / ap3a)

```java
M = inten/sIntensity * (1+pr)*(1-mv)/4;
return ordernumber*(1+csphi*mv)*photonenergy
     / (1 - pr*mv + M + photonenergy/(mc2*E*1e6)/gamma*(1+pr));
```

Maps to `ω_s = s·ω₀·(1+v) / [(1−v·cosθ)(1+M)]`:

| Paper | Code | Status |
|---|---|---|
| `s` | `ordernumber` | ✅ |
| `1 + v` | `1 + csphi·mv` | ✅ (see sign note §4.3) |
| `1 − v·cosθ` | `1 − pr·mv` | ✅ |
| `M` (ap3a1) | `M` (expanded additive form) | ✅ |
| — | `photonenergy/(mc2·E·1e6)/gamma·(1+pr)` | Compton recoil — extension (§4.1) |

`M` is implemented in the *expanded* form `(1 − v·cosθ) + M_code` instead of the paper's
*factored* `(1 − v·cosθ)(1 + M_paper)`. They are equivalent because
`M_code = (1 − v·cosθ)·M_paper`. Verified numerically: on-axis
`M_code / (1 − mv) = 2.4×10⁻³ = I_L/(2I_c)`.

### 2.3 Saturating intensity — `setsIntensity` (Eq. ap3c, `I_c = ω₀²A_s²/8π`)

```java
k = photonenergy / HC;                       // ω₀/c
sIntensity = 1e-5 * C * k² * AS² / 8 / π;    // AS = 1.704509e3
```

For λ = 1.03 µm this evaluates to **1.29×10²² W/m²**, exactly the standard relativistic
critical intensity. `AS = 1.704509e3` encodes `A_s = m_ec/e` in the code's SI conventions.

### 2.4 Non-linearity parameter M (Eqs. ap3a1 / ap3c)

`M` (directionEnergyBasic) matches ap3a1; `rho = inten/sIntensity/2 = I_L/(2I_c) = ξ²/2`
(used in `calculateGamma`) is exactly the paper's ap3c.

### 2.5 Fourier integrals — `generateFunctionList` (Eqs. 1m1–1m4, 1o1–1o4)

The 8 generated functions are the real/imaginary parts of
`exp(i·sτ + i·a₁·sinτ − i·a₂·cosτ + i·a₃·sin2τ)` and its `cosτ`, `sinτ`, `cos2τ`
prefactors. The code integrates `f₁,f₂,f₃` directly and obtains `f₀` from the recurrence

```
f[0] = -(a1·f[2] + a2·f[4] + 2·a3·f[6]) / ordernumber
```

which is Eq. 1t4 (`s·f₀ + a₁f₁ + a₂f₂ + 2a₃f₃ = 0`). ✅

### 2.6 a-coefficients — `directionFluxBasic` (Eqs. 1t1–1t3)

```java
coef1 = e/photonenergy · sqrt(intratio)/(1+mv)/gamma;    // → a₁ ∝ n·A⁽¹⁾/A_s
coef2 = e/photonenergy · intratio · (1+pr)/[γ(1+mv)]²/8; // → a₃ ∝ (K₁−K₂)/A_s²
```

`sqrt(intratio)` and `intratio` correctly convert the code's *dimensionless* polarization
vectors (`|A1[s]|² = K_s`, `K₁+K₂ = 1`) into the paper's *physical* amplitudes
(`(A⁽¹⁾)² = −K₁`, `I_{L0} = ω₀²(K₁+K₂)/8π`). Re-derived and verified to close exactly —
no residual `K₁+K₂` error once the two normalizations are distinguished.

### 2.7 Flux / cross-section — `directionFluxBasicAuxiliary` + `coef3` (Eqs. 1r, 1u)

```java
result = (f0²+f1²)(1/intratio + (K1+K2)/2) − (f2²+f3²)K1 − (f4²+f5²)K2
       + (f6·f0 + f7·f1)(K1−K2)/2;
coef3  = −linearTotalFlux · s · 3/2/π / [(1−pr·mv)(1+M)]² / γ²;
```

The bracket is Eq. 1u with `1/intratio ↔ A_s²` (equal for `K₁+K₂ = 1`); the `3/2π`,
`s`, `1/(1−nv)²`, `1/(1+M)²`, `1/γ²` prefactor is Eq. 1r, with `σ_T` replaced by
`linearTotalFlux × (bunch overlap)` to turn a cross-section into a flux. Sign and the
`Re(f₃ f₀*)` term match. ✅

### 2.8 Energy → γ mapping — `calculateGamma` (Eqs. 2o / ap3b)

```java
th2  = (1 − n·v)·2;
rho  = inten/sIntensity/2;                  // = M
ac   = ħω₀/(m_ec²);                         // Compton recoil
koef = 2(1+csphi)·photonenergy·ordernumber/e − th2;
return √(1+rho)·(2ac + √(4ac² + koef)) / koef;
```

Reduces to Eq. 2o (`γ² = (1+M)ω / [4ω₀(1 − θ²ω/4ω₀)]`) in the `ac → 0` limit, with
`rho = M` and the Compton recoil through `ac`. ✅

### 2.9 Polarization — `AbstractLaserPulse.setPolarization` (Appendix 1)

Implements the Stokes decomposition `I = (I₀/2)(κ₁h¹h¹* + κ₂h²h²*)`, `κ = 1±p`, with the
two orthonormal components scaled by `√((1±p)/2)` and the orthogonalization step
(Eqs. ap1c–ap1g). `A1/A2 ↔ A⁽¹⁾/A⁽²⁾`, `KA1/KA2 ↔ K₁/K₂`. ✅

---

## 3. Section 2 — bunch / laser integration (Eqs. 2a–2m)

| Paper | Code | Status |
|---|---|---|
| Gaussian overlap density (2k–2m integrand) | `volumeFlux` | ✅ |
| Total-flux prefactor `σ_T·N_e·N_ph·ν/…` | `calculateLinearTotalFlux` | ✅ |
| Laser-frame rotation (2l1–2l6) | `getTransformedCoordinates` | ✅ |
| `d³p d³k` integrals (2a) | spread/MC integrals, Sobol | ✅ |

`volumeFlux`'s compact form `2√π·…·exp(−K)` and the code's explicit form
`2/π^{3/2}·…·exp(−K)` are algebraically identical (verified).

---

## 4. Deviations and notes

### 4.1 Compton recoil (extension)

Present in `directionEnergyBasic` (the `photonenergy/(mc2·E·1e6)/gamma·(1+pr)` term) and
in `calculateGamma` (the `ac` term). The paper neglects it. Consequence: a ~20% shift in
the non-linear harmonic flux (on-axis energy moves e.g. 91.93 → 91.84 keV for order 2),
because the flux is very sensitive to the exact resonance condition.

### 4.2 `calculateGamma` Compton rewrite

Commit `97e85e6` rewrote `calculateGamma`/`calculateGammaDerivative` for the Compton model.
This affects only the **spectral cross-section map** (which uses `calculateGamma`), not the
angular flux map (`directionFlux` uses `directionEnergy`, not `calculateGamma`).

### 4.3 Laser-direction sign convention

The code stores `n₀ = (0, sinθ, cosθ)` (co-propagating with `v = (0,0,1)`) and uses
`1 + n₀·v`, while the paper stores head-on `n₀ ≈ −v` and uses `1 − n₀·v`. The two
conventions are mirrors of each other and are self-consistent: the code produces the
correct fundamental/harmonic energies (45.9 / 91.8 / 137.7 keV). The coordinate
transformations are correspondingly rotated by `−θ` vs. `+θ₀`.

### 4.4 Numerical cross-checks performed

- `directionFlux`, `directionEnergy`, `coef1/coef2/coef3` byte-identical to the 4.02
  source (`ca97006`) apart from `E`/`HC` (≈0.004%).
- Order-2 angular-flux peak: 7.73×10¹¹ photons/sr/s in both old and new code (0.03%).
- Fundamental energy 46 keV, 2nd harmonic 91.8 keV, 3rd 137.7 keV — match the paper's
  Table 1 / figure captions.
- Critical intensity 1.29×10²² W/m² — matches the standard relativistic value.
- The earlier "19% colourbar difference" vs. an old reference binary was traced entirely
  to the Compton recoil term (commit `ca97006`), not to a modelling error.

---

## 5. Bottom line

The non-linear physics core — harmonic energy law, non-linearity parameter `M`, critical
intensity, `a`-coefficients, the four Fourier integrals, the flux/cross-section bracket
and prefactors, and the polarization decomposition — is faithfully reproduced. The single
intentional (and user-approved) extension is the Compton recoil.
