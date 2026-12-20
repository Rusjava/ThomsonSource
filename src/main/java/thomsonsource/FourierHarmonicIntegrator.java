/*
 * Copyright (C) 2026 Ruslan Feshchenko
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */
package thomsonsource;

import java.util.concurrent.ConcurrentHashMap;

/**
 * Fused single-pass integrator for the non-linear Fourier harmonics.
 *
 * <p>For the phase
 * {@code Φ(τ) = s·τ + a1·sin τ − a2·cos τ + a3·sin 2τ}, the non-linear
 * cross-section needs the six Fourier coefficients {@code f[2]}…{@code f[7]}
 * (the real/imaginary parts of the three integrals of {@code cos τ·e^{iΦ}},
 * {@code sin τ·e^{iΦ}} and {@code cos 2τ·e^{iΦ}}). Each integrand is
 * 2π-periodic and analytic, so a uniform trapezoidal rule converges
 * exponentially, and all six accumulators can be produced from a single pass
 * over the nodes sharing one evaluation of {@code Φ} and of the trigonometric
 * factors.</p>
 *
 * <p>The remaining two coefficients {@code f[0]} and {@code f[1]} (the
 * real/imaginary parts of {@code ∫ e^{iΦ}}) are <em>not</em> integrated.
 * Instead they are derived from the exact identity obtained by integrating the
 * derivative of a 2π-periodic function by parts:</p>
 * <pre>
 *   0 = ∫ d(e^{iΦ}) = i·∫ Φ'(τ)·e^{iΦ} dτ
 *     with Φ' = s + a1·cos τ + a2·sin τ + 2·a3·cos 2τ
 *   ⇒  s·f0 + a1·f1 + a2·f2 + 2·a3·f3 = 0,
 * </pre>
 * i.e. {@code f[0] = −(a1·f[2] + a2·f[4] + 2·a3·f[6])/s} and the analogous
 * imaginary part for {@code f[1]}. This recurrence is a <em>necessary
 * condition</em> for the downstream direction/time integrals to converge:
 * integrating {@code f[0]} and {@code f[1]} independently leaves a
 * machine-epsilon inconsistency in this identity, which the ill-conditioned
 * on-resonance brilliance integral amplifies catastrophically. The old Swing
 * (Romberg) code and the adaptive Gauss-Legendre code both respect it.
 *
 * @author Ruslan Feshchenko
 * @version 1.1
 */
public final class FourierHarmonicIntegrator {

    /** Smallest number of trapezoidal nodes used by the adaptive scheme. */
    public static final int MIN_N = 16;

    /** Safety cap on the number of trapezoidal nodes. */
    public static final int MAX_N = 1 << 20;

    private FourierHarmonicIntegrator() {
        // Static utility class.
    }

    /**
     * Cached node basis per quadrature size. For each power-of-two {@code n}
     * this stores, for {@code j = 0..n-1}, the four values {@code sin τ_j},
     * {@code cos τ_j}, {@code sin 2τ_j} and {@code cos 2τ_j} computed from
     * {@code τ_j = -π + step·j} with {@code step = 2π/n}. These depend only on
     * {@code n} and {@code j}, not on the coefficients {@code a1/a2/a3}, so they
     * can be computed once and reused for every sample on every Monte-Carlo path.
     * The values are computed with the identical expressions as the original
     * per-node code, so the cached result is bit-for-bit identical.
     */
    private static final ConcurrentHashMap<Integer, double[][]> NODE_BASIS = new ConcurrentHashMap<>();

    /**
     * Returns (lazily building and caching) the node basis for a quadrature size
     * {@code n}: an array {@code {sinTau, cosTau, sin2Tau, cos2Tau}} of four
     * length-{@code n} arrays.
     */
    private static double[][] nodeBasis(int n) {
        double[][] basis = NODE_BASIS.get(n);
        if (basis != null) {
            return basis;
        }
        final double step = 2.0 * Math.PI / n;
        final double[] st = new double[n];
        final double[] ct = new double[n];
        final double[] s2 = new double[n];
        final double[] c2 = new double[n];
        for (int j = 0; j < n; j++) {
            final double tau = -Math.PI + step * j;
            final double sinTau = Math.sin(tau);
            final double cosTau = Math.cos(tau);
            st[j] = sinTau;
            ct[j] = cosTau;
            s2[j] = 2.0 * sinTau * cosTau;
            c2[j] = cosTau * cosTau - sinTau * sinTau;
        }
        final double[][] fresh = new double[][]{st, ct, s2, c2};
        final double[][] existing = NODE_BASIS.putIfAbsent(n, fresh);
        return existing != null ? existing : fresh;
    }

    /**
     * Integrates all six harmonics with a fixed number of trapezoidal nodes
     * evenly spaced over {@code [-π, π]}, and derives {@code f[0]}/{@code f[1]}
     * from the recurrence identity.
     *
     * @param s harmonic order number (the carrier frequency, {@code s >= 1})
     * @param a1 coefficient of {@code sin τ}
     * @param a2 coefficient of {@code -cos τ}
     * @param a3 coefficient of {@code sin 2τ}
     * @param n number of trapezoidal nodes
     * @return array {@code [f0, f1, f2, f3, f4, f5, f6, f7]} (real-valued,
     *         matching the indexing used by {@code NonLinearThomsonSource})
     */
    public static double[] integrate(int s, double a1, double a2, double a3, int n) {
        if (n < 1) {
            throw new IllegalArgumentException("n must be positive");
        }
        double f1r = 0, f1i = 0, f2r = 0, f2i = 0, f3r = 0, f3i = 0;
        final double step = 2.0 * Math.PI / n;
        final double[][] basis = nodeBasis(n);
        final double[] st = basis[0];
        final double[] ct = basis[1];
        final double[] s2 = basis[2];
        final double[] c2 = basis[3];
        for (int j = 0; j < n; j++) {
            final double tau = -Math.PI + step * j;
            final double stj = st[j];
            final double ctj = ct[j];
            final double ph = s * tau + a1 * stj - a2 * ctj + a3 * s2[j];
            final double sp = Math.sin(ph);
            final double cp = Math.cos(ph);
            f1r += ctj * cp;
            f1i += ctj * sp;
            f2r += stj * cp;
            f2i += stj * sp;
            f3r += c2[j] * cp;
            f3i += c2[j] * sp;
        }
        final double inv = 1.0 / n;
        final double[] out = new double[8];
        out[2] = f1r * inv;
        out[3] = f1i * inv;
        out[4] = f2r * inv;
        out[5] = f2i * inv;
        out[6] = f3r * inv;
        out[7] = f3i * inv;
        // f0/f1 from the recurrence identity s·f0 + a1·f1 + a2·f2 + 2·a3·f3 = 0.
        out[0] = -(a1 * out[2] + a2 * out[4] + 2.0 * a3 * out[6]) / s;
        out[1] = -(a1 * out[3] + a2 * out[5] + 2.0 * a3 * out[7]) / s;
        return out;
    }

    /**
     * Integrates with adaptive doubling until the requested relative accuracy is
     * reached. The trapezoidal rule converges exponentially for these integrands,
     * so the difference between two successive doublings is a reliable error
     * estimate (Richardson-style).
     *
     * @param s harmonic order number
     * @param a1 coefficient of {@code sin τ}
     * @param a2 coefficient of {@code -cos τ}
     * @param a3 coefficient of {@code sin 2τ}
     * @param relAccuracy relative accuracy target
     * @return the converged coefficient array (same layout as {@link #integrate})
     */
    public static double[] integrateAdaptive(int s, double a1, double a2, double a3,
            double relAccuracy) {
        int n = MIN_N;
        double[] coarse = integrate(s, a1, a2, a3, n);
        while (n < MAX_N) {
            n <<= 1;
            double[] fine = integrate(s, a1, a2, a3, n);
            double err = error(coarse, fine);
            if (err <= relAccuracy * norm(fine) || err < 1e-15) {
                return fine;
            }
            coarse = fine;
        }
        return coarse;
    }

    /**
     * Maximum absolute component of a coefficient array (a cheap norm used by the
     * adaptive error test).
     */
    private static double norm(double[] f) {
        double m = 0.0;
        for (double v : f) {
            m = Math.max(m, Math.abs(v));
        }
        return m;
    }

    /**
     * Maximum absolute component-wise difference between two coefficient arrays.
     */
    private static double error(double[] a, double[] b) {
        double m = 0.0;
        for (int i = 0; i < 8; i++) {
            m = Math.max(m, Math.abs(a[i] - b[i]));
        }
        return m;
    }
}
