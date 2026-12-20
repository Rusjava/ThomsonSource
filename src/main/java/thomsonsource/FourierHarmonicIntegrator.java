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

/**
 * Fused single-pass integrator for the non-linear Fourier harmonics.
 *
 * <p>For a fixed phase
 * {@code Φ(τ) = s·τ + a1·sinτ − a2·cosτ + a3·sin2τ}, computes the real and
 * imaginary parts of the four coefficients</p>
 * <pre>
 *   f0 = (1/2π)∫ e^{iΦ} dτ,
 *   f1 = (1/2π)∫ cosτ·e^{iΦ} dτ,
 *   f2 = (1/2π)∫ sinτ·e^{iΦ} dτ,
 *   f3 = (1/2π)∫ cos2τ·e^{iΦ} dτ.
 * </pre>
 *
 * <p>These are the six (eight, counting real/imaginary parts separately)
 * integrals previously evaluated by six independent
 * {@link AdaptiveLegendreGaussIntegrator} runs inside
 * {@code NonLinearThomsonSource.directionFluxBasicAuxiliary} /
 * {@code directionPolarizationBasicAuxiliary}. Because every integrand is
 * 2π-periodic and analytic, a uniform trapezoidal rule converges exponentially,
 * so all eight accumulators are produced from one pass over the nodes, sharing a
 * single evaluation of {@code Φ} and of the trigonometric factors.</p>
 *
 * @author Ruslan Feshchenko
 * @version 1.0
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
     * Integrates all four coefficients with a fixed number of trapezoidal nodes
     * evenly spaced over {@code [-π, π]}.
     *
     * @param s harmonic order number (the carrier frequency, {@code s >= 1})
     * @param a1 coefficient of {@code sin τ}
     * @param a2 coefficient of {@code -cos τ}
     * @param a3 coefficient of {@code sin 2τ}
     * @param n number of trapezoidal nodes
     * @return array {@code [Re f0, Im f0, Re f1, Im f1, Re f2, Im f2, Re f3, Im f3]}
     */
    public static double[] integrate(int s, double a1, double a2, double a3, int n) {
        if (n < 1) {
            throw new IllegalArgumentException("n must be positive");
        }
        double f0r = 0, f0i = 0, f1r = 0, f1i = 0, f2r = 0, f2i = 0, f3r = 0, f3i = 0;
        final double step = 2.0 * Math.PI / n;
        for (int j = 0; j < n; j++) {
            final double tau = -Math.PI + step * j;
            final double st = Math.sin(tau);
            final double ct = Math.cos(tau);
            // sin 2τ and cos 2τ obtained from the already-computed sin/cos of τ.
            final double s2 = 2.0 * st * ct;
            final double c2 = ct * ct - st * st;
            final double ph = s * tau + a1 * st - a2 * ct + a3 * s2;
            final double sp = Math.sin(ph);
            final double cp = Math.cos(ph);
            f0r += cp;
            f0i += sp;
            f1r += ct * cp;
            f1i += ct * sp;
            f2r += st * cp;
            f2i += st * sp;
            f3r += c2 * cp;
            f3i += c2 * sp;
        }
        final double inv = 1.0 / n;
        return new double[]{f0r * inv, f0i * inv, f1r * inv, f1i * inv,
            f2r * inv, f2i * inv, f3r * inv, f3i * inv};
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
     * Residual of the recurrence identity
     * {@code s·f0 + a1·f1 + a2·f2 + 2·a3·f3 = 0} (Eq. 1t4 of the model paper).
     * For a converged result this should be numerically zero; it is useful as an
     * independent consistency check.
     *
     * @param s harmonic order number
     * @param a1 coefficient of {@code sin τ}
     * @param a2 coefficient of {@code -cos τ}
     * @param a3 coefficient of {@code sin 2τ}
     * @param f the coefficient array produced by {@link #integrate} or {@link #integrateAdaptive}
     * @return the magnitude of the complex residual
     */
    public static double recurrenceResidual(int s, double a1, double a2, double a3, double[] f) {
        double rr = s * f[0] + a1 * f[2] + a2 * f[4] + 2.0 * a3 * f[6];
        double ri = s * f[1] + a1 * f[3] + a2 * f[5] + 2.0 * a3 * f[7];
        return Math.hypot(rr, ri);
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
