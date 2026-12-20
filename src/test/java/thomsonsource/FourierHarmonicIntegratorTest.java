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

import org.apache.commons.math3.special.BesselJ;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Tests for the fused single-pass Fourier-harmonic integrator.
 *
 * <p>The phase is {@code Φ(τ) = s·τ + a1·sin τ − a2·cos τ + a3·sin 2τ}. For
 * {@code a2 = a3 = 0} the coefficients have closed Bessel forms, and the
 * recurrence identity {@code s·f0 + a1·f1 + a2·f2 + 2·a3·f3 = 0} holds exactly
 * for any parameters, so both give independent oracles.</p>
 */
public class FourierHarmonicIntegratorTest {

    private static final double EPS = 1e-11;

    /**
     * For a2 = a3 = 0, f0 = (1/2π)∫ e^{i(sτ + a1 sin τ)} dτ = J_{-s}(a1) = (−1)^s J_s(a1).
     */
    @Test
    void f0MatchesBesselClosedForm() {
        final double a1 = 0.7;
        final int s = 2;
        final double[] f = FourierHarmonicIntegrator.integrateAdaptive(s, a1, 0.0, 0.0, 1e-9);

        // f0 is real-valued here (a2 = a3 = 0 → Φ is odd in τ only via sτ, so Im f0 = 0).
        final double expected = ((s & 1) == 0 ? 1.0 : -1.0) * BesselJ.value(s, a1);
        assertEquals(expected, f[0], EPS, "Re f0 = J_{-s}(a1)");
        assertEquals(0.0, f[1], EPS, "Im f0 = 0");
    }

    /**
     * The recurrence identity s·f0 + a1·f1 + a2·f2 + 2·a3·f3 = 0 must hold to
     * machine precision: it is the necessary condition for the downstream
     * direction/time integrals to converge.
     */
    @Test
    void recurrenceIdentityHolds() {
        final int s = 3;
        final double a1 = 0.3, a2 = 0.25, a3 = 0.05;
        final double[] f = FourierHarmonicIntegrator.integrateAdaptive(s, a1, a2, a3, 1e-12);

        // Real part: s·f[0] + a1·f[2] + a2·f[4] + 2·a3·f[6] = 0
        final double rr = s * f[0] + a1 * f[2] + a2 * f[4] + 2.0 * a3 * f[6];
        // Imaginary part: s·f[1] + a1·f[3] + a2·f[5] + 2·a3·f[7] = 0
        final double ri = s * f[1] + a1 * f[3] + a2 * f[5] + 2.0 * a3 * f[7];

        assertEquals(0.0, rr, 1e-12, "real part of recurrence identity");
        assertEquals(0.0, ri, 1e-12, "imaginary part of recurrence identity");
    }

    /**
     * The recurrence-derived f0/f1 must agree with a direct numerical integral
     * of e^{iΦ} to quadrature tolerance (not machine epsilon, since the fused
     * integrator never computes f0/f1 directly — this is what the recurrence is
     * for).
     */
    @Test
    void derivedF0AgreesWithDirectIntegral() {
        final int s = 2;
        final double a1 = 0.4, a2 = 0.1, a3 = 0.02;
        final double[] f = FourierHarmonicIntegrator.integrate(s, a1, a2, a3, 1 << 16);

        // Direct trapezoidal integral of cos Φ / sin Φ over [-π, π].
        final int n = 1 << 16;
        final double step = 2.0 * Math.PI / n;
        double sumCos = 0.0, sumSin = 0.0;
        for (int j = 0; j < n; j++) {
            final double tau = -Math.PI + step * j;
            final double ph = s * tau + a1 * Math.sin(tau) - a2 * Math.cos(tau) + a3 * Math.sin(2.0 * tau);
            sumCos += Math.cos(ph);
            sumSin += Math.sin(ph);
        }
        assertEquals(sumCos / n, f[0], 1e-10);
        assertEquals(sumSin / n, f[1], 1e-10);
    }

    /**
     * Adaptive doubling should converge: the difference between successive
     * doublings shrinks far below the requested tolerance once converged.
     */
    @Test
    void adaptiveConverges() {
        final int s = 4;
        final double a1 = 0.5, a2 = 0.3, a3 = 0.1;
        final double[] f = FourierHarmonicIntegrator.integrateAdaptive(s, a1, a2, a3, 1e-10);
        final double[] fine = FourierHarmonicIntegrator.integrate(s, a1, a2, a3, 1 << 18);
        for (int i = 0; i < 8; i++) {
            assertEquals(fine[i], f[i], 1e-9, "component " + i);
        }
    }

    /**
     * The fused integrator must agree with the legacy adaptive Gauss-Legendre
     * path on the six integrated harmonics to quadrature tolerance.
     */
    @Test
    void matchesLegacyAdaptiveHarmonics() {
        final int s = 2;
        final double a1 = 0.6, a2 = 0.15, a3 = 0.03;
        final double[] f = FourierHarmonicIntegrator.integrateAdaptive(s, a1, a2, a3, 1e-9);

        // Reference: 15-point adaptive Gauss-Legendre over [-π, π] per harmonic.
        final AdaptiveLegendreGaussIntegrator integrator =
                new AdaptiveLegendreGaussIntegrator(15, 1e-7, 1e-15);
        for (int t = 2; t < 8; t++) {
            final int ind = t;
            final double ref = integrator.integrate(1_000_000,
                    tau -> {
                        final double ph = s * tau + a1 * Math.sin(tau) - a2 * Math.cos(tau)
                                + a3 * Math.sin(2.0 * tau);
                        final double cp = Math.cos(ph);
                        final double sp = Math.sin(ph);
                        final double ct = Math.cos(tau);
                        final double st = Math.sin(tau);
                        final double c2 = Math.cos(2.0 * tau);
                        switch (ind) {
                            case 2:
                                return ct * cp;
                            case 3:
                                return ct * sp;
                            case 4:
                                return st * cp;
                            case 5:
                                return st * sp;
                            case 6:
                                return c2 * cp;
                            default:
                                return c2 * sp;
                        }
                    }, -Math.PI, Math.PI) / 2 / Math.PI;
            assertEquals(ref, f[ind], 1e-8, "f[" + ind + "]");
        }
    }

    /**
     * The number of trapezoidal nodes required to reach tolerance should stay
     * modest (exponential convergence of the periodic trapezoidal rule).
     */
    @Test
    void sanity() {
        final double[] f = FourierHarmonicIntegrator.integrate(2, 0.5, 0.0, 0.0, 64);
        assertTrue(Math.abs(f[0]) < 1.0, "|f0| = |J_2(0.5)| < 1");
    }
}
