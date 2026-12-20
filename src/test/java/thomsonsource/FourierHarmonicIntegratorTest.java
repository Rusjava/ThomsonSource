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

import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.analysis.integration.BaseAbstractUnivariateIntegrator;
import org.apache.commons.math3.special.BesselJ;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * Tests for {@link FourierHarmonicIntegrator}.
 *
 * <p>The layout of every returned array is
 * {@code [Re f0, Im f0, Re f1, Im f1, Re f2, Im f2, Re f3, Im f3]}.</p>
 */
class FourierHarmonicIntegratorTest {

    /** Absolute tolerance for the exact (closed-form) cases. */
    private static final double EPS = 1e-10;

    @Test
    void exactZeroCoefficientsOrder1() {
        // Φ = τ  ⇒  f0 = 0, f1 = 1/2, f2 = i/2, f3 = 0.
        double[] f = FourierHarmonicIntegrator.integrate(1, 0, 0, 0, 256);
        assertEquals(0.0, f[0], EPS);
        assertEquals(0.0, f[1], EPS);
        assertEquals(0.5, f[2], EPS);
        assertEquals(0.0, f[3], EPS);
        assertEquals(0.0, f[4], EPS);
        assertEquals(0.5, f[5], EPS);
        assertEquals(0.0, f[6], EPS);
        assertEquals(0.0, f[7], EPS);
    }

    @Test
    void exactZeroCoefficientsOrder2() {
        // Φ = 2τ  ⇒  f0 = 0, f1 = 0, f2 = 0, f3 = 1/2.
        double[] f = FourierHarmonicIntegrator.integrate(2, 0, 0, 0, 256);
        assertEquals(0.0, f[0], EPS);
        assertEquals(0.0, f[1], EPS);
        assertEquals(0.0, f[2], EPS);
        assertEquals(0.0, f[3], EPS);
        assertEquals(0.0, f[4], EPS);
        assertEquals(0.0, f[5], EPS);
        assertEquals(0.5, f[6], EPS);
        assertEquals(0.0, f[7], EPS);
    }

    @Test
    void besselClosedFormOrder1() {
        // For a2 = a3 = 0, f0 = (-1)^s J_s(a1) (Appendix 2, ap2c), purely real.
        for (double a : new double[]{0.1, 0.5, 1.0, 2.0, 3.0}) {
            double[] f = FourierHarmonicIntegrator.integrate(1, a, 0, 0, 512);
            assertEquals(-new BesselJ(1).value(a), f[0], 1e-9);
            assertEquals(0.0, f[1], 1e-9);
        }
    }

    @Test
    void besselClosedFormOrder2() {
        for (double a : new double[]{0.1, 0.5, 1.0, 2.0, 3.0}) {
            double[] f = FourierHarmonicIntegrator.integrate(2, a, 0, 0, 512);
            assertEquals(new BesselJ(2).value(a), f[0], 1e-9);
            assertEquals(0.0, f[1], 1e-9);
        }
    }

    @Test
    void recurrenceIdentityHolds() {
        // General non-zero coefficients: s·f0 + a1·f1 + a2·f2 + 2·a3·f3 = 0.
        int s = 3;
        double a1 = 0.7, a2 = -0.3, a3 = 0.15;
        double[] f = FourierHarmonicIntegrator.integrate(s, a1, a2, a3, 1024);
        assertEquals(0.0, FourierHarmonicIntegrator.recurrenceResidual(s, a1, a2, a3, f), 1e-9);
    }

    @Test
    void adaptiveMatchesFixedLargeN() {
        double[] adaptive = FourierHarmonicIntegrator.integrateAdaptive(2, 0.5, -0.2, 0.1, 1e-10);
        double[] reference = FourierHarmonicIntegrator.integrate(2, 0.5, -0.2, 0.1, 65536);
        for (int i = 0; i < 8; i++) {
            assertEquals(reference[i], adaptive[i], 1e-9);
        }
    }

    @Test
    void matchesLegacyAdaptiveGaussLegendre() {
        // Regression: the fused result must equal the current six-integral
        // AdaptiveLegendreGaussIntegrator path (mirrored from
        // NonLinearThomsonSource.directionFluxBasicAuxiliary) within the legacy tolerance.
        int s = 2;
        double a1 = 0.4, a2 = -0.1, a3 = 0.05;
        double[] fused = FourierHarmonicIntegrator.integrate(s, a1, a2, a3, 1024);
        double[] legacy = legacyFourier(s, a1, a2, a3, 1e-5);
        for (int i = 0; i < 8; i++) {
            assertEquals(legacy[i], fused[i], 1e-4);
        }
    }

    /**
     * Reimplements the current (pre-fusion) evaluation: six independent adaptive
     * Gauss-Legendre quadratures of the "1 + …" integrands, minus the constant,
     * with f0 recovered from the recurrence (Eq. 1t4). Used only as a test oracle.
     */
    private static double[] legacyFourier(int s, double a1, double a2, double a3, double tol) {
        double[] f = new double[8];
        for (int t = 2; t < 8; t++) {
            final int idx = t;
            double v = new AdaptiveLegendreGaussIntegrator(15, tol,
                    BaseAbstractUnivariateIntegrator.DEFAULT_ABSOLUTE_ACCURACY)
                    .integrate(1_000_000, new UnivariateFunction() {
                        @Override
                        public double value(double x) {
                            double st = Math.sin(x);
                            double ct = Math.cos(x);
                            double s2 = 2.0 * st * ct;
                            double c2 = ct * ct - st * st;
                            double ph = s * x + a1 * st - a2 * ct + a3 * s2;
                            double cp = Math.cos(ph);
                            double sp = Math.sin(ph);
                            switch (idx) {
                                case 2:
                                    return 1.0 + ct * cp;
                                case 3:
                                    return 1.0 + ct * sp;
                                case 4:
                                    return 1.0 + st * cp;
                                case 5:
                                    return 1.0 + st * sp;
                                case 6:
                                    return 1.0 + c2 * cp;
                                default:
                                    return 1.0 + c2 * sp;
                            }
                        }
                    }, -Math.PI, Math.PI) / (2.0 * Math.PI) - 1.0;
            f[t] = v;
        }
        f[0] = -(a1 * f[2] + a2 * f[4] + 2.0 * a3 * f[6]) / s;
        f[1] = -(a1 * f[3] + a2 * f[5] + 2.0 * a3 * f[7]) / s;
        return f;
    }
}
