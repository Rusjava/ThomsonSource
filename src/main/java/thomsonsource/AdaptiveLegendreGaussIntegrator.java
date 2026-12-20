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
import org.apache.commons.math3.analysis.integration.gauss.GaussIntegrator;
import org.apache.commons.math3.analysis.integration.gauss.GaussIntegratorFactory;
import org.apache.commons.math3.exception.MaxCountExceededException;
import org.apache.commons.math3.exception.NonMonotonicSequenceException;
import org.apache.commons.math3.exception.TooManyEvaluationsException;
import org.apache.commons.math3.util.FastMath;

/**
 * Adaptive Gauss-Legendre integrator.
 *
 * <p>The stock {@code IterativeLegendreGaussIntegrator} divides the interval
 * into equally sized sub-intervals, so a narrow, off-centre peak forces it to
 * refine the whole interval. This integrator instead recursively subdivides
 * only where the difference between the whole-interval and two-half estimates
 * is large, so quadrature points concentrate around sharp peaks (such as the
 * polarization resonance) and the integral converges far more quickly.</p>
 *
 * @author Ruslan Feshchenko
 * @version 3.0
 */
public class AdaptiveLegendreGaussIntegrator extends BaseAbstractUnivariateIntegrator {

    /** Maximum recursion depth (safety net against pathological integrands). */
    private static final int MAX_DEPTH = 64;

    private static final GaussIntegratorFactory FACTORY = new GaussIntegratorFactory();

    /** Number of Gauss-Legendre points per sub-interval. */
    private final int numberOfPoints;

    /**
     * Creates an integrator with the given number of points and accuracies.
     *
     * @param numberOfPoints number of Gauss points per sub-interval
     * @param relativeAccuracy relative accuracy of the result
     * @param absoluteAccuracy absolute accuracy of the result
     */
    public AdaptiveLegendreGaussIntegrator(int numberOfPoints,
            double relativeAccuracy, double absoluteAccuracy) {
        super(relativeAccuracy, absoluteAccuracy, 1, Integer.MAX_VALUE);
        this.numberOfPoints = numberOfPoints;
    }

    @Override
    protected double doIntegrate() throws TooManyEvaluationsException, MaxCountExceededException {
        return adaptive(getMin(), getMax(), 0);
    }

    /**
     * Recursively integrates over {@code [a, b]}. The interval is subdivided
     * whenever the coarse (whole-interval) and refined (two-half) estimates
     * disagree by more than the requested accuracy.
     */
    private double adaptive(double a, double b, int depth)
            throws TooManyEvaluationsException, MaxCountExceededException {
        if (depth > MAX_DEPTH) {
            throw new MaxCountExceededException(MAX_DEPTH);
        }
        double mid = (a + b) / 2;
        double whole = gauss(a, b);
        // If the interval can no longer be halved in floating point, accept the
        // whole-interval estimate rather than requesting a zero-width sub-interval,
        // whose Gauss-Legendre nodes would collapse to equal values and make the
        // Commons-Math GaussIntegrator throw "points ... are not strictly increasing".
        if (mid == a || mid == b) {
            return whole;
        }
        double sum = gauss(a, mid) + gauss(mid, b);
        double error = FastMath.abs(whole - sum);
        double limit = FastMath.max(getAbsoluteAccuracy(),
                getRelativeAccuracy() * FastMath.abs(sum));
        if (error <= limit) {
            return sum;
        }
        return adaptive(a, mid, depth + 1) + adaptive(mid, b, depth + 1);
    }

    /**
     * Computes the Gauss-Legendre integral over {@code [a, b]}.
     */
    private double gauss(double a, double b) throws TooManyEvaluationsException {
        if (a == b) {
            // Zero-width interval: the integral is zero, and the transformed
            // Gauss-Legendre nodes would collapse to a single value.
            return 0;
        }
        try {
            GaussIntegrator integrator = FACTORY.legendreHighPrecision(numberOfPoints, a, b);
            return integrator.integrate(new UnivariateFunction() {
                @Override
                public double value(double x) {
                    return computeObjectiveValue(x);
                }
            });
        } catch (NonMonotonicSequenceException ex) {
            // The interval is so narrow that the mapped nodes are no longer
            // strictly increasing (floating-point resolution limit); the
            // integral of such a sliver is negligible.
            return 0;
        }
    }
}
