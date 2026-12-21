/*
 * Copyright (C) 2024 Ruslan Feshchenko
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
package ThomsonSourcePhysics;

import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.ThreadLocalRandom;
import java.util.concurrent.atomic.*;
import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.exception.MaxCountExceededException;
import org.apache.commons.math3.analysis.integration.*;
import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.random.SobolSequenceGenerator;
import org.apache.commons.math3.special.Erf;
import org.ejml.simple.SimpleMatrix;

/**
 * The main class containing all physics of LEXG
 *
 * @author Ruslan Feshchenko
 * @version 3.0
 */
public class ThompsonSource implements Cloneable {

    /**
     * Constructor
     *
     * @param l
     * @param b
     */
    public ThompsonSource(LaserPulse l, ElectronBunch b) {
        this.threadNumber = Runtime.getRuntime().availableProcessors();
        this.lp = l;
        this.eb = b;
        this.montecarlocounter = new AtomicLong();
        this.partialFlux = new DoubleAdder();
        calculateTotalFlux();
        calculateGeometricFactor();
    }
    /**
     * Multiple for the range
     */
    private static final double INT_RANGE = 3;

    /**
     * Square root of two, used for mapping uniform samples to a standard
     * normal distribution.
     */
    private static final double SQRT2 = Math.sqrt(2);
    /**
     * The number of columns in Shadow files
     */
    public static final int NUMBER_OF_COLUMNS = 18;

    /**
     * The number of polarization parameters
     */
    public static final int NUMBER_OF_POL_PARAM = 4;

    /**
     * Angle range for rays exported for Shadow in the X-direction
     */
    private double rayXAnglerange = 0.0005;

    /**
     * Angle range for rays exported for Shadow in the Y-direction
     */
    private double rayYAnglerange = 0.0005;

    /**
     * Min ray energy
     */
    private double minEnergy = 25 * 1e3 * ElectronBunch.E;

    /**
     * Max ray energy
     */
    private double maxEnergy = 35 * 1e3 * ElectronBunch.E;

    /**
     * Number of points in Monte Carlo calculation of the geometric factor
     */
    private int npGeometricFactor = 50000;

    /**
     * Number of points in Monte Carlo calculation of the emittance averaging
     */
    private int npEmittance = 30000;

    /**
     * Maximal number of evaluations in calculations of the brilliance and
     * polarization
     */
    public static final int MAXIMAL_NUMBER_OF_EVALUATIONS = 1000000;

    /**
     * Precision in calculations of the brilliance
     */
    private double precision = 0.001;

    /**
     * Normalized total flux from the source
     */
    private double totalFlux;

    /**
     * Geometric factor. Assumes values from 0 to 1
     */
    private double geometricFactor = 1;

    /**
     * Flag - whether or not the electron beam transversal velocity spread is
     * taken into account
     */
    private boolean eSpread = false;

    /**
     * Flag - whether or not the Monte-Carlo method is used to calculate the
     * directional integral
     */
    private boolean IsMonteCarlo = true;

    /**
     * Flag - whether or not the Compton cross-sections are used
     */
    private boolean IsCompton = true;

    /**
     * Flux in the phase space volume of ray generation
     */
    private DoubleAdder partialFlux;

    /**
     * Number of used threads
     */
    private int threadNumber;

    /**
     * Counter of ray iterations
     */
    private AtomicLong montecarlocounter;

    private LaserPulse lp;
    private ElectronBunch eb;

    private double[] ksi = null;

    /**
     * Deterministic (Sobol-mapped) Gaussian samples reused by the emittance
     * Monte-Carlo methods. Reusing the same samples keeps the statistical
     * noise correlated between successive evaluations, so a scan (e.g. of
     * energy) produces a smooth curve rather than a jagged one. The Sobol
     * sequence also gives a lower variance than pseudo-random samples.
     */
    private double[][] emittanceSamples;
    private int emittanceSamplesPoints = -1;

    @Override
    public Object clone() throws CloneNotSupportedException {
        Object tm = super.clone();
        ((ThompsonSource) tm).eb = (ElectronBunch) this.eb.clone();
        ((ThompsonSource) tm).lp = (LaserPulse) this.lp.clone();
        ((ThompsonSource) tm).montecarlocounter = new AtomicLong();
        ((ThompsonSource) tm).partialFlux = new DoubleAdder();
        if (ksi != null) {
            ((ThompsonSource) tm).ksi = (double[]) ksi.clone();
        }
        return tm;
    }

    /**
     * Returns electron bunch reference
     *
     * @return
     */
    public ElectronBunch getElectronBunch() {
        return eb;
    }

    /**
     * Returns laser pulse reference
     *
     * @return
     */
    public LaserPulse getLaserPulse() {
        return lp;
    }

    /**
     * The full Thomson cross-section
     */
    public final static double SIGMA_T = 6.65e-29;

    /**
     * A method calculating normalized total flux
     */
    public final void calculateTotalFlux() {
        this.totalFlux = SIGMA_T * eb.getNumber() * lp.getPhotonNumber()
                * lp.getFq() / Math.PI / Math.sqrt((lp.getWidth2(0.0) + eb.getxWidth2(0.0))
                * (lp.getWidth2(0.0) + eb.getyWidth2(0.0)));
    }

    /**
     * A method calculating normalized total flux within a certain angle
     *
     * @param maxAngle
     * @return
     */
    public final double calculateAngleTotalFlux(double maxAngle) {
        double gamma2 = eb.getGamma() * eb.getGamma();
        double v = Math.sqrt(1 - 1 / gamma2);
        double v2 = v * v;
        double cs = Math.cos(maxAngle);
        if (!IsCompton) {
            return 3.0 / 4 / gamma2 * ((1 - cs) / (1 - v * cs) / (1 - v)
                    * (5.0 / 6 + 1.0 / 6 / v2 - 1.0 / 6 / gamma2 / v2 * (1 - v2 * cs) / (1 - v) / (1 - v * cs))
                    + 1.0 / 6 / gamma2 / v2 * (1 - cs * cs) / Math.pow((1 - v * cs), 3))
                    * getTotalFlux() * getGeometricFactor();
        } else {
            return 3.0 / 4 / gamma2 * ((1 - cs) / (1 - v * cs) / (1 - v)
                    * (5.0 / 6 + 1.0 / 6 / v2 - 1.0 / 6 / gamma2 / v2 * (1 - v2 * cs) / (1 - v) / (1 - v * cs))
                    + 1.0 / 6 / gamma2 / v2 * (1 - cs * cs) / Math.pow((1 - v * cs), 3))
                    * getTotalFlux() * getGeometricFactor();
        }
    }

    /**
     * Creates an adaptive Gauss-Legendre integrator using the configured
     * precision.
     *
     * @return a new integrator
     */
    private BaseAbstractUnivariateIntegrator newIntegrator() {
        return new AdaptiveLegendreGaussIntegrator(15, getPrecision(),
                BaseAbstractUnivariateIntegrator.DEFAULT_ABSOLUTE_ACCURACY);
    }

    /**
     * Returns (lazily generating and caching) a set of standard-normal samples
     * derived from a low-discrepancy Sobol sequence. The same samples are
     * reused for every evaluation so that the Monte-Carlo noise is correlated
     * between successive calls.
     *
     * @param np total number of emittance Monte-Carlo points
     * @param threads number of threads
     * @return a {@code [totalPoints][2]} array of standard-normal samples
     */
    private double[][] getEmittanceSamples(int np, int threads) {
        final int itNumber = (int) Math.round((double) np / threads);
        final int total = itNumber * threads;
        if (emittanceSamples != null && emittanceSamplesPoints == total) {
            return emittanceSamples;
        }
        double[][] samples = new double[total][2];
        SobolSequenceGenerator sobol = new SobolSequenceGenerator(2);
        for (int i = 0; i < total; i++) {
            double[] u = sobol.nextVector();
            // Map the [0,1) uniform pair to standard normals via the inverse
            // error function; clamp away from 0 and 1 so erfInv stays finite.
            double u0 = Math.min(Math.max(u[0], 1e-12), 1 - 1e-12);
            double u1 = Math.min(Math.max(u[1], 1e-12), 1 - 1e-12);
            samples[i][0] = SQRT2 * Erf.erfInv(2 * u0 - 1);
            samples[i][1] = SQRT2 * Erf.erfInv(2 * u1 - 1);
        }
        emittanceSamples = samples;
        emittanceSamplesPoints = total;
        return samples;
    }

    /**
     * A method calculating the geometric factor
     *
     */
    public final void calculateGeometricFactor() {
        ExecutorService execs = DaemonThreads.newFixedThreadPool(threadNumber);
        try {
            // We need to synchronize threads
            CountDownLatch lt = new CountDownLatch(threadNumber);
            // Atomic adder
            DoubleAdder sum = new DoubleAdder();
            double wdx, wdy, len;
            int mult = 3;
            wdx = mult * (eb.getxWidth(0.0) * lp.getWidth(0.0) / Math.sqrt(eb.getxWidth2(0.0) + lp.getWidth2(0.0)));
            wdy = mult * (eb.getyWidth(0.0) * lp.getWidth(0.0) / Math.sqrt(eb.getyWidth2(0.0) + lp.getWidth2(0.0)));
            len = mult * eb.getLength() * lp.getLength() / Math.sqrt(eb.getLength() * eb.getLength() + lp.getLength() * lp.getLength());
            final int itNumber = Math.round(getNpGeometricFactor() / threadNumber);
            final int totalPoints = itNumber * threadNumber;
            /*
             Generate a low-discrepancy Sobol sequence once and split the
             points between threads for the parallel volume integration.
             */
            final double[][] points = new double[totalPoints][3];
            SobolSequenceGenerator sobol = new SobolSequenceGenerator(3);
            for (int i = 0; i < totalPoints; i++) {
                points[i] = sobol.nextVector();
            }
            for (int m = 0; m < threadNumber; m++) {
                final int start = m * itNumber;
                execs.execute(() -> {
                    double psum = 0;
                    SimpleMatrix iter = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});
                    for (int i = start; i < start + itNumber; i++) {
                        if (Thread.currentThread().isInterrupted()) {
                            break;
                        }
                        iter.set(0, eb.getShift().get(0) / 2 + wdx * (2 * points[i][0] - 1.0));
                        iter.set(1, eb.getShift().get(1) / 2 + wdy * (2 * points[i][1] - 1.0));
                        iter.set(2, eb.getShift().get(2) / 2 + len * (2 * points[i][2] - 1.0));
                        psum += volumeFlux(iter);
                    }
                    sum.add(psum);
                    lt.countDown();
                });
            }
            try {
                lt.await();
            } catch (InterruptedException ex) {
                Thread.currentThread().interrupt();
                return;
            }
            this.geometricFactor = 8 * wdx * wdy * len * sum.sum() / itNumber / threadNumber;
        } finally {
            execs.shutdownNow();
        }
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy
     *
     * @param n direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double directionFrequencyFlux(SimpleMatrix n, SimpleMatrix v, double e) {
        return iseSpread() ? (isIsMonteCarlo() ? directionFrequencyFluxSpreadMonteCarlo(n, v, e) : directionFrequencyFluxSpreadIntegral(n, v, e)) : directionFrequencyFluxNoSpread(n, v, e);
    }

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy
     *
     * @param n direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyPolarization(SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        return iseSpread() ? (isIsMonteCarlo() ? directionFrequencyPolarizationSpreadMonteCarlo(n, v, e) : directionFrequencyPolarizationSpreadIntegral(n, v, e)) : directionFrequencyPolarizationNoSpread(n, v, e);
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy without taking into account electron transversal
     * momentum spread
     *
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double directionFrequencyFluxNoSpread(SimpleMatrix n, SimpleMatrix v, double e) {
        double th2, csphi, res, ac, koef, gamma, gamma2;
        th2 = (1 - n.dot(v)) * 2;
        csphi = v.dot(lp.getDirection()); // Cosine of the angle between the laser pulse and electron bunch
        if (IsCompton) {
            ac = lp.getPhotonEnergy() / (ElectronBunch.MC2 * ElectronBunch.E * 1e6);
        } else {
            ac = 0;
        }
        koef = 2 * (1 + csphi) * lp.getPhotonEnergy() / e - th2;
        gamma = (2 * ac + Math.sqrt(4 * ac * ac + koef)) / koef;
        gamma2 = gamma * gamma;
        res = getTotalFlux() * e * 1.5 / Math.pow(Math.PI, 1.5) / (Math.sqrt(2) * eb.getDelgamma()) / eb.getGamma() * lp.getPhotonEnergy() / Math.pow(e, 2)
                * Math.pow(eb.getGamma(), 5) / Math.pow((1 + gamma2 * th2 + 4 * ac * eb.getGamma()), 2) / (1 + 2 * gamma * ac)
                * (1 + Math.pow((1 - gamma2 * th2) / (1 + gamma2 * th2), 2)) * Math.exp(-Math.pow((gamma - eb.getGamma()) / (Math.sqrt(2) * eb.getDelgamma()) / eb.getGamma(), 2));

        return Double.isFinite(res) ? res : 0;
    }

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy without taking into account electron
     * transversal momentum spread
     *
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double[] directionFrequencyPolarizationNoSpread(SimpleMatrix n, SimpleMatrix v, double e) {
        double[] res = new double[NUMBER_OF_POL_PARAM];
        double th, csphi, m11, m22, m12, mlt, cs, sn, ac, koef, gamma, gamma2;
        th = (1 - n.dot(v)) * 2;
        csphi = v.dot(lp.getDirection()); // Cosine of the angle between the laser pulse and electron bunch
        if (IsCompton) {
            ac = lp.getPhotonEnergy() / (ElectronBunch.MC2 * ElectronBunch.E * 1e6);
        } else {
            ac = 0;
        }
        koef = 2 * (1 + csphi) * lp.getPhotonEnergy() / e - th;
        gamma = (2 * ac + Math.sqrt(4 * ac * ac + koef)) / koef;
        gamma2 = gamma * gamma;
        m11 = getTotalFlux() * e * 3.0 / Math.pow(Math.PI, 1.5) / (Math.sqrt(2) * eb.getDelgamma()) / eb.getGamma() * lp.getPhotonEnergy() / Math.pow(e, 2)
                * Math.pow(eb.getGamma(), 5) / Math.pow((1 + gamma2 * th + 4 * ac * eb.getGamma()), 2) / (1 + 2 * gamma * ac)
                * Math.exp(-Math.pow((gamma - eb.getGamma()) / (Math.sqrt(2) * eb.getDelgamma()) / eb.getGamma(), 2));
        mlt = (1 - gamma2 * th) / (1 + gamma2 * th);

        m12 = m11 * mlt;
        m22 = m12 * mlt;
        //Determine the polarization rotation angle
        double vn = v.dot(n);
        double norm = Math.sqrt((1 - vn * vn) * (1 - n.get(0) * n.get(0)));
        if (norm != 0) {
            cs = (v.get(0) - n.get(0) * vn) / norm;
            sn = (n.get(1) * v.get(2) - n.get(2) * v.get(1)) / norm;
        } else {
            cs = 1;
            sn = 0;
        }
        double cs2 = 2 * cs * cs - 1, sn2 = 2 * sn * cs;
        double cs2cs2 = cs2 * cs2, sn2sn2 = sn2 * sn2, cs2sn2 = sn2 * cs2;
        //Calculating Stocks parameters
        res[0] = (m11 + m22 - (cs2 * lp.getPolarization()[2] + sn2 * lp.getPolarization()[0]) * (m11 - m22)) / 2;
        res[3] = (cs2 * (m22 - m11) + lp.getPolarization()[2] * (cs2cs2 * (m11 + m22) + 2 * sn2sn2 * m12)
                + lp.getPolarization()[0] * cs2sn2 * (m11 + m22 - 2 * m12)) / 2;
        res[1] = (sn2 * (m22 - m11) + lp.getPolarization()[0] * (sn2sn2 * (m11 + m22) + 2 * cs2cs2 * m12)
                + lp.getPolarization()[2] * cs2sn2 * (m11 + m22 - 2 * m12)) / 2;
        res[2] = lp.getPolarization()[1] * m12;

        // If the intensity is NaN, zero or less than zero then set all Stocks intensities to zero
        // If a Stocks intensity is NaN then set it to zero
        for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
            if (!Double.isFinite(res[i]) || !Double.isFinite(res[0]) || res[0] <= 0) {
                res[i] = 0;
            }
        }
        return res;
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy taking into account electron transversal momentum
     * spread and using the conventional integration
     *
     * @param n observation direction
     * @param v0 normalized mean electron velocity
     * @param e X-ray energy
     * @return
     */
    public double directionFrequencyFluxSpreadIntegral(SimpleMatrix n, SimpleMatrix v0, double e) {
        BaseAbstractUnivariateIntegrator integrator = newIntegrator();
        double res;
        UnivariateFunction func
                = new UnivariateFrequencyFluxSpreadOuter(e, v0, n);
        try {
            res = integrator.integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func, -INT_RANGE * eb.getXSpread(), INT_RANGE * eb.getXSpread());
        } catch (MaxCountExceededException ex) {
            return 0;
        }
        return Double.isFinite(res) ? res : 0;
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy taking into account electron transversal momentum
     * spread and using the Monte-Carlo method
     *
     * @param n observation direction
     * @param v0 normalized mean electron velocity
     * @param e X-ray energy
     * @return
     */
    public double directionFrequencyFluxSpreadMonteCarlo(SimpleMatrix n, SimpleMatrix v0, double e) {
        ExecutorService execs = DaemonThreads.newFixedThreadPool(threadNumber);
        try {
            // We need to synchronize threads
            CountDownLatch lt = new CountDownLatch(threadNumber);
            // Atomic adder
            DoubleAdder sum = new DoubleAdder();
            double res;
            // Deterministic, low-discrepancy Gaussian samples (reused across
            // calls so the noise stays correlated from point to point).
            final double[][] samples = getEmittanceSamples(getNpEmittance(), threadNumber);
            final int itNumber = samples.length / threadNumber;
            // The angular distribution is a Gaussian with variance spread^2 / 2,
            // so its standard deviation is spread / sqrt(2).
            final double sigmax = eb.getXSpread() / Math.sqrt(2);
            final double sigmay = eb.getYSpread() / Math.sqrt(2);
            final double vx0 = v0.get(0);
            final double vy0 = v0.get(1);

            // Splitting the job into a number of threads
            for (int m = 0; m < threadNumber; m++) {
                final int start = m * itNumber;
                execs.execute(() -> {
                    double tm, psum = 0;
                    SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});
                    //Calculating a partial sum
                    for (int i = start; i < start + itNumber; i++) {
                        if (Thread.currentThread().isInterrupted()) {
                            break;
                        }
                        // Importance sampling: draw from the Gaussian angular distribution
                        double x = vx0 + sigmax * samples[i][0];
                        double y = vy0 + sigmay * samples[i][1];
                        v.set(0, x);
                        v.set(1, y);
                        v.set(2, Math.sqrt(1 - x * x - y * y));
                        tm = directionFrequencyFluxNoSpread(n, v, e);
                        psum += Double.isFinite(tm) ? tm : 0;
                    }
                    sum.add(psum);
                    lt.countDown();
                });
            }
            try {
                lt.await();
            } catch (InterruptedException ex) {
                Thread.currentThread().interrupt();
                return 0;
            }
            // Outputting the final result (importance sampling needs no box-area factor)
            res = sum.sum() / itNumber / threadNumber;
            return Double.isFinite(res) ? res : 0;
        } finally {
            execs.shutdownNow();
        }
    }

    /**
     * A multi-threaded method calculating the full polarization tensor density
     * in a given direction for a given X-ray photon energy taking into account
     * electron transversal momentum spread using the conventional integration
     *
     * @param n observation direction
     * @param v0 normalized mean electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyPolarizationSpreadIntegral(final SimpleMatrix n, final SimpleMatrix v0, final double e) throws InterruptedException {
        //An res for results
        double[] res = new double[NUMBER_OF_POL_PARAM];
        //Creating a pool of threads for calculations
        ExecutorService execs = DaemonThreads.newFixedThreadPool(threadNumber);
        try {
            //Creating a latch for threads
            CountDownLatch lt = new CountDownLatch(NUMBER_OF_POL_PARAM);
            //Calculating the polarization tensor elements
            for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
                int[] ia = new int[]{i};
                execs.execute(() -> {
                    UnivariateFunction func = new UnivariateFrequencyPolarizationSpreadOuter(e, v0, n, ia[0]);
                    try {
                        //Creating a separate inegrator for each thread
                        res[ia[0]] = newIntegrator().
                                integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func, -INT_RANGE * eb.getXSpread(), INT_RANGE * eb.getXSpread());
                    } catch (MaxCountExceededException ex) {
                        res[ia[0]] = 0;
                    }
                    lt.countDown();
                });
            }
            //Waiting for an interruption and shuting down threads if interrupted
            lt.await();

            // If the intensity is NaN, zero or less than zero then all Stocks intensities to zero
            // If a Stocks intensity is NaN then set it to zero
            for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
                if (!Double.isFinite(res[i]) || !Double.isFinite(res[0]) || res[0] <= 0) {
                    res[i] = 0;
                }
            }
            return res;
        } finally {
            execs.shutdownNow();
        }
    }

    /**
     * A multi-threaded method calculating the full polarization tensor density
     * in a given direction for a given X-ray photon energy taking into account
     * electron transversal momentum spread using the Monte-Carlo method
     *
     * @param n observation direction
     * @param v0 normalized mean electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyPolarizationSpreadMonteCarlo(final SimpleMatrix n, final SimpleMatrix v0, final double e) throws InterruptedException {
        //An res for results
        double[] res = new double[NUMBER_OF_POL_PARAM];
        //Creating a pool of threads for calculations
        ExecutorService execs = DaemonThreads.newFixedThreadPool(threadNumber);
        try {
            // Deterministic, low-discrepancy Gaussian samples (reused across
            // calls and across Stokes parameters so the noise stays correlated,
            // which keeps the ratios S/I smooth and accurate).
            final double[][] samples = getEmittanceSamples(getNpEmittance(), threadNumber);
            final int itNumber = samples.length / threadNumber;
            // The angular distribution is a Gaussian with variance spread^2 / 2,
            // so its standard deviation is spread / sqrt(2).
            final double sigmax = eb.getXSpread() / Math.sqrt(2);
            final double sigmay = eb.getYSpread() / Math.sqrt(2);
            final double vx0 = v0.get(0);
            final double vy0 = v0.get(1);
            //Calculating the polarization tensor elements
            for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
                int[] ia = new int[]{i};
                // An atomic adder
                DoubleAdder sum = new DoubleAdder();
                //Creating a latch for the threads
                CountDownLatch lt = new CountDownLatch(threadNumber);
                for (int m = 0; m < threadNumber; m++) {
                    final int start = m * itNumber;
                    execs.execute(() -> {
                        double tm, psum = 0;
                        SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});
                        //Calculating a partial sum
                        for (int p = start; p < start + itNumber; p++) {
                            if (Thread.currentThread().isInterrupted()) {
                                break;
                            }
                            // Importance sampling: draw from the Gaussian angular distribution
                            double x = vx0 + sigmax * samples[p][0];
                            double y = vy0 + sigmay * samples[p][1];
                            v.set(0, x);
                            v.set(1, y);
                            v.set(2, Math.sqrt(1 - x * x - y * y));
                            tm = directionFrequencyPolarizationNoSpread(n, v, e)[ia[0]];
                            psum += Double.isFinite(tm) ? tm : 0;
                        }
                        //Adding to the full sum
                        sum.add(psum);
                        //Counting down the latch
                        lt.countDown();
                    });
                }
                //Waiting for an interruption and shuting down threads if interrupted
                lt.await();
                //Outputting the result for the i-th2 Stocks intensity
                res[i] = sum.sum() / itNumber / threadNumber;
            }

            // If the intensity is NaN, zero or less than zero then all Stocks intensities to zero
            // If a Stocks intensity is NaN then set it to zero
            for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
                if (!Double.isFinite(res[i]) || !Double.isFinite(res[0]) || res[0] <= 0) {
                    res[i] = 0;
                }
            }
            return res;
        } finally {
            execs.shutdownNow();
        }
    }

    /**
     * An auxiliary class for Gauss-Legendre integrator for flux calculations
     */
    private class UnivariateFrequencyFluxSpreadOuter implements UnivariateFunction {

        private final double e;
        private final SimpleMatrix n, v0;
        private final BaseAbstractUnivariateIntegrator inergrator;

        public UnivariateFrequencyFluxSpreadOuter(double e, SimpleMatrix v0, SimpleMatrix n) {
            this.e = e;
            this.v0 = v0;
            this.n = n;
            this.inergrator = newIntegrator();
        }

        @Override
        public double value(double x) {
            double tmp;
            if (Thread.currentThread().isInterrupted()) {
                Thread.currentThread().interrupt();
                return 0;
            }
            UnivariateFunction func
                    = new UnivariateFrequencyFluxSpreadInner(x, e, v0, n);
            try {
                tmp = inergrator.integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func, -INT_RANGE * eb.getYSpread(), INT_RANGE * eb.getYSpread())
                        * eb.angleXDistribution(x - v0.get(0));
            } catch (MaxCountExceededException ex) {
                return 0;
            }
            //If the integral is NaN then set it as zero
            return Double.isFinite(tmp) ? tmp : 0;
        }
    }

    /**
     * An auxiliary class for Gauss-Legendre integrator for polarization calculations
     */
    private class UnivariateFrequencyPolarizationSpreadOuter implements UnivariateFunction {

        private final double e;
        private final SimpleMatrix n, v0;
        private final int index;
        private final BaseAbstractUnivariateIntegrator inergrator;

        public UnivariateFrequencyPolarizationSpreadOuter(double e, SimpleMatrix v0, SimpleMatrix n, int index) {
            this.e = e;
            this.v0 = v0;
            this.n = n;
            this.index = index;
            this.inergrator = newIntegrator();
        }

        @Override
        public double value(double x) {
            double tmp;
            if (Thread.currentThread().isInterrupted()) {
                Thread.currentThread().interrupt();
                return 0;
            }
            UnivariateFunction func
                    = new UnivariateFrequencyPolarizationSpreadInner(x, e, v0, n, index);
            try {
                tmp = inergrator.integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func, -INT_RANGE * eb.getYSpread(), INT_RANGE * eb.getYSpread())
                        * eb.angleXDistribution(x - v0.get(0));
            } catch (MaxCountExceededException ex) {
                return 0;
            }
            //If the integral is NaN then set it as zero
            return Double.isFinite(tmp) ? tmp : 0;
        }
    }

    /**
     * An auxiliary class for Gauss-Legendre integrator for flux calculations
     */
    private class UnivariateFrequencyFluxSpreadInner implements UnivariateFunction {

        private final double x, e;
        private final SimpleMatrix n, v0;
        private final SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});

        public UnivariateFrequencyFluxSpreadInner(double x, double e, SimpleMatrix v0, SimpleMatrix n) {
            this.x = x;
            this.e = e;
            this.n = n;
            this.v0 = v0;
        }

        @Override
        public double value(double y) {
            if (Thread.currentThread().isInterrupted()) {
                Thread.currentThread().interrupt();
                return 0;
            }
            double u;
            v.set(0, x);
            v.set(1, y);
            v.set(2, Math.sqrt(1 - x * x - y * y));
            u = directionFrequencyFluxNoSpread(n, v, e) * eb.angleYDistribution(y - v0.get(1));
            return Double.isFinite(u) ? u : 0;
        }
    }

    /**
     * An auxiliary class for Gauss-Legendre integrator for polarization calculations
     */
    private class UnivariateFrequencyPolarizationSpreadInner implements UnivariateFunction {

        private final double x, e;
        private final int index;
        private final SimpleMatrix n, v0;
        private final SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});

        public UnivariateFrequencyPolarizationSpreadInner(double x, double e, SimpleMatrix v0, SimpleMatrix n, int index) {
            this.x = x;
            this.e = e;
            this.n = n;
            this.index = index;
            this.v0 = v0;
        }

        @Override
        public double value(double y) {
            if (Thread.currentThread().isInterrupted()) {
                Thread.currentThread().interrupt();
                return 0;
            }
            double u;
            v.set(0, x);
            v.set(1, y);
            v.set(2, Math.sqrt(1 - x * x - y * y));
            // Normalization to the peak value
            u = directionFrequencyPolarizationNoSpread(n, v, e)[index] * eb.angleYDistribution(y - v0.get(1));
            return Double.isFinite(u) ? u : 0;
        }
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy for a given volume element
     *
     * @param r spatial position
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double directionFrequencyVolumeFlux(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) {
        return iseSpread() ? directionFrequencyVolumeFluxSpread(r, n, v, e) : directionFrequencyVolumeFluxNoSpread(r, n, v, e);
    }

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy for a given volume element
     *
     * @param r spatial position
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyVolumePolarization(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        return iseSpread() ? directionFrequencyVolumePolarizationSpread(r, n, v, e) : directionFrequencyVolumePolarizationNoSpread(r, n, v, e);
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy for a given volume element without taking into
     * account electron transversal momentum spread
     *
     * @param r spatial position
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double directionFrequencyVolumeFluxNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) {
        return directionFrequencyFluxNoSpread(n, v, e) * volumeFlux(r);
    }

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy for a given volume element without taking
     * into account electron transversal momentum spread
     *
     * @param r spatial position
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double[] directionFrequencyVolumePolarizationNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) {
        double[] stocks = directionFrequencyPolarizationNoSpread(n, v, e);
        double vFlux = volumeFlux(r);
        for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
            stocks[i] *= vFlux;
        }
        return stocks;
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy for a given volume element taking into account
     * electron transversal pulse spread
     *
     * @param r spatial position
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double directionFrequencyVolumeFluxSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) {
        return isIsMonteCarlo() ? directionFrequencyFluxSpreadMonteCarlo(n, v, e) * volumeFlux(r) : directionFrequencyFluxSpreadIntegral(n, v, e) * volumeFlux(r);
    }

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy for a given volume element taking into
     * account electron transversal pulse spread
     *
     * @param r spatial position
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyVolumePolarizationSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        double[] stocks = isIsMonteCarlo() ? directionFrequencyPolarizationSpreadMonteCarlo(n, v, e) : directionFrequencyPolarizationSpreadIntegral(n, v, e);
        double vFlux = volumeFlux(r);
        for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
            stocks[i] *= vFlux;
        }
        return stocks;
    }

    /**
     * An auxiliary method calculating volume density of the X-ray source
     *
     * @param r spatial position
     * @return
     */
    public double volumeFlux(SimpleMatrix r) {
        double u, z0, z, z1, x0, x, x1, y0, y, y1, sn, cs, K, len;
        len = Math.sqrt(lp.getLength() * lp.getLength()
                + eb.getLength() * eb.getLength());
        sn = lp.getDirection().get(1);
        cs = lp.getDirection().get(2);
        x0 = eb.getShift().get(0);
        y0 = eb.getShift().get(1);
        z0 = eb.getShift().get(2);
        x = r.get(0);
        y = r.get(1);
        z = r.get(2);
        x1 = x;
        y1 = -sn * z + cs * y;
        z1 = cs * z + sn * y;
        K = Math.pow((z + z1 - z0 - lp.getDelay()) / len, 2)
                + Math.pow((x - x0), 2) / eb.getxWidth2(z - z0) + Math.pow((y - y0), 2) / eb.getyWidth2(z - z0)
                + (Math.pow(x1, 2) + Math.pow(y1, 2)) / lp.getWidth2(z1);
        u = 2.0 / Math.pow(Math.PI, 1.5) * Math.sqrt((lp.getWidth2(0.0)
                + eb.getxWidth2(0.0)) * (lp.getWidth2(0.0)
                + eb.getyWidth2(0.0))) / len / lp.getWidth2(z1) / eb.getxWidth(z - z0) / eb.getyWidth(z - z0) * Math.exp(-K);
        return Double.isFinite(u) ? u : 0;
    }

    /**
     * A method giving the flux density in a given direction
     *
     * @param n observation direction
     * @param v normalized electron velocity
     * @return
     */
    public double directionFlux(SimpleMatrix n, SimpleMatrix v) {
        double gamma2, th;
        th = (1 - n.dot(v)) * 2;
        gamma2 = eb.getGamma() * eb.getGamma();
        if (!IsCompton) {
            return getTotalFlux() * 3.0 / 2 / Math.PI * gamma2 * (1 + Math.pow(th * gamma2, 2))
                    / Math.pow((1 + gamma2 * th), 4) * getGeometricFactor();
        } else {
            return getTotalFlux() * 3.0 / 2 / Math.PI * gamma2 * (1 + Math.pow(th * gamma2, 2))
                    / Math.pow((1 + gamma2 * th), 2)
                    / Math.pow((1 + gamma2 * th + 4 * lp.getPhotonEnergy() / (ElectronBunch.MC2 * ElectronBunch.E * 1e6) * eb.getGamma()), 2) * getGeometricFactor();
        }
    }

    /**
     * A method calculating X-ray energy in a given direction
     *
     * @param n observation direction
     * @param v normalized electron velocity
     * @return
     */
    public double directionEnergy(SimpleMatrix n, SimpleMatrix v) {
        double mv, cs, csphi;
        mv = Math.sqrt(1.0 - 1.0 / eb.getGamma() / eb.getGamma());
        csphi = v.dot(lp.getDirection()); // Cosine of the angle between the laser pulse and electron bunch
        cs = n.dot(v);
        if (!IsCompton) {
            return (1 + csphi * mv) * lp.getPhotonEnergy() / (1 - cs * mv);
        } else {
            return (1 + csphi * mv) * lp.getPhotonEnergy() / (1 - cs * mv + lp.getPhotonEnergy() / (ElectronBunch.MC2 * ElectronBunch.E * 1e6) / eb.getGamma() * (1 + cs));
        }
    }

    /**
     * A method calculating spectral brilliance in a given direction
     *
     * @param r0 spatial position for brightness
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double directionFrequencyBrilliance(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) {
        return iseSpread() ? directionFrequencyBrillianceSpread(r0, n, v, e) : directionFrequencyBrillianceNoSpread(r0, n, v, e);
    }

    /**
     * A method calculating spectral brilliance in a given direction with
     * polarization
     *
     * @param r0 spatial position for brightness
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyPolarizationBrilliance(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        return iseSpread() ? directionFrequencyBrilliancePolarizationSpread(r0, n, v, e) : directionFrequencyBrilliancePolarizationNoSpread(r0, n, v, e);
    }

    /**
     * A method calculating spectral brilliance in a given direction without
     * taking into account electron transversal momentum spread
     *
     * @param r0 spatial position for brightness
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double directionFrequencyBrillianceNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) {
        double u;
        BaseAbstractUnivariateIntegrator integrator = newIntegrator();
        UnivariateVolumeFlux func = new UnivariateVolumeFlux(r0, n);
        //Semiwidth of the integration interval
        double semiwidth = INT_RANGE * lp.getLength() * lp.getWidth(0)
                / Math.sqrt(Math.pow(lp.getLength(), 2) * (Math.pow(n.get(0), 2) + Math.pow(n.get(1), 2))
                        + lp.getWidth2(0) * Math.pow(n.get(2), 2)) / 2;

        try {
            u = integrator.integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func,
                    r0.normF() - semiwidth,
                    r0.normF() + semiwidth);

            return Double.isFinite(u) ? u * directionFrequencyFluxNoSpread(n, v, e) : 0;
        } catch (MaxCountExceededException ex) {
            return 0;
        }
    }

    /**
     * A method calculating spectral brilliance in a given direction without
     * taking into account electron transversal momentum spread but with
     * polarization
     *
     * @param r0 spatial position for brightness
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double[] directionFrequencyBrilliancePolarizationNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) {
        double mlt;
        double[] array = new double[NUMBER_OF_POL_PARAM];
        BaseAbstractUnivariateIntegrator integrator = newIntegrator();
        UnivariateVolumeFlux func = new UnivariateVolumeFlux(r0, n);
        //Semiwidth of the integration interval
        double semiwidth = INT_RANGE * lp.getLength() * lp.getWidth(0)
                / Math.sqrt(Math.pow(lp.getLength(), 2) * (Math.pow(n.get(0), 2) + Math.pow(n.get(1), 2))
                        + lp.getWidth2(0) * Math.pow(n.get(2), 2)) / 2;

        try {
            mlt = integrator.integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func,
                    r0.normF() - semiwidth,
                    r0.normF() + semiwidth);
            mlt = Double.isFinite(mlt) ? mlt : 0;
        } catch (MaxCountExceededException ex) {
            mlt = 0;
        }
        for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
            array[i] = mlt * directionFrequencyPolarizationNoSpread(n, v, e)[i];
        }
        return array;
    }

    /**
     * A method calculating spectral brilliance in a given direction taking into
     * account electron transversal momentum spread
     *
     * @param r0 spatial position for brightness
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    public double directionFrequencyBrillianceSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) {
        double u;
        BaseAbstractUnivariateIntegrator integrator = newIntegrator();
        UnivariateVolumeFlux func = new UnivariateVolumeFlux(r0, n);
        //Semiwidth of the integration interval
        double semiwidth = INT_RANGE * lp.getLength() * lp.getWidth(0)
                / Math.sqrt(Math.pow(lp.getLength(), 2) * (Math.pow(n.get(0), 2) + Math.pow(n.get(1), 2))
                        + lp.getWidth2(0) * Math.pow(n.get(2), 2)) / 2;

        try {
            u = integrator.integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func,
                    r0.normF() - semiwidth,
                    r0.normF() + semiwidth);

            return Double.isFinite(u) ? u * (isIsMonteCarlo() ? directionFrequencyFluxSpreadMonteCarlo(n, v, e) : directionFrequencyFluxSpreadIntegral(n, v, e)) : 0;
        } catch (MaxCountExceededException ex) {
            return 0;
        }
    }

    /**
     * A method calculating spectral brilliance in a given direction taking into
     * account the electron transversal momentum spread and with polarization
     *
     * @param r0 spatial position for brightness
     * @param n observation direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyBrilliancePolarizationSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        double mlt;
        double[] array = new double[NUMBER_OF_POL_PARAM];
        BaseAbstractUnivariateIntegrator integrator = newIntegrator();
        UnivariateVolumeFlux func = new UnivariateVolumeFlux(r0, n);
        //Semiwidth of the integration interval
        double semiwidth = INT_RANGE * lp.getLength() * lp.getWidth(0)
                / Math.sqrt(Math.pow(lp.getLength(), 2) * (Math.pow(n.get(0), 2) + Math.pow(n.get(1), 2))
                        + lp.getWidth2(0) * Math.pow(n.get(2), 2)) / 2;

        try {
            mlt = integrator.integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func,
                    r0.normF() - semiwidth,
                    r0.normF() + semiwidth);
            mlt = Double.isFinite(mlt) ? mlt : 0;
        } catch (MaxCountExceededException ex) {
            mlt = 0;
        }
        for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
            array[i] = mlt * (isIsMonteCarlo() ? directionFrequencyPolarizationSpreadMonteCarlo(n, v, e)[i] : directionFrequencyPolarizationSpreadIntegral(n, v, e)[i]);
        }
        return array;
    }

    /**
     * An auxiliary class for the brilliance calculations
     */
    private class UnivariateVolumeFlux implements UnivariateFunction {

        private final SimpleMatrix r0;
        private final SimpleMatrix n0;
        private final SimpleMatrix r = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});

        public UnivariateVolumeFlux(SimpleMatrix r0, SimpleMatrix n0) {
            this.r0 = r0;
            this.n0 = n0;
        }

        @Override
        public double value(double x) {
            if (Thread.currentThread().isInterrupted()) {
                Thread.currentThread().interrupt();
                return 0;
            }
            // r = r0 + n0 * x, computed in place to avoid per-evaluation allocations.
            r.set(0, r0.get(0) + n0.get(0) * x);
            r.set(1, r0.get(1) + n0.get(1) * x);
            r.set(2, r0.get(2) + n0.get(2) * x);
            double y = volumeFlux(r);
            if (n0.get(0) + n0.get(1) + n0.get(2) == 0) {
                throw new LocalException(x);
            }
            return y;
        }
    }

    /**
     * A custom exception class
     */
    private static class LocalException extends RuntimeException {

        // The x value that caused the problem.
        private final double x;

        public LocalException(double x) {
            this.x = x;
        }

        public double getX() {
            return x;
        }
    }

    /**
     * Returning a random ray
     *
     * @return an res with ray parameters
     * @throws java.lang.InterruptedException
     */
    public double[] getRay() throws InterruptedException {
        double[] ray = new double[NUMBER_OF_COLUMNS];
        SimpleMatrix T;
        SimpleMatrix n = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0});
        SimpleMatrix r = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});
        SimpleMatrix n0 = new SimpleMatrix(3, 1, true, new double[]{0.0, 1.0, 0.0}), As;
        double prob0, prob, EMax, MULT = 2, factor, sum = 0;
        int lcn = 0;
        double[] pol, polParam;
        EMax = directionEnergy(n, n);
        factor = 32 * MULT * MULT * MULT * Math.max(eb.getxWidth(0.0), lp.getWidth(0.0)) * Math.max(eb.getyWidth(0.0), lp.getWidth(0.0))
                * Math.max(eb.getLength(), lp.getLength()) * rayXAnglerange * rayYAnglerange
                * (maxEnergy - minEnergy);
        prob0 = directionFrequencyVolumePolarizationNoSpread(r, n, new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0}), EMax)[0] / EMax;
        if (iseSpread()) {
            prob0 *= eb.angleDistribution(0, 0);
            factor *= 4 * MULT * MULT * eb.getXSpread() * eb.getYSpread();
        }
        // Guard against a degenerate probability that would make the rejection
        // sampling loop below never terminate.
        if (!(prob0 > 0)) {
            return ray;
        }
        do {
            if (Thread.currentThread().isInterrupted()) {
                throw new InterruptedException();
            }
            ray[0] = MULT * (2 * ThreadLocalRandom.current().nextDouble() - 1.0) * Math.max(eb.getxWidth(0.0), lp.getWidth(0.0));
            ray[2] = MULT * (2 * ThreadLocalRandom.current().nextDouble() - 1.0) * Math.max(eb.getyWidth(0.0), lp.getWidth(0.0));
            ray[1] = MULT * (2 * ThreadLocalRandom.current().nextDouble() - 1.0) * Math.max(eb.getLength(), lp.getLength());
            r.set(0, ray[0]);
            r.set(1, ray[2]);
            r.set(2, ray[1]);
            ray[3] = rayXAnglerange * (2 * ThreadLocalRandom.current().nextDouble() - 1.0);
            ray[5] = rayYAnglerange * (2 * ThreadLocalRandom.current().nextDouble() - 1.0);
            n.set(0, ray[3]);
            n.set(1, ray[5]);
            n.set(2, 1.0);
            n = n.divide(n.normF());
            ray[3] = n.get(0);
            ray[5] = n.get(1);
            ray[4] = n.get(2);
            ray[10] = ThreadLocalRandom.current().nextDouble() * (maxEnergy - minEnergy) + minEnergy;
            if (iseSpread()) {
                double thetax = MULT * eb.getXSpread() * (2 * ThreadLocalRandom.current().nextDouble() - 1);
                double thetay = MULT * eb.getYSpread() * (2 * ThreadLocalRandom.current().nextDouble() - 1);
                SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{thetax, thetay, Math.sqrt(1 - thetax * thetax - thetay * thetay)});
                if (ksi == null) {
                    polParam = directionFrequencyVolumePolarizationNoSpread(r, n, v, ray[10]);
                } else {
                    polParam = new double[]{directionFrequencyVolumeFluxNoSpread(r, n, v, ray[10]), ksi[0], ksi[1], ksi[2]};
                }
                prob = polParam[0] * eb.angleDistribution(thetax, thetay) / ray[10];
            } else {
                if (ksi == null) {
                    polParam = directionFrequencyVolumePolarizationNoSpread(r, n, new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0}), ray[10]);
                } else {
                    polParam = new double[]{directionFrequencyVolumeFluxNoSpread(r, n, new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0}), ray[10]), ksi[0], ksi[1], ksi[2]};
                }
                prob = polParam[0] / ray[10];
            }
            if (Double.isFinite(prob)) {
                sum += prob;
            }
            lcn++;
        } while (prob / prob0 < ThreadLocalRandom.current().nextDouble() || !Double.isFinite(prob));

        // Calculating the rotated polarization vector and getting the full polarizaation state
        n = new SimpleMatrix(3, 1, true, new double[]{ray[3], ray[4], ray[5]});
        T = getTransform(n, n0);
        //Checking if polarization is pre-specified
        pol = (ksi != null) ? getPolarization(ksi)
                : getPolarization(new double[]{polParam[1] / polParam[0], polParam[2] / polParam[0], polParam[3] / polParam[0]});
        //Rotating the ray electrical vectors
        As = T.mult(new SimpleMatrix(3, 1, true, new double[]{1.0, 0.0, 0.0})).scale(pol[0]);
        ray[6] = As.get(0);
        ray[7] = As.get(1);
        ray[8] = As.get(2);
        As = T.mult(new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0})).scale(pol[1]);
        ray[15] = As.get(0);
        ray[16] = As.get(1);
        ray[17] = As.get(2);
        //Setting other columns
        ray[9] = 1.0;
        ray[13] = pol[2];
        ray[14] = pol[3];
        //Incrementing sum and inegration point counter
        partialFlux.add(sum * factor);
        montecarlocounter.addAndGet(lcn);
        return ray;
    }

    /**
     * Setting ranges for the Shadow ray generation
     *
     * @param xangle angle in the X direction
     * @param yangle angle in the Y direction
     * @param minEn minimum ray energy
     * @param maxEn maximum ray energy
     */
    public void setRayRanges(double xangle, double yangle, double minEn, double maxEn) {
        rayXAnglerange = xangle;
        rayYAnglerange = yangle;
        minEnergy = minEn;
        maxEnergy = maxEn;
    }

    /**
     * Returning the matrix of 3D rotation based on two unity vectors
     *
     * @param n
     * @param n0
     * @return transformation matrix
     */
    protected SimpleMatrix getTransform(SimpleMatrix n, SimpleMatrix n0) {
        SimpleMatrix D, A, I = new SimpleMatrix(3, 3);
        I.set(0, 0, 1.0);
        I.set(1, 1, 1.0);
        I.set(2, 2, 1.0);
        double innerProduct;
        innerProduct = n.dot(n0);
        D = n.mult(n0.transpose()).plus(n0.mult(n.transpose())).scale(innerProduct).minus(n.mult(n.transpose())
                .plus(n0.mult(n0.transpose()))).divide(innerProduct * innerProduct - 1.0);
        A = n.mult(n0.transpose()).minus(n0.mult(n.transpose())).plus(I.scale(innerProduct));
        return I.minus(D).scale(1 - innerProduct).plus(A);
    }

    /**
     * Setting Stocks parameters
     *
     * @param ksi
     */
    public void setPolarization(double[] ksi) {
        this.ksi = ksi;
    }

    /**
     * Number of points in Monte Carlo calculation of the geometric factor
     *
     * @return the npGeometricFactor
     */
    public int getNpGeometricFactor() {
        return npGeometricFactor;
    }

    /**
     * Number of points in Monte Carlo calculation of the geometric factor
     *
     * @param npGeometricFactor the npGeometricFactor to set
     */
    public void setNpGeometricFactor(int npGeometricFactor) {
        this.npGeometricFactor = npGeometricFactor;
    }

    /**
     * Precision in calculations of the brilliance
     *
     * @return the precision
     */
    public double getPrecision() {
        return precision;
    }

    /**
     * Precision in calculations of the brilliance
     *
     * @param precision the precision to set
     */
    public void setPrecision(double precision) {
        this.precision = precision;
    }

    /**
     * Normalized total flux from the source
     *
     * @return the totalFlux
     */
    public double getTotalFlux() {
        return totalFlux;
    }

    /**
     * Geometric factor. Assumes values from 0 to 1
     *
     * @return the geometricFactor
     */
    public double getGeometricFactor() {
        return geometricFactor;
    }

    /**
     * Approximate geometric factor calculated neglecting the "hourglass"
     * effect. It assumes values from 0 to 1.
     *
     * @return the approximate geometricFactor
     */
    public double getApproxGeometricFactor() {
        double cs2 = (1 + lp.getDirection().dot(new SimpleMatrix(3, 1, true, new double[]{0, 0, 1}))) / 2;
        double sn2 = (1 - lp.getDirection().dot(new SimpleMatrix(3, 1, true, new double[]{0, 0, 1}))) / 2;
        double w2 = lp.getWidth2(0) + eb.getyWidth2(0);
        double l2 = lp.getLength() * lp.getLength() + eb.getLength() * eb.getLength();
        return Math.sqrt(w2 / (l2 * sn2 + w2 * cs2) / cs2);
    }

    /**
     * Flag - whether or not the electron beam transversal velocity spread is
     * taken into account
     *
     * @return the eSpread
     */
    public boolean iseSpread() {
        return eSpread;
    }

    /**
     * Flag - whether or not the electron beam transversal velocity spread is
     * taken into account
     *
     * @param eSpread the eSpread to set
     */
    public void seteSpread(boolean eSpread) {
        this.eSpread = eSpread;
    }

    /**
     * Flux in the phase space volume of ray generation
     *
     * @return the partialFlux
     */
    public double getPartialFlux() {
        return partialFlux.sum();
    }

    /**
     * Counter of integral ray iterations
     *
     * @return the montecarlocounter
     */
    public long getMonteCarloCounter() {
        return montecarlocounter.get() == 0 ? 1 : montecarlocounter.get();
    }

    /**
     * Setting the number of used threads
     *
     * @param threadNumber the threadNumber to set
     */
    public void setThreadNumber(int threadNumber) {
        this.threadNumber = threadNumber;
    }

    /**
     * Getting the number of used threads
     *
     * @return
     */
    public int getThreadNumber() {
        return threadNumber;
    }

    /**
     * Calculation of random amplitudes and phases for an arbitrary state of
     * polarization
     *
     * @return
     */
    private double[] getPolarization(double[] ksiVector) {
        double[] pol = new double[4];
        Complex phase1 = Complex.I.multiply(ThreadLocalRandom.current().nextDouble() * 2 * Math.PI).exp();
        Complex phase2 = Complex.I.multiply(ThreadLocalRandom.current().nextDouble() * 2 * Math.PI).exp();
        double p = Math.sqrt(ksiVector[0] * ksiVector[0] + ksiVector[1] * ksiVector[1] + ksiVector[2] * ksiVector[2]);
        //If p > 1 reducing it to 1
        p = p > 1 ? 1 : p;
        //Special case when the denomonator is zero
        if (ksiVector[0] == -p) {
            pol[0] = Math.sqrt((1 - ksiVector[0]) / 2);
            pol[1] = Math.sqrt((1 + ksiVector[0]) / 2);
            pol[2] = ThreadLocalRandom.current().nextDouble() * 2 * Math.PI;
            pol[3] = ThreadLocalRandom.current().nextDouble() * 2 * Math.PI;
        } else {
            //General case
            double k1 = Math.sqrt(1 - p);
            double k2 = Math.sqrt(1 + p);
            double coef = Math.sqrt((p + ksiVector[0]) / p) / 2;
            Complex ksiD = new Complex(ksiVector[1], ksiVector[2]);
            Complex e1 = phase1.multiply(k1).add(phase2.multiply(ksiD).multiply(k2).divide(p + ksiVector[0])).multiply(coef);
            Complex e2 = phase2.multiply(k2).subtract(phase1.multiply(ksiD.conjugate()).multiply(k1).divide(p + ksiVector[0])).multiply(coef);
            pol[0] = e1.abs();
            pol[1] = e2.abs();
            pol[2] = e1.getArgument();
            pol[3] = e2.getArgument();
        }
        return pol;
    }

    /**
     * Getting the number of points in the emittance Monte-Carlo integration
     *
     * @return the npEmittance
     */
    public int getNpEmittance() {
        return npEmittance;
    }

    /**
     * Setting the number of points in the emittance Monte-Carlo integration
     *
     * @param npEmittance the npEmittance to set
     */
    public void setNpEmittance(int npEmittance) {
        this.npEmittance = npEmittance;
    }

    /**
     * Getting the IsMonteCarlo flag
     *
     * @return the IsMonteCarlo
     */
    public boolean isIsMonteCarlo() {
        return IsMonteCarlo;
    }

    /**
     * Setting the IsMonteCarlo flag
     *
     * @param IsMonteCarlo the IsMonteCarlo to set
     */
    public void setIsMonteCarlo(boolean IsMonteCarlo) {
        this.IsMonteCarlo = IsMonteCarlo;
    }

    /**
     * @return the IsCompton
     */
    public boolean isIsCompton() {
        return IsCompton;
    }

    /**
     * @param IsCompton the IsCompton to set
     */
    public void setIsCompton(boolean IsCompton) {
        this.IsCompton = IsCompton;
    }
}
