/*
 * Copyright (C) 2026 Ruslan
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

import com.lpi.shadowfileconverter.RayFile;
import com.lpi.shadowfileconverter.RayFiles;
import com.lpi.shadowfileconverter.RayFormat;
import electronbunch.AbstractElectronBunch;
import electronbunch.GaussianElectronBunch;
import java.io.File;
import java.io.FileReader;
import java.io.FileWriter;
import java.io.IOException;
import java.util.Properties;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.ThreadLocalRandom;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.concurrent.atomic.DoubleAdder;
import java.util.function.Consumer;
import laserpulse.AbstractLaserPulse;
import laserpulse.GaussianLaserPulse;
import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.analysis.integration.BaseAbstractUnivariateIntegrator;
import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.exception.MaxCountExceededException;
import org.apache.commons.math3.random.SobolSequenceGenerator;
import org.apache.commons.math3.special.Erf;
import org.ejml.simple.SimpleMatrix;

/**
 * An abstract class for Thomson source. Methods that calculated scattering by
 * one electron need to be defined.
 *
 * @version 1.44
 * @author Ruslan Feshchenko
 */
public abstract class AbstractThomsonSource implements Cloneable {

    /**
     * The non-linear order number
     */
    protected int ordernumber = 1;

    /**
     * Constructor
     *
     * @param l
     * @param b
     */
    public AbstractThomsonSource(AbstractLaserPulse l, AbstractElectronBunch b) {
        this.threadNumber = Runtime.getRuntime().availableProcessors();
        this.lp = l;
        this.eb = b;
        this.montecarlocounter = new AtomicLong();
        this.rayCounter = new AtomicInteger();
        this.partialFlux = new DoubleAdder();
        this.ksi = new double[]{0, 0, -1};
        this.paramNames = new String[]{"Electron_energy_MeV", "Electron_bunch_charge_nQ",
            "Electron_bunch_relative_energy_spread_%", "Electron_bunch_length_ps",
            "X-emittance_mm*mrad", "Y-emittance_mm*mrad", "Beta-x_function_mm", "Beta-y_function_mm", "Photon_energy_eV",
            "Pulse_energy_mJ", "Laser_pulse_length_ps", "Rayleigh_length_mm",
            "Pulse_frequency_MHz", "Delay_ps", "X-shift_mm",
            "Y-shift_mm", "Z-shift_mm", "Laser-electron_angle_mrad"};
    }
    /**
     * Names of Thomson source parameters
     */
    private final String[] paramNames;
    /**
     * Multiple for the range
     */
    protected static final double INT_RANGE = 3;
    /**
     * The number of columns in Shadow files
     */
    public static final int NUMBER_OF_COLUMNS = 18;
    /**
     * The number of polarization parameters
     */
    public static final int NUMBER_OF_POL_PARAM = 4;
    /**
     * Maximal number of evaluations in calculations of the brilliance and
     * polarization
     */
    public static final int MAXIMAL_NUMBER_OF_EVALUATIONS = 1000000;
    /**
     * The full Thomson cross-section
     */
    public static final double SIGMA_T = 6.65e-29;
    /**
     * The saturating potential in CGS system
     */
    public static final double AS = 1.704509e3;
    /**
     * Square root of two, used for mapping uniform samples to standard normals.
     */
    private static final double SQRT2 = Math.sqrt(2);
    /**
     * Angle range for rays exported for Shadow in the X-direction
     */
    protected double rayXAnglerange = 0.0003;
    /**
     * Angle range for rays exported for Shadow in the Y-direction
     */
    protected double rayYAnglerange = 0.0003;
    /**
     * Min ray energy
     */
    protected double minEnergy = 25 * 1e3 * GaussianElectronBunch.E;
    /**
     * Max ray energy
     */
    protected double maxEnergy = 35 * 1e3 * GaussianElectronBunch.E;
    /**
     * Number of points in Monte Carlo calculation of the geometric factor
     */
    protected int npGeometricFactor = 50000;
    /**
     * Precision in calculations of the brilliance
     */
    protected double precision = 0.001;
    /**
     * Normalized total flux from the source
     */
    protected double totalFlux;
    /**
     * Geometric factor. Assumes values from 0 to 1
     */
    protected double geometricFactor = 1;
    /**
     * Flag - whether or not the electron beam transversal velocity spread is
     * taken into account
     */
    protected boolean eSpread = false;
    /**
     * Flux in the phase space volume of ray generation
     */
    protected DoubleAdder partialFlux;
    /**
     * Number of used threads
     */
    protected int threadNumber;
    /**
     * Counter of Monte-Carlo iterations
     */
    protected AtomicLong montecarlocounter;
    /**
     * Counter of rays
     */
    private AtomicInteger rayCounter;
    /**
     * Flag - whether or not the Monte-Carlo method is used to do the emittance
     * averaging
     */
    private boolean IsMonteCarlo = true;
    /**
     * Number of points in Monte Carlo calculation of the emittance averaging
     */
    private int npEmittance = 30000;
    /**
     * A pointer for laser pulse
     */
    protected AbstractLaserPulse lp;

    /**
     * A pointer for electron bunch
     */
    protected AbstractElectronBunch eb;

    /**
     * An array for laser pulse polarization state
     */
    protected double[] ksi = null;

    /**
     * Cached deterministic (Sobol-mapped) Gaussian samples reused by the
     * emittance Monte-Carlo methods so a scan produces a smooth curve.
     */
    private double[][] emittanceSamples;
    private int emittanceSamplesPoints = -1;

    @Override
    public Object clone() throws CloneNotSupportedException {
        Object tm = super.clone();
        ((AbstractThomsonSource) tm).eb = (AbstractElectronBunch) this.eb.clone();
        ((AbstractThomsonSource) tm).lp = (AbstractLaserPulse) this.lp.clone();
        ((AbstractThomsonSource) tm).montecarlocounter = new AtomicLong();
        ((AbstractThomsonSource) tm).rayCounter = new AtomicInteger();
        ((AbstractThomsonSource) tm).partialFlux = new DoubleAdder();
        ((AbstractThomsonSource) tm).emittanceSamples = null;
        ((AbstractThomsonSource) tm).emittanceSamplesPoints = -1;
        if (ksi != null) {
            ((AbstractThomsonSource) tm).ksi = (double[]) ksi.clone();
        }
        return tm;
    }

    /**
     * Returns Electron Bunch reference
     *
     * @return
     */
    public AbstractElectronBunch getElectronBunch() {
        return eb;
    }

    /**
     * Returns laser pulse reference
     *
     * @return
     */
    public AbstractLaserPulse getLaserPulse() {
        return lp;
    }

    /**
     * Creates an adaptive Gauss-Legendre integrator using the configured
     * precision.
     *
     * @return a new integrator
     */
    protected BaseAbstractUnivariateIntegrator newIntegrator() {
        return new AdaptiveLegendreGaussIntegrator(15, getPrecision(),
                BaseAbstractUnivariateIntegrator.DEFAULT_ABSOLUTE_ACCURACY);
    }

    /**
     * A method calculating the linear total flux
     */
    public final void calculateLinearTotalFlux() {
        this.totalFlux = SIGMA_T * eb.getNumber() * lp.getPhotonNumber() * lp.getFq()
                / Math.PI / Math.sqrt((lp.getWidth2(0.0) + eb.getxWidth2(0.0)) * (lp.getWidth2(0.0) + eb.getyWidth2(0.0)));
    }

    /**
     * A method calculating normalized total flux within a certain angle
     *
     * @param maxAngle
     * @return
     */
    public final double calculateAngleLinearTotalFlux(double maxAngle) {
        double gamma2 = eb.getGamma() * eb.getGamma();
        double v = Math.sqrt(1 - 1 / gamma2);
        double cs = Math.cos(maxAngle);
        return 3.0 / 4 / gamma2 * ((1 - cs) / (1 - v * cs) / (1 - v)
                * (5.0 / 6 + 1.0 / 6 / v / v - 1.0 / 6 / gamma2 / v / v * (1 - v * v * cs) / (1 - v) / (1 - v * cs))
                + 1.0 / 6 / gamma2 / v * (1 - cs * cs) / Math.pow((1 - v * cs), 3))
                * getLinearTotalFlux() * getGeometricFactor();
    }

    /**
     * Returns (lazily generating and caching) a set of standard-normal samples
     * derived from a low-discrepancy Sobol sequence, reused across evaluations.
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
        ExecutorService execs = Executors.newFixedThreadPool(threadNumber);
        try {
            CountDownLatch lt = new CountDownLatch(threadNumber);
            DoubleAdder sum = new DoubleAdder();
            double wdx;
            double wdy;
            double len;
            int mult = 3;
            wdx = mult * (eb.getxWidth(0.0) * lp.getWidth(0.0) / Math.sqrt(eb.getxWidth2(0.0) + lp.getWidth2(0.0)));
            wdy = mult * (eb.getyWidth(0.0) * lp.getWidth(0.0) / Math.sqrt(eb.getyWidth2(0.0) + lp.getWidth2(0.0)));
            len = mult * eb.getLength() * lp.getLength() / Math.sqrt(eb.getLength() * eb.getLength() + lp.getLength() * lp.getLength());
            final int itNumber = Math.round(getNpGeometricFactor() / threadNumber);
            final int totalPoints = itNumber * threadNumber;
            // Low-discrepancy Sobol points generated once and split between threads.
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
     * X-ray photon energy multiplied by the photon energy
     *
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param r spatial position
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyFlux(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e) throws InterruptedException {
        return iseSpread() ? (isMonteCarlo() ? directionFrequencyFluxSpreadMonteCarlo(n, v, r, e) : directionFrequencyFluxSpreadIntegral(n, v, r, e)) : directionFrequencyFluxNoSpread(n, v, r, e);
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy multiplied by the photon energy and taking into
     * account transversal electron velocity spread
     *
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param r spatial position
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyFluxSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e) throws InterruptedException {
        return isMonteCarlo() ? directionFrequencyFluxSpreadMonteCarlo(n, v, r, e) : directionFrequencyFluxSpreadIntegral(n, v, r, e);
    }

    /**
     * A method calculating the full polarization tensor density in a given
     * direction for a given X-ray photon energy multiplied by the photon energy
     * and taking into account the electron transversal pulse spread
     *
     * @param n viewing direction
     * @param v
     * @param r spatial position
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyPolarizationSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e) throws InterruptedException {
        return isMonteCarlo() ? directionFrequencyPolarizationSpreadMonteCarlo(n, v, r, e) : directionFrequencyPolarizationSpreadIntegral(n, v, r, e);
    }

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy multiplied by the photon energy and
     * taking into account the electron transversal pulse spread
     *
     * @param n viewing direction
     * @param v
     * @param r spatial position
     * @param e X-ray energy
     * @param index
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyPolarizationSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e, int index) throws InterruptedException {
        return isMonteCarlo() ? directionFrequencyPolarizationSpreadMonteCarlo(n, v, r, e, index) : directionFrequencyPolarizationSpreadIntegral(n, v, r, e, index);
    }

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy multiplied by the photon energy
     *
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param r spatial position
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyPolarization(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e) throws InterruptedException {
        return iseSpread() ? directionFrequencyPolarizationSpread(n, v, r, e) : directionFrequencyPolarizationNoSpread(n, v, r, e);
    }

    /**
     * A method calculating a Stocks parameter density in a given direction for
     * a given X-ray photon energy multiplied by the photon energy
     *
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param r spatial position
     * @param e X-ray energy
     * @param index
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyPolarization(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e, int index) throws InterruptedException {
        return iseSpread() ? directionFrequencyPolarizationSpread(n, v, r, e, index) : directionFrequencyPolarizationNoSpread(n, v, r, e, index);
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy multiplied by the photon energy and without taking
     * into account electron transversal pulse spread
     *
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param r spatial position in the laser coordinates
     * @param e X-ray energy
     * @return
     */
    public abstract double directionFrequencyFluxNoSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e);

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy multiplied by the photon energy and
     * without taking into account electron transversal pulse spread
     *
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param r spatial position in the laser coordinates
     * @param e X-ray energy
     * @return
     */
    public abstract double[] directionFrequencyPolarizationNoSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e);

    /**
     * A method calculating a Stocks parameter density in a given direction for
     * a given X-ray photon energy multiplied by the photon energy and without
     * taking into account electron transversal pulse spread
     *
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param r spatial position in the laser coordinates
     * @param e X-ray energy
     * @param index polarization matrix element
     * @return
     */
    public abstract double directionFrequencyPolarizationNoSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e, int index);

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy taking into account the electron transversal pulse
     * spread (Cartesian integration)
     *
     * @param n viewing direction
     * @param v0 normalized electron velocity
     * @param r spatial position
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyFluxSpreadIntegral(SimpleMatrix n, SimpleMatrix v0, SimpleMatrix r, double e) throws InterruptedException {
        BaseAbstractUnivariateIntegrator integrator = newIntegrator();
        double res;
        UnivariateFunction func = new UnivariateFrequencyFluxSpreadOuter(e, v0, r, n);
        try {
            res = integrator.integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func,
                    -INT_RANGE * eb.getXSpread(), INT_RANGE * eb.getXSpread());
        } catch (MaxCountExceededException ex) {
            return 0;
        }
        return Double.isFinite(res) ? res : 0;
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy multiplied by the photon energy, taking into account
     * electron transversal momentum spread and using the Monte-Carlo method
     * (Sobol importance sampling)
     *
     * @param n observation direction
     * @param v0 normalized mean electron velocity
     * @param r spatial position
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyFluxSpreadMonteCarlo(final SimpleMatrix n, final SimpleMatrix v0, final SimpleMatrix r, final double e) throws InterruptedException {
        ExecutorService execs = Executors.newFixedThreadPool(threadNumber);
        try {
            CountDownLatch lt = new CountDownLatch(threadNumber);
            DoubleAdder sum = new DoubleAdder();
            double res;
            final double[][] samples = getEmittanceSamples(getNpEmittance(), threadNumber);
            final int itNumber = samples.length / threadNumber;
            final double sigmax = eb.getXSpread() / Math.sqrt(2);
            final double sigmay = eb.getYSpread() / Math.sqrt(2);
            final double vx0 = v0.get(0);
            final double vy0 = v0.get(1);

            for (int m = 0; m < threadNumber; m++) {
                final int start = m * itNumber;
                execs.execute(() -> {
                    double tm, psum = 0;
                    SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});
                    for (int i = start; i < start + itNumber; i++) {
                        if (Thread.currentThread().isInterrupted()) {
                            break;
                        }
                        double x = vx0 + sigmax * samples[i][0];
                        double y = vy0 + sigmay * samples[i][1];
                        v.set(0, x);
                        v.set(1, y);
                        v.set(2, Math.sqrt(1 - x * x - y * y));
                        tm = directionFrequencyFluxNoSpread(n, v, r, e);
                        psum += Double.isFinite(tm) ? tm : 0;
                    }
                    sum.add(psum);
                    lt.countDown();
                });
            }
            lt.await();
            // Importance sampling needs no box-area factor.
            res = sum.sum() / itNumber / threadNumber;
            return Double.isFinite(res) ? res : 0;
        } finally {
            execs.shutdownNow();
        }
    }

    /**
     * A method calculating the full polarization tensor density in a given
     * direction for a given X-ray photon energy multiplied by the photon
     * energy, taking into account the electron transversal pulse spread and
     * using integration (Cartesian, multithreaded)
     *
     * @param n viewing direction
     * @param v0 normalized electron velocity
     * @param r spatial position
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyPolarizationSpreadIntegral(final SimpleMatrix n, final SimpleMatrix v0, final SimpleMatrix r, final double e) throws InterruptedException {
        final double[] array = new double[NUMBER_OF_POL_PARAM];
        ExecutorService execs = Executors.newFixedThreadPool(threadNumber);
        try {
            CountDownLatch lt = new CountDownLatch(NUMBER_OF_POL_PARAM);
            for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
                final int index = i;
                execs.execute(() -> {
                    UnivariateFunction func = new UnivariateFrequencyPolarizationSpreadOuter(e, v0, n, r, index);
                    try {
                        array[index] = newIntegrator().integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func,
                                -INT_RANGE * eb.getXSpread(), INT_RANGE * eb.getXSpread());
                    } catch (MaxCountExceededException ex) {
                        array[index] = 0;
                    }
                    lt.countDown();
                });
            }
            lt.await();
            // If the intensity is NaN, zero or less than zero then all Stocks intensities to zero
            for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
                if (!Double.isFinite(array[i]) || !Double.isFinite(array[0]) || array[0] <= 0) {
                    array[i] = 0;
                }
            }
            return array;
        } finally {
            execs.shutdownNow();
        }
    }

    /**
     * A method calculating the full polarization tensor density in a given
     * direction for a given X-ray photon energy multiplied by the photon
     * energy, taking into account the electron transversal pulse and spread
     * using Monte-Carlo method (Sobol importance sampling)
     *
     * @param n viewing direction
     * @param v0 normalized electron velocity
     * @param r spatial position
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyPolarizationSpreadMonteCarlo(final SimpleMatrix n, final SimpleMatrix v0, final SimpleMatrix r, final double e) throws InterruptedException {
        final double[] array = new double[NUMBER_OF_POL_PARAM];
        ExecutorService execs = Executors.newFixedThreadPool(threadNumber);
        try {
            // Deterministic, low-discrepancy Gaussian samples reused across Stokes
            // parameters so the noise stays correlated.
            final double[][] samples = getEmittanceSamples(getNpEmittance(), threadNumber);
            final int itNumber = samples.length / threadNumber;
            final double sigmax = eb.getXSpread() / Math.sqrt(2);
            final double sigmay = eb.getYSpread() / Math.sqrt(2);
            final double vx0 = v0.get(0);
            final double vy0 = v0.get(1);
            for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
                final int index = i;
                DoubleAdder sum = new DoubleAdder();
                CountDownLatch lt = new CountDownLatch(threadNumber);
                for (int m = 0; m < threadNumber; m++) {
                    final int start = m * itNumber;
                    execs.execute(() -> {
                        double tm, psum = 0;
                        SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});
                        for (int p = start; p < start + itNumber; p++) {
                            if (Thread.currentThread().isInterrupted()) {
                                break;
                            }
                            double x = vx0 + sigmax * samples[p][0];
                            double y = vy0 + sigmay * samples[p][1];
                            v.set(0, x);
                            v.set(1, y);
                            v.set(2, Math.sqrt(1 - x * x - y * y));
                            tm = directionFrequencyPolarizationNoSpread(n, v, r, e, index);
                            psum += Double.isFinite(tm) ? tm : 0;
                        }
                        sum.add(psum);
                        lt.countDown();
                    });
                }
                lt.await();
                array[index] = sum.sum() / itNumber / threadNumber;
            }
            for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
                if (!Double.isFinite(array[i]) || !Double.isFinite(array[0]) || array[0] <= 0) {
                    array[i] = 0;
                }
            }
            return array;
        } finally {
            execs.shutdownNow();
        }
    }

    /**
     * A method calculating a Stocks parameter density in a given direction for
     * a given X-ray photon energy multiplied by the photon energy, taking into
     * account the electron transversal pulse spread and using integration
     *
     * @param n viewing direction
     * @param v0 normalized electron velocity
     * @param r spatial position
     * @param e X-ray energy
     * @param index polarization matrix element
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyPolarizationSpreadIntegral(final SimpleMatrix n, final SimpleMatrix v0, final SimpleMatrix r,
            final double e, int index) throws InterruptedException {
        UnivariateFunction func = new UnivariateFrequencyPolarizationSpreadOuter(e, v0, n, r, index);
        try {
            if (Thread.currentThread().isInterrupted()) {
                throw new InterruptedException("Interruption in directionFrequencyPolarizationSpread!");
            }
            return newIntegrator().integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, func,
                    -INT_RANGE * eb.getXSpread(), INT_RANGE * eb.getXSpread());
        } catch (MaxCountExceededException ex) {
            return 0;
        }
    }

    /**
     * A method calculating a Stocks parameter density in a given direction for
     * a given X-ray photon energy multiplied by the photon energy, taking into
     * account the electron transversal pulse spread and using Monte-Carlo method
     *
     * @param n viewing direction
     * @param v0 normalized electron velocity
     * @param r spatial position
     * @param e X-ray energy
     * @param index polarization matrix element
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyPolarizationSpreadMonteCarlo(final SimpleMatrix n, final SimpleMatrix v0, final SimpleMatrix r, final double e, final int index) throws InterruptedException {
        double res;
        ExecutorService execs = Executors.newFixedThreadPool(threadNumber);
        try {
            final double[][] samples = getEmittanceSamples(getNpEmittance(), threadNumber);
            final int itNumber = samples.length / threadNumber;
            final double sigmax = eb.getXSpread() / Math.sqrt(2);
            final double sigmay = eb.getYSpread() / Math.sqrt(2);
            final double vx0 = v0.get(0);
            final double vy0 = v0.get(1);
            DoubleAdder sum = new DoubleAdder();
            CountDownLatch lt = new CountDownLatch(threadNumber);
            for (int m = 0; m < threadNumber; m++) {
                final int start = m * itNumber;
                execs.execute(() -> {
                    double tm, psum = 0;
                    SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});
                    for (int p = start; p < start + itNumber; p++) {
                        if (Thread.currentThread().isInterrupted()) {
                            break;
                        }
                        double x = vx0 + sigmax * samples[p][0];
                        double y = vy0 + sigmay * samples[p][1];
                        v.set(0, x);
                        v.set(1, y);
                        v.set(2, Math.sqrt(1 - x * x - y * y));
                        tm = directionFrequencyPolarizationNoSpread(n, v, r, e, index);
                        psum += Double.isFinite(tm) ? tm : 0;
                    }
                    sum.add(psum);
                    lt.countDown();
                });
            }
            lt.await();
            res = sum.sum() / itNumber / threadNumber;
            return Double.isFinite(res) ? res : 0;
        } finally {
            execs.shutdownNow();
        }
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy multiplied by the photon energy for a given volume
     * element
     *
     * @param r spatial position
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyVolumeFlux(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        return iseSpread() ? directionFrequencyVolumeFluxSpread(r, n, v, e) : directionFrequencyVolumeFluxNoSpread(r, n, v, e);
    }

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy multiplied by the photon energy for a
     * given volume element
     *
     * @param r spatial position
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyVolumePolarization(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        return iseSpread() ? directionFrequencyVolumePolarizationSpread(r, n, v, e) : directionFrequencyVolumePolarizationNoSpread(r, n, v, e);
    }

    /**
     * A method calculating a Stocks parameter density in a given direction for
     * a given X-ray photon energy multiplied by the photon energy for a given
     * volume element
     *
     * @param r spatial position
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @param index polarization matrix element
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyVolumePolarization(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException {
        return iseSpread() ? directionFrequencyVolumePolarizationSpread(r, n, v, e, index) : directionFrequencyVolumePolarizationNoSpread(r, n, v, e, index);
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy multiplied by the photon energy for a given volume
     * element
     *
     * @param r spatial position
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double directionFrequencyVolumeFluxNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException;

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy multiplied by the photon energy for a
     * given volume element without taking into account the electron transversal
     * pulse spread
     *
     * @param r spatial position
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double[] directionFrequencyVolumePolarizationNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException;

    /**
     * A method calculating a Stocks parameter density in a given direction for
     * a given X-ray photon energy multiplied by the photon energy for a given
     * volume element without taking into account the electron transversal pulse
     * spread
     *
     * @param r spatial position
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @param index polarization matrix element
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double directionFrequencyVolumePolarizationNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException;

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy multiplied by the photon energy for a given volume
     * element taking into account the electron transversal pulse spread
     *
     * @param r spatial position
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double directionFrequencyVolumeFluxSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException;

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy multiplied by the photon energy for a
     * given volume element taking into account the electron transversal pulse
     * spread
     *
     * @param r spatial position
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double[] directionFrequencyVolumePolarizationSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException;

    /**
     * A method calculating a Stocks parameter density in a given direction for
     * a given X-ray photon energy multiplied by the photon energy for a given
     * volume element taking into account the electron transversal pulse spread
     *
     * @param r spatial position
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @param index polarization matrix element
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double directionFrequencyVolumePolarizationSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException;

    /**
     * An auxiliary method calculating volume density of the X-ray source
     *
     * @param r spatial position
     * @return
     */
    public double volumeFlux(SimpleMatrix r) {
        //If r is null then use zero coordinates
        if (r == null) {
            r = new SimpleMatrix(3, 1, true, new double[]{0, 0, 0});
        }
        double u;
        double len = Math.sqrt(lp.getLength() * lp.getLength() + eb.getLength() * eb.getLength());
        SimpleMatrix r1 = lp.getTransformedCoordinates(r);
        double K = Math.pow((r.get(2) - r1.get(2) - eb.getShift().get(2) + lp.getDelay()) / len, 2)
                + Math.pow(r.get(0) - eb.getShift().get(0), 2) / eb.getxWidth2(r.get(2) - eb.getShift().get(2))
                + Math.pow(r.get(1) - eb.getShift().get(1), 2) / eb.getyWidth2(r.get(2) - eb.getShift().get(2))
                + (Math.pow(r1.get(0), 2) + Math.pow(r1.get(1), 2)) / lp.getWidth2(r1.get(2));
        u = 2.0 / Math.pow(Math.PI, 1.5) * Math.sqrt((lp.getWidth2(0.0) + eb.getxWidth2(0.0))
                * (lp.getWidth2(0.0) + eb.getyWidth2(0.0))) / len / lp.getWidth2(r1.get(2))
                / eb.getxWidth(r.get(2) - eb.getShift().get(2)) / eb.getyWidth(r.get(2) - eb.getShift().get(2)) * Math.exp(-K);
        return Double.isFinite(u) ? u : 0;
    }

    /**
     * A method giving the flux density in a given direction
     *
     * @param n viewing direction
     * @param v normalized electron velocity
     * @return
     */
    public abstract double directionFlux(SimpleMatrix n, SimpleMatrix v);

    /**
     * A method calculating X-ray energy in a given direction
     *
     * @param n viewing direction
     * @param v normalized (to unity) electron velocity
     * @return
     */
    public abstract double directionEnergy(SimpleMatrix n, SimpleMatrix v);

    /**
     * A method calculating spectral brilliance in a given direction
     *
     * @param r0 spatial position for brightness
     * @param n viewing direction
     * @param v normalized (to unity) electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyBrilliance(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        return iseSpread() ? directionFrequencyBrillianceSpread(r0, n, v, e) : directionFrequencyBrillianceNoSpread(r0, n, v, e);
    }

    /**
     * A method calculating spectral brilliance in a given direction with
     * polarization
     *
     * @param r0 spatial position for brightness
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public double[] directionFrequencyPolarizationBrilliance(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        return iseSpread() ? directionFrequencyBrilliancePolarizationSpread(r0, n, v, e) : directionFrequencyBrilliancePolarizationNoSpread(r0, n, v, e);
    }

    /**
     * A method calculating spectral brilliance in a given direction with
     * polarization
     *
     * @param r0 spatial position for brightness
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @param index polarization matrix element
     * @return
     * @throws java.lang.InterruptedException
     */
    public double directionFrequencyPolarizationBrilliance(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException {
        return iseSpread() ? directionFrequencyBrilliancePolarizationSpread(r0, n, v, e, index) : directionFrequencyBrilliancePolarizationNoSpread(r0, n, v, e, index);
    }

    /**
     * A method calculating spectral brilliance in a given direction without
     * taking into account electron transversal pulse spread
     *
     * @param r0 spatial position for brightness
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double directionFrequencyBrillianceNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException;

    /**
     * A method calculating spectral brilliance in a given direction without
     * taking into account electron transversal pulse spread but with
     * polarization
     *
     * @param r0 spatial position for brightness
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double[] directionFrequencyBrilliancePolarizationNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException;

    /**
     * A method calculating spectral brilliance in a given direction without
     * taking into account electron transversal pulse spread but with
     * polarization
     *
     * @param r0 spatial position for brightness
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @param index polarization matrix element
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double directionFrequencyBrilliancePolarizationNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException;

    /**
     * A method calculating spectral brilliance in a given direction taking into
     * account electron transversal pulse spread
     *
     * @param r0 spatial position for brightness
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double directionFrequencyBrillianceSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException;

    /**
     * A method calculating spectral brilliance in a given direction taking into
     * account electron transversal pulse spread nd with polarization
     *
     * @param r0 spatial position for brightness
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double[] directionFrequencyBrilliancePolarizationSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException;

    /**
     * A method calculating spectral brilliance in a given direction taking into
     * account electron transversal pulse spread nd with polarization
     *
     * @param r0 spatial position for brilliance calculations
     * @param n viewing direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @param index polarization matrix element
     * @return
     * @throws java.lang.InterruptedException
     */
    public abstract double directionFrequencyBrilliancePolarizationSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException;

    /**
     * An auxiliary function calculating the brilliance integral along the given
     * direction
     *
     * @param r0 spatial position for brightness
     * @param n viewing direction
     * @param func the function to integrate over
     * @param ordernumber the order number
     * @return
     * @throws InterruptedException
     */
    protected double directionIntegralBasic(SimpleMatrix r0, SimpleMatrix n, UnivariateFunction func, int ordernumber) throws InterruptedException {
        BaseAbstractUnivariateIntegrator integrator = newIntegrator();

        //Semiwidth of the integration interval
        double semiwidth = INT_RANGE * lp.getLength() * lp.getWidth(0)
                / Math.sqrt(Math.pow(lp.getLength(), 2) * (Math.pow(n.get(0), 2) + Math.pow(n.get(1), 2)) + lp.getWidth2(0) * Math.pow(n.get(2), 2)) / 2 / Math.sqrt(ordernumber);
        //Integrating over a line to calculate spectral brilliance
        try {
            if (Thread.currentThread().isInterrupted()) {
                throw new InterruptedException("directionIntegralBasic!");
            }
            double u = integrator.integrate(AbstractThomsonSource.MAXIMAL_NUMBER_OF_EVALUATIONS, func,
                    r0.normF() - semiwidth, r0.normF() + semiwidth);
            return Double.isFinite(u) ? u : 0;
        } catch (MaxCountExceededException ex) {
            return 0;
        }
    }

    /**
     * Calculates the integral over time for the laser-electron interaction
     *
     * @param r spatial position
     * @param n viewing direction
     * @param func the function to integrate
     * @return
     * @throws java.lang.InterruptedException
     */
    protected double timeIntegralBasic(SimpleMatrix r, SimpleMatrix n, UnivariateFunction func) throws InterruptedException {
        BaseAbstractUnivariateIntegrator integrator = newIntegrator();
        double tmp;
        //Transforming coordinates between laser and electron beam frames
        SimpleMatrix rph = lp.getTransformedCoordinates(r);

        //Defining the upper and lower integration limits
        double semilength = INT_RANGE * eb.getLength() * lp.getLength() / Math.sqrt(eb.getLength() * eb.getLength() + lp.getLength() * lp.getLength());
        double shft = ((rph.get(2) - lp.getDelay()) * eb.getLength() * eb.getLength() + (r.get(2) - eb.getShift().get(2)) * lp.getLength() * lp.getLength())
                / (eb.getLength() * eb.getLength() + lp.getLength() * lp.getLength());

        double zmin = -semilength + shft;
        double zmax = semilength + shft;
        //Integrating by time
        try {
            if (Thread.currentThread().isInterrupted()) {
                throw new InterruptedException("timeIntegralBasic!");
            }
            tmp = 2.0 * Math.PI * Math.sqrt((lp.getWidth2(0.0) + eb.getxWidth2(0.0))
                    * (lp.getWidth2(0.0) + eb.getyWidth2(0.0))) * integrator.integrate(AbstractThomsonSource.MAXIMAL_NUMBER_OF_EVALUATIONS, func, zmin, zmax)
                    * lp.tSpatialDistribution(rph) * eb.tSpatialDistribution(r);

            return Double.isFinite(tmp) ? tmp : 0;
        } catch (MaxCountExceededException ex) {
            return 0;
        }
    }

    /**
     * Returning a random ray
     *
     * @return an array with ray parameters
     * @throws java.lang.InterruptedException
     */
    public double[] getRay() throws InterruptedException {
        SimpleMatrix T;
        SimpleMatrix n = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0});
        SimpleMatrix r = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});
        SimpleMatrix n0 = new SimpleMatrix(3, 1, true, new double[]{0.0, 1.0, 0.0});
        SimpleMatrix As;
        int lcn = 0;
        double prob0;
        double prob;
        double EMax;
        double MULT = 2;
        double factor;
        double sum = 0;
        double[] pol, polParam, ray = new double[NUMBER_OF_COLUMNS];
        EMax = directionEnergy(n, n);
        factor = 32 * MULT * MULT * MULT * Math.max(eb.getxWidth(0.0), lp.getWidth(0.0)) * Math.max(eb.getyWidth(0.0), lp.getWidth(0.0)) * Math.max(eb.getLength(), lp.getLength())
                * rayXAnglerange * rayYAnglerange * (maxEnergy - minEnergy);

        if (ksi == null) {
            prob0 = directionFrequencyVolumePolarizationNoSpread(r, n, new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0}), EMax)[0] / EMax;
        } else {
            prob0 = directionFrequencyVolumeFluxNoSpread(r, n, new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0}), EMax) / EMax;
        }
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
            //Incrementing the local itteration counter
            lcn++;
        } while (prob / prob0 < ThreadLocalRandom.current().nextDouble() || !Double.isFinite(prob));
        // Calculating the rotated polarization vector and getting the full polarizaation state
        //n is defined here with y in longitudinal direction
        n = new SimpleMatrix(3, 1, true, new double[]{ray[3], ray[4], ray[5]});
        T = get3DTransform(n, n0);
        //Checking if polarization is pre-specified
        pol = (ksi != null) ? getPolarization(ksi) : getPolarization(new double[]{polParam[1] / polParam[0], polParam[2] / polParam[0], polParam[3] / polParam[0]});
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
        //Adding to the Monte-Carlo sum and counter
        partialFlux.add(sum * factor);
        montecarlocounter.addAndGet(lcn);
        return ray;
    }

    /**
     * Writing a specific number of rays into a file
     *
     * @param rayFile the handle of the Shadow ray file
     * @param numberOfRays The number of rays to generate
     * @param con Consumer to update the progress bar
     * @return
     * @throws java.lang.InterruptedException
     */
    public boolean writeRays(RayFile rayFile, int numberOfRays, Consumer<Integer> con) throws InterruptedException {
        ExecutorService excs = Executors.newFixedThreadPool(getThreadNumber());
        try {
            CountDownLatch lt = new CountDownLatch(getThreadNumber());
            int rayNumber = getThreadNumber() * (numberOfRays / getThreadNumber());
            AtomicInteger raycounter = new AtomicInteger();
            for (int th = 0; th < getThreadNumber(); th++) {
                if (Thread.currentThread().isInterrupted()) {
                    excs.shutdownNow();
                    throw new InterruptedException("writeRays method interrupted!");
                }
                excs.execute(() -> {
                    for (int i = 0; i < rayNumber / getThreadNumber(); i++) {
                        if (Thread.currentThread().isInterrupted()) {
                            break;
                        }
                        try {
                            double[] ray = getRay();
                            ray[0] *= 1e2;
                            ray[1] *= 1e2;
                            ray[2] *= 1e2;
                            ray[10] *= 1e-2 / GaussianLaserPulse.HC;
                            ray[11] = raycounter.getAndIncrement();
                            rayFile.write(ray);
                            con.accept((int) 100 * (raycounter.get() + 1) / rayNumber);
                        } catch (IOException | InterruptedException ex) {
                            break;
                        }
                    }
                    lt.countDown();
                });
            }
            try {
                lt.await();
            } catch (InterruptedException ex) {
                excs.shutdownNow();
                throw ex;
            }
            rayFile.commit();
            return true;
        } finally {
            excs.shutdownNow();
        }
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
     * @param n vector 1
     * @param n0 vector 2
     * @return transformation matrix
     */
    protected SimpleMatrix get3DTransform(SimpleMatrix n, SimpleMatrix n0) {
        SimpleMatrix D;
        SimpleMatrix A;
        SimpleMatrix I = SimpleMatrix.identity(3);
        double innerProduct = n.dot(n0);
        D = n.mult(n0.transpose()).plus(n0.mult(n.transpose())).scale(innerProduct)
                .minus(n.mult(n.transpose()).plus(n0.mult(n0.transpose()))).divide(innerProduct * innerProduct - 1.0);
        A = n.mult(n0.transpose()).minus(n0.mult(n.transpose())).plus(I.scale(innerProduct));
        return I.minus(D).scale(1 - innerProduct).plus(A);
    }

    /**
     * Returning the matrix of 2D rotation from the v-n plane to the y-z plane
     *
     * @param v velocity vector
     * @param n direction vector
     * @return transformation matrix
     */
    protected SimpleMatrix get2DTransform(SimpleMatrix v, SimpleMatrix n) {
        SimpleMatrix I = SimpleMatrix.identity(2);
        double cs, sn, vn = v.dot(n);
        double norm = Math.sqrt((1 - vn * vn) * (1 - n.get(0) * n.get(0)));
        if (norm != 0) {
            cs = (v.get(0) - n.get(0) * vn) / norm;
            sn = (n.get(1) * v.get(2) - n.get(2) * v.get(1)) / norm;
        } else {
            cs = 1;
            sn = 0;
        }

        I = I.scale(cs);
        I.set(0, 1, sn);
        I.set(1, 0, -sn);
        return I;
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
    public double getLinearTotalFlux() {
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
        double w2 = lp.getWidth2(0) + eb.getWidth2(0);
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
        return partialFlux.sum() / (montecarlocounter.get() == 0 ? 1 : montecarlocounter.get());
    }

    /**
     * Counter of ray iterations
     *
     * @return the montecarlocounter
     */
    public long getCounter() {
        return montecarlocounter.get();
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
     * Getting the IsMonteCarlo flag
     *
     * @return the IsMonteCarlo
     */
    public boolean isMonteCarlo() {
        return IsMonteCarlo;
    }

    /**
     * Setting the IsMonteCarlo flag
     *
     * @param IsMonteCarlo the IsMonteCarlo to set
     */
    public void setMonteCarlo(boolean IsMonteCarlo) {
        this.IsMonteCarlo = IsMonteCarlo;
    }

    /**
     * Calculation of random amplitudes and phases for an arbitrary state of
     * polarization
     *
     * @param ksiVector
     * @return
     */
    protected double[] getPolarization(double[] ksiVector) {
        double[] pol = new double[4];
        Complex phase1 = Complex.I.multiply(ThreadLocalRandom.current().nextDouble() * 2 * Math.PI).exp();
        Complex phase2 = Complex.I.multiply(ThreadLocalRandom.current().nextDouble() * 2 * Math.PI).exp();
        double p = Math.sqrt(ksiVector[0] * ksiVector[0] + ksiVector[1] * ksiVector[1] + ksiVector[2] * ksiVector[2]);
        //If p > 1 reducing it yo 1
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
     * Save Thomson source properties into a file
     *
     * @param file file to save parameters to
     * @throws java.io.IOException
     */
    public void savePropperties(File file) throws IOException {
        Properties prop = new Properties();
        try (FileWriter fw = new FileWriter(file, false)) {
            prop.setProperty(paramNames[0], Double.toString(eb.getGamma() * AbstractElectronBunch.mc2));
            prop.setProperty(paramNames[1], Double.toString(eb.getNumber() * GaussianElectronBunch.E * 1e9));
            prop.setProperty(paramNames[2], Double.toString(eb.getDelGamma() * 200));
            prop.setProperty(paramNames[3], Double.toString(eb.getLength() * 2 / 3e-4));
            prop.setProperty(paramNames[4], Double.toString(eb.getEpsx() * 1e6));
            prop.setProperty(paramNames[5], Double.toString(eb.getEpsy() * 1e6));
            prop.setProperty(paramNames[6], Double.toString(eb.getBetax() * 1e3));
            prop.setProperty(paramNames[7], Double.toString(eb.getBetay() * 1e3));
            prop.setProperty(paramNames[8], Double.toString(lp.getPhotonEnergy() / GaussianElectronBunch.E));
            prop.setProperty(paramNames[9], Double.toString(lp.getPulseEnergy() * 1e3));
            prop.setProperty(paramNames[10], Double.toString(lp.getLength() * 2 / 3e-4));
            prop.setProperty(paramNames[11], Double.toString(lp.getRlength() * 1e3));
            prop.setProperty(paramNames[12], Double.toString(lp.getFq()));
            prop.setProperty(paramNames[13], Double.toString(lp.getDelay() / 3e-4));
            prop.setProperty(paramNames[14], Double.toString(eb.getShift().get(0) * 1e3));
            prop.setProperty(paramNames[15], Double.toString(eb.getShift().get(1) * 1e3));
            prop.setProperty(paramNames[16], Double.toString(eb.getShift().get(2) * 1e3));
            double sn = lp.getDirection().get(1);
            double cs = lp.getDirection().get(2);
            prop.setProperty(paramNames[17], Double.toString(Math.atan2(sn, cs) * 1e3));
            prop.store(fw, "Thomson source parameters");
        } catch (IOException e) {
            throw e;
        }
    }

    /**
     * Reads the file and loads the parameters into object field
     *
     * @param file file date to be read from
     * @return
     * @throws IOException
     * @throws NumberFormatException
     */
    public Properties loadProperties(File file) throws IOException, NumberFormatException {
        Properties prop = new Properties();
        try (FileReader fr = new FileReader(file)) {
            prop.load(fr);
        } catch (IOException e) {
            throw e;
        }
        try {
            eb.setGamma(Double.parseDouble(prop.getProperty(paramNames[0], "0")) / AbstractElectronBunch.mc2);
            eb.setNumber(Double.parseDouble(prop.getProperty(paramNames[1], "0")) / GaussianElectronBunch.E * 1e-9);
            eb.setDelgamma(Double.parseDouble(prop.getProperty(paramNames[2], "0")) / 200);
            eb.setLength(Double.parseDouble(prop.getProperty(paramNames[3], "0")) / 2 * 3e-4);
            eb.setEpsx(Double.parseDouble(prop.getProperty(paramNames[4], "0")) / 1e6);
            eb.setEpsy(Double.parseDouble(prop.getProperty(paramNames[5], "0")) / 1e6);
            eb.setBetax(Double.parseDouble(prop.getProperty(paramNames[6], "0")) * 1e-3);
            eb.setBetay(Double.parseDouble(prop.getProperty(paramNames[7], "0")) * 1e-3);
            lp.setPhotonEnergy(Double.parseDouble(prop.getProperty(paramNames[8], "0")) * GaussianElectronBunch.E);
            lp.setPulseEnergy(Double.parseDouble(prop.getProperty(paramNames[9], "0")) * 1e-3);
            lp.setLength(Double.parseDouble(prop.getProperty(paramNames[10], "0")) / 2 * 3e-4);
            lp.setRlength(Double.parseDouble(prop.getProperty(paramNames[11], "0")) * 1e-3);
            lp.setFq(Double.parseDouble(prop.getProperty(paramNames[12], "0")));
            lp.setDelay(Double.parseDouble(prop.getProperty(paramNames[13], "0")) * 3e-4);
            SimpleMatrix sht = new SimpleMatrix(3, 1, true, new double[3]);
            sht.set(0, Double.parseDouble(prop.getProperty(paramNames[14], "0")) * 1e-3);
            sht.set(1, Double.parseDouble(prop.getProperty(paramNames[15], "0")) * 1e-3);
            sht.set(2, Double.parseDouble(prop.getProperty(paramNames[16], "0")) * 1e-3);
            eb.setShift(sht);
            double angle = Double.parseDouble(prop.getProperty(paramNames[17], "0")) * 1e-3;
            SimpleMatrix dir = new SimpleMatrix(3, 1, true, new double[]{0, Math.sin(angle), Math.cos(angle)});
            lp.setDirection(dir);
        } catch (NumberFormatException e) {
            throw e;
        }
        return prop;
    }

    /**
     * @return the paramNames
     */
    public String[] getParamNames() {
        return paramNames;
    }

    /**
     * @return the rayCounter
     */
    public AtomicInteger getRayCounter() {
        return rayCounter;
    }

    /**
     *
     * @param polParam polarization parameter vector to multiply
     * @param factor factor to multiply by
     * @return
     */
    protected double[] multiplyPolarizationParameters(double[] polParam, double factor) {
        for (int s = 0; s < AbstractThomsonSource.NUMBER_OF_POL_PARAM; s++) {
            polParam[s] *= factor;
        }
        return polParam;
    }

    /**
     * Calculates vector product of two vectors in 3D space
     *
     * @param a
     * @param b
     * @return
     */
    protected SimpleMatrix crossProduct3D(SimpleMatrix a, SimpleMatrix b) {
        return new SimpleMatrix(3, 1, true, new double[]{a.get(1) * b.get(2) - a.get(2) * b.get(1),
            a.get(2) * b.get(0) - a.get(0) * b.get(2), a.get(0) * b.get(1) - a.get(1) * b.get(0)});
    }

    /**
     * Setting the non-linear order number
     *
     * @return non-linear order number
     */
    public int getOrdernumber() {
        return ordernumber;
    }

    /**
     * Getting the non-linear order number
     *
     * @param n non-linear order number to set
     */
    public void setOrdernumber(int n) {
        this.ordernumber = n;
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
     * An auxiliary class for adaptive Gauss-Legendre integrator for flux
     * calculations (Cartesian: outer integral over x, inner over y)
     */
    private class UnivariateFrequencyFluxSpreadOuter implements UnivariateFunction {

        private final double e;
        private final SimpleMatrix n, r, v0;
        private final BaseAbstractUnivariateIntegrator inergrator;

        public UnivariateFrequencyFluxSpreadOuter(double e, SimpleMatrix v0, SimpleMatrix r, SimpleMatrix n) {
            this.e = e;
            this.v0 = v0;
            this.n = n;
            this.r = r;
            this.inergrator = newIntegrator();
        }

        @Override
        public double value(double x) {
            double tmp;
            if (Thread.currentThread().isInterrupted()) {
                Thread.currentThread().interrupt();
                return 0;
            }
            try {
                tmp = inergrator.integrate(MAXIMAL_NUMBER_OF_EVALUATIONS, new UnivariateFrequencyFluxSpreadInner(x, e, v0, r, n),
                        -INT_RANGE * eb.getYSpread(), INT_RANGE * eb.getYSpread())
                        * eb.angleXDistribution(x - v0.get(0));
            } catch (MaxCountExceededException ex) {
                return 0;
            }
            return Double.isFinite(tmp) ? tmp : 0;
        }
    }

    /**
     * An auxiliary class for adaptive Gauss-Legendre integrator for flux
     * calculations
     */
    private class UnivariateFrequencyFluxSpreadInner implements UnivariateFunction {

        private final double x, e;
        private final SimpleMatrix n, r, v0;
        private final SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});

        public UnivariateFrequencyFluxSpreadInner(double x, double e, SimpleMatrix v0, SimpleMatrix r, SimpleMatrix n) {
            this.x = x;
            this.e = e;
            this.n = n;
            this.r = r;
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
            u = directionFrequencyFluxNoSpread(n, v, r, e) * eb.angleYDistribution(y - v0.get(1));
            return Double.isFinite(u) ? u : 0;
        }
    }

    /**
     * An auxiliary class for adaptive Gauss-Legendre integrator for
     * polarization calculations
     */
    private class UnivariateFrequencyPolarizationSpreadOuter implements UnivariateFunction {

        private final double e;
        private final SimpleMatrix n, v0, r;
        private final int index;
        private final BaseAbstractUnivariateIntegrator inergrator;

        public UnivariateFrequencyPolarizationSpreadOuter(double e, SimpleMatrix v0, SimpleMatrix n, SimpleMatrix r, int index) {
            this.e = e;
            this.v0 = v0;
            this.n = n;
            this.r = r;
            this.index = index;
            this.inergrator = newIntegrator();
        }

        @Override
        public double value(double x) {
            if (Thread.currentThread().isInterrupted()) {
                Thread.currentThread().interrupt();
                return 0;
            }
            double tmp;
            try {
                tmp = inergrator.integrate(MAXIMAL_NUMBER_OF_EVALUATIONS,
                        new UnivariateFrequencyPolarizationSpreadInner(x, e, v0, n, r, index), -INT_RANGE * eb.getYSpread(), INT_RANGE * eb.getYSpread())
                        * eb.angleXDistribution(x - v0.get(0));
            } catch (MaxCountExceededException ex) {
                return 0;
            }
            return Double.isFinite(tmp) ? tmp : 0;
        }
    }

    /**
     * An auxiliary class for adaptive Gauss-Legendre integrator for
     * polarization calculations
     */
    private class UnivariateFrequencyPolarizationSpreadInner implements UnivariateFunction {

        private final double x, e;
        private final int index;
        private final SimpleMatrix n, v0, r;
        private final SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});

        public UnivariateFrequencyPolarizationSpreadInner(double x, double e, SimpleMatrix v0, SimpleMatrix n, SimpleMatrix r, int index) {
            this.x = x;
            this.e = e;
            this.n = n;
            this.r = r;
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
            u = directionFrequencyPolarizationNoSpread(n, v, r, e, index) * eb.angleYDistribution(y - v0.get(1));
            return Double.isFinite(u) ? u : 0;
        }
    }

    /**
     * An auxiliary class for the brilliance calculations
     */
    protected class UnivariateVolumeFlux implements UnivariateFunction {

        SimpleMatrix r0;
        SimpleMatrix n0;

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
            if (n0.get(0) + n0.get(1) + n0.get(2) == 0) {
                throw new LocalException(x);
            }
            return volumeFlux(r0.plus(n0.scale(x)));
        }
    }

    /**
     * A custom exception class
     */
    public static class LocalException extends RuntimeException {

        // The x value that caused the problem.
        private final double x;

        /**
         * A class for exceptions in custom functions
         *
         * @param x
         */
        public LocalException(double x) {
            this.x = x;
        }

        public double getX() {
            return x;
        }
    }

}
