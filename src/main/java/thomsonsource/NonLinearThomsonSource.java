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

import electronbunch.AbstractElectronBunch;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import laserpulse.AbstractLaserPulse;
import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.exception.MaxCountExceededException;
import org.apache.commons.math3.random.SobolSequenceGenerator;
import org.ejml.simple.SimpleMatrix;
import static thomsonsource.AbstractThomsonSource.INT_RANGE;
import static thomsonsource.AbstractThomsonSource.MAXIMAL_NUMBER_OF_EVALUATIONS;

/**
 * The main class containing all physics of LEXG in non-linear case with Compton effect
 *
 * @version 1.8
 * @author Ruslan Feshchenko
 */
public final class NonLinearThomsonSource extends AbstractThomsonSource {

    /**
     * The saturating laser intensity
     */
    private double sIntensity = 1;

    /**
     * Cached deterministic 4D Sobol unit-cube samples reused by the 4D
     * brilliance Monte-Carlo methods so a parameter scan produces a smooth,
     * reproducible curve (mirrors {@code AbstractThomsonSource.emittanceSamples}).
     */
    private double[][] brillianceSamples4D;
    private int brillianceSamplesPoints = -1;

    /**
     * Returns (lazily generating and caching) a set of 4D Sobol points in the
     * unit cube, reused across evaluations for the given total point count.
     *
     * @param total total number of Monte-Carlo points across all threads
     * @return a {@code [total][4]} array of unit-cube points in [0, 1)
     */
    private double[][] getBrillianceSamples4D(int total) {
        if (brillianceSamples4D != null && brillianceSamplesPoints == total) {
            return brillianceSamples4D;
        }
        double[][] samples = new double[total][4];
        SobolSequenceGenerator sobol = new SobolSequenceGenerator(4);
        for (int i = 0; i < total; i++) {
            samples[i] = sobol.nextVector();
        }
        brillianceSamples4D = samples;
        brillianceSamplesPoints = total;
        return samples;
    }

    /**
     * Constructor
     *
     * @param l - laser pulse object
     * @param b - electron bunch object
     * @param ornum - the nonlinear order number
     */
    public NonLinearThomsonSource(AbstractLaserPulse l, AbstractElectronBunch b, int ornum) {
        super(l, b);
        this.ordernumber = ornum;
        setsIntensity();
        calculateLinearTotalFlux();
        calculateGeometricFactor();
    }

    @Override
    public Object clone() throws CloneNotSupportedException {
        NonLinearThomsonSource ts = (NonLinearThomsonSource) super.clone();
        ts.brillianceSamples4D = null;
        ts.brillianceSamplesPoints = -1;
        return ts;
    }

    @Override
    public double directionFrequencyFluxNoSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e) {
        //If vector r is null then use average intensity
        double intensity = (r == null) ? lp.getAverageIntensity() : lp.getIntensity(r);

        //Calculating factor gamma
        double gamma = calculateGamma(n, v, e, intensity);
        if (gamma < 1) {
            //Returning zero if gamma is zero
            return 0;
        } else {
            return directionFluxBasic(n, v, e, gamma, intensity) * eb.gammaDistribution(gamma) / calculateGammaDerivative(n, v, e, intensity);
        }
    }

    @Override
    public double[] directionFrequencyPolarizationNoSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e) {
        //If vector r is null then use average intensity
        double intensity = (r == null) ? lp.getAverageIntensity() : lp.getIntensity(r);

        //Calculating factor gamma
        double gamma = calculateGamma(n, v, e, intensity);
        double factor = eb.gammaDistribution(gamma) / calculateGammaDerivative(n, v, e, intensity);
        if (Double.isNaN(gamma) || gamma == 0) {
            //Returning zero if gamma is zero
            return new double[]{1, 0, 0, 0};
        } else {
            //Multiplying polarization matrix by gamma distribution and returning the result
            return multiplyPolarizationParameters(directionPolarizationBasic(n, v, e, gamma, intensity), factor);
        }
    }

    @Override
    public double directionFrequencyPolarizationNoSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e, int index) {
        double intensity, gamma;
        //If vector r is null then use average intensity
        intensity = (r == null) ? lp.getAverageIntensity() : lp.getIntensity(r);
        //Calculating factor gamma
        gamma = calculateGamma(n, v, e, intensity);
        if (Double.isNaN(gamma) || gamma <= 0) {
            //Returning zero if gamma is zero or NaN
            return 0;
        } else {
            //Multiplying polarization matrix by gamma distribution and returning the result
            return directionPolarizationBasic(n, v, e, gamma, intensity, index) * eb.gammaDistribution(gamma) / calculateGammaDerivative(n, v, e, intensity);
        }
    }

    @Override
    public double directionFlux(SimpleMatrix n, SimpleMatrix v) {
        return directionFluxBasic(n, v, directionEnergy(n, v), eb.getGamma(), lp.getAverageIntensity());
    }

    @Override
    public double directionEnergy(SimpleMatrix n, SimpleMatrix v) {
        return directionEnergyBasic(n, v, eb.getGamma(), lp.getAverageIntensity());
    }

    /**
     * @return the current saturating intensity in W/m^2
     */
    public double getsIntensity() {
        return sIntensity;
    }

    /**
     * Sets saturating intensity for a given photon energy, W/m^2
     */
    public void setsIntensity() {
        double k = lp.getPhotonEnergy() / AbstractLaserPulse.HC;
        this.sIntensity = 1e-5 * AbstractLaserPulse.C * k * k * AS * AS / 8 / Math.PI;
    }

    /**
     * Basic method for calculation of the X-ray energy
     *
     * @param n
     * @param v
     * @param gamma
     * @param inten
     * @return
     */
    private double directionEnergyBasic(SimpleMatrix n, SimpleMatrix v, double gamma, double inten) {
        double mv, csphi, M, pr;
        mv = Math.sqrt(1.0 - 1.0 / gamma / gamma);
        pr = n.dot(v);
        csphi = v.dot(lp.getDirection()); // Cosine of the angle between the laser pulse and electron bunch
        M = inten / sIntensity * (1 + pr) * (1 - mv) / 4;
        return ordernumber * (1 + csphi * mv) * lp.getPhotonEnergy() / (1 - pr * mv + M + lp.getPhotonEnergy() / (AbstractElectronBunch.mc2 * AbstractElectronBunch.E * 1e6) / eb.getGamma() * (1 + pr));
    }

    /**
     * Basic method for calculation of the X-ray flux
     *
     * @param n
     * @param v
     * @param e
     * @param gamma
     * @param inten
     * @return
     */
    private double directionFluxBasic(SimpleMatrix n, SimpleMatrix v, double e, double gamma, double inten) {
        //If gamma is less than unity (negative expression under the root) then return zero
        if (gamma < 1) {
            return 0;
        }
        //If gamma is not zero then proceed
        double mv, M, pr, gamma2, intratio, coef1, coef2, coef3, result;
        double[] K1 = lp.getKA1();
        double[] K2 = lp.getKA2();
        SimpleMatrix[] A1 = lp.getA1();
        SimpleMatrix[] A2 = lp.getA2();
        gamma2 = gamma * gamma;
        mv = Math.sqrt(1.0 - 1.0 / gamma2); //Dimesionaless speed
        pr = n.dot(v);
        intratio = inten / sIntensity;
        //Parameter of non-linearity
        M = intratio * (1 + pr) / 4 * (1 - mv);
        //Coefficients
        coef1 = e / lp.getPhotonEnergy()
                * Math.sqrt(intratio) / (1 + mv) / gamma;
        coef2 = e / lp.getPhotonEnergy() * intratio
                * (1 + pr) / Math.pow(gamma * (1 + mv), 2) / 8;
        coef3 = -getLinearTotalFlux() * ordernumber * 3 / 2 / Math.PI
                / Math.pow((1 - pr * mv) * (1 + M), 2) / gamma2;
        //Checking if the radiation is fully polarized and then just calculating intensity
        if (K1[0] == 0 && K2[0] == 0) {
            result = coef3 * directionFluxBasicAuxiliary(coef1, coef2, intratio, n, new SimpleMatrix[]{A1[1], A2[1]});
        } else if (K1[1] == 0 && K2[1] == 0) {
            result = coef3 * directionFluxBasicAuxiliary(coef1, coef2, intratio, n, new SimpleMatrix[]{A1[0], A2[0]});
        } else {
            //If not fully polarized then averaging over all possible surpepositions of two independant polarizations
            try {
                result = coef3 * newIntegrator().integrate(MAXIMAL_NUMBER_OF_EVALUATIONS,
                        new UnivariatePolarizationIntegration(coef1, coef2, intratio, n), -Math.PI, Math.PI) / 2 / Math.PI;
            } catch (MaxCountExceededException ex) {
                result = 0;
            }
        }
        return Double.isFinite(result) ? result : 0;
    }

    /**
     * Basic method for calculation of X-ray polarization matrix
     *
     * @param n
     * @param v
     * @param xenergy
     * @param gamma
     * @param inten
     * @return
     */
    private double[] directionPolarizationBasic(SimpleMatrix n, SimpleMatrix v, double xenergy, double gamma, double inten) {
        //If gamma is less than unity (negative expression under the root) then return zero
        if (gamma < 1) {
            return new double[]{0, 0, 0, 0};
        }
        //If gamma is not zero then proceed
        double mv, M, pr, gamma2, intratio, coef1, coef2, coef3;
        double[] result = new double[AbstractThomsonSource.NUMBER_OF_POL_PARAM];
        double[] K1 = lp.getKA1();
        double[] K2 = lp.getKA2();
        SimpleMatrix[] A1 = lp.getA1();
        SimpleMatrix[] A2 = lp.getA2();
        gamma2 = gamma * gamma;
        mv = Math.sqrt(1.0 - 1.0 / gamma2);//Dimesionaless speed
        pr = n.dot(v);
        intratio = inten / sIntensity;
        //Parameter of non-linearity
        M = intratio * (1 + pr) / 4 * (1 - mv);
        //Coefficients
        coef1 = xenergy / lp.getPhotonEnergy()
                * Math.sqrt(intratio) / (1 + mv) / gamma;
        coef2 = xenergy / lp.getPhotonEnergy() * intratio
                * (1 + pr) / Math.pow(gamma * (1 + mv), 2) / 8;
        coef3 = getLinearTotalFlux() * ordernumber * 3 / 2 / Math.PI
                / Math.pow((1 - pr * mv) * (1 + M), 2) / gamma2;
        //Checking if the radiation is fully poolarized and then just calculating intensity
        if (K1[0] == 0 && K2[0] == 0) {
            result = directionPolarizationBasicAuxiliary(coef1, coef2, intratio, n, new SimpleMatrix[]{A1[1], A2[1]}, gamma, v);
        } else if (K1[1] == 0 && K2[1] == 0) {
            result = directionPolarizationBasicAuxiliary(coef1, coef2, intratio, n, new SimpleMatrix[]{A1[0], A2[0]}, gamma, v);
        } else {
            //If not fully polarized then everaging over all possible surpepositions of two independant polarizations
            for (int s = 0; s < AbstractThomsonSource.NUMBER_OF_POL_PARAM; s++) {
                try {
                    result[s] = newIntegrator().integrate(MAXIMAL_NUMBER_OF_EVALUATIONS,
                            new UnivariatePolarizationIntegrationPolarization(coef1, coef2,
                                    intratio, gamma, n, v, s), -Math.PI, Math.PI) / 2 / Math.PI;
                } catch (MaxCountExceededException ex) {
                    result[s] = 0;
                }
            }
        }
        result = multiplyPolarizationParameters(result, coef3);

        //If the intensity is NaN, zero or less than zero then all Stocks intensities to zero
        // If a Stocks intensity is NaN then set it to zero
        for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
            if (!Double.isFinite(result[i]) || !Double.isFinite(result[0]) || result[0] == 0) {
                result[i] = 0;
            }
        }
        return result;
    }

    /**
     * Basic method for calculation of an element of X-ray polarization matrix
     *
     * @param n
     * @param v
     * @param e
     * @param gamma
     * @param inten
     * @param index
     * @return
     */
    private double directionPolarizationBasic(SimpleMatrix n, SimpleMatrix v, double e, double gamma, double inten, int index) {
        //If gamma is zero (negative expression under the root) then return zero
        if (gamma == 0) {
            return 0;
        }
        //If gamma is not zero then proceed
        double mv, M, pr, gamma2, intratio, coef1, coef2, coef3;
        double result;
        double[] K1 = lp.getKA1();
        double[] K2 = lp.getKA2();
        SimpleMatrix[] A1 = lp.getA1();
        SimpleMatrix[] A2 = lp.getA2();
        gamma2 = gamma * gamma;
        mv = Math.sqrt(1.0 - 1.0 / gamma2);//Dimesionaless speed
        pr = n.dot(v);
        intratio = inten / sIntensity;
        //Parameter of non-linearity
        M = intratio * (1 + pr) / 4 * (1 - mv);
        //Coefficients
        coef1 = e / lp.getPhotonEnergy()
                * Math.sqrt(intratio) / (1 + mv) / gamma;
        coef2 = e / lp.getPhotonEnergy() * intratio
                * (1 + pr) / Math.pow(gamma * (1 + mv), 2) / 8;
        coef3 = getLinearTotalFlux() * ordernumber * 3 / 2 / Math.PI
                / Math.pow((1 - pr * mv) * (1 + M), 2) / gamma2;
        //Checking if the radiation is fully poolarized and then just calculating intensity
        if (K1[0] == 0 && K2[0] == 0) {
            result = coef3 * directionPolarizationBasicAuxiliary(coef1, coef2, intratio,
                    n, new SimpleMatrix[]{A1[1], A2[1]}, gamma, v)[index];
        } else if (K1[1] == 0 && K2[1] == 0) {
            result = coef3 * directionPolarizationBasicAuxiliary(coef1, coef2, intratio,
                    n, new SimpleMatrix[]{A1[0], A2[0]}, gamma, v)[index];
        } else {
            //If not fully polarized then averaging over all possible surpepositions of two independant polarizations
            try {
                result = coef3 * newIntegrator().integrate(MAXIMAL_NUMBER_OF_EVALUATIONS,
                        new UnivariatePolarizationIntegrationPolarization(coef1, coef2,
                                intratio, gamma, n, v, index), -Math.PI, Math.PI) / 2 / Math.PI;
            } catch (MaxCountExceededException ex) {
                result = 0;
            }
        }

        //Returning the result and doing some checks
        return (!Double.isFinite(result) || (result == 0 && index == 0)) ? 0 : result;
    }

    /**
     * Basic method for calculation of X-ray flux with a given polarization
     *
     * @param cf1
     * @param cf2
     * @param intratio
     * @param n
     * @param B
     * @return
     */
    private double directionFluxBasicAuxiliary(double cf1, double cf2, double intratio, SimpleMatrix n, SimpleMatrix[] B) {
        double K1, K2, a1, a2, a3, result = 0;
        double[] f = new double[8]; //An array for integrals
        K1 = B[0].dot(B[0]);
        K2 = B[1].dot(B[1]);
        //If the fieled is zero, rerurn zero
        if (K1 != 0 || K2 != 0) {
            a1 = cf1 * n.dot(B[0]);
            a2 = cf1 * n.dot(B[1]);
            a3 = cf2 * (K1 - K2);
            //Calculation of the non-linear Fourier integrals. The six harmonics
            //f[2]..f[7] are integrated in a single fused trapezoidal pass; f[0]
            //and f[1] are derived from the exact recurrence identity, which is a
            //necessary condition for the downstream direction/time integrals to
            //converge (see FourierHarmonicIntegrator).
            f = FourierHarmonicIntegrator.integrateAdaptive(ordernumber, a1, a2, a3, getPrecision() / 100);
            //Calculating the total flux
            result = ((f[0] * f[0] + f[1] * f[1]) * (1.0 / intratio + (K1 + K2) / 2)
                    - (f[2] * f[2] + f[3] * f[3]) * K1 - (f[4] * f[4] + f[5] * f[5]) * K2
                    + (f[6] * f[0] + f[7] * f[1]) * (K1 - K2) / 2);
        }
        return Double.isFinite(result) ? result : 0;
    }

    /**
     * Basic method for calculation of X-ray polarization matrix with a given
     * polarization
     *
     * @param cf1
     * @param cf2
     * @param intratio
     * @param n
     * @param B
     * @param gamma
     * @param v
     * @return
     */
    private double[] directionPolarizationBasicAuxiliary(double cf1, double cf2, double intratio, SimpleMatrix n, SimpleMatrix[] B, double gamma, SimpleMatrix v) {
        double K1, K2, a1, a2, a3, gamma2, mv, pr, sq, sqrtratio;
        //Auxialiry parameters
        gamma2 = gamma * gamma;
        mv = Math.sqrt(1.0 - 1.0 / gamma2);//Dimesionaless speed
        pr = n.dot(v);
        sq = Math.sqrt(1.0 - pr * pr);
        sqrtratio = Math.sqrt(intratio);
        //Arrays for real and imagenary parts of polarization vectors
        SimpleMatrix pol1 = new SimpleMatrix(2, 1, true, new double[]{0, 0});
        SimpleMatrix pol2 = new SimpleMatrix(2, 1, true, new double[]{0, 0});
        SimpleMatrix T;
        //Defining a vector orthogonal to e_x and n
        SimpleMatrix e0 = crossProduct3D(new SimpleMatrix(3, 1, true, new double[]{1, 0, 0}), n);
        e0 = e0.divide(e0.normF());
        //Defining ortogonal unity vectors
        SimpleMatrix e1, e2;
        if (sq != 0) {
            e1 = crossProduct3D(n, v);
            e1 = e1.divide(e1.normF());
        } else {
            e1 = e0;
        }
        e2 = crossProduct3D(n, e1);
        //An array for results
        double[] result = new double[AbstractThomsonSource.NUMBER_OF_POL_PARAM];
        //A vector for integral coefficients
        double[] f = new double[8]; //An array for integrals
        K1 = B[0].dot(B[0]);
        K2 = B[1].dot(B[1]);
        //If the fieled is zero, rerurn zero
        if (K1 != 0 || K2 != 0) {
            a1 = cf1 * n.dot(B[0]);
            a2 = cf1 * n.dot(B[1]);
            a3 = cf2 * (K1 - K2);
            //Calculation of the non-linear Fourier integrals. The six harmonics
            //f[2]..f[7] are integrated in a single fused trapezoidal pass; f[0]
            //and f[1] are derived from the exact recurrence identity, which is a
            //necessary condition for the downstream direction/time integrals to
            //converge (see FourierHarmonicIntegrator).
            f = FourierHarmonicIntegrator.integrateAdaptive(ordernumber, a1, a2, a3, getPrecision());
            //Calculating orthogonal polarization vectors
            pol1.set(0, -e1.dot(B[0]) * f[2] - e1.dot(B[1]) * f[4]);
            pol2.set(0, -e1.dot(B[0]) * f[3] - e1.dot(B[1]) * f[5]);
            pol1.set(1, gamma * (mv - intratio * (K1 + K2) / 4 / gamma2 / (1 + mv)) * sq * f[0] / sqrtratio
                    + (e2.dot(B[0]) * f[2] + e2.dot(B[1]) * f[4])
                    - sqrtratio * (K1 - K2) / 4 / gamma / (1 + mv) * f[6] * sq);
            pol2.set(1, gamma * (mv - intratio * (K1 + K2) / 4 / gamma2 / (1 + mv)) * sq * f[1] / sqrtratio
                    + (e2.dot(B[0]) * f[3] + e2.dot(B[1]) * f[5])
                    - sqrtratio * (K1 - K2) / 4 / gamma / (1 + mv) * f[7] * sq);

            //Transforming pol1 and pol2 into the initial coordinate system
            T = get2DTransform(v, n);
            pol1 = T.transpose().mult(pol1);
            pol2 = T.transpose().mult(pol2);
            //Calculating the elements of the polarization matrix
            result[0] = (pol1.get(0) * pol1.get(0) + pol2.get(0) * pol2.get(0) + pol1.get(1) * pol1.get(1) + pol2.get(1) * pol2.get(1)) / 2;
            result[1] = pol1.get(0) * pol1.get(1) + pol2.get(0) * pol2.get(1);
            result[2] = pol2.get(0) * pol1.get(1) - pol1.get(0) * pol2.get(1);
            result[3] = (pol1.get(0) * pol1.get(0) + pol2.get(0) * pol2.get(0) - pol1.get(1) * pol1.get(1) - pol2.get(1) * pol2.get(1)) / 2;
        }
        //If the intensity is NaN, zero or less than zero then all Stocks intensities to zero
        // If a Stocks intensity is NaN then set it to zero
        for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
            if (!Double.isFinite(result[i]) || !Double.isFinite(result[0]) || result[0] == 0) {
                result[i] = 0;
            }
        }
        return result;
    }

    /**
     * A method calculating required gamma factor as function of X-ray energy,
     * laser intensity and other parameters with account of the Compton effect
     *
     * @param n
     * @param v
     * @param e
     * @param inten
     * @return
     */
    private double calculateGamma(SimpleMatrix n, SimpleMatrix v, double e, double inten) {
        double rho, csphi, th2, ac, koef;
        th2 = (1 - n.dot(v)) * 2;
        csphi = v.dot(lp.getDirection()); // Cosine of the angle between the laser pulse and electron bunch
        ac = lp.getPhotonEnergy() / (AbstractElectronBunch.mc2 * AbstractElectronBunch.E * 1e6);
        // The scattered energy e is the n-th harmonic, so the energy-to-gamma
        // mapping must use the fundamental energy e/ordernumber (otherwise the
        // resonance stays at the fundamental regardless of the order number).
        koef = 2 * (1 + csphi) * lp.getPhotonEnergy() * ordernumber / e - th2;

        rho = inten / sIntensity / 2;
        ac = ac / Math.sqrt(1 + rho); // Intensity normilzed values

        return Math.sqrt(1 + rho) * (2 * ac + Math.sqrt(4 * ac * ac + koef)) / koef;
    }

    /**
     * A method calculating derivative of X-ray energy by gamma factor
     * normalized by X-ray energy with acoounting for the Compton effect
     *
     * @param n
     * @param v
     * @param e
     * @param inten
     * @return
     */
    private double calculateGammaDerivative(SimpleMatrix n, SimpleMatrix v, double e, double inten) {
        double rho, fqratio, csphi, ac, gamma;
        csphi = v.dot(lp.getDirection()); // Cosine of the angle between the laser pulse and electron bunch
        ac = lp.getPhotonEnergy() / (AbstractElectronBunch.mc2 * AbstractElectronBunch.E * 1e6);

        rho = inten / sIntensity / 2;
        ac = ac / Math.sqrt(1 + rho); // Intensity normilzed values
        gamma = calculateGamma(n, v, e, inten) / Math.sqrt(1 + rho);
        fqratio = e / ordernumber / lp.getPhotonEnergy();

        return fqratio / (1 + csphi) / Math.pow(gamma, 3) * (1 + 2 * gamma * ac);
    }

    @Override
    public double directionFrequencyBrillianceNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        //Creating an anonymous class for the integrand
        UnivariateFunction func = (double x) -> {
            if (n.get(0) + n.get(1) + n.get(2) == 0) {
                throw new LocalException(x);
            }
            try {
                return directionFrequencyVolumeFluxNoSpread(r0.plus(n.scale(x)), n, v, e);
            } catch (InterruptedException ex) {
                return 0;
            }
        };

        return directionIntegralBasic(r0, n, func, ordernumber);
    }

    @Override
    public double directionFrequencyBrillianceSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        //If Monte-Carlo use special function
        if (isMonteCarlo()) {
            return directionFrequencyBrillianceSpreadMonteCarlo(r0, n, v, e);
        }
        //Creating an anonymous class for the integrand
        UnivariateFunction func = (double x) -> {
            if (n.get(0) + n.get(1) + n.get(2) == 0) {
                throw new LocalException(x);
            }
            try {
                return directionFrequencyVolumeFluxSpread(r0.plus(n.scale(x)), n, v, e);
            } catch (InterruptedException ex) {
                Thread.currentThread().interrupt();
                return 0;
            }
        };

        //Checking if NaN and setting to zero
        double result = directionIntegralBasic(r0, n, func, ordernumber);
        return Double.isFinite(result) ? result : 0;
    }

    //Private method for 4D MonterCarlo integration of brilliance
    private double directionFrequencyBrillianceSpreadMonteCarlo(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v0, double e) throws InterruptedException {
        ExecutorService execs = Executors.newFixedThreadPool(threadNumber);
        try {
            // We need to synchronize threads
            CountDownLatch lt = new CountDownLatch(threadNumber);
            // Atomic adder
            final double[] partials = new double[threadNumber];
            double res;
            final int itNumber = (int) Math.round((double) getNpEmittance() / threadNumber);
            final int totalPoints = itNumber * threadNumber;
            // Deterministic low-discrepancy 4D Sobol points in the unit cube,
            // reused across evaluations (mirrors the emittance Sobol sampling).
            final double[][] points = getBrillianceSamples4D(totalPoints);

            //Defining the upper and lower integration limits of the time integral
            double t_semilength = INT_RANGE * eb.getLength() * lp.getLength() / Math.sqrt(eb.getLength() * eb.getLength() + lp.getLength() * lp.getLength());

            //Defining the upper and lower integration limits of the direction integral
            double semiwidth = INT_RANGE * lp.getLength() * lp.getWidth(0)
                    / Math.sqrt(Math.pow(lp.getLength(), 2) * (Math.pow(n.get(0), 2) + Math.pow(n.get(1), 2)) + lp.getWidth2(0) * Math.pow(n.get(2), 2)) / 2 / Math.sqrt(ordernumber);

            // Invariant scalars hoisted out of the hot loop (bit-for-bit: the
            // getters return the same values on every sample).
            final double r0norm = r0.normF();
            final double r0x = r0.get(0), r0y = r0.get(1), r0z = r0.get(2);
            final double nx = n.get(0), ny = n.get(1), nz = n.get(2);
            final double sn = lp.getDirection().get(1);
            final double cs = lp.getDirection().get(2);
            final double ebL = eb.getLength();
            final double lpL = lp.getLength();
            final double delay = lp.getDelay();
            final double shift2 = eb.getShift().get(2);
            final double xspread = eb.getXSpread();
            final double yspread = eb.getYSpread();
            final double v0x = v0.get(0), v0y = v0.get(1);

            // Splitting the job into a number of threads
            for (int m = 0; m < threadNumber; m++) {
                final int start = m * itNumber;
                final int idx = m;
                execs.execute(() -> {
                    double dr, rx, ry, time, tm, dvx, dvy, psum = 0;
                    // Reusable scratch matrices, mutated in place (bit-for-bit
                    // identical to the previous per-sample r0.plus/scale/copy/minus).
                    SimpleMatrix r = new SimpleMatrix(3, 1);
                    SimpleMatrix rph = new SimpleMatrix(3, 1);
                    SimpleMatrix rphh = new SimpleMatrix(3, 1);
                    SimpleMatrix re = new SimpleMatrix(3, 1);
                    SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});

                    //Calculating a partial sum
                    for (int i = start; i < start + itNumber; i++) {
                        if (Thread.currentThread().isInterrupted()) {
                            return;
                        }

                        //Setting random direction position
                        dr = r0norm + semiwidth * (2 * points[i][0] - 1);
                        r.set(0, r0x + nx * dr);
                        r.set(1, r0y + ny * dr);
                        r.set(2, r0z + nz * dr);
                        //Coordinate transformation between laser and electron beam frames
                        rph.set(0, r.get(0));
                        rph.set(1, -sn * r.get(2) + cs * r.get(1));
                        rph.set(2, -cs * r.get(2) - sn * r.get(1));

                        //Setting random angles
                        rx = (2 * points[i][1] - 1) * INT_RANGE * xspread;
                        ry = (2 * points[i][2] - 1) * INT_RANGE * yspread;

                        //Setting random time
                        double t_shft = ((rph.get(2) - delay) * ebL * ebL + (r.get(2) - shift2) * lpL * lpL)
                                / (ebL * ebL + lpL * lpL);
                        time = t_shft - t_semilength + 2 * points[i][3] * t_semilength;
                        rphh.set(0, rph.get(0));
                        rphh.set(1, rph.get(1));
                        rphh.set(2, rph.get(2) - time);
                        re.set(0, r.get(0));
                        re.set(1, r.get(1));
                        re.set(2, r.get(2) - time);

                        v.set(0, rx);
                        v.set(1, ry);
                        v.set(2, Math.sqrt(1 - rx * rx - ry * ry));
                        dvx = v.get(0) - v0x;
                        dvy = v.get(1) - v0y;
                        tm = directionFrequencyFluxNoSpread(n, v, rphh, e) * eb.lSpatialDistribution(re) * lp.lSpatialDistribution(rphh) * eb.angleDistribution(dvx, dvy)
                                * lp.tSpatialDistribution(rph) * eb.tSpatialDistribution(r);
                        psum += Double.isFinite(tm) ? tm : 0;
                    }
                    partials[idx] = psum;
                    lt.countDown();
                });
            }
            lt.await();
            double total = 0;
            for (int k = 0; k < threadNumber; k++) {
                total += partials[k];
            }
            // Outputting the final normalized result
            res = 32 * Math.PI * semiwidth * t_semilength * INT_RANGE * INT_RANGE * eb.getXSpread() * eb.getYSpread() * Math.sqrt((lp.getWidth2(0.0) + eb.getxWidth2(0.0)) * (lp.getWidth2(0.0) + eb.getyWidth2(0.0)))
                    * total / itNumber / threadNumber;
            return Double.isFinite(res) ? res : 0;
        } finally {
            execs.shutdownNow();
        }
    }

    @Override
    public double[] directionFrequencyBrilliancePolarizationNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        double[] stocks = new double[AbstractThomsonSource.NUMBER_OF_POL_PARAM];
        for (int i = 0; i < AbstractThomsonSource.NUMBER_OF_POL_PARAM; i++) {
            stocks[i] = directionFrequencyBrilliancePolarizationNoSpread(r0, n, v, e, i);
        }
        return stocks;
    }

    @Override
    public double[] directionFrequencyBrilliancePolarizationSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        double[] stocks = new double[AbstractThomsonSource.NUMBER_OF_POL_PARAM];
        for (int i = 0; i < AbstractThomsonSource.NUMBER_OF_POL_PARAM; i++) {
            stocks[i] = directionFrequencyBrilliancePolarizationSpread(r0, n, v, e, i);
        }
        return stocks;
    }

    @Override
    public double directionFrequencyBrilliancePolarizationNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException {
        //Creating an anonymous class for the integrand
        UnivariateFunction func = (double x) -> {
            if (n.get(0) + n.get(1) + n.get(2) == 0) {
                throw new LocalException(x);
            }
            try {
                return directionFrequencyVolumePolarizationNoSpread(r0.plus(n.scale(x)), n, v, e, index);
            } catch (InterruptedException ex) {
                Thread.currentThread().interrupt();
                return 0;
            }
        };

        //Checking if NaN and setting to zero
        double result = directionIntegralBasic(r0, n, func, ordernumber);
        return Double.isFinite(result) ? result : 0;
    }

    @Override
    public double directionFrequencyBrilliancePolarizationSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException {
        //If Monte-Carlo use special function
        if (isMonteCarlo()) {
            return directionFrequencyBrilliancePolarizationSpreadMonteCarlo(r0, n, v, e, index);
        }
        //Creating an anonymous class for the integrand
        UnivariateFunction func = (double x) -> {
            if (n.get(0) + n.get(1) + n.get(2) == 0) {
                throw new LocalException(x);
            }
            try {
                return directionFrequencyVolumePolarizationSpread(r0.plus(n.scale(x)), n, v, e, index);
            } catch (InterruptedException ex) {
                Thread.currentThread().interrupt();
                return 0;
            }
        };

        //Checking if NaN and setting to zero
        double result = directionIntegralBasic(r0, n, func, ordernumber);
        return Double.isFinite(result) ? result : 0;
    }

    //A private method for 4D MonterCarlo integration of polarization
    private double directionFrequencyBrilliancePolarizationSpreadMonteCarlo(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v0, double e, int index) throws InterruptedException {
        ExecutorService execs = Executors.newFixedThreadPool(threadNumber);
        try {
            // We need to synchronize threads
            CountDownLatch lt = new CountDownLatch(threadNumber);
            // Atomic adder
            final double[] partials = new double[threadNumber];
            double res;
            final int itNumber = (int) Math.round((double) getNpEmittance() / threadNumber);
            final int totalPoints = itNumber * threadNumber;
            // Deterministic low-discrepancy 4D Sobol points in the unit cube,
            // reused across evaluations (mirrors the emittance Sobol sampling).
            final double[][] points = getBrillianceSamples4D(totalPoints);

            //Defining the upper and lower integration limits of the time integral
            double t_semilength = INT_RANGE * eb.getLength() * lp.getLength() / Math.sqrt(eb.getLength() * eb.getLength() + lp.getLength() * lp.getLength());

            //Defining the upper and lower integration limits of the direction integral
            double semiwidth = INT_RANGE * lp.getLength() * lp.getWidth(0)
                    / Math.sqrt(Math.pow(lp.getLength(), 2) * (Math.pow(n.get(0), 2) + Math.pow(n.get(1), 2)) + lp.getWidth2(0) * Math.pow(n.get(2), 2)) / 2 / Math.sqrt(ordernumber);

            // Invariant scalars hoisted out of the hot loop (bit-for-bit).
            final double r0norm = r0.normF();
            final double r0x = r0.get(0), r0y = r0.get(1), r0z = r0.get(2);
            final double nx = n.get(0), ny = n.get(1), nz = n.get(2);
            final double sn = lp.getDirection().get(1);
            final double cs = lp.getDirection().get(2);
            final double ebL = eb.getLength();
            final double lpL = lp.getLength();
            final double delay = lp.getDelay();
            final double shift2 = eb.getShift().get(2);
            final double xspread = eb.getXSpread();
            final double yspread = eb.getYSpread();
            final double v0x = v0.get(0), v0y = v0.get(1);

            // Splitting the job into a number of threads
            for (int m = 0; m < threadNumber; m++) {
                final int start = m * itNumber;
                final int idx = m;
                execs.execute(() -> {
                    double dr, rx, ry, time, tm, dvx, dvy, psum = 0;
                    // Reusable scratch matrices, mutated in place (bit-for-bit
                    // identical to the previous per-sample allocations).
                    SimpleMatrix r = new SimpleMatrix(3, 1);
                    SimpleMatrix rph = new SimpleMatrix(3, 1);
                    SimpleMatrix rphh = new SimpleMatrix(3, 1);
                    SimpleMatrix re = new SimpleMatrix(3, 1);
                    SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});

                    //Calculating a partial sum
                    for (int i = start; i < start + itNumber; i++) {
                        if (Thread.currentThread().isInterrupted()) {
                            return;
                        }

                        //Setting random direction position
                        dr = r0norm + semiwidth * (2 * points[i][0] - 1);
                        r.set(0, r0x + nx * dr);
                        r.set(1, r0y + ny * dr);
                        r.set(2, r0z + nz * dr);
                        //Coordinate transformation between laser and electron beam frames
                        rph.set(0, r.get(0));
                        rph.set(1, -sn * r.get(2) + cs * r.get(1));
                        rph.set(2, -cs * r.get(2) - sn * r.get(1));

                        //Setting random angles
                        rx = (2 * points[i][1] - 1) * INT_RANGE * xspread;
                        ry = (2 * points[i][2] - 1) * INT_RANGE * yspread;

                        //Setting random time
                        double t_shft = ((rph.get(2) - delay) * ebL * ebL + (r.get(2) - shift2) * lpL * lpL)
                                / (ebL * ebL + lpL * lpL);
                        time = t_shft - t_semilength + 2 * points[i][3] * t_semilength;
                        rphh.set(0, rph.get(0));
                        rphh.set(1, rph.get(1));
                        rphh.set(2, rph.get(2) - time);
                        re.set(0, r.get(0));
                        re.set(1, r.get(1));
                        re.set(2, r.get(2) - time);

                        v.set(0, rx);
                        v.set(1, ry);
                        v.set(2, Math.sqrt(1 - rx * rx - ry * ry));
                        dvx = v.get(0) - v0x;
                        dvy = v.get(1) - v0y;
                        tm = directionFrequencyPolarizationNoSpread(n, v, rphh, e, index) * eb.lSpatialDistribution(re) * lp.lSpatialDistribution(rphh) * eb.angleDistribution(dvx, dvy)
                                * lp.tSpatialDistribution(rph) * eb.tSpatialDistribution(r);
                        psum += Double.isFinite(tm) ? tm : 0;
                    }
                    partials[idx] = psum;
                    lt.countDown();
                });
            }
            lt.await();
            double total = 0;
            for (int k = 0; k < threadNumber; k++) {
                total += partials[k];
            }
            // Outputting the final normalized result
            res = 32 * Math.PI * semiwidth * t_semilength * INT_RANGE * INT_RANGE * eb.getXSpread() * eb.getYSpread() * Math.sqrt((lp.getWidth2(0.0) + eb.getxWidth2(0.0)) * (lp.getWidth2(0.0) + eb.getyWidth2(0.0)))
                    * total / itNumber / threadNumber;
            return Double.isFinite(res) ? res : 0;
        } finally {
            execs.shutdownNow();
        }
    }

    @Override
    public double directionFrequencyVolumeFluxNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        //Transforming coordinates between laser and electron beam frames
        SimpleMatrix rph = lp.getTransformedCoordinates(r);
        // Reusable scratch vectors for the shifted coordinates, avoiding two
        // SimpleMatrix allocations per time-integral node.
        final SimpleMatrix ree = new SimpleMatrix(3, 1);
        final SimpleMatrix rphh = new SimpleMatrix(3, 1);

        //Creating an anonymous class for the integrand
        UnivariateFunction func = (double x) -> {
            //Coordinate transformation between laser and electron beams frames
            ree.set(0, r.get(0));
            ree.set(1, r.get(1));
            ree.set(2, r.get(2) - x);
            rphh.set(0, rph.get(0));
            rphh.set(1, rph.get(1));
            rphh.set(2, rph.get(2) - x);
            double tmp = directionFrequencyFluxNoSpread(n, v, rphh, e) * eb.lSpatialDistribution(ree) * lp.lSpatialDistribution(rphh);
            return Double.isFinite(tmp) ? tmp : 0;
        };

        //Returning the result
        return timeIntegralBasic(r, n, func);
    }

    @Override
    public double[] directionFrequencyVolumePolarizationNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        double[] stocks = new double[AbstractThomsonSource.NUMBER_OF_POL_PARAM];
        for (int i = 0; i < AbstractThomsonSource.NUMBER_OF_POL_PARAM; i++) {
            stocks[i] = directionFrequencyVolumePolarizationNoSpread(r, n, v, e, i);
        }
        return stocks;
    }

    @Override
    public double directionFrequencyVolumePolarizationNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException {
        //Transforming coordinates between laser and electron beam frames
        SimpleMatrix rph = lp.getTransformedCoordinates(r);
        final SimpleMatrix ree = new SimpleMatrix(3, 1);
        final SimpleMatrix rphh = new SimpleMatrix(3, 1);

        //Creating an anonymous class for the integrand
        UnivariateFunction func = (double x) -> {
            //Coordinate transformation between laser and electron beams frames
            ree.set(0, r.get(0));
            ree.set(1, r.get(1));
            ree.set(2, r.get(2) - x);
            rphh.set(0, rph.get(0));
            rphh.set(1, rph.get(1));
            rphh.set(2, rph.get(2) - x);
            double tmp = directionFrequencyPolarizationNoSpread(n, v, rphh, e, index) * eb.lSpatialDistribution(ree) * lp.lSpatialDistribution(rphh);
            return Double.isFinite(tmp) ? tmp : 0;
        };

        //Returning the result
        return timeIntegralBasic(r, n, func);
    }

    @Override
    public double directionFrequencyVolumeFluxSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        //Transforming coordinates between laser and electron beam frames
        SimpleMatrix rph = lp.getTransformedCoordinates(r);
        final SimpleMatrix ree = new SimpleMatrix(3, 1);
        final SimpleMatrix rphh = new SimpleMatrix(3, 1);

        //Creating an anonymous class for the integrand
        UnivariateFunction func = (double x) -> {
            //Coordinate transformation between laser and electron beams frames
            ree.set(0, r.get(0));
            ree.set(1, r.get(1));
            ree.set(2, r.get(2) - x);
            rphh.set(0, rph.get(0));
            rphh.set(1, rph.get(1));
            rphh.set(2, rph.get(2) - x);
            try {
                double tmp = directionFrequencyFluxSpread(n, v, rphh, e) * eb.lSpatialDistribution(ree) * lp.lSpatialDistribution(rphh);
                return Double.isFinite(tmp) ? tmp : 0;
            } catch (InterruptedException ex) {
                Thread.currentThread().interrupt();
                return 0;
            }
        };

        //Returning the result
        return timeIntegralBasic(r, n, func);
    }

    @Override
    public double[] directionFrequencyVolumePolarizationSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        double[] stocks = new double[AbstractThomsonSource.NUMBER_OF_POL_PARAM];
        for (int i = 0; i < AbstractThomsonSource.NUMBER_OF_POL_PARAM; i++) {
            stocks[i] = directionFrequencyVolumePolarizationSpread(r, n, v, e, i);
        }
        return stocks;
    }

    @Override
    public double directionFrequencyVolumePolarizationSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException {
        //Transforming coordinates between laser and electron beam frames
        SimpleMatrix rph = lp.getTransformedCoordinates(r);
        final SimpleMatrix ree = new SimpleMatrix(3, 1);
        final SimpleMatrix rphh = new SimpleMatrix(3, 1);

        //Creating an anonymous class for the integrand
        UnivariateFunction func = (double x) -> {
            //Coordinate transformation between laser and electron beams frames
            ree.set(0, r.get(0));
            ree.set(1, r.get(1));
            ree.set(2, r.get(2) - x);
            rphh.set(0, rph.get(0));
            rphh.set(1, rph.get(1));
            rphh.set(2, rph.get(2) - x);
            try {
                double tmp = directionFrequencyPolarizationSpread(n, v, rphh, e, index) * eb.lSpatialDistribution(ree) * lp.lSpatialDistribution(rphh);
                return Double.isFinite(tmp) ? tmp : 0;
            } catch (InterruptedException ex) {
                Thread.currentThread().interrupt();
                return 0;
            }
        };

        //Returning the result
        return timeIntegralBasic(r, n, func);
    }

    /**
     * An auxiliary class for integration over all possible polarization
     * superpositions for flux calculations
     */
    private class UnivariatePolarizationIntegration implements UnivariateFunction {

        private final double cf1, cf2, intratio;
        private final SimpleMatrix n;

        public UnivariatePolarizationIntegration(double cf1, double cf2, double intratio, SimpleMatrix n) {
            this.cf1 = cf1;
            this.cf2 = cf2;
            this.intratio = intratio;
            this.n = n;
        }

        @Override
        public double value(double phase) {
            //Getting phase weighted superposition of polarizations
            SimpleMatrix[] B = lp.getPhaseWeightedPolarizationVectors2(phase);
            //Returning the calculated intensity
            return directionFluxBasicAuxiliary(cf1, cf2, intratio, n, B);
        }
    }

    /**
     * An auxiliary class for integration over all possible polarization
     * superpositions for polarization matrix calculations
     */
    private class UnivariatePolarizationIntegrationPolarization implements UnivariateFunction {

        private final double cf1, cf2, intratio, gamma;
        private final SimpleMatrix n, v;
        private final int index;

        public UnivariatePolarizationIntegrationPolarization(double cf1, double cf2,
                double intratio, double gamma, SimpleMatrix n, SimpleMatrix v, int index) {
            this.cf1 = cf1;
            this.cf2 = cf2;
            this.intratio = intratio;
            this.n = n;
            this.index = index;
            this.v = v;
            this.gamma = gamma;
        }

        @Override
        public double value(double phase) {
            //Getting phase weighted superposition of polarizations
            SimpleMatrix[] B = lp.getPhaseWeightedPolarizationVectors2(phase);
            //Returning the calculated intensity
            return directionPolarizationBasicAuxiliary(cf1, cf2, intratio, n, B, gamma, v)[index];
        }
    }
}
