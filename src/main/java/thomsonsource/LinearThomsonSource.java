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

import electronbunch.AbstractElectronBunch;
import laserpulse.AbstractLaserPulse;
import org.apache.commons.math3.analysis.UnivariateFunction;
import org.ejml.simple.SimpleMatrix;

/**
 * The main class containing all physics of LEXG in linear approximation with Compton effect
 *
 * @author Ruslan Feshchenko
 * @version 3.4
 */
public class LinearThomsonSource extends AbstractThomsonSource {

    /**
     * Constructor
     *
     * @param l
     * @param b
     */
    public LinearThomsonSource(AbstractLaserPulse l, AbstractElectronBunch b) {
        super(l, b);
        calculateLinearTotalFlux();
        calculateGeometricFactor();
    }

    @Override
    public double directionFrequencyFluxNoSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e) {
        double th2, csphi, res, gamma, gamma2, koef, ac;
        th2 = (1 - n.dot(v)) * 2;
        csphi = v.dot(lp.getDirection()); // Cosine of the angle between the laser pulse and electron bunch
        ac = lp.getPhotonEnergy() / (AbstractElectronBunch.mc2 * AbstractElectronBunch.E * 1e6);
        koef = 2 * (1 + csphi) * lp.getPhotonEnergy() / e - th2;
        gamma = (2 * ac + Math.sqrt(4 * ac * ac + koef)) / koef; // Taking into account Compton effect
        gamma2 = gamma * gamma;

        res = getLinearTotalFlux() * e * 1.5 / Math.pow(Math.PI, 1.5) / (Math.sqrt(2) * eb.getDelGamma()) / eb.getGamma() * lp.getPhotonEnergy() / Math.pow(e, 2)
                * Math.pow(eb.getGamma(), 5) / Math.pow((1 + gamma2 * th2), 2)
                * (1 + Math.pow((1 - gamma2 * th2) / (1 + gamma2 * th2), 2)) * Math.exp(-Math.pow((gamma - eb.getGamma()) / (Math.sqrt(2) * eb.getDelGamma()) / eb.getGamma(), 2));

        return Double.isFinite(res) ? res : 0;
    }

    @Override
    public double[] directionFrequencyPolarizationNoSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e) {
        double[] array = new double[NUMBER_OF_POL_PARAM];
        double th2, m11, m22, m12, mlt, cs, sn, koef, ac, gamma, gamma2, csphi;

        th2 = (1 - n.dot(v)) * 2;
        csphi = v.dot(lp.getDirection()); // Cosine of the angle between the laser pulse and electron bunch
        ac = lp.getPhotonEnergy() / (AbstractElectronBunch.mc2 * AbstractElectronBunch.E * 1e6);
        koef = 2 * (1 + csphi) * lp.getPhotonEnergy() / e - th2;
        gamma = (2 * ac + Math.sqrt(4 * ac * ac + koef)) / koef; // Taking into account Compton effect
        gamma2 = gamma * gamma;

        mlt = (1 - gamma2 * th2) / (1 + gamma2 * th2);
        m11 = getLinearTotalFlux() * e * 3.0 / Math.pow(Math.PI, 1.5) / (Math.sqrt(2) * eb.getDelGamma()) / eb.getGamma() * lp.getPhotonEnergy() / Math.pow(e, 2)
                * Math.pow(eb.getGamma(), 5) / Math.pow((1 + gamma2 * th2 + 4 * ac * eb.getGamma()), 2) / (1 + 2 * gamma * ac)
                * Math.exp(-Math.pow((gamma - eb.getGamma()) / (Math.sqrt(2) * eb.getDelGamma()) / eb.getGamma(), 2));
        m12 = m11 * mlt;
        m22 = m12 * mlt;
        //Determine the polarization rotation angle
        SimpleMatrix T = get2DTransform(v, n);
        cs = T.get(0, 0);
        sn = T.get(0, 1);
        double cs2 = 2 * cs * cs - 1, sn2 = 2 * sn * cs;
        double cs2cs2 = cs2 * cs2, sn2sn2 = sn2 * sn2, cs2sn2 = sn2 * cs2;

        //Calculating Stocks parameters multiplied by intensity
        array[0] = (m11 + m22 - (cs2 * lp.getPolarization()[2] + sn2 * lp.getPolarization()[0]) * (m11 - m22)) / 2;
        array[3] = (cs2 * (m22 - m11) + lp.getPolarization()[2] * (cs2cs2 * (m11 + m22) + 2 * sn2sn2 * m12)
                + lp.getPolarization()[0] * cs2sn2 * (m11 + m22 - 2 * m12)) / 2;
        array[1] = (sn2 * (m22 - m11) + lp.getPolarization()[0] * (sn2sn2 * (m11 + m22) + 2 * cs2cs2 * m12)
                + lp.getPolarization()[2] * cs2sn2 * (m11 + m22 - 2 * m12)) / 2;
        array[2] = lp.getPolarization()[1] * m12;

        //If the intensity is NaN, zero or less than zero then all Stocks intensities to zero
        // If a Stocks intensity is NaN then set it to zero
        for (int i = 0; i < NUMBER_OF_POL_PARAM; i++) {
            if (!Double.isFinite(array[i]) || !Double.isFinite(array[0]) || array[0] <= 0) {
                array[i] = 0;
            }
        }
        return array;
    }

    @Override
    public double directionFlux(SimpleMatrix n, SimpleMatrix v) {
        double gamma2, th;
        th = (1 - n.dot(v)) * 2;
        gamma2 = eb.getGamma() * eb.getGamma();
        return getLinearTotalFlux() * 3.0 / 2 / Math.PI * gamma2 * (1 + Math.pow(th * gamma2, 2))
                / Math.pow((1 + gamma2 * th), 2)
                / Math.pow((1 + gamma2 * th + 4 * lp.getPhotonEnergy() / (AbstractElectronBunch.mc2 * AbstractElectronBunch.E * 1e6) * eb.getGamma()), 2)
                * getGeometricFactor();
    }

    @Override
    public double directionEnergy(SimpleMatrix n, SimpleMatrix v) {
        double mv, csphi, cs;
        mv = Math.sqrt(1.0 - 1.0 / eb.getGamma() / eb.getGamma());
        cs = n.dot(v);
        csphi = v.dot(lp.getDirection()); // Cosine of the angle between the laser pulse and electron bunch
        return (1 + csphi * mv) * lp.getPhotonEnergy() / (1 - cs * mv + lp.getPhotonEnergy() / (AbstractElectronBunch.mc2 * AbstractElectronBunch.E * 1e6) / eb.getGamma() * (1 + cs));

    }

    @Override
    public double directionFrequencyBrillianceNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        //Defining the integrand of the volume distribution and integrating in a given direction
        UnivariateFunction func = new UnivariateVolumeFlux(r0, n);
        return directionIntegralBasic(r0, n, func, 1) * directionFrequencyFluxNoSpread(n, v, null, e);
    }

    @Override
    public double directionFrequencyBrillianceSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        //Defining the integrand of the volume distribution and integrating in a given direction
        UnivariateFunction func = new UnivariateVolumeFlux(r0, n);
        return directionIntegralBasic(r0, n, func, 1) * directionFrequencyFluxSpread(n, v, null, e);
    }

    @Override
    public double[] directionFrequencyBrilliancePolarizationNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        double mlt;
        double[] array = new double[AbstractThomsonSource.NUMBER_OF_POL_PARAM];

        //Defining the integrand of the volume distribution and integrating in a given direction
        UnivariateFunction func = new UnivariateVolumeFlux(r0, n);
        mlt = directionIntegralBasic(r0, n, func, 1);
        mlt = Double.isFinite(mlt) ? mlt : 0;

        //Multiplying the the integral in the direction over the volume distribution by the direction polarization
        for (int i = 0; i < AbstractThomsonSource.NUMBER_OF_POL_PARAM; i++) {
            array[i] = mlt * directionFrequencyPolarizationNoSpread(n, v, null, e)[i];
        }
        return array;
    }

    @Override
    public double[] directionFrequencyBrilliancePolarizationSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        double mlt;
        double[] array = new double[AbstractThomsonSource.NUMBER_OF_POL_PARAM];

        //Defining the integrand of the volume distribution and integrating in a given direction
        UnivariateFunction func = new UnivariateVolumeFlux(r0, n);
        mlt = directionIntegralBasic(r0, n, func, 1);
        mlt = Double.isFinite(mlt) ? mlt : 0;

        //Multiplying the the integral in the direction over the volume distribution by the direction polarization
        for (int i = 0; i < AbstractThomsonSource.NUMBER_OF_POL_PARAM; i++) {
            array[i] = mlt * directionFrequencyPolarizationSpread(n, v, null, e)[i];
        }
        return array;
    }

    @Override
    public double directionFrequencyPolarizationNoSpread(SimpleMatrix n, SimpleMatrix v, SimpleMatrix r, double e, int index) {
        return directionFrequencyPolarizationNoSpread(n, v, r, e)[index];
    }

    @Override
    public double directionFrequencyBrilliancePolarizationNoSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException {
        //Defining the integrand of the volume distribution and integrating in a given direction
        UnivariateFunction func = new UnivariateVolumeFlux(r0, n);
        return directionIntegralBasic(r0, n, func, 1) * directionFrequencyPolarizationNoSpread(n, v, null, e)[index];
    }

    @Override
    public double directionFrequencyBrilliancePolarizationSpread(SimpleMatrix r0, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException {
        //Defining the integrand of the volume distribution and integrating in a given direction
        UnivariateFunction func = new UnivariateVolumeFlux(r0, n);
        return directionIntegralBasic(r0, n, func, 1) * directionFrequencyPolarizationSpread(n, v, null, e)[index];
    }

    /**
     * A method calculating the flux density in a given direction for a given
     * X-ray photon energy for a given volume element without taking into
     * account electron transversal pulse spread
     *
     * @param r spatial position
     * @param n direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    @Override
    public double directionFrequencyVolumeFluxNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) {
        return directionFrequencyFluxNoSpread(n, v, r, e) * volumeFlux(r);
    }

    /**
     * A method calculating the Stocks parameters density in a given direction
     * for a given X-ray photon energy for a given volume element without taking
     * into account electron transversal pulse spread
     *
     * @param r spatial position
     * @param n direction
     * @param v normalized electron velocity
     * @param e X-ray energy
     * @return
     */
    @Override
    public double[] directionFrequencyVolumePolarizationNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) {
        double[] stocks = directionFrequencyPolarizationNoSpread(n, v, r, e);
        double vFlux = volumeFlux(r);
        for (int i = 0; i < AbstractThomsonSource.NUMBER_OF_POL_PARAM; i++) {
            stocks[i] *= vFlux;
        }
        return stocks;
    }

    @Override
    public double directionFrequencyVolumePolarizationNoSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e, int index) {
        return directionFrequencyPolarizationNoSpread(n, v, r, e, index) * volumeFlux(r);
    }

    @Override
    public double directionFrequencyVolumeFluxSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        return directionFrequencyFluxSpread(n, v, r, e) * volumeFlux(r);
    }

    @Override
    public double[] directionFrequencyVolumePolarizationSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e) throws InterruptedException {
        double[] stocks = directionFrequencyPolarizationSpread(n, v, r, e);
        double vFlux = volumeFlux(r);
        for (int i = 0; i < AbstractThomsonSource.NUMBER_OF_POL_PARAM; i++) {
            stocks[i] *= vFlux;
        }
        return stocks;
    }

    @Override
    public double directionFrequencyVolumePolarizationSpread(SimpleMatrix r, SimpleMatrix n, SimpleMatrix v, double e, int index) throws InterruptedException {
        return directionFrequencyPolarizationSpread(n, v, r, e, index) * volumeFlux(r);
    }
}
