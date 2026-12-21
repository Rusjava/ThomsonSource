/*
 * Copyright (C) 2015 Ruslan Feshchenko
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
package electronbunch;

/**
 * The package for the laser-electron source simulation
 *
 */
import org.ejml.simple.SimpleMatrix;

/**
 * A class for properties of the Gaussian electron bunch. All properties are in
 * the SI system of units
 *
 * @author Ruslan Feshchenko
 * @version 3.0
 */
public class GaussianElectronBunch extends AbstractElectronBunch {

    /**
     * Constructor
     */
    public GaussianElectronBunch() {
        super();
    }

    /**
     * The transversal spatial distribution of electrons in the Gaussian bunch
     *
     * @return
     */
    @Override
    public double tSpatialDistribution(SimpleMatrix r) {
        double K = Math.pow((r.get(0) - getShift().get(0)), 2) / getxWidth2(r.get(2) - getShift().get(2))
                + Math.pow((r.get(1) - getShift().get(1)), 2) / getyWidth2(r.get(2) - getShift().get(2));
        return Math.exp(-K) / getxWidth(r.get(2) - getShift().get(2))
                / getyWidth(r.get(2) - getShift().get(2)) / Math.PI;
    }

    /**
     * Returning the width of the Gaussian electron bunch in x direction at
     * position z. The width is the 1/e density radius (&#8730;2&middot;&sigma;).
     *
     * @param z coordinate z
     * @return width in the x direction
     */
    @Override
    public double getxWidth(double z) {
        return Math.sqrt(2 * (getBetax() + z * z / getBetax()) * getEpsx() / getGamma());
    }

    /**
     * Returning the width squared of the Gaussian electron bunch in x direction
     * at position z. The width is the 1/e density radius (&#8730;2&middot;&sigma;),
     * so this is 2&middot;&sigma;&#178; = 2(&beta; + z&#178;/&beta;)&middot;&epsilon;/&gamma;.
     *
     * @param z coordinate z
     * @return width in the x direction squared
     */
    @Override
    public double getxWidth2(double z) {
        return 2 * (getBetax() + z * z / getBetax()) * getEpsx() / getGamma();
    }

    /**
     * Returning the width of the Gaussian electron bunch in y direction at
     * position z. The width is the 1/e density radius (&#8730;2&middot;&sigma;).
     *
     * @param z coordinate z
     * @return width in the y direction
     */
    @Override
    public double getyWidth(double z) {
        return Math.sqrt(2 * (getBetay() + z * z / getBetay()) * getEpsy() / getGamma());
    }

    /**
     * Returning the width squared of the Gaussian electron bunch in y direction
     * at position z. The width is the 1/e density radius (&#8730;2&middot;&sigma;).
     *
     * @param z coordinate z
     * @return width in the y direction squared
     */
    @Override
    public double getyWidth2(double z) {
        return 2 * (getBetay() + z * z / getBetay()) * getEpsy() / getGamma();
    }

    /**
     * Returning the average width of the Gaussian electron bunch at position z
     *
     * @param z coordinate z
     * @return average width
     */
    @Override
    public double getWidth(double z) {
        return Math.sqrt(getxWidth(z) * getyWidth(z));
    }

    /**
     * The longitudinal Gaussian spatial distribution of electrons in the bunch
     *
     * @param r
     * @return
     */
    @Override
    public double lSpatialDistribution(SimpleMatrix r) {
        return Math.exp(-Math.pow((r.get(2) - getShift().get(2)) / getLength(), 2)) / getLength() / Math.sqrt(Math.PI);
    }

    /**
     * Gaussian distribution of electrons by factor gamma (delgamma is the rms
     * relative spread, so the 1/e width is sqrt(2)&middot;delgamma).
     *
     * @param g - gamma factor
     * @return
     */
    @Override
    public double gammaDistribution(double g) {
        return 1.0 / (Math.sqrt(2) * getDelGamma()) / getGamma() / Math.sqrt(Math.PI)
                * Math.exp(-Math.pow((g - getGamma()) / (Math.sqrt(2) * getDelGamma()) / getGamma(), 2));
    }
}
