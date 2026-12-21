/*
 * Copyright (C) 2023 Ruslan Feshchenko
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

import org.ejml.simple.SimpleMatrix;

/**
 * A class for the electron bunch properties. All properties are in the SI
 * system of units
 *
 * @author Ruslan Feshchenko
 * @version 3.0
 */
public class ElectronBunch implements Cloneable {

    /**
     * Constructor creating vector shift
     */
    public ElectronBunch() {
        shift = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0});
    }

    @Override
    public Object clone() throws CloneNotSupportedException {
        Object tm = super.clone();
        ((ElectronBunch) tm).setShift(new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 0.0}));
        ((ElectronBunch) tm).getShift().set(0, this.getShift().get(0));
        ((ElectronBunch) tm).getShift().set(1, this.getShift().get(1));
        ((ElectronBunch) tm).getShift().set(2, this.getShift().get(2));
        return tm;
    }

    /**
     * sets electron's gamma parameter
     *
     * @param gamma electron's gamma
     */
    public void setGamma(double gamma) {
        this.gamma = gamma;
    }

    /**
     * Returning gamma
     *
     * @return gamma
     */
    public double getGamma() {
        return gamma;
    }

    /**
     * @return the number
     */
    public double getNumber() {
        return number;
    }

    /**
     * @param number the number to set
     */
    public void setNumber(double number) {
        this.number = number;
    }

    /**
     * @return the rms relative electron bunch energy spread
     */
    public double getDelgamma() {
        return delgamma;
    }

    /**
     * @param delgamma the rms relative electron bunch energy spread to set
     */
    public void setDelgamma(double delgamma) {
        this.delgamma = delgamma;
    }

    /**
     * @return the length
     */
    public double getLength() {
        return length;
    }

    /**
     * @param length the length to set
     */
    public void setLength(double length) {
        this.length = length;
    }

    /**
     * @return returning the emittance in the x direction
     */
    public double getEpsx() {
        return epsx;
    }

    /**
     * @param epsx setting the emittance in the x direction
     */
    public void setEpsx(double epsx) {
        this.epsx = epsx;
    }

    /**
     * @return returning the emittance in the y direction
     */
    public double getEpsy() {
        return epsy;
    }

    /**
     * @param epsy setting the emittance in the y direction
     */
    public void setEpsy(double epsy) {
        this.epsy = epsy;
    }

    /**
     * @return the betax
     */
    public double getBetax() {
        return betax;
    }

    /**
     * @param betax the betax to set
     */
    public void setBetax(double betax) {
        this.betax = betax;
    }

    /**
     * @return the betay
     */
    public double getBetay() {
        return betay;
    }

    /**
     * @param betay the betay to set
     */
    public void setBetay(double betay) {
        this.betay = betay;
    }

    /**
     * @return the shift
     */
    public SimpleMatrix getShift() {
        return shift;
    }

    /**
     * @param shift the shift to set
     */
    public void setShift(SimpleMatrix shift) {
        this.shift = shift;
    }

    /**
     * Returning the width of the electron bunch in x direction. The width is
     * the 1/e density radius (&#8730;2&middot;&sigma;, where &sigma; is the
     * rms), so the density is exp(-x&#178;/w&#178;).
     *
     * @param z coordinate z
     * @return width in the x direction
     */
    public double getxWidth(double z) {
        return Math.sqrt(2 * (getBetax() + z * z / getBetax()) * getEpsx() / getGamma());
    }

    /**
     * Setting the width of the electron bunch in x direction
     *
     * @param w width
     */
    public void setxWidth(double w) {
        setBetax(w * w / getEpsx() * getGamma() / 2);
    }

    /**
     * Returning the width squared of the electron bunch in x direction. The
     * width is the 1/e density radius (&#8730;2&middot;&sigma;), so this is
     * 2&middot;&sigma;&#178; = 2(&beta; + z&#178;/&beta;)&middot;&epsilon;/&gamma;.
     *
     * @param z coordinate z
     * @return width in the x direction squared
     */
    public double getxWidth2(double z) {
        return 2 * (getBetax() + z * z / getBetax()) * getEpsx() / getGamma();
    }

    /**
     * Returning the velocity spread of the electron bunch in x direction. The
     * spread is the 1/e width (&#8730;2&middot;&sigma;<sub>&theta;</sub>).
     *
     * @return velocity spread in the x direction
     */
    public double getXSpread() {
        return Math.sqrt(2 * getEpsx() / getGamma() / getBetax());
    }

    /**
     * Returning the width of the electron bunch in y direction. The width is
     * the 1/e density radius (&#8730;2&middot;&sigma;).
     *
     * @param z coordinate z
     * @return width in the y direction
     */
    public double getyWidth(double z) {
        return Math.sqrt(2 * (getBetay() + z * z / getBetay()) * getEpsy() / getGamma());
    }

    /**
     * Setting the width of the electron bunch in y direction
     *
     * @param w width
     */
    public void setyWidth(double w) {
        setBetay(w * w / getEpsy() * getGamma() / 2);
    }

    /**
     * Returning the width squared of the electron bunch in y direction. The
     * width is the 1/e density radius (&#8730;2&middot;&sigma;).
     *
     * @param z coordinate z
     * @return width in the y direction squared
     */
    public double getyWidth2(double z) {
        return 2 * (getBetay() + z * z / getBetay()) * getEpsy() / getGamma();
    }

    /**
     * Returning the velocity spread of the electron bunch in y direction. The
     * spread is the 1/e width (&#8730;2&middot;&sigma;<sub>&theta;</sub>).
     *
     * @return velocity spread in the y direction
     */
    public double getYSpread() {
        return Math.sqrt(2 * getEpsy() / getGamma() / getBetay());
    }

    /**
     * Returning the average width of the electron bunch
     *
     * @param z coordinate z
     * @return average width
     */
    public double getWidth(double z) {
        return Math.sqrt(getxWidth(z) * getyWidth(z));
    }

    /**
     * Returning the average velocity spread of the electron bunch
     *
     * @return average velocity spread
     */
    public double getSpread() {
        return Math.sqrt(getXSpread() * getYSpread());
    }
    
     /**
     * The angular distribution of electrons in the bunch in x direction
     *
     * @param thetax
     * @return
     */
    public double angleXDistribution(double thetax) {
        double dpx = getXSpread();
        return Math.exp(-Math.pow(thetax / dpx, 2))/ dpx / Math.sqrt(Math.PI);
    }
    
     /**
     * The angular distribution of electrons in the bunch in y direction
     *
     * @param thetay
     * @return
     */
    public double angleYDistribution(double thetay) {
        double dpy = getYSpread();
        return Math.exp(-Math.pow(thetay / dpy, 2))/ dpy / Math.sqrt(Math.PI);
    }

    /**
     * The angular distribution of electrons in the bunch
     *
     * @param thetax
     * @param thetay
     * @return
     */
    public double angleDistribution(double thetax, double thetay) {
        double dpx = getXSpread();
        double dpy = getYSpread();
        return Math.exp(-Math.pow(thetax / dpx, 2) - Math.pow(thetay / dpy, 2))
                / dpx / dpy / Math.PI;
    }

    /**
     * Mean electron bunch gamma
     */
    private double gamma = 50 / MC2;

    /**
     * Number of electrons in the bunch
     */
    private double number = 0.2 / E * 1e-9;

    /**
     * rms relative electron bunch energy spread (&sigma;<sub>&gamma;</sub>/&gamma;).
     * The Gaussian in gamma is exp(-((gamma-gamma0)/(sqrt(2)&middot;delgamma&middot;gamma0))^2).
     */
    private double delgamma = 1.25e-3;

    /**
     * Electron bunch semi-length, m
     */
    private double length = 0.0015;

    /**
     * Electron transversal bunch emittance in x direction (rms, normalized),
     * m*rad
     */
    private double epsx = 5e-7;

    /**
     * Electron transversal bunch emittance in y direction (rms, normalized),
     * m*rad
     */
    private double epsy = 5e-7;

    /**
     * Electron bunch beta function in x direction, m
     */
    private double betax = 0.02;

    /**
     * Electron bunch beta function in y direction, m
     */
    private double betay = 0.02;

    /**
     * Electron bunch shift relative to the laser pulse, m
     */
    private SimpleMatrix shift;

    /**
     * The charge of electron, C (CODATA 2019 exact value)
     */
    public static final double E = 1.602176634e-19;
    
    /**
     * The mass of electron in MeV
     */
    public static final double MC2=0.5109989461;

}
