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
package thomsonsourcegui;

import electronbunch.GaussianElectronBunch;
import laserpulse.GaussianLaserPulse;
import thomsonsource.AbstractThomsonSource;
import thomsonsource.DaemonThreads;
import thomsonsource.LinearThomsonSource;
import thomsonsource.NonLinearThomsonSource;
import java.awt.Dimension;
import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.text.DecimalFormat;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Optional;
import java.util.Properties;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.Function;
import java.util.logging.Level;
import java.util.logging.Logger;
import com.lpi.shadowfileconverter.RayFile;
import com.lpi.shadowfileconverter.RayFiles;
import com.lpi.shadowfileconverter.RayFormat;
import javafx.application.Application;
import javafx.application.Platform;
import javafx.concurrent.Task;
import javafx.fxml.FXML;
import javafx.fxml.FXMLLoader;
import javafx.geometry.Insets;
import javafx.scene.Scene;
import javafx.scene.control.Alert;
import javafx.scene.control.Button;
import javafx.scene.control.ButtonType;
import javafx.scene.control.CheckBox;
import javafx.scene.control.CheckMenuItem;
import javafx.scene.control.ComboBox;
import javafx.scene.control.Dialog;
import javafx.scene.control.Hyperlink;
import javafx.scene.control.Label;
import javafx.scene.control.ProgressBar;
import javafx.scene.control.Separator;
import javafx.scene.control.Slider;
import javafx.scene.control.TextField;
import javafx.scene.control.TitledPane;
import javafx.scene.layout.BorderPane;
import javafx.scene.layout.ColumnConstraints;
import javafx.scene.layout.GridPane;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Priority;
import javafx.scene.layout.Region;
import javafx.scene.layout.VBox;
import javafx.stage.FileChooser;
import javafx.stage.Stage;
import javax.swing.JOptionPane;
import javax.swing.JScrollPane;
import javax.swing.JTextPane;
import org.ejml.simple.SimpleMatrix;
import org.jfree.chart.JFreeChart;
import org.jfree.chart.fx.ChartViewer;

/**
 * JavaFX user interface for the Thomson-source application.
 *
 * @author Ruslan Feshchenko
 * @version 3.0
 */
public class ThomsonFX extends Application {

    // Physics objects
    private final GaussianElectronBunch ebunch = new GaussianElectronBunch();
    private final GaussianLaserPulse lpulse = new GaussianLaserPulse();
    private final NonLinearThomsonSource tsource = new NonLinearThomsonSource(lpulse, ebunch, 1);
    private final LinearThomsonSource tsourcelinear = new LinearThomsonSource(lpulse, ebunch);
    private NonLinearThomsonSource tsourceRayClone;

    // Display parameters
    private int xsize = 300, ysize = 200, sliderposition = 50;
    private double xstep = 20.0 / 300, ystep = 20.0 / 200, estep = 2000 / 300, hoffset = 0;
    private int orderofmagnitude = 10;
    private double normfactor = Math.pow(10, -15 - 10);

    // Chart data
    private final ColorChartParam fluxdata = new ColorChartParam() {
        @Override
        public double func(double thetax, double thetay) {
            SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0});
            SimpleMatrix n = new SimpleMatrix(3, 1, true, new double[]{thetax * 1e-3, thetay * 1e-3, 1.0});
            n = n.divide(n.normF());
            return 1e-6 * 1e-7 * tsource.directionFlux(n, v);
        }
    };
    private final ColorChartParam fluxcrossdata = new ColorChartParam() {
        @Override
        public double func(double e, double theta) {
            SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0});
            SimpleMatrix n = new SimpleMatrix(3, 1, true, new double[]{hoffset * 1e-3, theta * 1e-3, 1.0});
            n = n.divide(n.normF());
            try {
                return 1e-9 * 1e-7 * tsource.getGeometricFactor() * tsource.directionFrequencyFlux(n, v, null, e * GaussianElectronBunch.E);
            } catch (InterruptedException ex) {
                Thread.currentThread().interrupt();
                return 0;
            }
        }
    };
    private final ColorChartParam xenergydata = new ColorChartParam() {
        @Override
        public double func(double thetax, double thetay) {
            SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0.0, 0.0, 1.0});
            SimpleMatrix n = new SimpleMatrix(3, 1, true, new double[]{thetax * 1e-3, thetay * 1e-3, 1.0});
            n = n.divide(n.normF());
            return tsource.directionEnergy(n, v) / GaussianElectronBunch.E * 1e-3;
        }
    };
    private final LinearChartParam xenergycrossdata = new LinearChartParam();

    // Main-window numeric fields
    @FXML private TextField energyField;
    @FXML private TextField chargeField;
    @FXML private TextField spreadField;
    @FXML private TextField elengthField;
    @FXML private TextField eemitxField;
    @FXML private TextField ebetaxField;
    @FXML private TextField eemityField;
    @FXML private TextField ebetayField;
    @FXML private TextField phenergyField;
    @FXML private TextField pulseenergyField;
    @FXML private TextField pulselengthField;
    @FXML private TextField pulserelField;
    @FXML private TextField pulsefreqField;
    @FXML private TextField pulsedelayField;
    @FXML private TextField eshiftxField;
    @FXML private TextField eshiftyField;
    @FXML private TextField eshiftzField;
    @FXML private TextField pulseangleField;

    // Chart viewers and controls
    @FXML private ChartViewer fluxViewer;
    @FXML private ChartViewer fluxCrossViewer;
    @FXML private ChartViewer energyViewer;
    @FXML private ChartViewer energyCrossViewer;
    @FXML private ChartViewer fluxColorBar;
    @FXML private ChartViewer fluxCrossColorBar;
    @FXML private ChartViewer energyColorBar;
    @FXML private Slider pickupSlider;
    @FXML private Label totalFluxLabel;
    @FXML private Label totalFluxAngleLabel;
    @FXML private Label energyTitle;
    @FXML private ProgressBar mainProgressBar;
    @FXML private Button startButton;
    @FXML private CheckMenuItem spreadCheckItem;
    @FXML private CheckMenuItem monteCarloCheckItem;
    private Task<Void> mainTask;
    private Task<Void> crossSectionTask;

    // Ray generation state
    private int numberOfRays = 1000;
    private double rayXAnglerange = 0.0005;
    private double rayYAnglerange = 0.0005;
    private double rayMinEnergy = 25e3 * GaussianElectronBunch.E;
    private double rayMaxEnergy = 35e3 * GaussianElectronBunch.E;
    private File bFile = null;
    private boolean rayWorking = false;
    private RayFormat rayFormat = RayFormat.SHADOW3_BINARY;
    private Task<Void> rayTask;
    private Stage primaryStage;
    // Open calculation-box windows, closed together with the main window.
    private final List<CalcBox> calcBoxes = new ArrayList<>();
    // Other secondary windows (the ray-generation box), also closed on exit.
    private final List<Stage> extraWindows = new ArrayList<>();
    // Scenes that receive the light/dark theme (main window + calculation boxes).
    private final List<Scene> openScenes = new ArrayList<>();
    private static final String DARK_THEME_CSS = "/fxml/dark-theme.css";
    private boolean darkTheme = false;

    /** Application name, used in window titles. */
    private static final String APP_NAME = "TSourceNXE";

    private final String[] paramNames = new String[]{"Electron_energy_MeV", "Electron_bunch_charge_nQ",
        "Electron_bunch_relative_energy_spread_%", "Electron_bunch_length_ps",
        "X-emittance_mm*mrad", "Y-emittance_mm*mrad", "Beta-x_function_mm", "Beta-y_function_mm", "Photon_energy_eV",
        "Pulse_energy_mJ", "Laser_pulse_length_ps", "Rayleigh_length_mm",
        "Pulse_frequency_MHz", "Delay_ps", "X-shift_mm",
        "Y-shift_mm", "Z-shift_mm", "Laser-electron_angle_mrad"};

    public ThomsonFX() {
        tsource.setPolarization(new double[]{0, 0, 0});
    }

    @Override
    public void start(Stage stage) {
        primaryStage = stage;
        stage.setTitle("TSourceNXE");
        stage.setMinWidth(750);
        // Close any open calculation-box and secondary windows when the main
        // window closes. Iterate over snapshots: each window's onHidden handler
        // removes it from the list, which would otherwise cause a
        // ConcurrentModificationException and leave orphaned windows behind.
        stage.setOnCloseRequest(e -> {
            for (CalcBox box : new ArrayList<>(calcBoxes)) {
                box.stage.close();
            }
            for (Stage win : new ArrayList<>(extraWindows)) {
                win.close();
            }
        });
        try {
            FXMLLoader loader = new FXMLLoader(ThomsonFX.class.getResource("/fxml/main.fxml"));
            loader.setController(this);
            BorderPane root = loader.load();
            Scene scene = new Scene(root);
            openScenes.add(scene);
            stage.setScene(scene);
            stage.show();
        } catch (IOException ex) {
            Logger.getLogger(ThomsonFX.class.getName()).log(Level.SEVERE, "Unable to load the main window layout", ex);
        }
    }

    /**
     * Called by the JavaFX runtime when the application is shutting down
     * (window closed or {@code Platform.exit()}). Cancels every in-flight
     * background computation so the worker threads stop promptly.
     */
    @Override
    public void stop() {
        if (mainTask != null && mainTask.isRunning()) {
            mainTask.cancel(true);
        }
        if (crossSectionTask != null && crossSectionTask.isRunning()) {
            crossSectionTask.cancel(true);
        }
        if (rayTask != null && rayTask.isRunning()) {
            rayTask.cancel(true);
        }
        for (CalcBox box : new ArrayList<>(calcBoxes)) {
            box.cancel();
        }
    }

    /**
     * Invoked by the FXML loader after the {@code @FXML} fields are injected.
     * Applies the numeric input filters and wires up the controls that cannot
     * be expressed declaratively.
     */
    @FXML
    private void initialize() {
        NumericField.configure(energyField, 50);
        NumericField.configure(chargeField, 0.2);
        NumericField.configure(spreadField, 0.125);
        NumericField.configure(elengthField, 10);
        NumericField.configure(eemitxField, 0.5);
        NumericField.configure(ebetaxField, 20);
        NumericField.configure(eemityField, 0.5);
        NumericField.configure(ebetayField, 20);
        NumericField.configure(phenergyField, 1.204);
        NumericField.configure(pulseenergyField, 100);
        NumericField.configure(pulselengthField, 10);
        NumericField.configure(pulserelField, 0.35);
        NumericField.configure(pulsefreqField, 1000);
        NumericField.configure(pulsedelayField, 0);
        NumericField.configure(eshiftxField, 0);
        NumericField.configure(eshiftyField, 0);
        NumericField.configure(eshiftzField, 0);
        NumericField.configure(pulseangleField, 52);

        mainProgressBar.setMaxWidth(Double.MAX_VALUE);

        // Keep the physics state in sync with the initial menu check boxes.
        tsource.seteSpread(spreadCheckItem.isSelected());
        tsource.setMonteCarlo(monteCarloCheckItem.isSelected());

        pickupSlider.valueProperty().addListener((obs, oldV, newV) -> {
            sliderposition = newV.intValue();
            if (!pickupSlider.isValueChanging()) {
                recomputeCrossSection();
            }
        });
        // The value property no longer fires when the user releases the thumb,
        // so trigger the recompute from the value-changing property instead.
        pickupSlider.valueChangingProperty().addListener((obs, wasChanging, isChanging) -> {
            if (!isChanging) {
                recomputeCrossSection();
            }
        });
    }

    @FXML
    private void exit() {
        Platform.exit();
    }

    @FXML
    private void openBrilliance() {
        openCalcBox(CalcKind.BRILLIANCE);
    }

    @FXML
    private void openBrillianceNonLinear() {
        openCalcBox(CalcKind.BRILLIANCE_NONLINEAR);
    }

    @FXML
    private void openGeometricFactor() {
        openCalcBox(CalcKind.GEOMETRIC_FACTOR);
    }

    @FXML
    private void openPolarization() {
        openCalcBox(CalcKind.POLARIZATION);
    }

    @FXML
    private void openPolarizationNonLinear() {
        openCalcBox(CalcKind.POLARIZATION_NONLINEAR);
    }

    @FXML
    private void onSpreadChanged() {
        tsource.seteSpread(spreadCheckItem.isSelected());
    }

    @FXML
    private void onMonteCarloChanged() {
        tsource.setMonteCarlo(monteCarloCheckItem.isSelected());
    }

    @FXML
    private void onLightTheme() {
        setTheme(false);
    }

    @FXML
    private void onDarkTheme() {
        setTheme(true);
    }

    /**
     * Applies the chosen light or dark colour scheme to all open windows and
     * re-draws the charts with the matching colours.
     *
     * @param dark {@code true} for the dark theme
     */
    private void setTheme(boolean dark) {
        darkTheme = dark;
        ChartUtils.setDarkTheme(dark);
        applyThemeToAll();
        refreshCharts();
    }

    private void applyTheme(Scene scene) {
        if (darkTheme) {
            if (!scene.getStylesheets().contains(DARK_THEME_CSS)) {
                scene.getStylesheets().add(DARK_THEME_CSS);
            }
        } else {
            scene.getStylesheets().remove(DARK_THEME_CSS);
        }
    }

    private void applyThemeToAll() {
        for (Scene scene : openScenes) {
            applyTheme(scene);
        }
    }

    /**
     * Re-draws the charts (which are rendered with AWT colours rather than CSS)
     * so they follow the selected theme. Only re-uses already-computed data.
     */
    private void refreshCharts() {
        if (xenergydata.getudata() != null) {
            refreshFluxCharts();
            refreshEnergyCharts();
        }
        for (CalcBox box : calcBoxes) {
            box.retheme();
        }
    }

    @FXML
    private void toggleComputation() {
        if ("Start".equals(startButton.getText())) {
            startButton.setText("Stop");
            pickupSlider.setDisable(true);
            applyParameters();
            computeMaps();
        } else if (mainTask != null) {
            mainTask.cancel(true);
        }
    }

    private void finishMainTask() {
        startButton.setText("Start");
        pickupSlider.setDisable(false);
        mainTask = null;
    }

    private void applyParameters() {
        ebunch.setGamma(NumericField.read(energyField, 0, 3000, 50) / GaussianElectronBunch.mc2);
        ebunch.setNumber(NumericField.read(chargeField, 0, 10, 0.2) / GaussianElectronBunch.E * 1e-9);
        ebunch.setDelgamma(NumericField.read(spreadField, 0.0001, 2, 0.125) / 100);
        ebunch.setLength(NumericField.read(elengthField, 0, 1000, 10) * 3e-4 / 2);
        ebunch.setEpsx(NumericField.read(eemitxField, 0.01, 1000, 0.5) * 1e-6);
        ebunch.setBetax(NumericField.read(ebetaxField, 0.1, 100000, 20) * 1e-3);
        ebunch.setEpsy(NumericField.read(eemityField, 0.01, 1000, 0.5) * 1e-6);
        ebunch.setBetay(NumericField.read(ebetayField, 0.1, 100000, 20) * 1e-3);
        lpulse.setPhotonEnergy(NumericField.read(phenergyField, 0, 10, 1.204) * GaussianElectronBunch.E);
        lpulse.setPulseEnergy(NumericField.read(pulseenergyField, 0, 100000, 100) * 1e-3);
        lpulse.setLength(NumericField.read(pulselengthField, 0, 1000, 10) * 3e-4 / 2);
        lpulse.setRlength(NumericField.read(pulserelField, 0.01, 1000, 0.35) * 1e-3);
        lpulse.setFq(NumericField.read(pulsefreqField, 0, 100000000, 1000));
        lpulse.setDelay(NumericField.read(pulsedelayField, 0, 1000, 0) * 3e-4);
        ebunch.getShift().set(0, NumericField.read(eshiftxField, 0, 10, 0) * 1e-3);
        ebunch.getShift().set(1, NumericField.read(eshiftyField, 0, 10, 0) * 1e-3);
        ebunch.getShift().set(2, NumericField.read(eshiftzField, 0, 1000, 0) * 1e-3);
        double angle = NumericField.read(pulseangleField, 0, 300, 52) * 1e-3;
        lpulse.getDirection().set(2, Math.cos(angle));
        lpulse.getDirection().set(1, Math.sin(angle));
        // The non-linear saturating intensity depends on the photon energy, and
        // the linear source must stay in sync with the shared bunch/pulse.
        tsource.setsIntensity();
        tsource.calculateLinearTotalFlux();
        tsourcelinear.calculateLinearTotalFlux();
    }

    private void computeMaps() {
        mainTask = new Task<Void>() {
            @Override
            protected Void call() throws Exception {
                tsource.calculateLinearTotalFlux();
                tsource.calculateGeometricFactor();
                fluxdata.setup(xsize, ysize, xstep, ystep, 0, 0);
                updateProgress(1, 4);
                xenergydata.setup(xsize, ysize, xstep, ystep, 0, 0);
                updateProgress(2, 4);
                fluxcrossdata.setup(xsize, ysize, estep, ystep, xenergydata.func(hoffset, 0.0) * 1e3, 0.0);
                updateProgress(3, 4);
                xenergycrossdata.setup(xenergydata.getudata(),
                        (int) (xenergydata.getxsize() - 1) * sliderposition / 100,
                        false, ysize, ystep, -ystep * ysize / 2);
                updateProgress(4, 4);
                return null;
            }
        };
        mainProgressBar.progressProperty().bind(mainTask.progressProperty());
        mainTask.setOnSucceeded(e -> {
            refreshFluxCharts();
            refreshEnergyCharts();
            totalFluxLabel.setText("Total flux: "
                    + new DecimalFormat("##.#####").format(tsource.getLinearTotalFlux() * tsource.getGeometricFactor() * 1e-10)
                    + "\u00B710\u00B9\u2070\u00B7ph\u00B7s\u207B\u00B9");
            totalFluxAngleLabel.setText("Within limits: "
                    + new DecimalFormat("##.#####").format(tsource.calculateAngleLinearTotalFlux(Math.max(xsize * xstep, ysize * ystep) * 1e-3 / 2) * 1e-10)
                    + "\u00B710\u00B9\u2070\u00B7ph\u00B7s\u207B\u00B9");
            finishMainTask();
        });
        mainTask.setOnCancelled(e -> finishMainTask());
        mainTask.setOnFailed(e -> finishMainTask());
        DaemonThreads.start(mainTask);
    }

    private void refreshFluxCharts() {
        fluxViewer.setChart(ChartUtils.createChart(ChartUtils.createDataset(fluxdata, true, sliderposition), fluxdata,
                "theta_x, mrad", "theta_y, mrad"));
        fluxColorBar.setChart(ChartUtils.createColorBar(fluxdata, "mrad\u207B\u00B2\u00B7s\u207B\u00B9\u00B710\u2077"));
        fluxCrossViewer.setChart(ChartUtils.createChart(ChartUtils.createDataset(fluxcrossdata, false, 0), fluxcrossdata,
                "X-ray energy, eV", "theta_y, mrad"));
        fluxCrossColorBar.setChart(ChartUtils.createColorBar(fluxcrossdata, "mrad\u207B\u00B2\u00B7s\u207B\u00B9\u00B70.1%\u00B710\u2077"));
    }

    private void refreshEnergyCharts() {
        energyViewer.setChart(ChartUtils.createChart(ChartUtils.createDataset(xenergydata, false, 0), xenergydata,
                "theta_x, mrad", "theta_y, mrad"));
        energyColorBar.setChart(ChartUtils.createColorBar(xenergydata, "keV"));
        energyCrossViewer.setChart(ChartUtils.createLineChart(
                ChartUtils.createLineDataset(xenergycrossdata, new String[]{"Energy cross section"}),
                "theta_y, mrad", "Energy, keV"));
        energyTitle.setText("X-ray photon energy. Max: "
                + new DecimalFormat("######.##").format(xenergydata.getumax()) + " keV");
    }

    private void recomputeCrossSection() {
        if (xenergydata.getudata() == null) {
            return;
        }
        if (crossSectionTask != null && crossSectionTask.isRunning()) {
            crossSectionTask.cancel(true);
        }
        hoffset = xsize * xstep * (sliderposition - 50) / 100;
        crossSectionTask = new Task<Void>() {
            @Override
            protected Void call() throws Exception {
                fluxcrossdata.setup(xsize, ysize, estep, ystep, xenergydata.func(hoffset, 0.0) * 1e3, 0.0);
                xenergycrossdata.setup(xenergydata.getudata(),
                        (int) (xenergydata.getxsize() - 1) * sliderposition / 100,
                        false, ysize, ystep, -ystep * ysize / 2);
                return null;
            }
        };
        crossSectionTask.setOnSucceeded(e -> {
            fluxCrossViewer.setChart(ChartUtils.createChart(ChartUtils.createDataset(fluxcrossdata, false, 0), fluxcrossdata,
                    "X-ray energy, eV", "theta_y, mrad"));
            fluxCrossColorBar.setChart(ChartUtils.createColorBar(fluxcrossdata, "mrad\u207B\u00B2\u00B7s\u207B\u00B9\u00B70.1%\u00B710\u2077"));
            energyCrossViewer.setChart(ChartUtils.createLineChart(
                    ChartUtils.createLineDataset(xenergycrossdata, new String[]{"Energy cross section"}),
                    "theta_y, mrad", "Energy, keV"));
        });
        DaemonThreads.start(crossSectionTask);
    }

    // ---- Calculation boxes ----

    private enum CalcKind { BRILLIANCE, BRILLIANCE_NONLINEAR, GEOMETRIC_FACTOR, POLARIZATION, POLARIZATION_NONLINEAR }

    /** Whether the box uses the non-linear source (and an order number). */
    private static boolean isNonLinear(CalcKind kind) {
        return kind == CalcKind.BRILLIANCE_NONLINEAR || kind == CalcKind.POLARIZATION_NONLINEAR;
    }

    private void openCalcBox(CalcKind kind) {
        Stage box = new Stage();
        box.setTitle(calcBoxTitle(switch (kind) {
            case BRILLIANCE -> "Linear brilliance box";
            case BRILLIANCE_NONLINEAR -> "Non-linear brilliance box";
            case GEOMETRIC_FACTOR -> "Total flux box";
            case POLARIZATION -> "Linear polarization box";
            default -> "Non-linear polarization box";
        }));
        box.setMinWidth(800);
        box.setMinHeight(500);
        CalcBox calc = new CalcBox(kind, box);
        Scene scene = new Scene(calc.build());
        box.setScene(scene);
        applyTheme(scene);
        calcBoxes.add(calc);
        openScenes.add(scene);
        box.setOnHidden(e -> {
            calcBoxes.remove(calc);
            openScenes.remove(scene);
            // Stop any in-progress calculation when the box is closed.
            calc.cancel();
        });
        box.show();
    }

    /**
     * Builds a calculation-box window title by appending the application name.
     *
     * @param name the box name (e.g. "Brilliance box")
     * @return the full window title
     */
    private static String calcBoxTitle(String name) {
        return name + ": " + APP_NAME;
    }

    /**
     * A single calculation box (brilliance / geometric factor / polarization).
     */
    private final class CalcBox {
        private final CalcKind kind;
        private final Stage stage;
        private final ComboBox<String> paramBox = new ComboBox<>();
        private final TextField minField = new TextField("0");
        private final TextField maxField = new TextField("100");
        private final CheckBox spreadCheck = new CheckBox("Spread");
        private final TextField angleField = NumericField.create(0, 0, 100);
        private final TextField azimuthField = NumericField.create(0, 0, 360);
        private final TextField energyField = NumericField.create(46, 0, 100000);
        private final TextField orderNumberField = NumericField.create(1, 1, 10);
        private final Label orderNumberUnit = new Label("");
        private final ComboBox<String> gfModeBox = new ComboBox<>();
        private final Label minUnit = new Label();
        private final Label maxUnit = new Label();
        private final Label angleUnit = new Label("mrad");
        private final Label azimuthUnit = new Label("deg");
        private final Label energyUnit = new Label("keV");
        private final Button calcButton = new Button("Calculate");
        private final Button saveButton = new Button("Save");
        private final ProgressBar progress = new ProgressBar(0);
        private final ChartViewer viewer;
        private final LinearChartParam chartParam = new LinearChartParam();
        private TitledPane graphPane;
        private AbstractThomsonSource clone;
        private Task<Void> worker;

        private final String[] labels;
        private final String[] shortLabels;
        private final String[] units;
        private final double[] conversion;
        private final String[] minValues;
        private final String[] maxValues;

        CalcBox(CalcKind kind, Stage stage) {
            this.kind = kind;
            this.stage = stage;
            if (kind == CalcKind.BRILLIANCE || kind == CalcKind.BRILLIANCE_NONLINEAR) {
                shortLabels = new String[]{"Laser-electron angle", "Delay", "Z-shift", "Beta function", "Emittance",
                    "X-emittance", "Y-emittance", "Rayleigh length", "Waist semi-width", "Energy spread",
                    "X-ray energy", "Observation angle"};
                labels = new String[]{"Laser-electron angle, mrad", "Delay, ps", "Z-shift, mm", "beta, mm",
                    "eps, mm mrad", "X-eps, mm mrad", "Y-eps, mm mrad", "Reyleigh length, mm", "Waist semi-width, \u03BCm",
                    "\u03C3\u03B3/\u03B3", "X-ray energy, keV", "Observation angle, mrad"};
                units = new String[]{"mrad", "ps", "mm", "mm", "mm mrad", "mm mrad", "mm mrad", "mm",
                    "\u03BCm", "", "keV", "mrad"};
                conversion = new double[]{1e-3, 3e-4, 1e-3, 1e-3, 1e-6, 1e-6, 1e-6, 1e-3, 1e-6, 0.01, GaussianElectronBunch.E * 1e3, 1e-3};
                minValues = new String[]{"0", "0", "0", "10", "0.5", "0.5", "0.5", "0.3", "5", "0.1", "0", "0"};
                maxValues = new String[]{"50", "100", "10", "50", "5", "5", "5", "3", "50", "1", "100", "5"};
            } else if (kind == CalcKind.GEOMETRIC_FACTOR) {
                shortLabels = new String[]{"Laser-electron angle", "Delay", "Z-shift", "Beta function", "Emittance",
                    "Rayleigh length", "Waist semi-width"};
                labels = new String[]{"Angle, mrad", "Delay, ps", "Z-shift, mm", "beta, mm", "eps, mm mrad",
                    "Reyleigh length, mm", "Waist semi-width, \u03BCm"};
                units = new String[]{"mrad", "ps", "mm", "mm", "mm mrad", "mm", "\u03BCm"};
                conversion = new double[]{1e-3, 3e-4, 1e-3, 1e-3, 1e-6, 1e-3, 1e-6};
                minValues = new String[]{"0", "0", "0", "10", "0.5", "0.3", "5"};
                maxValues = new String[]{"50", "100", "10", "50", "5", "3", "50"};
            } else {
                shortLabels = new String[]{"Laser-electron angle", "Delay", "Z-shift", "Beta function", "Emittance",
                    "X-emittance", "Y-emittance", "Rayleigh length", "Waist semi-width", "Energy spread",
                    "X-ray energy", "Observation angle"};
                labels = new String[]{"Laser-electron angle, mrad", "Delay, ps", "Z-shift, mm", "beta, mm",
                    "eps, mm mrad", "X-eps, mm mrad", "Y-eps, mm mrad", "Reyleigh length, mm", "Waist semi-width, \u03BCm",
                    "\u03C3\u03B3/\u03B3", "X-ray energy, keV", "Observation angle, mrad"};
                units = new String[]{"mrad", "ps", "mm", "mm", "mm mrad", "mm mrad", "mm mrad", "mm",
                    "\u03BCm", "", "keV", "mrad"};
                conversion = new double[]{1e-3, 3e-4, 1e-3, 1e-3, 1e-6, 1e-6, 1e-6, 1e-3, 1e-6, 0.01, GaussianElectronBunch.E * 1e3, 1e-3};
                minValues = new String[]{"0", "0", "0", "10", "0.5", "0.5", "0.5", "0.3", "5", "0.1", "0", "0"};
                maxValues = new String[]{"50", "100", "10", "50", "5", "5", "5", "3", "50", "1", "100", "5"};
            }
            this.viewer = new ChartViewer();
            // The ChartViewer's preferred size is 0 by default, so give it a
            // non-zero size so the TitledPane allocates room for the chart.
            viewer.setMinSize(200, 200);
            viewer.setPrefSize(500, 300);
            viewer.setMaxSize(Double.MAX_VALUE, Double.MAX_VALUE);
            paramBox.getItems().addAll(shortLabels);
            paramBox.setPrefWidth(320);
            if (kind == CalcKind.GEOMETRIC_FACTOR) {
                gfModeBox.getItems().addAll("Total flux", "Geometric factor");
                gfModeBox.getSelectionModel().select(0);
                gfModeBox.setOnAction(e -> updateGfMode());
            }
            int defaultIndex = kind == CalcKind.GEOMETRIC_FACTOR ? 0 : 10;
            paramBox.getSelectionModel().select(defaultIndex);
            applyParameterSelection(defaultIndex);
            paramBox.setOnAction(e -> applyParameterSelection(paramBox.getSelectionModel().getSelectedIndex()));
        }

        /**
         * Updates the min/max value fields, their unit labels and the enabled
         * state of the angle/energy fields when the selected parameter changes.
         *
         * @param index the newly selected parameter index
         */
        private void applyParameterSelection(int index) {
            minUnit.setText(units[index]);
            maxUnit.setText(units[index]);
            minField.setText(minValues[index]);
            maxField.setText(maxValues[index]);
            if (kind != CalcKind.GEOMETRIC_FACTOR) {
                switch (index) {
                    case 10 -> {
                        angleField.setDisable(false);
                        energyField.setDisable(true);
                    }
                    case 11 -> {
                        angleField.setDisable(true);
                        energyField.setDisable(false);
                    }
                    default -> {
                        angleField.setDisable(false);
                        energyField.setDisable(false);
                    }
                }
            }
        }

        /**
         * Updates the window and graph titles when the geometric-factor mode
         * (total flux vs geometric factor) changes.
         */
        private void updateGfMode() {
            boolean gf = gfModeBox.getSelectionModel().getSelectedIndex() == 1;
            stage.setTitle(calcBoxTitle(gf ? "Geometric factor box" : "Total flux box"));
            graphPane.setText(gf ? "Geometric factor" : "Total flux");
        }

        /**
         * Returns the title of the graph panel (the plotted quantity name).
         *
         * @return the graph panel title
         */
        private String graphTitle() {
            return switch (kind) {
                case BRILLIANCE, BRILLIANCE_NONLINEAR -> "Spectral brilliance";
                case GEOMETRIC_FACTOR ->
                    gfModeBox.getSelectionModel().getSelectedIndex() == 1 ? "Geometric factor" : "Total flux";
                default -> "Polarization parameters";
            };
        }

        private String[] keys() {
            if (kind == CalcKind.GEOMETRIC_FACTOR) {
                return gfModeBox.getSelectionModel().getSelectedIndex() == 1
                        ? new String[]{"Geometric factor", "Approximate geometric factor"}
                        : new String[]{"Total flux", "Approximate total flux"};
            } else if (kind == CalcKind.POLARIZATION || kind == CalcKind.POLARIZATION_NONLINEAR) {
                return new String[]{"\u03BE1", "\u03BE2", "\u03BE3", "polarization degree"};
            }
            return new String[]{"Spectral brilliance"};
        }

        private String rangeLabel() {
            return switch (kind) {
                case BRILLIANCE, BRILLIANCE_NONLINEAR ->
                    "mm\u207B\u00B2\u00B7mrad\u207B\u00B2\u00B7s\u207B\u00B9\u00B70.1%\u00B710\u00B9\u2070";
                case GEOMETRIC_FACTOR ->
                    gfModeBox.getSelectionModel().getSelectedIndex() == 1 ? " " : "ph/s\u00B710\u00B9\u00B2";
                default -> "Polarization parameters";
            };
        }

        private BorderPane build() {
            // Parameter panel, laid out like the original Swing dialog: the
            // parameter combo box on the top row (with the Calculate/Save
            // buttons and the angle fields to its right), and the min/max row
            // below it.
            GridPane param = new GridPane();
            param.setHgap(12);
            param.setVgap(8);
            param.setPadding(new Insets(8));

            HBox buttons = new HBox(8, calcButton, saveButton);
            buttons.setMaxWidth(Double.MAX_VALUE);
            calcButton.setMaxWidth(Double.MAX_VALUE);
            saveButton.setMaxWidth(Double.MAX_VALUE);
            HBox.setHgrow(calcButton, Priority.ALWAYS);
            HBox.setHgrow(saveButton, Priority.ALWAYS);
            HBox minMax = new HBox(6, new Label("Min value"), minField, minUnit,
                    new Label("Max value"), maxField, maxUnit);
            if (kind == CalcKind.GEOMETRIC_FACTOR) {
                minMax.getChildren().add(gfModeBox);
            } else {
                minMax.getChildren().add(spreadCheck);
            }

            param.add(paramBox, 0, 0);
            param.add(minMax, 0, 1);
            progress.setMaxWidth(Double.MAX_VALUE);
            // Stack the buttons above the progress bar so they share the same width.
            param.add(new VBox(8, buttons, progress), 1, 0, 1, 2);

            if (kind != CalcKind.GEOMETRIC_FACTOR) {
                GridPane obs = new GridPane();
                obs.setHgap(6);
                obs.setVgap(8);
                obs.add(new Label("Angle"), 0, 0);
                obs.add(angleField, 1, 0);
                obs.add(angleUnit, 2, 0);
                obs.add(new Label("Azimuth"), 3, 0);
                obs.add(azimuthField, 4, 0);
                obs.add(azimuthUnit, 5, 0);
                obs.add(new Label("Energy"), 0, 1);
                obs.add(energyField, 1, 1);
                obs.add(energyUnit, 2, 1);
                if (isNonLinear(kind)) {
                    obs.add(new Label("Order number"), 3, 1);
                    obs.add(orderNumberField, 4, 1);
                    obs.add(orderNumberUnit, 5, 1);
                }
                param.add(obs, 2, 0, 1, 2);
            }

            ColumnConstraints col0 = new ColumnConstraints();
            col0.setHgrow(Priority.ALWAYS);
            ColumnConstraints col1 = new ColumnConstraints();
            col1.setPrefWidth(180);
            param.getColumnConstraints().addAll(col0, col1, new ColumnConstraints());

            TitledPane paramPane = new TitledPane("Plot parameter selection", param);
            paramPane.setCollapsible(false);
            paramPane.setAnimated(false);

            graphPane = new TitledPane(graphTitle(), viewer);
            graphPane.setCollapsible(false);
            graphPane.setAnimated(false);
            // Resize the chart with the window.
            viewer.prefWidthProperty().bind(graphPane.widthProperty());
            viewer.prefHeightProperty().bind(graphPane.heightProperty());

            VBox content = new VBox(8, paramPane, graphPane);
            content.setPadding(new Insets(8));
            VBox.setVgrow(graphPane, Priority.ALWAYS);

            calcButton.setOnAction(e -> run());
            saveButton.setDisable(true);
            saveButton.setOnAction(e -> save());

            BorderPane pane = new BorderPane();
            pane.setCenter(content);
            return pane;
        }

        private void run() {
            if (worker != null && worker.isRunning()) {
                worker.cancel(true);
                return;
            }
            // Apply the current main-window parameter values before cloning,
            // so the calculation reflects the latest edits even if Start has
            // not been clicked since they were changed.
            applyParameters();
            try {
                clone = isNonLinear(kind)
                        ? (NonLinearThomsonSource) tsource.clone()
                        : (LinearThomsonSource) tsourcelinear.clone();
            } catch (CloneNotSupportedException ex) {
                Logger.getLogger(ThomsonFX.class.getName()).log(Level.SEVERE, null, ex);
                return;
            }
            if (isNonLinear(kind)) {
                ((NonLinearThomsonSource) clone).setOrdernumber((int) NumericField.read(orderNumberField, 1, 10, 1));
            }
            clone.seteSpread(spreadCheck.isSelected());
            final int index = paramBox.getSelectionModel().getSelectedIndex();
            final double min = Double.parseDouble(minField.getText());
            final double max = Double.parseDouble(maxField.getText());
            final double angle = NumericField.read(angleField, 0, 100, 0);
            final double azimuth = NumericField.read(azimuthField, 0, 360, 0);
            final double energy = NumericField.read(energyField, 0, 100000, 46);
            final int gfMode = kind == CalcKind.GEOMETRIC_FACTOR
                    ? gfModeBox.getSelectionModel().getSelectedIndex() : 0;

            worker = new Task<Void>() {
                @Override
                protected Void call() throws Exception {
                    double step = (max - min) / (xsize - 1);
                    double offset = min;
                    List<Function<Double, Double>> func = new ArrayList<>();
                    switch (kind) {
                        case BRILLIANCE, BRILLIANCE_NONLINEAR ->
                            func.add(xp -> brilliance(xp, index, angle, azimuth, energy, clone));
                        case GEOMETRIC_FACTOR -> {
                            func.add(xp -> geometricFactor(xp, index, gfMode, clone));
                            func.add(xp -> approxGeometricFactor(xp, index, gfMode, clone));
                        }
                        case POLARIZATION, POLARIZATION_NONLINEAR -> {
                            final double[] rescash = new double[]{1, 0, 0, 0};
                            final double[] xpcash = new double[]{-1};
                            for (int i = 0; i < AbstractThomsonSource.NUMBER_OF_POL_PARAM; i++) {
                                final int comp = i;
                                func.add(xp -> polarization(xp, index, comp, angle, azimuth, energy, clone, rescash, xpcash));
                            }
                        }
                    }
                    // Report 0 immediately so the progress bar becomes
                    // determinate (not the indeterminate "bouncing" animation)
                    // before the first point is computed.
                    updateProgress(0, xsize);
                    chartParam.setup(func, xsize, step, offset,
                            i -> updateProgress(i, xsize));
                    return null;
                }
            };
            progress.progressProperty().bind(worker.progressProperty());
            worker.setOnSucceeded(e -> {
                JFreeChart chart = ChartUtils.createLineChart(
                        ChartUtils.createLineDataset(chartParam, keys()),
                        labels[index], rangeLabel());
                applyChartRange(chart);
                viewer.setChart(chart);
                saveButton.setDisable(false);
                calcButton.setText("Calculate");
                worker = null;
            });
            worker.setOnCancelled(e -> {
                calcButton.setText("Calculate");
                saveButton.setDisable(true);
                worker = null;
            });
            worker.setOnFailed(e -> {
                calcButton.setText("Calculate");
                Throwable t = worker.getException();
                worker = null;
                if (t != null) {
                    showError("Calculation failed: " + t.getMessage());
                }
            });
            calcButton.setText("Terminate");
            saveButton.setDisable(true);
            DaemonThreads.start(worker);
        }

        /**
         * Cancels any in-progress calculation worker. Called when the
         * application is shutting down so the background computation stops
         * immediately rather than lingering until JVM exit.
         */
        private void cancel() {
            if (worker != null && worker.isRunning()) {
                worker.cancel(true);
            }
        }

        /**
         * Re-draws the already-computed chart so its colours follow the
         * selected theme (the charts are rendered with AWT colours, which the
         * CSS theme does not affect).
         */
        private void retheme() {
            if (chartParam.getData() == null) {
                return;
            }
            JFreeChart chart = ChartUtils.createLineChart(
                    ChartUtils.createLineDataset(chartParam, keys()),
                    labels[paramBox.getSelectionModel().getSelectedIndex()], rangeLabel());
            applyChartRange(chart);
            viewer.setChart(chart);
        }

        /**
         * Sets the range-axis bounds so that all series (e.g. the precise and
         * approximate curves) are fully visible. Polarization Stokes parameters
         * are fixed to [-1, 1]; other quantities span the computed data range
         * with a small margin.
         *
         * @param chart the chart whose range axis to configure
         */
        private void applyChartRange(JFreeChart chart) {
            if (kind == CalcKind.POLARIZATION) {
                // Stokes parameters range from -1 to 1; keep the full range
                // so parameters close to zero remain visible.
                chart.getXYPlot().getRangeAxis().setRange(-1.0, 1.0);
            } else {
                double lo = chartParam.getUMin();
                double hi = chartParam.getUMax();
                if (Double.isFinite(lo) && Double.isFinite(hi) && hi > lo) {
                    double span = hi - lo;
                    chart.getXYPlot().getRangeAxis().setRange(lo - 0.05 * span, hi + 0.05 * span);
                }
            }
        }

        private void save() {
            FileChooser chooser = new FileChooser();
            chooser.setTitle("Save data");
            File file = chooser.showSaveDialog(stage);
            if (file == null) {
                return;
            }
            try (FileWriter writer = new FileWriter(file)) {
                for (int i = 0; i < chartParam.getSize(); i++) {
                    StringBuilder line = new StringBuilder(String.format("%10.3f", i * chartParam.getStep() + chartParam.getOffset()));
                    for (double[] data : chartParam.getData()) {
                        line.append(String.format(" %10.3f", data[i]));
                    }
                    writer.write(line.toString());
                    writer.write(System.lineSeparator());
                }
            } catch (IOException ex) {
                showError("Error while writing to the file");
            }
        }
    }

    private double brilliance(double xp, int index, double angle, double azimuth, double energy, AbstractThomsonSource ts) {
        double x = xp * conversionValue(index);
        applyParameter(ts, index, x);
        double ang = angle * 1e-3;
        double phi = azimuth * Math.PI / 180;
        double e = energy * GaussianElectronBunch.E * 1e3;
        switch (index) {
            case 10 -> e = x;
            case 11 -> ang = x;
            default -> {
            }
        }
        if (index != 1) {
            ts.calculateLinearTotalFlux();
        }
        double factor = (index == 0 || index == 1) ? 1e-15 * normfactor : normfactor;
        try {
            return ts.directionFrequencyBrilliance(
                    new SimpleMatrix(3, 1, true, new double[]{0, 0, 0}),
                    new SimpleMatrix(3, 1, true, new double[]{
                        Math.sin(ang) * Math.cos(phi), Math.sin(ang) * Math.sin(phi), Math.cos(ang)}),
                    new SimpleMatrix(3, 1, true, new double[]{0, 0, 1}), e) * factor;
        } catch (InterruptedException ex) {
            Thread.currentThread().interrupt();
            return 0;
        }
    }

    private double geometricFactor(double xp, int index, int gfMode, AbstractThomsonSource ts) {
        double x = xp * gfConversion(index);
        applyGfParameter(ts, index, x);
        ts.calculateGeometricFactor();
        ts.calculateLinearTotalFlux();
        return gfMode == 1 ? ts.getGeometricFactor()
                : ts.getGeometricFactor() * ts.getLinearTotalFlux() * 1e-12;
    }

    private double approxGeometricFactor(double xp, int index, int gfMode, AbstractThomsonSource ts) {
        double x = xp * gfConversion(index);
        applyGfParameter(ts, index, x);
        ts.calculateLinearTotalFlux();
        return gfMode == 1 ? ts.getApproxGeometricFactor()
                : ts.getApproxGeometricFactor() * ts.getLinearTotalFlux() * 1e-12;
    }

    private double polarization(double xp, int index, int component, double angle, double azimuth, double energy,
            AbstractThomsonSource ts, double[] rescash, double[] xpcash) {
        double x = xp * conversionValue(index);
        applyParameter(ts, index, x);
        double ang = angle * 1e-3;
        double phi = azimuth * Math.PI / 180;
        double e = energy * GaussianElectronBunch.E * 1e3;
        switch (index) {
            case 10 -> e = x;
            case 11 -> ang = x;
            default -> {
            }
        }
        ts.calculateLinearTotalFlux();
        // Reuse the previously computed Stokes parameters for the same point.
        if (xpcash[0] != xp) {
            double[] res;
            try {
                SimpleMatrix n = new SimpleMatrix(3, 1, true, new double[]{
                    Math.sin(ang) * Math.cos(phi), Math.sin(ang) * Math.sin(phi), Math.cos(ang)});
                SimpleMatrix v = new SimpleMatrix(3, 1, true, new double[]{0, 0, 1});
                if (ts instanceof NonLinearThomsonSource) {
                    // Non-linear polarization depends on the intensity, so the
                    // position-averaged (brilliance) form must be used.
                    res = new double[AbstractThomsonSource.NUMBER_OF_POL_PARAM];
                    for (int i = 0; i < AbstractThomsonSource.NUMBER_OF_POL_PARAM; i++) {
                        res[i] = ts.directionFrequencyPolarizationBrilliance(
                                new SimpleMatrix(3, 1, true, new double[]{0, 0, 0}), n, v, e, i);
                    }
                } else {
                    res = ts.directionFrequencyPolarization(n, v, null, e);
                }
            } catch (InterruptedException ex) {
                Thread.currentThread().interrupt();
                return stokesComponent(rescash, component);
            }
            if (res[0] == 0 || !Double.isFinite(res[0]) || !Double.isFinite(res[1])
                    || !Double.isFinite(res[2]) || !Double.isFinite(res[3])) {
                return stokesComponent(rescash, component);
            }
            xpcash[0] = xp;
            System.arraycopy(res, 0, rescash, 0, 4);
            return stokesComponent(res, component);
        }
        return stokesComponent(rescash, component);
    }

    private static double stokesComponent(double[] res, int component) {
        return switch (component) {
            case 0 -> res[0] == 0 ? 0 : res[1] / res[0];
            case 1 -> res[0] == 0 ? 0 : res[2] / res[0];
            case 2 -> res[0] == 0 ? 0 : res[3] / res[0];
            default -> res[0] == 0 ? 0 : Math.sqrt(res[1] * res[1] + res[2] * res[2] + res[3] * res[3]) / res[0];
        };
    }

    private double conversionValue(int index) {
        if (index == 10) {
            return GaussianElectronBunch.E * 1e3;
        }
        return switch (index) {
            case 0, 2, 3, 7 -> 1e-3;
            case 1 -> 3e-4;
            case 4, 5, 6, 8 -> 1e-6;
            case 9 -> 0.01;
            case 11 -> 1e-3;
            default -> 1e-3;
        };
    }

    private double gfConversion(int index) {
        return switch (index) {
            case 0, 2, 3, 5 -> 1e-3;
            case 1 -> 3e-4;
            case 4, 6 -> 1e-6;
            default -> 1e-3;
        };
    }

    private void applyParameter(AbstractThomsonSource ts, int index, double x) {
        switch (index) {
            case 0 -> {
                ts.getLaserPulse().getDirection().set(2, Math.cos(x));
                ts.getLaserPulse().getDirection().set(1, Math.sin(x));
            }
            case 1 -> ts.getLaserPulse().setDelay(x);
            case 2 -> ts.getElectronBunch().getShift().set(2, x);
            case 3 -> {
                ts.getElectronBunch().setBetax(x);
                ts.getElectronBunch().setBetay(x);
            }
            case 4 -> {
                ts.getElectronBunch().setEpsx(x);
                ts.getElectronBunch().setEpsy(x);
            }
            case 5 -> ts.getElectronBunch().setEpsx(x);
            case 6 -> ts.getElectronBunch().setEpsy(x);
            case 7 -> ts.getLaserPulse().setRlength(x);
            case 8 -> {
                ts.getLaserPulse().setWidth(x);
                ts.getElectronBunch().setxWidth(x);
                ts.getElectronBunch().setyWidth(x);
            }
            case 9 -> ts.getElectronBunch().setDelgamma(x);
            default -> {
                // cases 10 (X-ray energy) and 11 (observation angle) do not
                // change the source; handled in the value functions.
            }
        }
    }

    private void applyGfParameter(AbstractThomsonSource ts, int index, double x) {
        switch (index) {
            case 0 -> {
                ts.getLaserPulse().getDirection().set(2, Math.cos(x));
                ts.getLaserPulse().getDirection().set(1, Math.sin(x));
            }
            case 1 -> ts.getLaserPulse().setDelay(x);
            case 2 -> ts.getElectronBunch().getShift().set(2, x);
            case 3 -> {
                ts.getElectronBunch().setBetax(x);
                ts.getElectronBunch().setBetay(x);
            }
            case 4 -> {
                ts.getElectronBunch().setEpsx(x);
                ts.getElectronBunch().setEpsy(x);
            }
            case 5 -> ts.getLaserPulse().setRlength(x);
            case 6 -> {
                ts.getLaserPulse().setWidth(x);
                ts.getElectronBunch().setxWidth(x);
                ts.getElectronBunch().setyWidth(x);
            }
            default -> {
            }
        }
    }

    // ---- Ray generation ----

    @FXML
    private void generateRays() {
        showRayGenerationBox();
    }

    /**
     * Opens the ray-generation box, from which the user picks the output
     * format (Shadow3/Shadow4) and starts the generation.
     */
    private void showRayGenerationBox() {
        if (rayWorking) {
            return;
        }
        Stage box = new Stage();
        box.setTitle(calcBoxTitle("Ray generation"));
        box.setResizable(false);

        ComboBox<String> formatBox = new ComboBox<>();
        formatBox.getItems().addAll("Shadow3", "Shadow4");
        formatBox.getSelectionModel().select(rayFormat == RayFormat.SHADOW4_HDF5 ? 1 : 0);

        Button startStop = new Button("Start");
        ProgressBar bar = new ProgressBar(0);
        Label flux = new Label("Flux:");

        HBox formatRow = new HBox(8, new Label("Format:"), formatBox);
        HBox controls = new HBox(8, startStop, bar, flux);
        bar.setMaxWidth(Double.MAX_VALUE);
        HBox.setHgrow(bar, Priority.ALWAYS);
        flux.setMinWidth(Region.USE_PREF_SIZE);
        VBox content = new VBox(8, formatRow, controls);
        content.setPadding(new Insets(10));
        // Wide enough for the window title and the full flux value; the box is
        // not resizable, so the progress bar simply shrinks to make room.
        content.setPrefWidth(540);
        Scene scene = new Scene(content);
        applyTheme(scene);
        box.setScene(scene);
        extraWindows.add(box);
        openScenes.add(scene);
        box.setOnHidden(e -> {
            extraWindows.remove(box);
            openScenes.remove(scene);
            // If the box is closed mid-generation, stop the background task and
            // reset the guard flag, otherwise rayWorking stays true and the box
            // cannot be reopened.
            if (rayTask != null && rayTask.isRunning()) {
                rayTask.cancel(true);
            }
            rayWorking = false;
        });
        box.show();

        startStop.setOnAction(e -> toggleRayGeneration(formatBox, startStop, bar, flux));
    }

    /**
     * Handles the Start/Stop button: Start chooses the output file and begins
     * generation, Stop cancels the running generation.
     */
    private void toggleRayGeneration(ComboBox<String> formatBox, Button startStop, ProgressBar bar, Label flux) {
        if ("Stop".equals(startStop.getText())) {
            if (rayTask != null) {
                rayTask.cancel(true);
            }
            return;
        }
        rayFormat = formatBox.getSelectionModel().getSelectedIndex() == 1
                ? RayFormat.SHADOW4_HDF5 : RayFormat.SHADOW3_BINARY;
        // Ask for the output file before starting the generation.
        String title = rayFormat == RayFormat.SHADOW4_HDF5
                ? "Choose an HDF5 file to save a ray set in"
                : "Choose a binary file to save a ray set in";
        // The native save dialog already asks to replace an existing file, so a
        // second explicit overwrite prompt would appear twice.
        JavaFxFileInteraction fileInteraction = new JavaFxFileInteraction(primaryStage);
        File target = fileInteraction.chooseFile(true, title, bFile);
        if (target == null) {
            return;
        }
        bFile = target;
        startStop.setText("Stop");
        startRayGeneration(startStop, bar, flux);
    }

    /**
     * Starts the ray-generation task on a background thread.
     */
    private void startRayGeneration(Button startStop, ProgressBar bar, Label flux) {
        try {
            tsourceRayClone = (NonLinearThomsonSource) tsource.clone();
        } catch (CloneNotSupportedException ex) {
            Logger.getLogger(ThomsonFX.class.getName()).log(Level.SEVERE, null, ex);
            startStop.setText("Start");
            return;
        }
        applyParameters();
        tsourceRayClone.calculateLinearTotalFlux();
        tsourceRayClone.setRayRanges(rayXAnglerange, rayYAnglerange, rayMinEnergy, rayMaxEnergy);
        final int threads = tsource.getThreadNumber();
        final int rayNumber = threads * (numberOfRays / threads);
        final RayFormat format = rayFormat;
        rayWorking = true;

        rayTask = new Task<Void>() {
            @Override
            protected Void call() throws Exception {
                ExecutorService execs = DaemonThreads.newFixedThreadPool(threads);
                try {
                    CountDownLatch lt = new CountDownLatch(threads);
                    AtomicInteger raycounter = new AtomicInteger();
                    try (RayFile rayFile = RayFiles.openForWriting(format, AbstractThomsonSource.NUMBER_OF_COLUMNS, rayNumber, bFile)) {
                        bFile = rayFile.getFile();
                        for (int th = 0; th < threads; th++) {
                            execs.execute(() -> {
                                for (int i = 0; i < rayNumber / threads; i++) {
                                    if (Thread.currentThread().isInterrupted()) {
                                        break;
                                    }
                                    try {
                                        double[] ray = tsourceRayClone.getRay();
                                        ray[0] *= 1e2;
                                        ray[1] *= 1e2;
                                        ray[2] *= 1e2;
                                        ray[10] *= 1e-2 / GaussianLaserPulse.HC;
                                        ray[11] = raycounter.getAndIncrement();
                                        rayFile.write(ray);
                                        updateProgress(raycounter.get(), rayNumber);
                                    } catch (IOException | InterruptedException ex) {
                                        break;
                                    }
                                }
                                lt.countDown();
                            });
                        }
                        lt.await();
                        rayFile.commit();
                    }
                } finally {
                    execs.shutdownNow();
                }
                return null;
            }
        };
        bar.progressProperty().bind(rayTask.progressProperty());
        rayTask.setOnSucceeded(e -> {
            flux.setText("Flux: " + new DecimalFormat("##.######")
                    .format(tsourceRayClone.getPartialFlux() * 1e-10)
                    + " 10\u00B9\u2070 s\u207B\u00B9");
            startStop.setText("Start");
            rayWorking = false;
            rayTask = null;
        });
        rayTask.setOnCancelled(e -> {
            startStop.setText("Start");
            rayWorking = false;
            rayTask = null;
        });
        rayTask.setOnFailed(e -> {
            startStop.setText("Start");
            rayWorking = false;
            rayTask = null;
        });
        DaemonThreads.start(rayTask);
    }

    @FXML
    private void showRayParameters() {
        TextField numberField = NumericField.create(numberOfRays, 1, 1000000);
        TextField xAngleField = NumericField.create(rayXAnglerange * 1e3, 0, 100);
        TextField yAngleField = NumericField.create(rayYAnglerange * 1e3, 0, 100);
        TextField minEnergyField = NumericField.create(rayMinEnergy / GaussianElectronBunch.E * 1e-3, 0, 100000);
        TextField maxEnergyField = NumericField.create(rayMaxEnergy / GaussianElectronBunch.E * 1e-3, 0, 100000);
        GridPane grid = new GridPane();
        grid.setHgap(8);
        grid.setVgap(8);
        grid.setPadding(new Insets(10));
        grid.add(new Label("Number of rays:"), 0, 0);
        grid.add(numberField, 1, 0);
        grid.add(new Label("X angular range, mrad:"), 0, 1);
        grid.add(xAngleField, 1, 1);
        grid.add(new Label("Y angular range, mrad:"), 0, 2);
        grid.add(yAngleField, 1, 2);
        grid.add(new Label("Min energy, keV:"), 0, 3);
        grid.add(minEnergyField, 1, 3);
        grid.add(new Label("Max energy, keV:"), 0, 4);
        grid.add(maxEnergyField, 1, 4);

        showOkCancelDialog("Shadow parameters", grid).filter(ButtonType.OK::equals).ifPresent(r -> {
            numberOfRays = (int) NumericField.read(numberField, 1, 1000000, 1000);
            rayXAnglerange = NumericField.read(xAngleField, 0, 100, 0.5) * 1e-3;
            rayYAnglerange = NumericField.read(yAngleField, 0, 100, 0.5) * 1e-3;
            rayMinEnergy = NumericField.read(minEnergyField, 0, 100000, 25) * 1e3 * GaussianElectronBunch.E;
            rayMaxEnergy = NumericField.read(maxEnergyField, 0, 100000, 35) * 1e3 * GaussianElectronBunch.E;
        });
    }

    // ---- Options dialogs ----

    @FXML
    private void showLaserPolarization() {
        TextField ksi1 = NumericField.create(lpulse.getPolarization()[0], -1, 1);
        TextField ksi2 = NumericField.create(lpulse.getPolarization()[1], -1, 1);
        TextField ksi3 = NumericField.create(lpulse.getPolarization()[2], -1, 1);
        GridPane grid = new GridPane();
        grid.setHgap(8);
        grid.setVgap(8);
        grid.setPadding(new Insets(10));
        grid.add(new Label("ksi1:"), 0, 0);
        grid.add(ksi1, 1, 0);
        grid.add(new Label("ksi2:"), 0, 1);
        grid.add(ksi2, 1, 1);
        grid.add(new Label("ksi3:"), 0, 2);
        grid.add(ksi3, 1, 2);

        showOkCancelDialog("Laser light polarization", grid).filter(ButtonType.OK::equals).ifPresent(r -> {
            double k1 = NumericField.read(ksi1, -1, 1, 0);
            double k2 = NumericField.read(ksi2, -1, 1, 0);
            double k3 = NumericField.read(ksi3, -1, 1, 0);
            if (k1 * k1 + k2 * k2 + k3 * k3 <= 1) {
                lpulse.setPolarization(k1, k2, k3);
            } else {
                showError("The sum of squares of ksi1, ksi2 and ksi3 must not exceed unity!");
            }
        });
    }

    @FXML
    private void showGraphParameters() {
        TextField xs = NumericField.create(xsize, 1, 10000);
        TextField ys = NumericField.create(ysize, 1, 10000);
        TextField xr = NumericField.create(xsize * xstep, 0, 100);
        TextField yr = NumericField.create(ysize * ystep, 0, 100);
        TextField er = NumericField.create(xsize * estep, 0, 20000000);
        GridPane grid = new GridPane();
        grid.setHgap(8);
        grid.setVgap(8);
        grid.setPadding(new Insets(10));
        grid.add(new Label("x-size:"), 0, 0);
        grid.add(xs, 1, 0);
        grid.add(new Label("y-size:"), 0, 1);
        grid.add(ys, 1, 1);
        grid.add(new Label("x-range, mrad:"), 0, 2);
        grid.add(xr, 1, 2);
        grid.add(new Label("y-range, mrad:"), 0, 3);
        grid.add(yr, 1, 3);
        grid.add(new Label("xenergy-range, eV:"), 0, 4);
        grid.add(er, 1, 4);

        showOkCancelDialog("Graphical parameters", grid).filter(ButtonType.OK::equals).ifPresent(r -> {
            xsize = (int) NumericField.read(xs, 1, 10000, 300);
            ysize = (int) NumericField.read(ys, 1, 10000, 200);
            xstep = NumericField.read(xr, 0, 100, 20) / xsize;
            ystep = NumericField.read(yr, 0, 100, 20) / ysize;
            estep = NumericField.read(er, 0, 20000000, 2000) / xsize;
        });
    }

    @FXML
    private void showNumericalParameters() {
        TextField gfN = NumericField.create(tsource.getNpGeometricFactor(), 1, 100000000);
        TextField emN = NumericField.create(tsource.getNpEmittance(), 1, 100000000);
        TextField prec = NumericField.create(tsource.getPrecision(), 1e-10, 0.1);
        TextField threads = NumericField.create(tsource.getThreadNumber(), 1, 100);
        GridPane grid = new GridPane();
        grid.setHgap(8);
        grid.setVgap(8);
        grid.setPadding(new Insets(10));
        grid.add(new Label("Geometric factor Monte-Carlo points:"), 0, 0);
        grid.add(gfN, 1, 0);
        grid.add(new Label("Emittance Monte-Carlo points:"), 0, 1);
        grid.add(emN, 1, 1);
        grid.add(new Label("Integration precision:"), 0, 2);
        grid.add(prec, 1, 2);
        grid.add(new Label("Threads:"), 0, 3);
        grid.add(threads, 1, 3);

        showOkCancelDialog("Numerical parameters", grid).filter(ButtonType.OK::equals).ifPresent(r -> {
            tsource.setNpGeometricFactor((int) NumericField.read(gfN, 1, 100000000, 50000));
            tsource.setNpEmittance((int) NumericField.read(emN, 1, 100000000, 30000));
            tsource.setPrecision(NumericField.read(prec, 1e-10, 0.1, 1e-4));
            tsource.setThreadNumber((int) NumericField.read(threads, 1, 100, Runtime.getRuntime().availableProcessors()));
        });
    }

    @FXML
    private void showOrderNumber() {
        TextField orderField = NumericField.create(tsource.getOrdernumber(), 1, 10);
        GridPane grid = new GridPane();
        grid.setHgap(8);
        grid.setVgap(8);
        grid.setPadding(new Insets(10));
        grid.add(new Label("Order number:"), 0, 0);
        grid.add(orderField, 1, 0);

        showOkCancelDialog("Non-linear parameters", grid).filter(ButtonType.OK::equals).ifPresent(r -> {
            tsource.setOrdernumber((int) NumericField.read(orderField, 1, 10, 1));
        });
    }

    /**
     * Shows a modal dialog with OK and Cancel buttons and returns the clicked
     * button type, so the caller can distinguish OK from Cancel (and the X
     * button, which maps to Cancel). The dialog is owned by the main window.
     *
     * @param title the dialog title
     * @param content the dialog content node
     * @return the clicked {@link ButtonType}, or empty if the dialog was closed
     *         without a result
     */
    private Optional<ButtonType> showOkCancelDialog(String title, javafx.scene.Node content) {
        Dialog<ButtonType> dialog = new Dialog<>();
        dialog.initOwner(primaryStage);
        dialog.setTitle(title);
        dialog.getDialogPane().setContent(content);
        dialog.getDialogPane().getButtonTypes().addAll(ButtonType.OK, ButtonType.CANCEL);
        if (darkTheme) {
            dialog.getDialogPane().getStylesheets().add(DARK_THEME_CSS);
        }
        return dialog.showAndWait();
    }

    // ---- Save / load parameters ----

    @FXML
    private void saveParameters() {
        FileChooser chooser = new FileChooser();
        chooser.setTitle("Choose a file to save Thompson source parameters");
        chooser.getExtensionFilters().add(new FileChooser.ExtensionFilter("ini file", "*.ini"));
        File file = chooser.showSaveDialog(null);
        if (file == null) {
            return;
        }
        applyParameters();
        Properties prop = new Properties();
        prop.setProperty(paramNames[0], Double.toString(ebunch.getGamma() * GaussianElectronBunch.mc2));
        prop.setProperty(paramNames[1], Double.toString(ebunch.getNumber() * GaussianElectronBunch.E * 1e9));
        prop.setProperty(paramNames[2], Double.toString(ebunch.getDelGamma() * 100));
        prop.setProperty(paramNames[3], Double.toString(ebunch.getLength() * 2 / 3e-4));
        prop.setProperty(paramNames[4], Double.toString(ebunch.getEpsx() * 1e6));
        prop.setProperty(paramNames[5], Double.toString(ebunch.getEpsy() * 1e6));
        prop.setProperty(paramNames[6], Double.toString(ebunch.getBetax() * 1e3));
        prop.setProperty(paramNames[7], Double.toString(ebunch.getBetay() * 1e3));
        prop.setProperty(paramNames[8], Double.toString(lpulse.getPhotonEnergy() / GaussianElectronBunch.E));
        prop.setProperty(paramNames[9], Double.toString(lpulse.getPulseEnergy() * 1e3));
        prop.setProperty(paramNames[10], Double.toString(lpulse.getLength() * 2 / 3e-4));
        prop.setProperty(paramNames[11], Double.toString(lpulse.getRlength() * 1e3));
        prop.setProperty(paramNames[12], Double.toString(lpulse.getFq() * 1e-6));
        prop.setProperty(paramNames[13], Double.toString(lpulse.getDelay() / 3e-4));
        prop.setProperty(paramNames[14], Double.toString(ebunch.getShift().get(0) * 1e3));
        prop.setProperty(paramNames[15], Double.toString(ebunch.getShift().get(1) * 1e3));
        prop.setProperty(paramNames[16], Double.toString(ebunch.getShift().get(2) * 1e3));
        prop.setProperty(paramNames[17], Double.toString(Math.acos(lpulse.getDirection().get(2)) * 1e3));
        try (FileWriter writer = new FileWriter(file)) {
            prop.store(writer, "Thomson source parameters");
        } catch (IOException ex) {
            showError("Error while writing to the file");
        }
    }

    @FXML
    private void loadParameters() {
        FileChooser chooser = new FileChooser();
        chooser.setTitle("Choose a file to load Thompson source parameters from");
        chooser.getExtensionFilters().add(new FileChooser.ExtensionFilter("ini file", "*.ini"));
        File file = chooser.showOpenDialog(null);
        if (file == null) {
            return;
        }
        Properties prop = new Properties();
        try (java.io.FileReader reader = new java.io.FileReader(file)) {
            prop.load(reader);
        } catch (IOException ex) {
            showError("Error while reading the file");
            return;
        }
        energyField.setText(prop.getProperty(paramNames[0], "50"));
        chargeField.setText(prop.getProperty(paramNames[1], "0.2"));
        spreadField.setText(prop.getProperty(paramNames[2], "0.125"));
        elengthField.setText(prop.getProperty(paramNames[3], "10"));
        eemitxField.setText(prop.getProperty(paramNames[4], "0.5"));
        eemityField.setText(prop.getProperty(paramNames[5], "0.5"));
        ebetaxField.setText(prop.getProperty(paramNames[6], "20"));
        ebetayField.setText(prop.getProperty(paramNames[7], "20"));
        phenergyField.setText(prop.getProperty(paramNames[8], "1.204"));
        pulseenergyField.setText(prop.getProperty(paramNames[9], "100"));
        pulselengthField.setText(prop.getProperty(paramNames[10], "10"));
        pulserelField.setText(prop.getProperty(paramNames[11], "0.35"));
        // The stored value is in MHz while the field is in Hz.
        pulsefreqField.setText(Double.toString(
                Double.parseDouble(prop.getProperty(paramNames[12], "0.001")) * 1e6));
        pulsedelayField.setText(prop.getProperty(paramNames[13], "0"));
        eshiftxField.setText(prop.getProperty(paramNames[14], "0"));
        eshiftyField.setText(prop.getProperty(paramNames[15], "0"));
        eshiftzField.setText(prop.getProperty(paramNames[16], "0"));
        pulseangleField.setText(prop.getProperty(paramNames[17], "52"));
        applyParameters();
    }

    // ---- Help (kept as a Swing JTextPane viewer) ----

    @FXML
    private void showHelp() {
        JTextPane textArea = new JTextPane();
        try {
            textArea.setPage(ThomsonFX.class.getResource("/thomsonsourcehelp/thomsonsourcehelp.html"));
        } catch (IOException e) {
            showError("The help file does not exist!");
            return;
        }
        textArea.addHyperlinkListener(e -> {
            if (e.getEventType() == javax.swing.event.HyperlinkEvent.EventType.ACTIVATED) {
                String ref = e.getDescription();
                if (ref != null && ref.startsWith("#")) {
                    textArea.scrollToReference(ref.substring(1));
                }
            }
        });
        textArea.setPreferredSize(new Dimension(600, 400));
        textArea.setEditable(false);
        JScrollPane scrollPane = new JScrollPane();
        scrollPane.setVerticalScrollBarPolicy(JScrollPane.VERTICAL_SCROLLBAR_AS_NEEDED);
        scrollPane.setViewportView(textArea);
        JOptionPane.showMessageDialog(null, new Object[]{"Program description", scrollPane}, "Help", JOptionPane.INFORMATION_MESSAGE);
    }

    @FXML
    private void showAbout() {
        String version = readVersion();

        Label appTitle = new Label("TSourceNXE");
        appTitle.setStyle("-fx-font-size: 18px; -fx-font-weight: bold;");
        Label subtitle = new Label("Non-linear Thomson source simulations");
        Label versionLabel = new Label("Version " + version);
        Label authorLabel = new Label("Author: Ruslan Feshchenko");
        Label description = new Label("Calculates the intensity, brilliance and polarization of the "
                + "laser-electron X-ray source in the linear and non-linear Thomson scattering regimes and "
                + "generates ray sets for use with the SHADOW code.");
        description.setWrapText(true);
        description.setMaxWidth(420);

        Label licenseHeader = new Label("License");
        licenseHeader.setStyle("-fx-font-weight: bold;");
        Label licenseText = new Label("This program is free software: you can redistribute it and/or modify "
                + "it under the terms of the GNU General Public License as published by the Free Software "
                + "Foundation, either version 3 of the License, or (at your option) any later version.\n\n"
                + "This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; "
                + "without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.");
        licenseText.setWrapText(true);
        licenseText.setMaxWidth(420);
        Hyperlink licenseLink = new Hyperlink("View the GNU General Public License v3");
        licenseLink.setOnAction(e -> getHostServices().showDocument("https://www.gnu.org/licenses/gpl-3.0.html"));

        VBox content = new VBox(6, appTitle, subtitle, versionLabel, authorLabel,
                new Separator(), description, new Separator(), licenseHeader, licenseText, licenseLink);
        content.setPadding(new Insets(16));
        content.setMaxWidth(460);

        Dialog<ButtonType> dialog = new Dialog<>();
        dialog.initOwner(primaryStage);
        dialog.setTitle("About TSourceNXE");
        dialog.getDialogPane().setContent(content);
        dialog.getDialogPane().getButtonTypes().add(ButtonType.CLOSE);
        if (darkTheme) {
            dialog.getDialogPane().getStylesheets().add(DARK_THEME_CSS);
        }
        dialog.showAndWait();
    }

    /**
     * Returns the application version from the filtered {@code version.properties}
     * resource (which Maven fills from the {@code project.version} in pom.xml),
     * falling back to the manifest {@code Implementation-Version} when available.
     *
     * @return the version string, or "unknown" if it cannot be determined
     */
    private static String readVersion() {
        try (java.io.InputStream in = ThomsonFX.class.getResourceAsStream("/version.properties")) {
            if (in != null) {
                Properties props = new Properties();
                props.load(in);
                String v = props.getProperty("version");
                if (v != null && !v.isEmpty() && !v.startsWith("${")) {
                    return v;
                }
            }
        } catch (IOException ex) {
            // Fall through to the next source.
        }
        String manifest = ThomsonFX.class.getPackage() == null ? null
                : ThomsonFX.class.getPackage().getImplementationVersion();
        if (manifest != null && !manifest.isEmpty()) {
            return manifest;
        }
        return "unknown";
    }

    /**
     * Shows a modal error dialog owned by the main window.
     *
     * @param message the error message
     */
    private void showError(String message) {
        Alert alert = new Alert(Alert.AlertType.ERROR);
        alert.initOwner(primaryStage);
        alert.setTitle("Error");
        alert.setHeaderText(null);
        alert.setContentText(message);
        if (darkTheme) {
            alert.getDialogPane().getStylesheets().add(DARK_THEME_CSS);
        }
        alert.showAndWait();
    }

    public static void main(String[] args) {
        // Force the decimal dot (not comma) in all number formatting.
        Locale.setDefault(Locale.ROOT);
        launch(args);
    }
}
