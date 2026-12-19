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

import java.awt.BasicStroke;
import java.awt.Color;
import org.jfree.chart.JFreeChart;
import org.jfree.chart.axis.NumberAxis;
import org.jfree.chart.plot.XYPlot;
import org.jfree.chart.renderer.PaintScale;
import org.jfree.chart.renderer.xy.XYBlockRenderer;
import org.jfree.chart.renderer.xy.XYLineAndShapeRenderer;
import org.jfree.data.DomainOrder;
import org.jfree.data.general.DatasetChangeListener;
import org.jfree.data.general.DatasetGroup;
import org.jfree.data.xy.XYDataset;
import org.jfree.data.xy.XYZDataset;

/**
 * Static factories that build the JFreeChart charts and datasets used by the
 * application. These are toolkit-independent and are shared by the JavaFX UI.
 *
 * @author Ruslan Feshchenko
 * @version 1.0
 */
public final class ChartUtils {

    /** Dark-theme background colour. */
    private static final Color DARK_BACKGROUND = new Color(43, 43, 43);
    /** Dark-theme gridline colour. */
    private static final Color DARK_GRIDLINE = new Color(95, 95, 95);
    /** Dark-theme text (axis labels and ticks) colour. */
    private static final Color DARK_TEXT = new Color(220, 220, 220);

    /** Whether the charts are drawn with a dark background. */
    private static boolean darkTheme = false;

    private ChartUtils() {
    }

    /**
     * Selects the light or dark colour scheme used by the chart factories.
     *
     * @param dark {@code true} for the dark scheme, {@code false} for light
     */
    public static void setDarkTheme(boolean dark) {
        darkTheme = dark;
    }

    private static Color background() {
        return darkTheme ? DARK_BACKGROUND : Color.white;
    }

    private static Color gridline() {
        return darkTheme ? DARK_GRIDLINE : Color.black;
    }

    private static Color textColor() {
        return darkTheme ? DARK_TEXT : Color.black;
    }

    private static void themeAxis(NumberAxis axis) {
        axis.setLabelPaint(textColor());
        axis.setTickLabelPaint(textColor());
    }

    /**
     * Creates a heat-map chart from the given dataset.
     *
     * @param dataset the XYZ dataset
     * @param data the colour-chart parameters
     * @param xlabel the x-axis label
     * @param ylabel the y-axis label
     * @return the chart
     */
    public static JFreeChart createChart(XYZDataset dataset, ColorChartParam data, String xlabel, String ylabel) {
        NumberAxis xAxis = new NumberAxis(xlabel);
        xAxis.setStandardTickUnits(NumberAxis.createStandardTickUnits());
        xAxis.setLowerMargin(0.0);
        xAxis.setUpperMargin(0.0);
        xAxis.setAutoRangeIncludesZero(false);
        themeAxis(xAxis);
        NumberAxis yAxis = new NumberAxis(ylabel);
        yAxis.setStandardTickUnits(NumberAxis.createStandardTickUnits());
        yAxis.setLowerMargin(0.0);
        yAxis.setUpperMargin(0.0);
        yAxis.setAutoRangeIncludesZero(false);
        themeAxis(yAxis);
        XYBlockRenderer renderer = new XYBlockRenderer();
        PaintScale scale = new JetPaintScale(0, data.getumax());
        renderer.setPaintScale(scale);
        renderer.setBlockHeight(data.getystep());
        renderer.setBlockWidth(data.getxstep());
        XYPlot plot = new XYPlot(dataset, xAxis, yAxis, renderer);
        plot.setBackgroundPaint(background());
        plot.setDomainGridlinesVisible(false);
        plot.setRangeGridlinePaint(gridline());
        JFreeChart chart = new JFreeChart(plot);
        chart.removeLegend();
        chart.setBackgroundPaint(background());
        return chart;
    }

    /**
     * Creates a vertical colour-bar chart for a colour map.
     *
     * @param data the colour-chart parameters
     * @param label the bar label
     * @return the chart
     */
    public static JFreeChart createColorBar(final ColorChartParam data, String label) {
        NumberAxis xAxis = new NumberAxis();
        xAxis.setLowerMargin(0.0);
        xAxis.setUpperMargin(0.0);
        xAxis.setVisible(false);
        NumberAxis yAxis = new NumberAxis(label);
        yAxis.setStandardTickUnits(NumberAxis.createStandardTickUnits());
        yAxis.setLowerMargin(0.0);
        yAxis.setUpperMargin(0.0);
        XYZDataset dataset = new XYZDataset() {
            @Override
            public int getSeriesCount() {
                return 1;
            }

            @Override
            public int getItemCount(int series) {
                return data.getysize();
            }

            @Override
            public Number getX(int series, int item) {
                return Double.valueOf(getXValue(series, item));
            }

            @Override
            public double getXValue(int series, int item) {
                return 0;
            }

            @Override
            public Number getY(int series, int item) {
                return Double.valueOf(getYValue(series, item));
            }

            @Override
            public double getYValue(int series, int item) {
                return item * data.getumax() / (data.getysize() - 1);
            }

            @Override
            public Number getZ(int series, int item) {
                return Double.valueOf(getZValue(series, item));
            }

            @Override
            public double getZValue(int series, int item) {
                return getYValue(series, item);
            }

            @Override
            public void addChangeListener(DatasetChangeListener listener) {
                // ignore - this dataset never changes
            }

            @Override
            public void removeChangeListener(DatasetChangeListener listener) {
                // ignore
            }

            @Override
            public DatasetGroup getGroup() {
                return null;
            }

            @Override
            public void setGroup(DatasetGroup group) {
                // ignore
            }

            @Override
            public Comparable getSeriesKey(int series) {
                return "colorbar";
            }

            @Override
            public int indexOf(Comparable seriesKey) {
                return 0;
            }

            @Override
            public DomainOrder getDomainOrder() {
                return DomainOrder.ASCENDING;
            }
        };
        XYBlockRenderer renderer = new XYBlockRenderer();
        PaintScale scale = new JetPaintScale(0, data.getumax());
        renderer.setPaintScale(scale);
        renderer.setBlockHeight((double) data.getumax() / (data.getysize() - 1));
        themeAxis(yAxis);
        XYPlot plot = new XYPlot(dataset, xAxis, yAxis, renderer);
        plot.setBackgroundPaint(background());
        plot.setDomainGridlinesVisible(false);
        plot.setRangeGridlinePaint(gridline());
        JFreeChart chart = new JFreeChart("", plot);
        chart.removeLegend();
        chart.setBackgroundPaint(background());
        return chart;
    }

    /**
     * Creates the XYZ dataset for a colour map.
     *
     * @param data the colour-chart parameters
     * @param linemark whether to mark the column selected by {@code sliderposition}
     * @param sliderposition the slider position (0..100), used only when {@code linemark} is true
     * @return the dataset
     */
    public static XYZDataset createDataset(final ColorChartParam data, final boolean linemark, final int sliderposition) {
        return new XYZDataset() {
            @Override
            public int getSeriesCount() {
                return 1;
            }

            @Override
            public int getItemCount(int series) {
                return data.getxsize() * data.getysize();
            }

            @Override
            public Number getX(int series, int item) {
                return Double.valueOf(getXValue(series, item));
            }

            @Override
            public double getXValue(int series, int item) {
                return (getXindex(item) - data.getxsize() / 2) * data.getxstep() + data.getxoffset();
            }

            private int getXindex(int item) {
                return item / data.getysize();
            }

            @Override
            public Number getY(int series, int item) {
                return Double.valueOf(getYValue(series, item));
            }

            @Override
            public double getYValue(int series, int item) {
                return (getYindex(item) - data.getysize() / 2) * data.getystep() + data.getyoffset();
            }

            private int getYindex(int item) {
                return item - (item / data.getysize()) * data.getysize();
            }

            @Override
            public Number getZ(int series, int item) {
                return Double.valueOf(getZValue(series, item));
            }

            @Override
            public double getZValue(int series, int item) {
                int x = getXindex(item);
                int y = getYindex(item);
                if (!linemark) {
                    return data.getudata()[x][y];
                } else if (x == (int) (data.getxsize() - 1) * sliderposition / 100) {
                    return data.getumax() / 2;
                } else {
                    return data.getudata()[x][y];
                }
            }

            @Override
            public void addChangeListener(DatasetChangeListener listener) {
                // ignore - this dataset never changes
            }

            @Override
            public void removeChangeListener(DatasetChangeListener listener) {
                // ignore
            }

            @Override
            public DatasetGroup getGroup() {
                return null;
            }

            @Override
            public void setGroup(DatasetGroup group) {
                // ignore
            }

            @Override
            public Comparable getSeriesKey(int series) {
                return "Flux";
            }

            @Override
            public int indexOf(Comparable seriesKey) {
                return 0;
            }

            @Override
            public DomainOrder getDomainOrder() {
                return DomainOrder.ASCENDING;
            }
        };
    }

    /**
     * Creates a line chart from the given dataset.
     *
     * @param dataset the XY dataset
     * @param xlabel the x-axis label
     * @param ylabel the y-axis label
     * @return the chart
     */
    public static JFreeChart createLineChart(XYDataset dataset, String xlabel, String ylabel) {
        NumberAxis xAxis = new NumberAxis(xlabel);
        xAxis.setStandardTickUnits(NumberAxis.createStandardTickUnits());
        xAxis.setLowerMargin(0.0);
        xAxis.setUpperMargin(0.0);
        xAxis.setAutoRangeIncludesZero(false);
        themeAxis(xAxis);
        NumberAxis yAxis = new NumberAxis(ylabel);
        yAxis.setStandardTickUnits(NumberAxis.createStandardTickUnits());
        yAxis.setLowerMargin(0.0);
        yAxis.setUpperMargin(0.0);
        yAxis.setAutoRangeIncludesZero(false);
        themeAxis(yAxis);
        XYLineAndShapeRenderer renderer = new XYLineAndShapeRenderer();
        for (int i = 0; i < dataset.getSeriesCount(); i++) {
            renderer.setSeriesLinesVisible(i, true);
            renderer.setSeriesShapesVisible(i, false);
            renderer.setSeriesStroke(i, new BasicStroke(2.0f));
        }
        renderer.setSeriesPaint(0, darkTheme ? Color.CYAN : Color.BLUE);
        renderer.setSeriesPaint(1, darkTheme ? new Color(120, 220, 120) : Color.GREEN);
        renderer.setSeriesPaint(2, darkTheme ? new Color(240, 130, 240) : Color.MAGENTA);
        renderer.setSeriesPaint(3, darkTheme ? Color.WHITE : Color.BLACK);
        XYPlot plot = new XYPlot(dataset, xAxis, yAxis, renderer);
        plot.setBackgroundPaint(background());
        plot.setRangeGridlinePaint(gridline());
        plot.setDomainGridlinePaint(gridline());
        JFreeChart chart = new JFreeChart(plot);
        chart.setBackgroundPaint(background());
        return chart;
    }

    /**
     * Creates the XY dataset for a line chart.
     *
     * @param data the line-chart parameters
     * @param keys the series keys
     * @return the dataset
     */
    public static XYDataset createLineDataset(final LinearChartParam data, final String[] keys) {
        return new XYDataset() {
            @Override
            public int getSeriesCount() {
                return data.getData().length;
            }

            @Override
            public int getItemCount(int series) {
                return data.getSize();
            }

            @Override
            public Number getX(int series, int item) {
                return Double.valueOf(getXValue(series, item));
            }

            @Override
            public double getXValue(int series, int item) {
                return item * data.getStep() + data.getOffset();
            }

            @Override
            public Number getY(int series, int item) {
                return Double.valueOf(getYValue(series, item));
            }

            @Override
            public double getYValue(int series, int item) {
                return data.getData()[series][item];
            }

            @Override
            public void addChangeListener(DatasetChangeListener listener) {
                // ignore - this dataset never changes
            }

            @Override
            public void removeChangeListener(DatasetChangeListener listener) {
                // ignore
            }

            @Override
            public DatasetGroup getGroup() {
                return null;
            }

            @Override
            public void setGroup(DatasetGroup group) {
                // ignore
            }

            @Override
            public Comparable getSeriesKey(int series) {
                return keys[series];
            }

            @Override
            public int indexOf(Comparable seriesKey) {
                return 0;
            }

            @Override
            public DomainOrder getDomainOrder() {
                return DomainOrder.ASCENDING;
            }
        };
    }
}
