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

import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.Locale;
import java.util.function.UnaryOperator;
import javafx.scene.control.TextField;
import javafx.scene.control.TextFormatter;

/**
 * Helper that creates JavaFX text fields with bounded numeric input, replacing
 * the Swing {@code JFormattedTextField} based fields of the original UI.
 *
 * @author Ruslan Feshchenko
 * @version 1.0
 */
public final class NumericField {

    // Use a locale-independent format so numbers always use the decimal dot
    // (not a comma, as some locales would produce).
    private static final DecimalFormat FORMAT = new DecimalFormat("0.####",
            DecimalFormatSymbols.getInstance(Locale.ROOT));

    private NumericField() {
    }

    /**
     * Creates a text field pre-filled with {@code init} and accepting only
     * numeric input.
     *
     * @param init the initial value
     * @param min the smallest accepted value (used by {@link #read})
     * @param max the largest accepted value (used by {@link #read})
     * @return the text field
     */
    public static TextField create(double init, double min, double max) {
        TextField field = new TextField();
        configure(field, init);
        return field;
    }

    /**
     * Configures an existing text field (typically one instantiated by an
     * FXML loader) with the initial value and a numeric input filter.
     *
     * @param field the text field to configure
     * @param init the initial value
     */
    public static void configure(TextField field, double init) {
        field.setText(FORMAT.format(init));
        UnaryOperator<TextFormatter.Change> filter = change -> {
            String text = change.getControlNewText();
            if (text.isEmpty() || text.matches("-?\\d*\\.?\\d*([eE][-+]?\\d+)?")) {
                return change;
            }
            return null;
        };
        field.setTextFormatter(new TextFormatter<String>(filter));
    }

    /**
     * Parses the field value, clamping it to {@code [min, max]}. On invalid
     * input the text is reset to {@code fallback}.
     *
     * @param field the field to read
     * @param min the smallest accepted value
     * @param max the largest accepted value
     * @param fallback the value used on invalid input
     * @return the clamped value
     */
    public static double read(TextField field, double min, double max, double fallback) {
        try {
            double value = Double.parseDouble(field.getText().trim());
            if (Double.isFinite(value)) {
                double clamped = Math.max(min, Math.min(max, value));
                if (clamped != value) {
                    field.setText(FORMAT.format(clamped));
                }
                return clamped;
            }
        } catch (NumberFormatException ex) {
            // fall through to the fallback
        }
        field.setText(FORMAT.format(fallback));
        return fallback;
    }
}
