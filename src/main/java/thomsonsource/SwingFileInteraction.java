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

import com.lpi.shadowfileconverter.FileInteraction;
import java.io.File;
import javax.swing.JFileChooser;
import javax.swing.JOptionPane;
import javax.swing.SwingUtilities;

/**
 * Swing implementation of the {@link FileInteraction} interface used by the
 * Shadow file converter library.
 *
 * <p>The dialogs are shown on the event dispatch thread so that they can be
 * used safely from a background worker.</p>
 *
 * @author Ruslan Feshchenko
 * @version 1.0
 */
public class SwingFileInteraction implements FileInteraction {

    /**
     * Shows a file chooser.
     *
     * @param save true for a save dialog, false for an open dialog
     * @param title dialog title
     * @param initial initial file or directory, or null for the toolkit default
     * @return the selected file, or null when the user cancels
     */
    @Override
    public File chooseFile(boolean save, String title, File initial) {
        final File[] result = new File[1];
        Runnable chooser = () -> {
            JFileChooser fc = new JFileChooser(initial);
            fc.setDialogTitle(title);
            int ans = save ? fc.showSaveDialog(null) : fc.showOpenDialog(null);
            result[0] = (ans == JFileChooser.APPROVE_OPTION) ? fc.getSelectedFile() : null;
        };
        runOnEventDispatchThread(chooser);
        return result[0];
    }

    /**
     * Asks whether an existing destination file may be replaced.
     *
     * @param file existing destination file
     * @return true when the user agrees to overwrite it
     */
    @Override
    public boolean confirmOverwrite(File file) {
        final boolean[] answer = new boolean[1];
        Runnable prompt = () -> {
            int n = JOptionPane.showConfirmDialog(null,
                    "The file already exists. Overwrite?", "Warning",
                    JOptionPane.YES_NO_OPTION, JOptionPane.WARNING_MESSAGE);
            answer[0] = (n == JOptionPane.YES_OPTION);
        };
        runOnEventDispatchThread(prompt);
        return answer[0];
    }

    /**
     * Runs a dialog on the event dispatch thread, waiting for it to finish.
     *
     * @param runnable the dialog action
     */
    private static void runOnEventDispatchThread(Runnable runnable) {
        if (SwingUtilities.isEventDispatchThread()) {
            runnable.run();
            return;
        }
        try {
            SwingUtilities.invokeAndWait(runnable);
        } catch (InterruptedException ex) {
            // Restore the interrupt flag so callers can observe the interruption.
            Thread.currentThread().interrupt();
        } catch (Exception ex) {
            // The dialog cannot be shown; treat it as a cancellation.
        }
    }
}
