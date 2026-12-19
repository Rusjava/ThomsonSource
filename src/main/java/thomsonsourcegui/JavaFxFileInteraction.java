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

import com.lpi.shadowfileconverter.FileInteraction;
import java.io.File;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.atomic.AtomicReference;
import javafx.application.Platform;
import javafx.scene.control.Alert;
import javafx.scene.control.ButtonBar;
import javafx.scene.control.ButtonType;
import javafx.stage.FileChooser;
import javafx.stage.Window;

/**
 * JavaFX implementation of the {@link FileInteraction} interface used by the
 * Shadow file converter library.
 *
 * <p>The conversion core calls the dialogs from a background worker, so each
 * method marshals its dialog onto the JavaFX application thread and blocks the
 * caller until the user answers. When the calling thread is interrupted while
 * waiting, the dialog is treated as a cancellation.</p>
 *
 * @author Ruslan Feshchenko
 * @version 1.0
 */
public class JavaFxFileInteraction implements FileInteraction {

    private final Window owner;

    /**
     * Creates a file interaction whose dialogs belong to the supplied window.
     *
     * @param owner owner window, or null for an unowned dialog
     */
    public JavaFxFileInteraction(Window owner) {
        this.owner = owner;
    }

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
        if (Platform.isFxApplicationThread()) {
            return chooseFileOnFxThread(save, title, initial);
        }
        AtomicReference<File> result = new AtomicReference<>();
        CountDownLatch latch = new CountDownLatch(1);
        Platform.runLater(() -> {
            try {
                result.set(chooseFileOnFxThread(save, title, initial));
            } finally {
                latch.countDown();
            }
        });
        await(latch);
        return result.get();
    }

    private File chooseFileOnFxThread(boolean save, String title, File initial) {
        FileChooser chooser = new FileChooser();
        chooser.setTitle(title);
        if (initial != null) {
            if (initial.isDirectory()) {
                chooser.setInitialDirectory(initial);
            } else {
                File parent = initial.getParentFile();
                if (parent != null && parent.isDirectory()) {
                    chooser.setInitialDirectory(parent);
                }
                chooser.setInitialFileName(initial.getName());
            }
        }
        return save ? chooser.showSaveDialog(owner) : chooser.showOpenDialog(owner);
    }

    /**
     * Asks whether an existing destination file may be replaced.
     *
     * @param file existing destination file
     * @return true when the user agrees to overwrite it
     */
    @Override
    public boolean confirmOverwrite(File file) {
        if (Platform.isFxApplicationThread()) {
            return confirmOnFxThread(file);
        }
        AtomicReference<Boolean> result = new AtomicReference<>(false);
        CountDownLatch latch = new CountDownLatch(1);
        Platform.runLater(() -> {
            try {
                result.set(confirmOnFxThread(file));
            } finally {
                latch.countDown();
            }
        });
        await(latch);
        return result.get();
    }

    private boolean confirmOnFxThread(File file) {
        ButtonType yes = new ButtonType("Yes", ButtonBar.ButtonData.YES);
        ButtonType no = new ButtonType("No", ButtonBar.ButtonData.NO);
        Alert alert = new Alert(Alert.AlertType.WARNING,
                "The file already exists. Overwrite?", yes, no);
        alert.initOwner(owner);
        alert.setTitle("Warning");
        alert.setHeaderText(null);
        return alert.showAndWait().orElse(no) == yes;
    }

    /**
     * Waits for the dialog to close, restoring the interrupt flag if the
     * calling thread is interrupted while blocked.
     *
     * @param latch the latch to await
     */
    private static void await(CountDownLatch latch) {
        try {
            latch.await();
        } catch (InterruptedException ex) {
            Thread.currentThread().interrupt();
        }
    }
}
