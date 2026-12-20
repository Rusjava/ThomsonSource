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
package ThomsonSourcePhysics;

import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.ThreadFactory;

/**
 * Factory for the daemon background threads used by the long-running
 * computations (flux/brilliance maps, Monte-Carlo sampling, ray generation).
 *
 * <p>These threads are deliberately created as <em>daemon</em> threads. The
 * background work is fired from the JavaFX application thread with no explicit
 * life-cycle management, so leaving the threads non-daemon means a computation
 * still in progress when the window is closed keeps the JVM alive (the "still
 * running threads" symptom seen when quitting from NetBeans). Marking them
 * daemon lets the JVM exit as soon as the JavaFX application thread ends.</p>
 *
 * @author Ruslan Feshchenko
 * @version 1.0
 */
public final class DaemonThreads {

    private static final ThreadFactory DAEMON_FACTORY = runnable -> {
        Thread t = new Thread(runnable);
        t.setDaemon(true);
        return t;
    };

    private DaemonThreads() {
        // Static utility class.
    }

    /**
     * A fixed thread pool whose worker threads are daemon threads.
     *
     * @param nThreads the number of threads in the pool
     * @return a daemon-threaded fixed thread pool
     */
    public static ExecutorService newFixedThreadPool(int nThreads) {
        return Executors.newFixedThreadPool(nThreads, DAEMON_FACTORY);
    }

    /**
     * Starts {@code runnable} on a new daemon thread.
     *
     * @param runnable the task to run
     */
    public static void start(Runnable runnable) {
        Thread t = new Thread(runnable);
        t.setDaemon(true);
        t.start();
    }
}
