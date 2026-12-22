# TSourceNXE — Non-linear Thomson source simulation

Calculates the intensity, brilliance and polarization of the laser-electron
X-ray source in the linear and non-linear Thomson scattering regimes and
generates ray sets for use with the SHADOW code.

## Build

Requires JDK 26 or newer and Maven (e.g. the Maven bundled with NetBeans). From
the project directory run:

    mvn package

which produces `target/ThomsonSource-5.3.1.jar` (and copies the runtime
dependencies into `target/lib`). To run the application:

    mvn exec:java

or, after packaging:

    java -jar target/ThomsonSource-5.3.1.jar

## Dependencies

The build depends on the local artifact `com.lpi:ShadowFileConverter:4.1.1`.
Install it into the local Maven repository by running `mvn install` in the
ShadowFileConverter project before building.

## License

GNU General Public License v3.0 or later.
