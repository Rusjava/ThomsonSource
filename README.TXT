TSourceNXE — Non-linear Thomson source simulation.

To build TSourceNXE you need a JDK 26 or newer and Maven (e.g. the Maven bundled
with NetBeans). From the project directory run:

    mvn package

which produces target/ThomsonSource-5.3.1.jar. To run the application:

    mvn exec:java

or, after packaging:

    java -jar target/ThomsonSource-5.3.1.jar

The build depends on the local artifact com.lpi:ShadowFileConverter:4.1.1.
Install it into the local Maven repository by running `mvn install` in the
ShadowFileConverter project before building ThomsonSource.
