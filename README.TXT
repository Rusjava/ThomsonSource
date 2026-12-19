TSourceNXE — Non-linear Thomson source simulation.

To build TSourceNXE you need a JDK 26 or newer and Maven. The project ships with
the Maven wrapper, so from the project directory run:

    mvnw package

which produces target/ThomsonSource-5.1.jar. To run the application:

    mvnw exec:java

or, after packaging:

    java -jar target/ThomsonSource-5.1.jar

The build depends on the local artifact com.lpi:ShadowFileConverter:4.1.0.
Install it into the local Maven repository by running `mvn install` in the
ShadowFileConverter project before building ThomsonSource.
