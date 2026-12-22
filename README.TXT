To build ThomsonSource you need a JDK 26 or newer and Maven. The project ships
with the Maven wrapper, so from the project directory run:

    mvnw package

which produces target/ThomsonSource-3.3.1.jar. To run the application:

    java -jar target/ThomsonSource-3.3.1.jar

The build depends on the local artifacts com.lpi:ShadowFileConverter:4.1.1 and
com.lpi:TextUtilities:1.1. Install them into the local Maven repository by
running `mvn install` in the ShadowFileConverter and TextUtilities projects
before building ThomsonSource.
