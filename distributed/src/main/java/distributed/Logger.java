// Logger.java
package distributed;

import java.time.LocalDateTime;
import java.time.format.DateTimeFormatter;

public class Logger {
    private static final DateTimeFormatter FORMATTER = DateTimeFormatter.ofPattern("HH:mm:ss.SSS");

    public static synchronized void log(String message, LogLevel level, int rank) {
        String time = LocalDateTime.now().format(FORMATTER);
        System.out.printf("[%s] [Rank %d] [%s] %s%n", time, rank, level, message);
    }

    public static void log(String message, LogLevel level) {
        log(message, level, -1);
    }
}
