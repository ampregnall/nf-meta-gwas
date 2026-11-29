import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.util.zip.GZIPInputStream

/** Helpers for checking process outputs. */
class Result {

    /**
     * The path for an output with exactly one file. A list fails, even if it
     * has one file, because main.nf and the next process expect a path.
     */
    static Path one(value) {
        assert value instanceof CharSequence : "expected one file, but got: ${value}"
        return Paths.get(value.toString())
    }

    /**
     * Sorted file names for an output with any number of files. Old-style
     * modules return a single file as a path, and typed modules return a list.
     */
    static List<String> names(value) {
        def files = value instanceof Collection ? value : [value]
        return files.collect { Paths.get(it.toString()).fileName.toString() }.sort()
    }

    /** The lines of a text or gzipped file. */
    static List<String> lines(file) {
        def stream = Files.newInputStream(Paths.get(file.toString()))
        if (file.toString().endsWith('.gz')) {
            stream = new GZIPInputStream(stream)
        }
        return stream.withCloseable { it.getText('UTF-8').readLines() }
    }

    /** The column names of a tab-separated file. */
    static List<String> header(file) {
        return lines(file)[0].split('\t', -1) as List
    }

    /** The rows of a tab-separated file, as maps from column name to text. */
    static List<Map<String, String>> rows(file) {
        def columns = header(file)
        return lines(file).drop(1).collect { line ->
            def values = line.split('\t', -1) as List
            assert values.size() == columns.size() : "wrong number of columns: ${line}"
            [columns, values].transpose().collectEntries { it }
        }
    }

    /** Whether a number is within the given relative tolerance. */
    static boolean close(value, expected, tolerance = 1e-6) {
        def target = expected as double
        return Math.abs((value as double) - target) <= tolerance * Math.abs(target)
    }

    /** Whether a file is the kind of plot (PNG or PDF) that its name says. */
    static boolean isPlot(file) {
        def start = Files.newInputStream(Paths.get(file.toString())).withCloseable {
            new String(it.readNBytes(4), 'ISO-8859-1')
        }
        return file.toString().endsWith('.pdf') ? start == '%PDF' : start.endsWith('PNG')
    }

    /** The commands that fake tools were run with, in the task that made this output. */
    static List<String> commands(output) {
        return lines(Paths.get(output.toString()).parent.resolve('wiring-commands.txt'))
    }
}
