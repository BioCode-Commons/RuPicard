package org.rupicard.boot.pull;

import org.rupicard.boot.Capture;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;

/**
 * What one answer carries to Rust: items (records, loci), what was printed, and the consumption log,
 * with the position in both that held when each item was complete. Rust commits output and log
 * entries only up to the item it has reached; what lies beyond is dropped when it stops.
 *
 * <p>Layout: u8 tail (0 more, 1 end, 2 the next request raises, 3 a session's chain is still being built);
 * the printed calls ({@link Capture.Buffer#write}); i32 entries, i32 bytes and the log; i32 items, then per item i32 printed
 * calls before its completion, i32 log entries before it, i32 length; then the items' bytes.
 */
public final class Shipment {
    public static final int MORE = 0;
    public static final int END = 1;
    public static final int THREW = 2;
    public static final int OPENING = 3;

    /** Delivered without an item from here on: a round trip costs little against this many records. */
    private static final int LOG_BYTES = 1 << 16;
    private static final int PRINTED_CALLS = 1 << 10;
    /** Bytes written in a shipment whose writers serve the next one too. */
    private static final int KEPT = 1 << 15;

    /** Where the calls printed for this consumer are recorded. */
    private final Capture.Buffer printed = new Capture.Buffer();

    private Out log = Out.onHeap();
    private int entries;
    private Out items = Out.onHeap();
    private int start;
    private int n;
    private int[] marks = new int[3 * 16];

    Capture.Buffer printed() {
        return printed;
    }

    /** The log, to write one entry to; {@link #logged} completes it. */
    Out log() {
        return log;
    }

    void logged() {
        entries++;
    }

    /** The item being written. */
    Out item() {
        return items;
    }

    /**
     * True when so much was consumed or printed since the last delivery that it has to go, although
     * no item is complete: a source that rejects every record would fill the heap, where stock keeps
     * nothing of them. Rust commits what follows the last item when the loop asks for the next one.
     */
    boolean isDue() {
        return items.size() == start && (log.size() >= LOG_BYTES || printed.size() >= PRINTED_CALLS
                || printed.bytes() >= LOG_BYTES);
    }

    /** Completes the item: everything printed and logged so far belongs to it or to earlier ones. */
    void mark() {
        if (3 * n == marks.length) {
            marks = java.util.Arrays.copyOf(marks, 2 * marks.length);
        }
        marks[3 * n] = printed.size();
        marks[3 * n + 1] = entries;
        marks[3 * n + 2] = items.size() - start;
        start = items.size();
        n++;
    }

    /** Forgets an item whose writing was interrupted. */
    void abandon() {
        items.truncate(start);
    }

    int items() {
        return n;
    }

    /** What it holds: the items, and what was printed. */
    long bytes() {
        return items.size() + printed.bytes();
    }

    /** Two positions and a length per item. Rows already counts them in {@link Held#BESIDE}. */
    long marked() {
        return 12L * n;
    }

    /** True when there is nothing to deliver. */
    boolean isEmpty() {
        return n == 0 && entries == 0 && printed.isEmpty();
    }

    /** Writes everything and starts the next shipment. */
    void write(final int tail, final Out out) {
        try {
            put(tail, out);
        } catch (final Throwable t) {
            throw ProtocolError.of("a shipment could not be written", t);
        }
    }

    private void put(final int tail, final Out out) {
        out.i8(tail);
        printed.write(out);
        out.i32(entries);
        out.i32(log.size());
        log.copyTo(out);
        out.i32(n);
        for (int i = 0; i < 3 * n; i++) {
            out.i32(marks[i]);
        }
        final boolean large = items.size() > KEPT;
        out.take(items);
        if (large) {
            items = Out.onHeap();
        }
        log = restart(log);
        if (marks.length > KEPT / 4) {
            marks = new int[3 * 16];
        }
        entries = 0;
        start = 0;
        n = 0;
    }

    /**
     * Keeps a small writer for the next shipment, so that small ones allocate little. A large one goes:
     * the sources that are open at once would hold one each (L214).
     */
    private static Out restart(final Out o) {
        if (o.size() > KEPT) {
            return Out.onHeap();
        }
        o.reset();
        return o;
    }
}
