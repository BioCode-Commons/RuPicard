package org.rupicard.boot.pull;

import java.util.Iterator;
import org.rupicard.boot.Capture;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Stock;

/**
 * Performs an iterator's {@code hasNext()} and {@code next()} up to a window of elements ahead, and
 * gives each outcome to the consumer when it makes that call: the element, the end, or the Throwable,
 * after releasing what the operation printed into the consumer's buffer. Relative to everything the
 * consumer does, each operation therefore takes effect where it does without the window.
 *
 * <p>A window of one element performs each operation when it is called and records nothing.
 *
 * <p>The operations ahead alternate {@code hasNext()}, {@code next()}. A consumer may call
 * {@code hasNext()} again before {@code next()} and gets the same answer, which is what the source
 * would give; it may call {@code next()} without {@code hasNext()}, and then an error of either
 * surfaces there.
 *
 * @param <T> the element type
 */
public final class Ahead<T> {
    /** What the owner does with an element when it is really read. */
    public interface Reader<T> {
        /** Registers the element and estimates the bytes it holds, without changing it. */
        long read(T element);
    }

    private static final class Outcome<T> {
        final boolean isNext;
        boolean more;
        T element;
        Stock.Raised error;
        Capture.Buffer printed;

        Outcome(final boolean isNext) {
            this.isNext = isNext;
        }

        /** The bytes of what the operation printed. */
        long printed() {
            return printed == null ? 0L : printed.bytes();
        }
    }

    private final Iterator<T> source;
    private final int window;
    private final long windowBytes;
    private final Reader<T> reader;
    private final java.util.ArrayDeque<Outcome<T>> outcomes = new java.util.ArrayDeque<>();
    private Capture.Buffer spare = new Capture.Buffer();
    /** The answer of the last hasNext() delivered, until next() follows it. */
    private Boolean answered;

    private boolean started;

    public Ahead(final Iterator<T> source, final int window, final long windowBytes, final Reader<T> reader) {
        if (window < 1 || windowBytes < 1) {
            throw new IllegalArgumentException("window of " + window + " elements, " + windowBytes + " bytes");
        }
        this.source = source;
        this.window = window;
        this.windowBytes = windowBytes;
        this.reader = reader;
    }

    /** True once an operation was performed. */
    boolean started() {
        return started;
    }

    public boolean hasNext() throws Stock.Raised {
        started = true;
        if (window == 1) {
            return Stock.call(source::hasNext);
        }
        if (answered != null) {
            return answered;
        }
        if (outcomes.isEmpty()) {
            fill();
        }
        final Outcome<T> o = deliver();
        answered = o.more;
        return answered;
    }

    public T next() throws Stock.Raised {
        started = true;
        if (window == 1) {
            final T t = Stock.call(source::next);
            read(t);
            return t;
        }
        if (answered == null && !hasNext() || !answered) {
            // past the end: the source itself raises what it raises
            final T t = Stock.call(source::next);
            read(t);
            answered = null;
            return t;
        }
        answered = null;
        return deliver().element;
    }

    /** Takes the next outcome: releases its output, then raises its error if it has one. */
    private Outcome<T> deliver() throws Stock.Raised {
        final Outcome<T> o = outcomes.remove();
        if (o.printed != null) {
            final Capture.Buffer mine = Capture.current();
            if (mine == null) {
                throw new ProtocolError("captured output has no buffer to go to");
            }
            mine.append(o.printed);
        }
        if (o.error != null) {
            answered = null;
            throw o.error;
        }
        return o;
    }

    /** The owner's work on an element, outside of the source's own calls: not an outcome (L127). */
    private long read(final T element) {
        try {
            return reader.read(element);
        } catch (final Throwable t) {
            throw ProtocolError.of("an element read could not be kept", t);
        }
    }

    private void fill() {
        long bytes = 0;
        for (int n = 0; n < window && bytes < windowBytes; n++) {
            final Outcome<T> h = perform(false);
            if (h.error != null || !h.more) {
                return;
            }
            final Outcome<T> x = perform(true);
            if (x.error != null) {
                return;
            }
            bytes += read(x.element) + h.printed() + x.printed();
        }
    }

    private Outcome<T> perform(final boolean isNext) {
        final Outcome<T> o = new Outcome<>(isNext);
        final Capture.Buffer mine = Capture.swap(spare);
        try {
            if (isNext) {
                o.element = Stock.call(source::next);
            } else {
                o.more = Stock.call(source::hasNext);
            }
        } catch (final Stock.Raised e) {
            o.error = e;
        } finally {
            Capture.swap(mine);
        }
        if (!spare.isEmpty()) {
            o.printed = spare;
            spare = new Capture.Buffer();
        }
        outcomes.add(o);
        return o;
    }
}
