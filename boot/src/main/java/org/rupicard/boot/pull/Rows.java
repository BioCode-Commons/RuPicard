package org.rupicard.boot.pull;

import java.util.Iterator;
import org.rupicard.boot.Caps;
import org.rupicard.boot.Capture;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.Pending;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
import org.rupicard.boot.Tally;

/**
 * The elements of a loop {@code while (it.hasNext()) { x = it.next(); ... }} whose body is in Rust,
 * in batches. Each batch is a {@link Shipment}: every element with the position in the captured
 * output at which {@code next()} returned it, so Rust releases what HTSJDK printed while reading
 * element k before its own effects for element k, and after those for element k - 1. An error ends
 * the batch and is raised by the next request, which Rust makes when its loop gets there.
 *
 * <p>The elements stay behind as window slots ({@link Slots}) until the next batch.
 *
 * @param <T> the element type
 */
public final class Rows<T> implements Slots.Holder {
    /**
     * Writes the columns of an element. Runs directly after the {@code next()} that returned it, before
     * any other call on the source: a family may also note here what the reader's state is (L102). Only
     * accessors without an effect may be used (M12); one that throws is not, and ends the run as an
     * internal error.
     */
    public interface Columns<T> {
        void write(T element, Out item) throws Throwable;
    }

    private final String kind;
    private final Iterator<T> source;
    private final Held<? super T> held;
    private final Columns<T> columns;
    private final Slots slots = new Slots();
    private final Shipment shipment = new Shipment();
    private Pending error;
    private boolean ended;

    /**
     * @param kind the source kind in the tally
     * @param held what an element holds while it is a slot: {@link Held#read}, {@link Held#variant}
     */
    public Rows(final String kind, final Iterator<T> source, final Held<? super T> held, final Columns<T> columns) {
        this.kind = kind;
        this.source = source;
        this.held = held;
        this.columns = columns;
        Pull.installCapture();
    }

    @Override
    public Slots slots() {
        return slots;
    }

    /**
     * NEXT: i32 record cap, i32 byte cap. Answers i64 generation and a shipment. The batch ends with the
     * element that reaches a cap; the byte cap holds for the columns and what the elements hold together.
     * Starts the next generation, also when it raises.
     */
    public int next(final In in, final Out out) throws Stock.Raised {
        final int maxRecords = in.i32();
        final int maxBytes = in.i32();
        in.end();
        Caps.check(maxRecords, maxBytes);
        slots.advance();
        if (error != null) {
            final Pending e = error;
            error = null;
            throw e.fetch();
        }
        if (ended) {
            throw new ProtocolError("batch requested past the end");
        }
        final Capture.Buffer mine = Capture.swap(shipment.printed());
        try {
            long holds = 0;
            while (shipment.items() < maxRecords && shipment.bytes() + holds < maxBytes) {
                if (!Stock.call(source::hasNext)) {
                    ended = true;
                    break;
                }
                holds += keep(Stock.call(source::next));
            }
        } catch (final Stock.Raised e) {
            shipment.abandon();
            if (shipment.isEmpty()) {
                throw e;
            }
            error = Pending.readAhead(e);
        } finally {
            Capture.swap(mine);
        }
        if (shipment.items() > 0) {
            Tally.batch(kind, shipment.items());
        }
        out.i64(slots.generation());
        shipment.write(error != null ? Shipment.THREW : ended ? Shipment.END : Shipment.MORE, out);
        return Status.OK;
    }

    /** Returns what the element holds. */
    private long keep(final T x) {
        if (x == null) {
            throw new ProtocolError(kind + ": next() returned null");
        }
        try {
            columns.write(x, shipment.item());
            slots.put(x);
            shipment.mark();
            return Held.BESIDE + held.bytes(x);
        } catch (final Throwable t) {
            throw ProtocolError.of(kind + ": an element read could not be kept", t);
        }
    }
}
