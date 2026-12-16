package org.rupicard.boot.pull;

import java.util.Iterator;
import org.rupicard.boot.Caps;
import org.rupicard.boot.Capture;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Tally;
import org.rupicard.boot.Tokens;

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
    /** Writes the columns of an element. Only accessors without an effect may be used here (M12). */
    public interface Columns<T> {
        void write(T element, Out item) throws Throwable;
    }

    private final String kind;
    private final Iterator<T> source;
    private final Columns<T> columns;
    private final Slots slots = new Slots();
    private final Shipment shipment = new Shipment();
    private Throwable error;
    private boolean ended;

    /** @param kind the source kind in the tally */
    public Rows(final String kind, final Iterator<T> source, final Columns<T> columns) {
        this.kind = kind;
        this.source = source;
        this.columns = columns;
        Pull.installCapture();
    }

    @Override
    public Slots slots() {
        return slots;
    }

    /**
     * NEXT: i32 record cap, i32 byte cap. Answers i32 generation and a shipment. The batch ends with the
     * element that reaches the byte cap.
     */
    public int next(final In in, final Out out) {
        final int maxRecords = in.i32();
        final int maxBytes = in.i32();
        in.end();
        Caps.check(maxRecords, maxBytes);
        slots.next();
        if (error != null) {
            final Throwable t = error;
            error = null;
            return Tokens.raise(out, t);
        }
        if (ended) {
            throw new ProtocolError("batch requested past the end");
        }
        final Capture.Buffer mine = Capture.swap(shipment.printed());
        try {
            while (shipment.items() < maxRecords && shipment.bytes() < maxBytes) {
                if (!source.hasNext()) {
                    ended = true;
                    break;
                }
                final T x = source.next();
                columns.write(x, shipment.item());
                slots.add(x);
                shipment.mark();
            }
        } catch (final ProtocolError e) {
            throw e;
        } catch (final Throwable t) {
            shipment.abandon();
            if (shipment.isEmpty()) {
                return Tokens.raise(out, t);
            }
            error = t;
        } finally {
            Capture.swap(mine);
        }
        if (shipment.items() > 0) {
            Tally.batch(kind, shipment.items());
        }
        out.i32(slots.generation());
        shipment.write(error != null ? Shipment.THREW : ended ? Shipment.END : Shipment.MORE, out);
        return Status.OK;
    }
}
