package org.rupicard.boot.pull;

import htsjdk.samtools.SamReader.Type;
import htsjdk.samtools.ValidationStringency;
import java.util.Collection;
import java.util.Iterator;
import org.rupicard.boot.Caps;
import org.rupicard.boot.Capture;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Stock;

/**
 * A source that can print any amount in one call. With one element per batch the loop has already
 * reached that call, even the last hasNext(), and its output can go straight to the streams.
 */
public final class AtOnce<T> implements Iterator<T> {
    private final Iterator<T> source;
    private final Rows<T> rows;
    private long delivered;

    private AtOnce(final String kind, final Iterator<T> source, final Held<? super T> held,
                   final Rows.Columns<T> columns) {
        this.source = source;
        rows = new Rows<>(kind, this, x -> Math.max(Caps.MAX_BYTES, held.bytes(x)), columns);
    }

    /** Always read one element at a time. */
    public static <T> Rows<T> rows(final String kind, final Iterator<T> source, final Held<? super T> held,
                                   final Rows.Columns<T> columns) {
        return new AtOnce<>(kind, source, held, columns).rows;
    }

    /**
     * Reads, through whatever iterator. With LENIENT one call can print without a bound: an iterator that drops or
     * groups reads takes any number of them, a SAM line prints itself for each bad tag, and a CIGAR gives a message
     * for each pair of equal indel operators. CRAM's reader logs whatever the stringency is.
     */
    public static <T> Rows<T> reads(final String kind, final ValidationStringency stringency,
                                    final Collection<Type> types, final Iterator<T> source,
                                    final Held<? super T> held, final Rows.Columns<T> columns) {
        if (stringency == null || types == null || types.isEmpty()) {
            throw new ProtocolError("a read source needs a validation stringency and at least one type");
        }
        boolean logs = stringency == ValidationStringency.LENIENT;
        for (final Type type : types) {
            logs |= type != Type.SAM_TYPE && type != Type.BAM_TYPE && type != Type.BAM_CSI_TYPE
                    && type != Type.BAM_HTSGET_TYPE;
        }
        return logs ? rows(kind, source, held, columns) : new Rows<>(kind, source, held, columns);
    }

    @Override
    public boolean hasNext() {
        return Stock.callback(() -> read(source::hasNext));
    }

    @Override
    public T next() {
        return Stock.callback(() -> {
            final T element = read(source::next);
            delivered = rows.slots().generation();
            return element;
        });
    }

    private <R> R read(final Stock.Call<R> call) throws Stock.Raised {
        // A second call after delivery could print before the loop has used the first element.
        if (delivered == rows.slots().generation()) {
            throw new ProtocolError("a second element was requested in a batch that prints at once");
        }
        final Capture.Buffer mine = Capture.swap(null);
        try {
            return Stock.call(call);
        } finally {
            Capture.swap(mine);
        }
    }
}
