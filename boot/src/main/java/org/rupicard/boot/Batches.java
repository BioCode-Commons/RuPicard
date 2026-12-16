package org.rupicard.boot;

/**
 * Record batches (docs/BOUNDARY.md, "Batches"). A batch is filled greedily and contiguously from
 * a source, up to the record cap and the byte cap the core sends with each request. It always
 * holds at least one record: a record larger than the byte cap travels alone. A record that would
 * overflow a non-empty batch waits for the next one.
 *
 * <p>An exception while producing a record ends the batch at the last good record: the records
 * before it are delivered, and the exception is raised (as a token) by the next request, which is
 * where stock would have met it.
 *
 * <p>Response: i32 count, u8 flags (bit 0: the source is exhausted), then count x (i32 length,
 * bytes).
 */
public final class Batches {
    private Batches() {}

    /** Largest record cap the core may send (PLAN-v2 2.1). */
    public static final int MAX_RECORDS = 65_536;
    /** Largest byte cap the core may send. */
    public static final int MAX_BYTES = 32 << 20;

    /** A producer of encoded records. */
    public interface Source {
        /** The next record's encoding, or null at the end. May raise (a decode error). */
        byte[] next() throws Stock.Raised;

        /** The kind reported in the tally (for example "reads"). */
        String kind();
    }

    /** A source and its look-ahead state. */
    public static final class Cursor {
        final Source source;
        private byte[] pending;
        private Pending error;
        private boolean exhausted;

        public Cursor(final Source source) {
            this.source = source;
        }
    }

    /** NEXT: i32 record cap, i32 byte cap. */
    public static int next(final Cursor c, final In in, final Out out) throws Stock.Raised {
        final int maxRecords = in.i32();
        final int maxBytes = in.i32();
        in.end();
        if (maxRecords < 1 || maxRecords > MAX_RECORDS) {
            throw new ProtocolError("record cap " + maxRecords + " outside 1.." + MAX_RECORDS);
        }
        if (maxBytes < 1 || maxBytes > MAX_BYTES) {
            throw new ProtocolError("byte cap " + maxBytes + " outside 1.." + MAX_BYTES);
        }
        if (c.error != null) {
            final Pending e = c.error;
            c.error = null;
            c.exhausted = true;
            throw e.fetch();
        }
        final Out body = Out.onHeap();
        int n = 0;
        long bytes = 0;
        while (n < maxRecords && !c.exhausted) {
            byte[] r = c.pending;
            c.pending = null;
            if (r == null) {
                try {
                    r = c.source.next();
                } catch (final Stock.Raised e) {
                    if (n == 0) {
                        c.exhausted = true;
                        throw e;
                    }
                    c.error = Pending.readAhead(e);
                    break;
                }
                if (r == null) {
                    c.exhausted = true;
                    break;
                }
            }
            if (n > 0 && bytes + r.length > maxBytes) {
                c.pending = r;
                break;
            }
            body.i32(r.length);
            body.bytes(r);
            bytes += r.length;
            n++;
        }
        if (n > 0) {
            Tally.batch(c.source.kind(), n);
        }
        out.i32(n);
        out.i8(c.exhausted && c.pending == null && c.error == null ? 1 : 0);
        out.bytes(body.toByteArray());
        return Status.OK;
    }
}
