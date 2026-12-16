package org.rupicard.boot.pull;

import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;
import htsjdk.samtools.SamReader;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Stock;

/**
 * The reader an HTSJDK chain gets in a pull session: its iterators read ahead ({@link Ahead}). Only
 * what the locus iterators, the interval factory and plain iteration call is here; any other method
 * is a {@link ProtocolError}. Opening an iterator is not done ahead: it happens when it is called.
 * HTSJDK's frames are above these methods, so what is ours in them runs in {@link Stock#callback}.
 */
final class WindowReader implements SamReader {
    /** The session sees both when a record is read and when the chain actually takes it. */
    interface Records extends Ahead.Reader<SAMRecord> {
        void opened();

        void taken();
    }

    private final SamReader real;
    private final int window;
    private final long windowBytes;
    private final Records reader;
    /** Runs before each record is handed to the chain. */
    private final Runnable before;

    WindowReader(final SamReader real, final int window, final long windowBytes, final Records reader,
                 final Runnable before) {
        this.real = real;
        this.window = window;
        this.windowBytes = windowBytes;
        this.reader = reader;
        this.before = before;
    }

    private static <T> T refused(final String method) {
        return Stock.callback(() -> {
            throw new ProtocolError("SamReader." + method + " is not available in a pull session");
        });
    }

    @Override
    public SAMFileHeader getFileHeader() {
        return real.getFileHeader();
    }

    @Override
    public String getResourceDescription() {
        return real.getResourceDescription();
    }

    @Override
    public boolean hasIndex() {
        return real.hasIndex();
    }

    @Override
    public SAMRecordIterator iterator() {
        return Stock.callback(() -> new Windowed(Stock.call(real::iterator)));
    }

    @Override
    public SAMRecordIterator queryOverlapping(final QueryInterval[] intervals) {
        return Stock.callback(() -> new Windowed(Stock.call(() -> real.queryOverlapping(intervals))));
    }

    private final class Windowed implements SAMRecordIterator {
        private final SAMRecordIterator source;
        private final Ahead<SAMRecord> ahead;

        Windowed(final SAMRecordIterator source) {
            this.source = source;
            this.ahead = new Ahead<>(source, window, windowBytes, reader);
            reader.opened();
        }

        @Override
        public boolean hasNext() {
            return Stock.callback(ahead::hasNext);
        }

        @Override
        public SAMRecord next() {
            return Stock.callback(() -> {
                before.run();
                final SAMRecord r = ahead.next();
                reader.taken();
                return r;
            });
        }

        @Override
        public SAMRecordIterator assertSorted(final SAMFileHeader.SortOrder sortOrder) {
            if (ahead.started()) {
                return refused("iterator().assertSorted after the first record");
            }
            source.assertSorted(sortOrder);
            return this;
        }

        @Override
        public void remove() {
            refused("iterator().remove");
        }

        @Override
        public void close() {
            source.close();
        }
    }

    @Override
    public Type type() {
        return refused("type");
    }

    @Override
    public Indexing indexing() {
        return refused("indexing");
    }

    @Override
    public SAMRecordIterator query(final String sequence, final int start, final int end, final boolean contained) {
        return refused("query");
    }

    @Override
    public SAMRecordIterator queryOverlapping(final String sequence, final int start, final int end) {
        return refused("queryOverlapping(String, int, int)");
    }

    @Override
    public SAMRecordIterator queryContained(final String sequence, final int start, final int end) {
        return refused("queryContained");
    }

    @Override
    public SAMRecordIterator query(final QueryInterval[] intervals, final boolean contained) {
        return refused("query(QueryInterval[], boolean)");
    }

    @Override
    public SAMRecordIterator queryContained(final QueryInterval[] intervals) {
        return refused("queryContained(QueryInterval[])");
    }

    @Override
    public SAMRecordIterator queryUnmapped() {
        return refused("queryUnmapped");
    }

    @Override
    public SAMRecordIterator queryAlignmentStart(final String sequence, final int start) {
        return refused("queryAlignmentStart");
    }

    @Override
    public SAMRecord queryMate(final SAMRecord rec) {
        return refused("queryMate");
    }

    @Override
    public void close() {
        refused("close (the owner closes the real reader)");
    }
}
