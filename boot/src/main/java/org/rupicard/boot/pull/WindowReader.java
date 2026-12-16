package org.rupicard.boot.pull;

import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordIterator;
import htsjdk.samtools.SamReader;
import java.util.function.Function;
import org.rupicard.boot.ProtocolError;

/**
 * The reader an HTSJDK chain gets in a pull session: its iterators read ahead ({@link Ahead}). Only
 * what the locus iterators, the interval factory and plain iteration call is here; any other method
 * is a {@link ProtocolError}. Opening an iterator is not done ahead: it happens when it is called.
 * HTSJDK's frames are above these methods and could swallow a ProtocolError, so the session is told of
 * each ({@code misuse}).
 */
final class WindowReader implements SamReader {
    private final SamReader real;
    private final int window;
    private final long windowBytes;
    private final Ahead.Reader<SAMRecord> reader;
    private final Function<ProtocolError, ProtocolError> misuse;

    WindowReader(final SamReader real, final int window, final long windowBytes, final Ahead.Reader<SAMRecord> reader,
                 final Function<ProtocolError, ProtocolError> misuse) {
        this.real = real;
        this.window = window;
        this.windowBytes = windowBytes;
        this.reader = reader;
        this.misuse = misuse;
    }

    private ProtocolError refused(final String method) {
        return misuse.apply(new ProtocolError("SamReader." + method + " is not available in a pull session"));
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
        return new Windowed(real.iterator());
    }

    @Override
    public SAMRecordIterator queryOverlapping(final QueryInterval[] intervals) {
        return new Windowed(real.queryOverlapping(intervals));
    }

    private final class Windowed implements SAMRecordIterator {
        private final SAMRecordIterator source;
        private final Ahead<SAMRecord> ahead;

        Windowed(final SAMRecordIterator source) {
            this.source = source;
            this.ahead = new Ahead<>(source, window, windowBytes, reader);
        }

        @Override
        public boolean hasNext() {
            try {
                return ahead.hasNext();
            } catch (final ProtocolError e) {
                throw misuse.apply(e);
            }
        }

        @Override
        public SAMRecord next() {
            try {
                return ahead.next();
            } catch (final ProtocolError e) {
                throw misuse.apply(e);
            }
        }

        @Override
        public SAMRecordIterator assertSorted(final SAMFileHeader.SortOrder sortOrder) {
            if (ahead.started()) {
                throw refused("iterator().assertSorted after the first record");
            }
            source.assertSorted(sortOrder);
            return this;
        }

        @Override
        public void remove() {
            throw refused("iterator().remove");
        }

        @Override
        public void close() {
            source.close();
        }
    }

    @Override
    public Type type() {
        throw refused("type");
    }

    @Override
    public Indexing indexing() {
        throw refused("indexing");
    }

    @Override
    public SAMRecordIterator query(final String sequence, final int start, final int end, final boolean contained) {
        throw refused("query");
    }

    @Override
    public SAMRecordIterator queryOverlapping(final String sequence, final int start, final int end) {
        throw refused("queryOverlapping(String, int, int)");
    }

    @Override
    public SAMRecordIterator queryContained(final String sequence, final int start, final int end) {
        throw refused("queryContained");
    }

    @Override
    public SAMRecordIterator query(final QueryInterval[] intervals, final boolean contained) {
        throw refused("query(QueryInterval[], boolean)");
    }

    @Override
    public SAMRecordIterator queryContained(final QueryInterval[] intervals) {
        throw refused("queryContained(QueryInterval[])");
    }

    @Override
    public SAMRecordIterator queryUnmapped() {
        throw refused("queryUnmapped");
    }

    @Override
    public SAMRecordIterator queryAlignmentStart(final String sequence, final int start) {
        throw refused("queryAlignmentStart");
    }

    @Override
    public SAMRecord queryMate(final SAMRecord rec) {
        throw refused("queryMate");
    }

    @Override
    public void close() {
        throw refused("close (the owner closes the real reader)");
    }
}
