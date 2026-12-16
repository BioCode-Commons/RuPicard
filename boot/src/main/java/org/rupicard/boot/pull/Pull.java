package org.rupicard.boot.pull;

import htsjdk.samtools.AlignmentBlock;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.filter.SamRecordFilter;
import htsjdk.samtools.util.Log;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import org.rupicard.boot.Caps;
import org.rupicard.boot.Capture;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Sessions;
import org.rupicard.boot.Stock;
import org.rupicard.boot.Tally;
import org.rupicard.boot.Tokens;

/**
 * A pull session (PLAN-v2 2.2): a real HTSJDK iterator chain on the session's pump, whose Picard
 * filters are decided in Rust.
 *
 * <p>The chain gets a reader that reads up to W records ahead and, in place of each Picard filter,
 * a verdict filter. When the chain asks one about a record without a verdict, the pump suspends with
 * the flag words and mapping qualities of that record and, if still in the window, those after it.
 * Rust answers once per record, asking first for the bases of the rows that need them. A rejection's
 * values and everything printed are recorded at the point in the chain where stock has them, and travel
 * with the items in a {@link Shipment}.
 *
 * <p>Suspending, pump to Rust: u8 kind, then
 *
 * <ul>
 *   <li>VERDICTS: i32 n, n x i16 flags, n x u8 mapping quality;
 *   <li>CELLS: i32 n, then per cell asked for u8 state (0 value, 1 raised), i32 length, bytes;
 *   <li>ITEMS: a {@link Shipment};
 *   <li>THREW: the Throwable of the chain, as an exception payload ({@link Tokens#write}).
 * </ul>
 *
 * The body never returns: at the end and after a Throwable it stays suspended, so that stock's
 * close(), or another hasNext(), still runs on the pump. Resuming, Rust to pump: u8 kind, then
 *
 * <ul>
 *   <li>GO (start, or after ITEMS and THREW): nothing;
 *   <li>WANT: u8 filter, u8 column (1: bases), i32 n, n x i32 row, ascending;
 *   <li>VERDICT: i32 n, n x u8 code (0 pass, j rejected by filter j, 255 raise), then i32 m and m x
 *       (i32 row, u8 filter, i64 token; token 0 raises the cell of that filter).
 * </ul>
 */
public final class Pull {
    /** What a verdict filter evaluates when it rejects a record. */
    public static final int VALUES_NONE = 0;
    /** The lengths of {@code getAlignmentBlocks()}. */
    public static final int VALUES_BLOCK_LENGTHS = 1;

    private static final int NEED_VERDICTS = 1;
    private static final int NEED_CELLS = 2;
    private static final int NEED_ITEMS = 3;
    private static final int NEED_THREW = 4;

    private static final int IN_GO = 0;
    private static final int IN_VERDICT = 1;
    private static final int IN_WANT = 2;

    private static final int COLUMN_BASES = 1;

    private static final int UNKNOWN = 254;
    private static final int RAISE = 255;

    /**
     * The stock chain: built on, and used from, the pump only. Every call into stock's code is made
     * through {@link Stock}; what else leaves {@link #open}, {@link #hasNext} and {@link #next} is a
     * failure of ours and ends the command (L127).
     *
     * @param <T> the element type
     */
    public interface Chain<T> {
        /**
         * Builds the chain as stock builds it.
         *
         * @param reader the windowed reader, in place of the real one
         * @param verdicts one filter per Picard filter, in stock order, to set in their places
         */
        void open(SamReader reader, List<SamRecordFilter> verdicts) throws Stock.Raised;

        boolean hasNext() throws Stock.Raised;

        T next() throws Stock.Raised;

        /**
         * Writes the columns of an element, directly after {@link #next} returned it. As in
         * {@link Rows.Columns}: accessors without an effect only, and one that raises ends the run as an
         * internal error.
         */
        void write(T element, Out item) throws Throwable;
    }

    /** The limits of a session. */
    public static final class Limits {
        final int window;
        final int windowBytes;
        final int items;
        final int itemBytes;
        /** The items the loop takes at most; -1: to the end. */
        final long take;

        /**
         * Reads i32 records and i32 bytes of the window, i32 items and i32 bytes of a shipment, and i64
         * items the loop takes at most (-1: to the end).
         */
        public Limits(final In in) {
            window = in.i32();
            windowBytes = in.i32();
            items = in.i32();
            itemBytes = in.i32();
            take = in.i64();
            Caps.check(window, windowBytes);
            Caps.check(items, itemBytes);
            if (take < -1) {
                throw new ProtocolError("pull session: at most " + take + " items");
            }
        }

        /** The items the next shipment may hold after {@code shipped}: past what the loop takes, one. */
        int nextItems(final long shipped) {
            return take < 0 ? items : (int) Math.min(items, Math.max(1, take - shipped));
        }
    }

    /** A value of a second-stage column, or the Throwable its accessor raised. */
    private static final class Cell {
        final int filter;
        final Cell next;
        byte[] value;
        Stock.Raised error;
        final Capture.Buffer printed = new Capture.Buffer();

        Cell(final int filter, final Cell next) {
            this.filter = filter;
            this.next = next;
        }
    }

    private final Chain<Object> chain;
    private final SamReader real;
    private final int[] values;
    private final Limits limits;
    private final Window window = new Window();
    private final Shipment shipment = new Shipment();
    /** Items of all shipments so far. */
    private long shipped;
    private Sessions.Pump pump;
    /** True once the chain was built, and Rust was told so. Building it can read any number of records too. */
    private boolean built;

    @SuppressWarnings("unchecked")
    private Pull(final SamReader real, final Chain<?> chain, final int[] values, final Limits limits) {
        this.real = real;
        // it gets back only what it returned itself
        this.chain = (Chain<Object>) chain;
        this.values = values;
        this.limits = limits;
    }

    /**
     * Opens a session (a family's open operation): answers OK with i64 session. Installs the
     * thread-aware streams.
     *
     * @param values per Picard filter, what it evaluates when it rejects a record
     */
    public static int open(final SamReader real, final Chain<?> chain, final int[] values, final Limits limits,
                           final Out out) {
        if (values.length >= UNKNOWN) {
            throw new ProtocolError(values.length + " filters");
        }
        installCapture();
        return Sessions.open(new Pull(real, chain, values.clone(), limits)::run, out);
    }

    /** Installs the thread-aware streams, for HTSJDK's log as well. */
    public static void installCapture() {
        final PrintStream log = Log.getGlobalPrintStream();
        Capture.install();
        final PrintStream c = Capture.standingFor(log);
        if (c == null) {
            throw new ProtocolError("HTSJDK's log does not go to a standard stream");
        }
        if (c != log) {
            Log.setGlobalPrintStream(c);
        }
    }

    /**
     * Runs a task on the suspended pump of a pull session. It prints directly: Rust has released what
     * came before it, and nothing after it has happened.
     */
    public static int task(final long session, final Sessions.Task task, final Out out) throws Stock.Raised {
        return Sessions.task(session, () -> {
            final Capture.Buffer mine = Capture.swap(null);
            try {
                return task.run();
            } finally {
                Capture.swap(mine);
            }
        }, out);
    }

    /**
     * The body. What stock's calls raise reaches Rust through {@link #raise}; so whatever leaves the
     * body is a failure of our own work, and never a token (L127).
     */
    private byte[] run(final Sessions.Pump p, final byte[] first) {
        try {
            return serve(p, first);
        } catch (final Sessions.Closed c) {
            throw c;
        } catch (final Throwable t) {
            throw ProtocolError.of("pull session", t);
        }
    }

    private byte[] serve(final Sessions.Pump p, final byte[] first) throws Throwable {
        pump = p;
        go(first);
        Capture.swap(shipment.printed());
        final List<SamRecordFilter> filters = new ArrayList<>();
        for (int j = 1; j <= values.length; j++) {
            filters.add(new VerdictFilter(j));
        }
        final WindowReader reader = new WindowReader(real, limits.window, limits.windowBytes, window, this::due);
        final List<SamRecordFilter> verdicts = Collections.unmodifiableList(filters);
        try {
            chain.open(reader, verdicts);
        } catch (final Stock.Raised e) {
            raise(e);
            throw new ProtocolError("pull session: its chain was not built");
        }
        // Rust's start() ends here: stock does other things between building the iterator and using it
        ship(Shipment.MORE);
        built = true;
        while (true) {
            final boolean more;
            Object element = null;
            try {
                more = chain.hasNext();
                if (more) {
                    element = chain.next();
                }
            } catch (final Stock.Raised e) {
                raise(e);
                continue;
            }
            if (!more) {
                ship(Shipment.END);
                throw new ProtocolError("pull session: resumed after its end");
            }
            if (element == null) {
                throw new ProtocolError("pull session: next() returned null");
            }
            chain.write(element, shipment.item());
            shipment.mark();
            if (shipment.items() >= limits.nextItems(shipped)
                    || shipment.bytes() + shipment.marked() >= limits.itemBytes) {
                ship(Shipment.MORE);
            }
        }
    }

    /** Delivers what came before {@code e}, then {@code e}. Returns when Rust goes on after it. */
    private void raise(final Stock.Raised e) {
        shipment.abandon();
        if (!shipment.isEmpty()) {
            ship(Shipment.THREW);
        }
        final Out payload = Out.onHeap();
        Tokens.write(payload, e, e.context());
        final Out d = Out.onHeap();
        d.i8(NEED_THREW);
        payload.copyTo(d);
        go(pump.need(d::copyTo));
    }

    private void ship(final int tail) {
        if (shipment.items() > 0) {
            Tally.batch("pull-items", shipment.items());
            shipped += shipment.items();
        }
        go(pump.need(out -> {
            out.i8(NEED_ITEMS);
            shipment.write(tail, out);
        }));
    }

    private static In input(final byte[] b) {
        return new In(ByteBuffer.wrap(b).order(ByteOrder.LITTLE_ENDIAN));
    }

    private void go(final byte[] b) {
        final In in = input(b);
        final int kind = in.u8();
        if (kind != IN_GO) {
            throw new ProtocolError("pull session: input kind " + kind + " where it may only go on");
        }
        in.end();
    }

    /** The chain reads on, so it writes no item now: what it has rejected since the last one may have to go. */
    private void due() {
        if (shipment.isDue()) {
            ship(built ? Shipment.MORE : Shipment.OPENING);
        }
    }

    // --- records -----------------------------------------------------------------------------

    /** Kept on the record itself if it leaves the window. Must not point back to the session. */
    private static final class Row {
        final SAMRecord record;
        final long number;
        int code = UNKNOWN;
        Cell cells;
        int raiseAt;
        /** Null for the error of that filter's cell. */
        Stock.Raised raised;

        Row(final SAMRecord record, final long number) {
            this.record = record;
            this.number = number;
        }
    }

    private final class Window implements WindowReader.Records {
        // The interval iterator and FilteringSamIterator's peek can each look one record past a filter's row.
        private static final int RECENT = 3;
        /** Private to this session. HTSJDK omits transient attributes from SAM tags, equals and hashCode. */
        private final Object key = new Object();
        /** The last few deliveries, then what is still ahead. */
        private final ArrayDeque<Row> rows = new ArrayDeque<>();
        private int taken;
        private long number;
        /** The filters ask in turn about this record, then move on in reading order. */
        private Row current;

        @Override
        public void opened() {
            // A reader has one iterator at a time. The last one may have closed in the middle of a window.
            while (rows.size() > taken) {
                rows.removeLast();
            }
        }

        @Override
        public long read(final SAMRecord r) {
            if (r == null) {
                throw new ProtocolError("pull session: the reader returned null");
            }
            if (values.length == 0) {
                return Held.BESIDE + Held.read(r);
            }
            rows.addLast(new Row(r, ++number));
            return Held.BESIDE + Held.VERDICT + Held.read(r);
        }

        @Override
        public void taken() {
            if (values.length == 0) {
                return;
            }
            if (++taken > RECENT) {
                // Only the chain knows whether it dropped this record or still holds it. Leave the
                // verdict, including any output and Throwable, with the record itself in case it asks.
                final Row old = removeFirst();
                old.record.setTransientAttribute(key, old);
            }
        }

        private Row removeFirst() {
            taken--;
            return rows.removeFirst();
        }

        /** Once a later delivery is asked about, the earlier ones were dropped. */
        private Row recent(final SAMRecord r) {
            while (taken > 0 && rows.getFirst().record != r) {
                removeFirst();
            }
            return taken == 0 ? null : rows.getFirst();
        }

        Row locate(final SAMRecord r) {
            if (current != null && current.record == r) {
                return current;
            }
            final Row held = r == null ? null : (Row) r.removeTransientAttribute(key);
            final Row row = held != null ? held : recent(r);
            if (row == null || row.record != r || current != null && row.number <= current.number) {
                throw new ProtocolError(
                        "a filter was asked about a record that the session did not read, or asked again");
            }
            if (row.code == UNKNOWN) {
                // In the deque, verdicts always form a prefix. A record held longer stands on its own.
                demand(held != null || limits.window == 1 ? new Row[] {row} : rows.toArray(Row[]::new));
            }
            if (held == null) {
                removeFirst();
            }
            current = row;
            return row;
        }
    }

    // --- verdicts ----------------------------------------------------------------------------

    /** Suspends for the verdicts of these records, in reading order. */
    private void demand(final Row[] rows) {
        final int n = rows.length;
        Tally.batch("pull-window", n);
        final Out d = Out.onHeap();
        d.i8(NEED_VERDICTS);
        d.i32(n);
        for (int k = 0; k < n; k++) {
            d.i16(rows[k].record.getFlags());
        }
        for (int k = 0; k < n; k++) {
            d.i8(rows[k].record.getMappingQuality());
        }
        In in = input(pump.need(d::copyTo));
        int kind = in.u8();
        while (kind == IN_WANT) {
            in = input(pump.need(cells(in, rows)::copyTo));
            kind = in.u8();
        }
        if (kind != IN_VERDICT) {
            throw new ProtocolError("pull session: input kind " + kind + " where verdicts are due");
        }
        if (in.count(1) != n) {
            throw new ProtocolError("pull session: verdicts for another number of records than " + n);
        }
        for (int k = 0; k < n; k++) {
            final int code = in.u8();
            if (code > values.length && code != RAISE) {
                throw new ProtocolError("pull session: verdict " + code + " with " + values.length + " filters");
            }
            rows[k].code = code;
        }
        final int m = in.count(13);
        for (int k = 0; k < m; k++) {
            final int row = in.i32();
            final int filter = in.u8();
            final long token = in.i64();
            if (row < 0 || row >= n || rows[row].code != RAISE || rows[row].raiseAt != 0 || filter < 1
                    || filter > values.length) {
                throw new ProtocolError("pull session: raise of row " + row + " at filter " + filter);
            }
            rows[row].raiseAt = filter;
            if (token != 0) {
                // from here on the session owns it, whether the chain gets that far or not
                rows[row].raised = Stock.again(token);
            }
        }
        in.end();
        for (int k = 0; k < n; k++) {
            if (rows[k].code == RAISE && rows[k].raiseAt == 0) {
                throw new ProtocolError("pull session: row " + k + " raises nothing");
            }
        }
    }

    /** Evaluates a second-stage column for the rows asked for. */
    private Out cells(final In in, final Row[] rows) {
        final int filter = in.u8();
        final int column = in.u8();
        if (filter < 1 || filter > values.length || column != COLUMN_BASES) {
            throw new ProtocolError("pull session: column " + column + " for filter " + filter);
        }
        final int m = in.count(4);
        final Out d = Out.onHeap();
        d.i8(NEED_CELLS);
        d.i32(m);
        int last = -1;
        for (int k = 0; k < m; k++) {
            final int row = in.i32();
            if (row <= last || row >= rows.length) {
                throw new ProtocolError("pull session: cell of row " + row);
            }
            last = row;
            final Row x = rows[row];
            final Cell c = new Cell(filter, x.cells);
            x.cells = c;
            final Capture.Buffer mine = Capture.swap(c.printed);
            try {
                c.value = Stock.call(x.record::getReadBases);
            } catch (final Stock.Raised e) {
                c.error = e;
            } finally {
                Capture.swap(mine);
            }
            d.i8(c.error == null ? 0 : 1);
            d.i32(c.error == null ? c.value.length : 0);
            if (c.error == null) {
                d.bytes(c.value);
            }
            c.value = null;
        }
        in.end();
        return d;
    }

    /** Stands where stock has its j-th Picard filter. */
    private final class VerdictFilter implements SamRecordFilter {
        private final int j;

        VerdictFilter(final int j) {
            this.j = j;
        }

        @Override
        public boolean filterOut(final SAMRecord r) {
            return Stock.callback(() -> decide(r));
        }

        private boolean decide(final SAMRecord r) throws Stock.Raised {
            final Row row = window.locate(r);
            // what reading this filter's column printed happens here
            Cell c = row.cells;
            while (c != null && c.filter != j) {
                c = c.next;
            }
            if (c != null) {
                shipment.printed().append(c.printed);
            }
            final int code = row.code;
            if (code == RAISE && row.raiseAt == j) {
                final Stock.Raised e = row.raised != null ? row.raised : c == null ? null : c.error;
                if (e == null) {
                    throw new ProtocolError("pull session: filter " + j + " raises nothing");
                }
                throw e;
            }
            if (code == j || j == values.length) {
                shipment.log().i8(code == j ? j : 0);
                shipment.logged();
            }
            if (code == j && values[j - 1] == VALUES_BLOCK_LENGTHS) {
                blockLengths(r);
            }
            return code == j;
        }

        /** Logs the values of a rejection, evaluated here, where stock evaluates them. */
        private void blockLengths(final SAMRecord r) throws Stock.Raised {
            final Out log = shipment.log();
            final List<AlignmentBlock> blocks;
            try {
                blocks = Stock.call(r::getAlignmentBlocks);
            } catch (final Stock.Raised e) {
                log.i32(-1);
                throw e;
            }
            log.i32(blocks.size());
            for (final AlignmentBlock b : blocks) {
                log.i32(b.getLength());
            }
        }

        @Override
        public boolean filterOut(final SAMRecord first, final SAMRecord second) {
            return Stock.callback(() -> {
                throw new ProtocolError("pull session: filtering by pair is not available");
            });
        }
    }

    /** What the values of a filter may be, for a family that reads them from a request. */
    public static int[] readValues(final In in) {
        final int[] v = new int[in.count(1)];
        for (int i = 0; i < v.length; i++) {
            v[i] = in.u8();
            if (v[i] > VALUES_BLOCK_LENGTHS) {
                throw new ProtocolError("reject values " + v[i]);
            }
        }
        return Arrays.copyOf(v, v.length);
    }
}
