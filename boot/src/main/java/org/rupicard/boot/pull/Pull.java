package org.rupicard.boot.pull;

import htsjdk.samtools.AlignmentBlock;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.filter.SamRecordFilter;
import htsjdk.samtools.util.Log;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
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
import org.rupicard.boot.Tally;
import org.rupicard.boot.Tokens;

/**
 * A pull session (PLAN-v2 2.2): a real HTSJDK iterator chain on the session's pump, whose Picard
 * filters are decided in Rust.
 *
 * <p>The chain gets a reader that reads up to W records ahead and, in place of each Picard filter,
 * a verdict filter. When the chain asks one about a record without a verdict, the pump suspends with
 * the flag words and mapping qualities of the records read so far, and Rust answers one verdict per
 * record, asking first for the bases of the rows that need them. A rejection's values and everything
 * printed are recorded at the point in the chain where stock has them, and travel with the items in a
 * {@link Shipment}.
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
 *       (i32 row, u8 filter, i32 token; token 0 raises the cell of that filter).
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
     * The stock chain: built on, and used from, the pump only. What {@link #open}, {@link #hasNext} and
     * {@link #next} raise goes to Rust as raised by stock, so they make stock's calls and do nothing
     * else (L127).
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
        void open(SamReader reader, List<SamRecordFilter> verdicts) throws Throwable;

        boolean hasNext() throws Throwable;

        T next() throws Throwable;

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
        Throwable error;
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
    private final Shipment shipment = new Shipment();
    /** Items of all shipments so far. */
    private long shipped;
    private Sessions.Pump pump;
    /** A misuse met under HTSJDK frames, which could swallow it: raised at the next suspension. */
    private ProtocolError fault;

    // records read and not yet passed by the chain, oldest at `head`
    private SAMRecord[] records = new SAMRecord[16];
    private byte[] codes = new byte[16];
    private Cell[] cells = new Cell[16];
    private int[] raiseAt = new int[16];
    /** What to raise there; null for the error of that filter's cell. */
    private Throwable[] raises = new Throwable[16];
    private int head;
    private int count;

    @SuppressWarnings("unchecked")
    private Pull(final SamReader real, final Chain<?> chain, final int[] values, final Limits limits) {
        this.real = real;
        // it gets back only what it returned itself
        this.chain = (Chain<Object>) chain;
        this.values = values;
        this.limits = limits;
    }

    /**
     * Opens a session (a family's open operation): answers OK with i32 session. Installs the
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
    public static int task(final long session, final Sessions.Task task, final Out out) {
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
     * body is an error of our own work, and never a token (L127).
     */
    private byte[] run(final Sessions.Pump p, final byte[] first) {
        try {
            return serve(p, first);
        } catch (final Sessions.Closed c) {
            throw c;
        } catch (final Throwable t) {
            throw own("pull session", t);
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
        final WindowReader reader = new WindowReader(real, limits.window, limits.windowBytes, this::read, this::misuse);
        final List<SamRecordFilter> verdicts = Collections.unmodifiableList(filters);
        Throwable error = null;
        try {
            chain.open(reader, verdicts);
        } catch (final Throwable t) {
            error = t;
        }
        if (error != null) {
            raise(error);
            throw misuse("pull session: its chain was not built");
        }
        // stock does other things between building the iterator and using it
        ship(Shipment.MORE);
        while (true) {
            boolean more = false;
            Object element = null;
            try {
                more = chain.hasNext();
                if (more) {
                    element = chain.next();
                }
            } catch (final Throwable t) {
                error = t;
            }
            if (error != null) {
                raise(error);
                error = null;
                continue;
            }
            if (!more) {
                ship(Shipment.END);
                throw misuse("pull session: resumed after its end");
            }
            chain.write(element, shipment.item());
            shipment.mark();
            if (shipment.items() >= limits.nextItems(shipped) || shipment.bytes() >= limits.itemBytes) {
                ship(Shipment.MORE);
            }
        }
    }

    /** Delivers what came before {@code t}, then {@code t}. Returns when Rust goes on after it. */
    private void raise(final Throwable t) {
        if (t instanceof Sessions.Closed || t instanceof ProtocolError || fault != null) {
            throw Ahead.<RuntimeException>raise(fault != null ? fault : t);
        }
        shipment.abandon();
        if (!shipment.isEmpty()) {
            ship(Shipment.THREW);
        }
        final Out e = Out.onHeap();
        Tokens.write(e, t, Tokens.NO_CONTEXT);
        final Out d = Out.onHeap();
        d.i8(NEED_THREW);
        e.copyTo(d);
        go(pump.need(d.toByteArray()));
    }

    private void ship(final int tail) {
        if (fault != null) {
            throw fault;
        }
        if (shipment.items() > 0) {
            Tally.batch("pull-items", shipment.items());
            shipped += shipment.items();
        }
        final byte[] demand;
        try {
            final Out d = Out.onHeap();
            d.i8(NEED_ITEMS);
            shipment.write(tail, d);
            demand = d.toByteArray();
        } catch (final Throwable t) {
            throw own("pull session: nothing shipped", t);
        }
        go(pump.need(demand));
    }

    private static In input(final byte[] b) {
        return new In(ByteBuffer.wrap(b).order(ByteOrder.LITTLE_ENDIAN));
    }

    private void go(final byte[] b) {
        final In in = input(b);
        final int kind = in.u8();
        if (kind != IN_GO) {
            throw misuse("pull session: input kind " + kind + " where it may only go on");
        }
        in.end();
    }

    /** Keeps the first misuse, and returns it to be thrown. */
    private ProtocolError misuse(final String message) {
        return misuse(new ProtocolError(message));
    }

    private ProtocolError misuse(final ProtocolError e) {
        if (fault == null) {
            fault = e;
        }
        return fault;
    }

    /** What to throw when our own work failed, also under HTSJDK's frames. */
    private ProtocolError own(final String what, final Throwable t) {
        return misuse(ProtocolError.of(what, t));
    }

    // --- records -----------------------------------------------------------------------------

    private int at(final int row) {
        return head + row & records.length - 1;
    }

    /** A record was read from the real reader. Uses effect-free accessors only. */
    private long read(final SAMRecord r) {
        if (count == records.length) {
            grow();
        }
        final int i = at(count++);
        records[i] = r;
        codes[i] = (byte) UNKNOWN;
        return Held.read(r);
    }

    private void grow() {
        final int n = records.length;
        final SAMRecord[] r = new SAMRecord[2 * n];
        final byte[] c = new byte[2 * n];
        final Cell[] x = new Cell[2 * n];
        final int[] a = new int[2 * n];
        final Throwable[] t = new Throwable[2 * n];
        for (int k = 0; k < count; k++) {
            final int i = at(k);
            r[k] = records[i];
            c[k] = codes[i];
            x[k] = cells[i];
            a[k] = raiseAt[i];
            t[k] = raises[i];
        }
        records = r;
        codes = c;
        cells = x;
        raiseAt = a;
        raises = t;
        head = 0;
    }

    /**
     * Finds the record the chain asks about, by reference. The chain asks in reading order, so those
     * before it were dropped upstream of the filters and are forgotten.
     */
    private int locate(final SAMRecord r) {
        while (count > 0 && records[head] != r) {
            records[head] = null;
            cells[head] = null;
            raises[head] = null;
            head = at(1);
            count--;
        }
        if (count == 0) {
            throw misuse("a filter was asked about a record that the session did not read, or asked again");
        }
        return head;
    }

    // --- verdicts ----------------------------------------------------------------------------

    /** Suspends for the verdicts of the record at {@code head} and of those read after it. */
    private void demand() {
        final int n = limits.window == 1 ? 1 : count;
        Tally.batch("pull-window", n);
        final Out d = Out.onHeap();
        d.i8(NEED_VERDICTS);
        d.i32(n);
        for (int k = 0; k < n; k++) {
            d.i16(records[at(k)].getFlags());
        }
        for (int k = 0; k < n; k++) {
            d.i8(records[at(k)].getMappingQuality());
        }
        In in = input(pump.need(d.toByteArray()));
        int kind = in.u8();
        while (kind == IN_WANT) {
            in = input(pump.need(cells(in, n)));
            kind = in.u8();
        }
        if (kind != IN_VERDICT) {
            throw misuse("pull session: input kind " + kind + " where verdicts are due");
        }
        if (in.count(1) != n) {
            throw misuse("pull session: verdicts for another number of records than " + n);
        }
        for (int k = 0; k < n; k++) {
            final int code = in.u8();
            if (code > values.length && code != RAISE) {
                throw misuse("pull session: verdict " + code + " with " + values.length + " filters");
            }
            codes[at(k)] = (byte) code;
            raiseAt[at(k)] = 0;
            raises[at(k)] = null;
        }
        final int m = in.count(9);
        for (int k = 0; k < m; k++) {
            final int row = in.i32();
            final int filter = in.u8();
            final int token = in.i32();
            if (row < 0 || row >= n || (codes[at(row)] & 0xFF) != RAISE || raiseAt[at(row)] != 0 || filter < 1
                    || filter > values.length) {
                throw misuse("pull session: raise of row " + row + " at filter " + filter);
            }
            raiseAt[at(row)] = filter;
            if (token != 0) {
                // from here on the session owns it, whether the chain gets that far or not
                raises[at(row)] = Tokens.take(token);
                if (raises[at(row)] == null) {
                    throw misuse("pull session: unknown token " + token);
                }
            }
        }
        in.end();
        for (int k = 0; k < n; k++) {
            if ((codes[at(k)] & 0xFF) == RAISE && raiseAt[at(k)] == 0) {
                throw misuse("pull session: row " + k + " raises nothing");
            }
        }
    }

    /** Evaluates a second-stage column for the rows asked for. */
    private byte[] cells(final In in, final int n) {
        final int filter = in.u8();
        final int column = in.u8();
        if (filter < 1 || filter > values.length || column != COLUMN_BASES) {
            throw misuse("pull session: column " + column + " for filter " + filter);
        }
        final int m = in.count(4);
        final Out d = Out.onHeap();
        d.i8(NEED_CELLS);
        d.i32(m);
        int last = -1;
        for (int k = 0; k < m; k++) {
            final int row = in.i32();
            if (row <= last || row >= n) {
                throw misuse("pull session: cell of row " + row);
            }
            last = row;
            final int i = at(row);
            final Cell c = new Cell(filter, cells[i]);
            cells[i] = c;
            final Capture.Buffer mine = Capture.swap(c.printed);
            try {
                c.value = records[i].getReadBases();
            } catch (final Throwable t) {
                c.error = t;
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
        return d.toByteArray();
    }

    /** Stands where stock has its j-th Picard filter. */
    private final class VerdictFilter implements SamRecordFilter {
        private final int j;

        VerdictFilter(final int j) {
            this.j = j;
        }

        @Override
        public boolean filterOut(final SAMRecord r) {
            if (fault != null) {
                throw fault;
            }
            final int code;
            Throwable raised = null;
            try {
                final int i = locate(r);
                if ((codes[i] & 0xFF) == UNKNOWN) {
                    demand();
                }
                // what reading this filter's column printed happens here
                Cell c = cells[i];
                while (c != null && c.filter != j) {
                    c = c.next;
                }
                if (c != null) {
                    shipment.printed().append(c.printed);
                }
                code = codes[i] & 0xFF;
                if (code == RAISE && raiseAt[i] == j) {
                    raised = raises[i] != null ? raises[i] : c == null ? null : c.error;
                    if (raised == null) {
                        throw misuse("pull session: filter " + j + " raises nothing");
                    }
                } else if (code == j || j == values.length) {
                    shipment.log().i8(code == j ? j : 0);
                    shipment.logged();
                }
            } catch (final Sessions.Closed c) {
                throw c;
            } catch (final Throwable t) {
                throw own("pull session: no verdict", t);
            }
            if (raised != null) {
                throw Ahead.<RuntimeException>raise(raised);
            }
            if (code == j && values[j - 1] == VALUES_BLOCK_LENGTHS) {
                blockLengths(r);
            }
            return code == j;
        }

        /** Logs the values of a rejection, evaluated here, where stock evaluates them. */
        private void blockLengths(final SAMRecord r) {
            List<AlignmentBlock> blocks = null;
            Throwable raised = null;
            try {
                blocks = r.getAlignmentBlocks();
            } catch (final Throwable t) {
                raised = t;
            }
            try {
                final Out log = shipment.log();
                log.i32(raised != null ? -1 : blocks.size());
                if (raised == null) {
                    for (final AlignmentBlock b : blocks) {
                        log.i32(b.getLength());
                    }
                }
            } catch (final Throwable t) {
                throw own("pull session: no values of a rejection", t);
            }
            if (raised != null) {
                throw Ahead.<RuntimeException>raise(raised);
            }
        }

        @Override
        public boolean filterOut(final SAMRecord first, final SAMRecord second) {
            throw misuse("pull session: filtering by pair is not available");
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
