package org.rupicard.boot.svc;

import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.Arrays;
import org.rupicard.boot.Batches;
import org.rupicard.boot.Boot;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Sessions;
import org.rupicard.boot.Status;
import org.rupicard.boot.Tokens;

/**
 * Service family 15, Tests: hooks for the boundary self-tests. Enabled only when the JVM starts
 * with {@code -Drupicard.selftest=true}; otherwise every call and every effect of this family is
 * a PROTOCOL error. Uses JDK classes only.
 *
 * <p>CALL_VALIDATION and CALL_DOWORK are the S0C template probe (lead ruling on S0C Q1): they run
 * a stock tool's own {@code customCommandLineValidation()} or {@code doWork()} on its carrier, so
 * that the native template can be compared with stock on every path without a ported tool body.
 * Like the whole family they exist only under {@code -Drupicard.selftest=true}; no production
 * route reaches them.
 */
public final class Family15 implements Family {
    /** Loaded by {@link Boot} through its name. */
    public Family15() {}

    @Override
    public int call(final int op, final long handle, final In in, final Out out) {
        return dispatch(op, handle, in, out);
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        return decode(opcode, payload);
    }

    static final int ECHO = 0;
    static final int SIZED = 1;
    static final int COUNTERS = 2;
    static final int THROW = 3;
    static final int SESSION_OPEN = 4;
    static final int SESSION_TASK = 5;
    static final int SOURCE_OPEN = 6;
    static final int SOURCE_NEXT = 7;
    static final int APPLIED = 8;
    static final int CALL_VALIDATION = 9;
    static final int CALL_DOWORK = 10;

    static final int E_RECORD = 0;
    static final int E_FAIL = 1;

    /** Operations that did their work (ECHO, SIZED): a re-run would show here. */
    private static long executions;
    /** Session bodies whose finally block ran. */
    private static int finallyRuns;
    /** Ids recorded by E_RECORD effects, in the order they ran. */
    private static int[] applied = new int[16];
    private static int appliedCount;

    static int dispatch(final int op, final long handle, final In in, final Out out) {
        switch (op) {
            case ECHO: {
                final byte[] b = in.rest();
                executions++;
                out.bytes(b);
                return Status.OK;
            }
            case SIZED: {
                final int n = in.i32();
                final int fill = in.u8();
                in.end();
                if (n < 0) {
                    throw new ProtocolError("negative size " + n);
                }
                executions++;
                final byte[] b = new byte[n];
                Arrays.fill(b, (byte) fill);
                out.bytes(b);
                return Status.OK;
            }
            case COUNTERS:
                in.end();
                out.i64(executions);
                out.i32(finallyRuns);
                return Status.OK;
            case THROW:
                return Tokens.raise(out, chain(in));
            case SESSION_OPEN:
                in.end();
                return Sessions.open(Family15::sessionBody, out);
            case SESSION_TASK: {
                final long x = in.i64();
                in.end();
                final Thread main = Boot.mainThread();
                return Sessions.task(handle, () -> {
                    if (x < 0) {
                        throw new IllegalStateException("task got " + x);
                    }
                    final ByteBuffer r = ByteBuffer.allocate(10).order(ByteOrder.LITTLE_ENDIAN);
                    r.putLong(2 * x);
                    r.put((byte) (Thread.currentThread().getName().startsWith("rupicard-pump-") ? 1 : 0));
                    r.put((byte) (main != null && main.getState() == Thread.State.WAITING ? 1 : 0));
                    return r.array();
                }, out);
            }
            case SOURCE_OPEN:
                return sourceOpen(in, out);
            case SOURCE_NEXT:
                return Batches.next(Handles.get(handle, Batches.Cursor.class), in, out);
            case APPLIED:
                in.end();
                out.i32(appliedCount);
                for (int i = 0; i < appliedCount; i++) {
                    out.i32(applied[i]);
                }
                return Status.OK;
            case CALL_VALIDATION:
            case CALL_DOWORK:
                in.end();
                return callBody(op == CALL_DOWORK, Handles.get(handle), out);
            default:
                throw new ProtocolError("service 15 has no operation " + op);
        }
    }

    /**
     * CALL_VALIDATION / CALL_DOWORK (handle = the tool's carrier): the no-argument method
     * {@code customCommandLineValidation} or {@code doWork}, the most derived declaration found
     * from the carrier's class upwards, called reflectively. CALL_VALIDATION answers i32 -1 for
     * null, else i32 n and n nullable strings; CALL_DOWORK answers i32. A Throwable of the method
     * answers EXCEPTION with that Throwable.
     */
    private static int callBody(final boolean doWork, final Object carrier, final Out out) {
        final String name = doWork ? "doWork" : "customCommandLineValidation";
        Method m = null;
        for (Class<?> c = carrier.getClass(); c != null && m == null; c = c.getSuperclass()) {
            try {
                m = c.getDeclaredMethod(name);
            } catch (final NoSuchMethodException e) {
                // look in the superclass
            }
        }
        if (m == null) {
            throw new ProtocolError(carrier.getClass().getName() + " has no method " + name + "()");
        }
        final Object r;
        try {
            m.setAccessible(true);
            r = m.invoke(carrier);
        } catch (final InvocationTargetException e) {
            return Tokens.raise(out, e.getCause());
        } catch (final ReflectiveOperationException | RuntimeException e) {
            throw new ProtocolError("cannot call " + name + "(): " + e);
        }
        if (doWork) {
            if (!(r instanceof Integer)) {
                throw new ProtocolError(name + "() did not return an int");
            }
            out.i32((Integer) r);
        } else if (r == null) {
            out.i32(-1);
        } else if (r instanceof String[]) {
            final String[] a = (String[]) r;
            out.i32(a.length);
            for (final String x : a) {
                out.str(x);
            }
        } else {
            throw new ProtocolError(name + "() did not return a String[]");
        }
        return Status.OK;
    }

    /**
     * THROW: i32 depth, then depth x (str class, str message), outermost first. Each class must
     * be a JDK Throwable with a public (String) constructor.
     */
    private static Throwable chain(final In in) {
        final int depth = in.count(8);
        if (depth < 1 || depth > 16) {
            throw new ProtocolError("chain depth " + depth);
        }
        final String[] cls = new String[depth];
        final String[] msg = new String[depth];
        for (int i = 0; i < depth; i++) {
            cls[i] = in.strNonNull();
            msg[i] = in.str();
        }
        in.end();
        Throwable cause = null;
        for (int i = depth - 1; i >= 0; i--) {
            if (!cls[i].startsWith("java.")) {
                throw new ProtocolError("test throwables are JDK classes: " + cls[i]);
            }
            final Throwable t;
            try {
                t = (Throwable) Class.forName(cls[i]).getConstructor(String.class).newInstance(msg[i]);
            } catch (final ReflectiveOperationException | ClassCastException e) {
                throw new ProtocolError("cannot construct " + cls[i] + ": " + e);
            }
            if (cause != null) {
                t.initCause(cause);
            }
            cause = t;
        }
        return cause;
    }

    /**
     * The test session. Input: u8 command (0 add, 1 finish, 2 throw), then for "add" an i64.
     * Each "add" suspends with the demand i32 step. "finish" returns the i64 sum. The finally
     * block counts in {@link #finallyRuns}, on close as well.
     */
    private static byte[] sessionBody(final Sessions.Pump pump, final byte[] first) {
        long sum = 0;
        int step = 0;
        byte[] input = first;
        try {
            while (true) {
                final ByteBuffer b = ByteBuffer.wrap(input == null ? new byte[0] : input).order(ByteOrder.LITTLE_ENDIAN);
                if (!b.hasRemaining()) {
                    throw new ProtocolError("empty session input");
                }
                final int cmd = b.get();
                if (cmd == 1) {
                    return ByteBuffer.allocate(8).order(ByteOrder.LITTLE_ENDIAN).putLong(sum).array();
                }
                if (cmd == 2) {
                    throw new IllegalStateException("session asked to throw at step " + step);
                }
                if (cmd != 0 || b.remaining() != 8) {
                    throw new ProtocolError("bad session input");
                }
                sum += b.getLong();
                step++;
                input = pump.need(ByteBuffer.allocate(4).order(ByteOrder.LITTLE_ENDIAN).putInt(step).array());
            }
        } finally {
            synchronized (Family15.class) {
                finallyRuns++;
            }
        }
    }

    /**
     * SOURCE_OPEN: str kind, i64 records, i32 n + n i32 record sizes (cycled; at least 4 each),
     * i64 index of the record whose production throws (-1 for none). Record i is its index as
     * an i64 then filler. Answers i64 handle.
     */
    private static int sourceOpen(final In in, final Out out) {
        final String kind = in.strNonNull();
        final long total = in.i64();
        final int n = in.count(4);
        if (n < 1) {
            throw new ProtocolError("a test source needs at least one record size");
        }
        final int[] sizes = new int[n];
        for (int i = 0; i < n; i++) {
            sizes[i] = in.i32();
            if (sizes[i] < 8 || sizes[i] > (64 << 20)) {
                throw new ProtocolError("test record size " + sizes[i]);
            }
        }
        final long failAt = in.i64();
        in.end();
        if (total < 0) {
            throw new ProtocolError("negative record count");
        }
        final Batches.Source src = new Batches.Source() {
            private long i;

            @Override
            public byte[] next() {
                if (i == total) {
                    return null;
                }
                if (i == failAt) {
                    i++;
                    throw new IllegalStateException("test source fails at record " + failAt);
                }
                final byte[] r = new byte[sizes[(int) (i % n)]];
                ByteBuffer.wrap(r).order(ByteOrder.LITTLE_ENDIAN).putLong(i);
                Arrays.fill(r, 8, r.length, (byte) i);
                i++;
                return r;
            }

            @Override
            public String kind() {
                return kind;
            }
        };
        out.i64(Handles.put(new Batches.Cursor(src)));
        return Status.OK;
    }

    static Effects.Effect decode(final int opcode, final In p) {
        switch (opcode) {
            case E_RECORD: {
                final int id = p.i32();
                return () -> record(id);
            }
            case E_FAIL: {
                final String message = p.strNonNull();
                return () -> {
                    throw new IllegalStateException(message);
                };
            }
            default:
                throw new ProtocolError("service 15 has no effect " + opcode);
        }
    }

    private static synchronized void record(final int id) {
        if (appliedCount == applied.length) {
            applied = Arrays.copyOf(applied, 2 * applied.length);
        }
        applied[appliedCount++] = id;
    }
}
