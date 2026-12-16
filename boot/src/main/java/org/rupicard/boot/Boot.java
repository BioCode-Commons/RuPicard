package org.rupicard.boot;

import java.io.FileDescriptor;
import java.io.FileOutputStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.util.concurrent.locks.LockSupport;

/**
 * Main class of the native route (docs/BOUNDARY.md).
 *
 * <pre>
 * java &lt;JVM options&gt; -Drupicard.core=&lt;library&gt; -Drupicard.route=&lt;rule&gt;:&lt;table sha256&gt;
 *      -cp &lt;boot jar&gt;:&lt;pinned picard.jar&gt; org.rupicard.boot.Boot &lt;Tool&gt; &lt;arguments&gt;
 * </pre>
 *
 * <p>{@link #main} loads the Rust core and calls it once, on the main thread. From then on Rust
 * drives: it calls {@link #call} for every operation, and Java never calls Rust. When the core
 * returns, the command ends as stock ends: {@code System.exit(code)}, or the original Throwable is
 * rethrown from {@code main}, so the JVM prints it and exits 1.
 *
 * <p>Nothing in this class, nor in the classes the handshake uses, touches Picard, HTSJDK,
 * Barclay, GKL or Commons: the service families that do are separate classes, loaded only when a
 * call reaches them.
 */
public final class Boot {
    private Boot() {}

    /** Version of the wire protocol; the handshake refuses any other. */
    public static final int PROTOCOL = 2;

    /** Family 0's FETCH: delivers a parked response; answered here, before any family loads. */
    static final int FETCH = 0;

    /** Exit status of an internal error (EX_SOFTWARE). */
    static final int EXIT_INTERNAL = 70;

    /** Outcome kinds returned by the core: (kind &lt;&lt; 56) | value. */
    static final int OUTCOME_EXIT = 0;
    static final int OUTCOME_RETHROW = 1;
    /** The bits of an outcome below its kind: an exit code or a token. */
    static final long OUTCOME_VALUE = (1L << 56) - 1;

    /** Highest family number. */
    static final int MAX_FAMILY = 15;
    /** The test family: refused unless -Drupicard.selftest=true. */
    static final int TEST_FAMILY = 15;

    private static final Family[] families = new Family[MAX_FAMILY + 1];
    private static String[] appArgs = new String[0];
    private static boolean prepared;
    private static boolean selfTest;
    private static Thread mainThread;
    /** The calls that Rust made, FETCH too; Rust counts them as well ({@link Slots#made}). */
    private static long calls;

    /**
     * The native route's main method.
     *
     * @param args the tool name and its arguments, exactly as stock's PicardCommandLine gets them
     * @throws Throwable the original Throwable of an exception that stock leaves uncaught
     */
    public static void main(final String[] args) throws Throwable {
        prepare(args);
        final String core = System.getProperty("rupicard.core");
        if (core == null || core.isEmpty()) {
            internalError("the system property rupicard.core does not name the core library");
        }
        try {
            System.load(core);
        } catch (final Throwable t) {
            internalError("cannot load the core library " + core + ": " + t);
        }
        finish(run());
    }

    /** The core's single native entry point: runs the command and returns its outcome. */
    private static native long run();

    /**
     * Records the application arguments and the start-up flags. Called once, by {@link #main} or
     * by a test driver standing in for it.
     *
     * @param args the tool name and its arguments
     */
    public static void prepare(final String[] args) {
        if (prepared) {
            throw new IllegalStateException("Boot.prepare called twice");
        }
        prepared = true;
        appArgs = args; // no copy: stock has one array besides this, the one for its parser
        mainThread = Thread.currentThread();
        Runtime.getRuntime().addShutdownHook(END_HOOK);
        rehearse();
        selfTest = "true".equals(System.getProperty("rupicard.selftest"));
    }

    /**
     * Ends the command with the core's outcome. Exit 70 instead, if our own code failed inside a
     * stock call and nothing has reported it yet, or if the command ends with an exit code and an
     * announced exception was never fetched ({@link Pending}).
     *
     * @param outcome (kind &lt;&lt; 56) | value: exit with the value (its low 32 bits), or rethrow the
     *     token's Throwable
     * @throws Throwable the original Throwable, for a rethrow
     */
    public static void finish(final long outcome) throws Throwable {
        Throwable rethrown = null;
        try {
            rethrown = decide((int) (outcome >>> 56), outcome & OUTCOME_VALUE);
        } catch (final Throwable t) {
            // no memory, also for System.exit itself
            internalError(NO_END);
        }
        throw rethrown;
    }

    /** Exits, or returns what to rethrow. */
    private static Throwable decide(final int kind, final long value) {
        if (kind == OUTCOME_EXIT && value == EXIT_INTERNAL) {
            internalError(null); // the core has said why
        }
        Throwable rethrown = null;
        if (kind == OUTCOME_RETHROW) {
            try {
                rethrown = Tokens.take(value);
            } catch (final ProtocolError e) {
                internalError("the core asked to rethrow " + Kind.text(value) + ": " + e.getMessage());
            }
            if (rethrown == null) {
                internalError("the core asked to rethrow " + Kind.text(value) + ", which does not exist");
            }
        } else if (kind != OUTCOME_EXIT || value >>> 32 != 0) {
            internalError("the core returned the unknown outcome " + kind + ", " + value);
        }
        try {
            Stock.check();
            if (kind == OUTCOME_EXIT) {
                Pending.check();
            }
        } catch (final ProtocolError e) {
            internalError(e.getMessage());
        }
        synchronized (END) {
            exiting = !failed;
        }
        stopIfFailed();
        if (rethrown == null) {
            System.exit((int) value);
        }
        return rethrown;
    }

    // How the command ends is decided once, under END. A failure counts until END_HOOK has run: up
    // to there it wins over an exit code that is already on its way, after it the command is over.
    private static final Object END = new Object();
    /** Seconds that the shutdown hooks get when the command ends with exit 70. */
    private static final int EXIT_LIMIT = 5;
    // What the way out needs is made at the start, because there may be no memory left then.
    private static final Runtime RUNTIME = Runtime.getRuntime();
    private static final Thread LIMIT = new Thread("rupicard-exit-limit") {
        @Override
        public void run() {
            Boot.sleep(EXIT_LIMIT);
            RUNTIME.halt(EXIT_INTERNAL);
        }
    };
    private static final FileOutputStream STDERR = new FileOutputStream(FileDescriptor.err);
    private static final byte[] WITHOUT_MESSAGE =
            "rupicard: internal error: no memory is left to say which\n".getBytes(StandardCharsets.UTF_8);

    private static final byte[] NOTHING = new byte[0];
    // not a constant: the JVM would make its String at the first use
    private static final String NO_END = String.valueOf("the command could not be ended");
    static final ProtocolError REHEARSAL = new ProtocolError("rehearsal");

    static {
        LIMIT.setDaemon(true);
    }

    /** The JVM is ending with exit 70. */
    private static volatile boolean failed;
    /** The JVM is ending with the core's outcome. */
    private static boolean exiting;
    private static boolean over;
    private static final Thread END_HOOK = new Thread("rupicard-end") {
        @Override
        public void run() {
            final boolean halts;
            synchronized (END) {
                over = !failed;
                halts = failed && exiting;
            }
            if (halts) {
                Boot.sleep(2 * EXIT_LIMIT); // the thread that failed halts the JVM
            }
        }
    };

    /**
     * Ends the command with exit 70, on any thread; never returns. The way out is System.exit, as
     * for every other exit code, so shutdown hooks run and delete stock's temporary files. But a
     * hook may wait for a lock that a thread of the command holds for ever, so the JVM is halted if
     * it is still there after EXIT_LIMIT seconds, and at once if it was already ending with
     * another exit code. After a halt temporary files may stay behind.
     *
     * @param message for stderr; null if it is there already
     */
    static void internalError(final String message) {
        final boolean first;
        final boolean late;
        final boolean halt;
        synchronized (END) {
            first = !failed;
            late = over;
            halt = exiting || over;
            failed = true;
        }
        if (!first) {
            forever();
        }
        if (late) {
            // The command was over, and the JVM is gone before this ends. If it is not, it waits
            // for this very thread (a shutdown hook), and then the failure is reported after all.
            sleep(EXIT_LIMIT);
        }
        leave(message, halt, false);
    }

    /**
     * The way out with exit 70. It works without free memory and without a new thread, at worst
     * without hooks and message: an error thrown here would end the command with exit 1, as an
     * OutOfMemoryError of stock's.
     */
    private static void leave(final String message, final boolean halt, final boolean rehearsal) {
        boolean said = message == null;
        try {
            if (rehearsal) {
                throw REHEARSAL;
            }
            // before the message: another thread may hold the lock of System.err for ever
            LIMIT.start();
            if (!said) {
                System.err.println("rupicard: internal error: " + message);
                System.err.flush();
                said = true;
            }
            if (!halt) {
                System.exit(EXIT_INTERNAL);
            }
        } catch (final Throwable t) {
            // no memory or no thread; from here on nothing is allocated and no lock is taken
            if (!said) {
                try {
                    STDERR.write(rehearsal ? NOTHING : WITHOUT_MESSAGE);
                } catch (final Throwable e) {
                    // nowhere to say it; the exit code does
                }
            }
        }
        if (rehearsal) {
            RUNTIME.availableProcessors();
        } else {
            RUNTIME.halt(EXIT_INTERNAL);
        }
    }

    /**
     * Goes the way out once without leaving. The JVM looks up a class that a method names when the
     * method first uses it, and that takes memory; so each class is used here, from the same code.
     */
    private static void rehearse() {
        leave("", false, true);
        sleep(0);
        LockSupport.unpark(null);
        Sessions.isPump(Thread.currentThread());
        Stock.rehearse();
    }

    /** Keeps a thread of a command that another thread is ending with exit 70 from going on. */
    static void stopIfFailed() {
        if (failed) {
            forever();
        }
    }

    private static void forever() {
        while (true) {
            LockSupport.park();
        }
    }

    private static void sleep(final int seconds) {
        final long end = System.nanoTime() + seconds * 1_000_000_000L;
        for (long left = end - System.nanoTime(); left > 0; left = end - System.nanoTime()) {
            LockSupport.parkNanos(left);
        }
    }

    /** The application arguments (a copy). */
    public static String[] appArgs() {
        return appArgs.clone();
    }

    /**
     * The application argument at {@code place} if it has this text, else {@code text}. Stock's
     * parser works on the JVM's own strings, and a copy of all of them takes heap that stock has.
     */
    public static String own(final int place, final String text) {
        return place < appArgs.length && text.equals(appArgs[place]) ? appArgs[place] : text;
    }

    /** True for the threads that make stock calls: the main thread and the pumps of sessions. */
    static boolean callsStock(final Thread t) {
        return t == mainThread || Sessions.isPump(t);
    }

    /** The thread that called {@link #prepare}: the JVM's main thread. */
    public static Thread mainThread() {
        return mainThread;
    }

    /** True when the family 15 test hooks are enabled (-Drupicard.selftest=true at start-up). */
    public static boolean selfTest() {
        return selfTest;
    }

    /**
     * The family object for a service number, loaded on first use from
     * {@code org.rupicard.boot.svc.Family<N>}.
     */
    static synchronized Family family(final int service) {
        if (service < 0 || service > MAX_FAMILY) {
            throw new ProtocolError("unknown service " + service);
        }
        if (service == TEST_FAMILY && !selfTest) {
            throw new ProtocolError("service 15 (test hooks) is disabled");
        }
        Family f = families[service];
        if (f == null) {
            final String name = "org.rupicard.boot.svc.Family" + service;
            final Class<?> c;
            try {
                c = Class.forName(name, true, Boot.class.getClassLoader());
            } catch (final ClassNotFoundException e) {
                throw new ProtocolError("unknown service " + service);
            }
            if (!Family.class.isAssignableFrom(c)) {
                throw new ProtocolError(name + " is not a service family");
            }
            try {
                f = (Family) c.getConstructor().newInstance();
            } catch (final ReflectiveOperationException e) {
                throw new ProtocolError("cannot instantiate " + name + ": " + e);
            }
            families[service] = f;
        }
        return f;
    }

    /** The number of the call that runs, from 1. */
    public static long calls() {
        return calls;
    }

    /**
     * The one method Rust calls. Never throws: a malformed call is answered with PROTOCOL.
     *
     * @param service the service family
     * @param op the operation
     * @param handle an object handle, ticket, session or token, as the operation defines
     * @param req the request: a u32 length, then that many payload bytes
     * @param resp the response buffer
     * @return the status word (see {@link Status})
     */
    public static long call(final int service, final int op, final long handle, final ByteBuffer req,
                            final ByteBuffer resp) {
        calls++;
        Tally.call(service, op);
        if (req == null || resp == null || !req.isDirect() || !resp.isDirect()) {
            return Status.protocol(resp, "request and response must be direct buffers");
        }
        final ByteBuffer in = req.duplicate().order(ByteOrder.LITTLE_ENDIAN);
        final ByteBuffer outBuf = resp.duplicate().order(ByteOrder.LITTLE_ENDIAN);
        final Out out = new Out(outBuf);
        try {
            if (in.capacity() < 4) {
                throw new ProtocolError("request buffer smaller than its length field");
            }
            final long len = in.getInt(0) & 0xFFFFFFFFL;
            if (len > in.capacity() - 4L) {
                throw new ProtocolError("request length " + len + " exceeds the buffer (" + in.capacity() + ")");
            }
            in.position(4);
            in.limit(4 + (int) len);
            final In r = new In(in);
            if (service == 0 && op == FETCH) {
                r.end();
                return Tickets.fetch(handle, out, outBuf.capacity());
            }
            int status;
            try {
                status = family(service).call(op, handle, r, out);
            } catch (final Stock.Raised e) {
                Tokens.write(out, e, e.context());
                status = Status.EXCEPTION;
            }
            return out.finish(status);
        } catch (final ProtocolError e) {
            return Status.protocol(resp, e.getMessage());
        } catch (final Throwable t) {
            // Not raised by stock's code (Stock.Raised): a failure of the boot jar itself.
            return Status.protocol(resp, "boot jar failure in " + service + "." + op + ": " + t);
        }
    }
}
