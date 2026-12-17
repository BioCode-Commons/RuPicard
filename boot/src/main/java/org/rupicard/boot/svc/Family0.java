package org.rupicard.boot.svc;

import java.io.File;
import java.io.PrintStream;
import java.lang.reflect.InvocationTargetException;
import java.net.InetAddress;
import java.net.URL;
import java.security.CodeSource;
import java.text.DecimalFormat;
import java.util.Date;
import org.rupicard.boot.Boot;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Sessions;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
import org.rupicard.boot.Tally;
import org.rupicard.boot.Tokens;
import org.rupicard.boot.Values;

/**
 * Service family 0, Runtime: the handshake, the effect log, tickets, sessions, tokens, and the
 * JDK operations of the command-line template (properties, dates, host name, memory, formatting,
 * printing). Only JDK types appear here; the HTSJDK and GKL global settings live in
 * {@link Family0Hts}, which loads only when the first such effect arrives.
 */
public final class Family0 implements Family {
    /** Loaded by {@link Boot} through its name. */
    public Family0() {}

    @Override
    public int call(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
        return dispatch(op, handle, in, out);
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        return decode(opcode, payload);
    }

    // operations
    static final int FETCH = 0;
    static final int HANDSHAKE = 1;
    static final int TALLY = 2;
    static final int REPLAY = 3;
    static final int RESUME = 4;
    static final int CLOSE_SESSION = 5;
    static final int RELEASE = 6;
    static final int TOKEN_RELEASE = 7;
    static final int TOKEN_INSTANCEOF = 8;
    static final int NEW_THROWABLE = 9;
    static final int GET_PROPERTY = 10;
    static final int NOW = 11;
    static final int DATE_STRING = 12;
    static final int HOSTNAME = 13;
    static final int MEMORY = 14;
    static final int FORMAT = 15;
    static final int DECIMAL_FORMAT = 16;
    static final int GET_ENV = 17;
    static final int HTS_QUERY = 18;
    static final int TO_STRING = 19;
    static final int FILE = 20;
    static final int DEFAULT_TMP_DIR = 21;
    static final int HTS_PATH = 22;
    static final int TOKEN_SUPPRESS = 23;
    static final int CHECK_FIELDS = 24;
    static final int PARSE_NUMBER = 25;
    static final int SPLIT = 26;
    static final int STRING_HEADER = 27;
    static final int NOT_BLANK = 28;
    static final int JOIN = 29;
    static final int PACKAGE_NAME = 30;
    static final int DECIMAL_BATCH = 230;
    static final int ZERO_ARG_METHODS = 231;
    static final int SCALE_DOWN = 232;
    static final int ISO_DATES = 233;
    static final int DEFAULT_GROUPS = 234;
    static final int METRIC_VALUES = 235;
    static final int STRING_HISTOGRAM = 236;
    static final int WORKER_LABELS = 237;
    static final int FORMAT_US = 238;

    // FILE kinds: u8 kind, str path; each on new File(path)
    static final int F_EXISTS = 0;
    static final int F_MKDIRS = 1;
    static final int F_SET_READABLE_ALL = 2;
    static final int F_SET_WRITABLE_ALL = 3;
    static final int F_ABSOLUTE_PATH = 4;
    static final int F_PATH = 5;
    static final int F_TO_URI = 6;

    // PARSE_NUMBER types: u8 type, str text
    static final int N_INTEGER = 0;
    static final int N_LONG = 1;
    static final int N_FLOAT = 2;
    static final int N_DOUBLE = 3;

    // NEW_THROWABLE: the constructor's arguments
    static final int A_MESSAGE = 0;
    static final int A_MESSAGE_AND_CAUSE = 1;
    static final int A_CAUSE = 2;
    static final int A_SINGLE_CHILD = 3;
    static final int A_CHILDREN = 4;

    // effects
    static final int E_PRINT = 0;
    static final int E_FLUSH = 1;
    static final int E_LOG = 2;
    static final int E_SET_PROPERTY = 3;
    static final int E_HTS_GLOBAL = 4;
    static final int E_STACK_TRACE = 230;

    static final int OUT = 1;
    static final int ERR = 2;

    static int dispatch(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
        switch (op) {
            case FETCH:
                // answered by Boot.call before dispatch
                throw new ProtocolError("FETCH reached the service dispatcher");
            case HANDSHAKE:
                return handshake(in, out);
            case TALLY:
                in.end();
                Tally.write(out);
                return Status.OK;
            case REPLAY:
                return Effects.replay(in, out);
            case RESUME:
                return Sessions.resume(handle, in.rest(), out);
            case CLOSE_SESSION:
                in.end();
                return Sessions.close(handle, out);
            case RELEASE:
                in.end();
                Handles.release(handle);
                return Status.OK;
            case TOKEN_RELEASE:
                in.end();
                Tokens.release(handle);
                return Status.OK;
            case TOKEN_INSTANCEOF: {
                final String name = in.strNonNull();
                in.end();
                out.bool(isInstance(Tokens.get(handle).getClass(), name));
                return Status.OK;
            }
            case NEW_THROWABLE:
                return newThrowable(in, out);
            case GET_PROPERTY: {
                final String key = in.strNonNull();
                in.end();
                out.str(System.getProperty(key));
                return Status.OK;
            }
            case NOW: {
                in.end();
                final Date d = new Date();
                out.i64(d.getTime());
                out.str(d.toString());
                return Status.OK;
            }
            case DATE_STRING: {
                final long millis = in.i64();
                in.end();
                out.str(new Date(millis).toString());
                return Status.OK;
            }
            case HOSTNAME: {
                in.end();
                final String name = Stock.call(() -> InetAddress.getLocalHost().getHostName());
                out.str(name);
                return Status.OK;
            }
            case MEMORY: {
                final boolean collect = in.bool();
                in.end();
                final Runtime r = Runtime.getRuntime();
                if (collect) {
                    System.gc();
                }
                out.i64(r.totalMemory());
                out.i64(r.freeMemory());
                out.i64(r.maxMemory());
                out.i32(r.availableProcessors());
                return Status.OK;
            }
            case FORMAT_US:
            case FORMAT: {
                final String format = in.strNonNull();
                final Object[] args = Values.readArray(in);
                in.end();
                final String s = Stock.call(() -> op == FORMAT_US
                        ? String.format(java.util.Locale.US, format, args)
                        : String.format(format, args));
                out.str(s);
                return Status.OK;
            }
            case ZERO_ARG_METHODS: {
                final String name = in.strNonNull();
                in.end();
                final Class<?> type = loaded(name);
                final java.lang.reflect.Method[] methods = Stock.call(type::getMethods);
                for (final java.lang.reflect.Method method : methods) {
                    if (method.getParameterCount() == 0) out.str(method.getName());
                }
                return Status.OK;
            }
            case SCALE_DOWN: {
                final int places = in.i32();
                final int size = in.count(8);
                for (int i = 0; i < size; i++) {
                    final double value = Double.longBitsToDouble(in.i64());
                    out.str(Stock.call(() -> java.math.BigDecimal.valueOf(value)
                        .setScale(places, java.math.RoundingMode.DOWN).toString()));
                }
                in.end();
                return Status.OK;
            }
            case ISO_DATES:
                return Family0Hts.isoDates(in, out);
            case WORKER_LABELS: {
                final int n = in.i32();
                in.end();
                if (n < 1 || n > Runtime.getRuntime().availableProcessors()) {
                    throw new ProtocolError("worker count " + n);
                }
                final var factory = Stock.call(java.util.concurrent.Executors::defaultThreadFactory);
                for (int i = 0; i < n; i++) {
                    out.str(Stock.call(() -> factory.newThread(() -> {}).toString()));
                }
                return Status.OK;
            }
            case DEFAULT_GROUPS:
                return Family0Hts.defaultGroups(in, out);
            case METRIC_VALUES:
                return Family0Hts.metricValues(in, out);
            case STRING_HISTOGRAM:
                return Family0Hts.stringHistogram(in, out);
            case DECIMAL_BATCH: {
                final String pattern = in.strNonNull();
                final int size = in.count(8);
                final DecimalFormat formatter = Stock.call(() -> new DecimalFormat(pattern));
                for (int i = 0; i < size; i++) {
                    final double value = Double.longBitsToDouble(in.i64());
                    out.str(Stock.call(() -> formatter.format(value)));
                }
                in.end();
                return Status.OK;
            }
            case DECIMAL_FORMAT: {
                final String pattern = in.strNonNull();
                final double value = Double.longBitsToDouble(in.i64());
                in.end();
                final String s = Stock.call(() -> new DecimalFormat(pattern).format(value));
                out.str(s);
                return Status.OK;
            }
            case GET_ENV: {
                final String name = in.strNonNull();
                in.end();
                out.str(System.getenv(name));
                return Status.OK;
            }
            case HTS_QUERY:
                return Family0Hts.query(in, out);
            case TO_STRING: {
                final Object v = Values.read(in);
                in.end();
                final String s = Stock.call(() -> String.valueOf(v));
                out.str(s);
                return Status.OK;
            }
            case FILE:
                return file(in, out);
            case DEFAULT_TMP_DIR:
                in.end();
                return Family0Hts.defaultTmpDir(out);
            case HTS_PATH:
                return Family0Hts.htsPath(in, out);
            case TOKEN_SUPPRESS: {
                final Throwable second = Tokens.get(in.i64());
                in.end();
                final Throwable first = Tokens.get(handle);
                Stock.run(() -> first.addSuppressed(second));
                return Status.OK;
            }
            case CHECK_FIELDS:
                return checkFields(in);
            case SPLIT: {
                final String separator = in.strNonNull();
                final int limit = in.i32();
                final String[] texts = in.strings(false);
                in.end();
                // every command in the legacy syntax comes here once: a lambda takes 1 ms more to start
                final String[][] parts = Stock.call(new Stock.Call<String[][]>() {
                    @Override
                    public String[][] run() {
                        final String[][] p = new String[texts.length][];
                        for (int i = 0; i < p.length; i++) {
                            p[i] = texts[i].split(separator, limit);
                        }
                        return p;
                    }
                });
                out.i32(parts.length);
                for (final String[] p : parts) {
                    out.i32(p.length);
                    for (final String s : p) {
                        out.str(s);
                    }
                }
                return Status.OK;
            }
            case STRING_HEADER:
                return Family0Hts.stringHeader(in);
            case NOT_BLANK:
                return Family0Hts.notBlank(in, out);
            case JOIN:
                return Family0Hts.join(in, out);
            case PACKAGE_NAME: {
                final Class<?> c = loaded(in.strNonNull());
                in.end();
                final String name = Stock.call(() -> c.getPackage().getName());
                out.str(name);
                return Status.OK;
            }
            case PARSE_NUMBER: {
                final int kind = in.u8();
                final String text = in.strNonNull();
                in.end();
                if (kind > N_DOUBLE) {
                    throw new ProtocolError("unknown number type " + kind);
                }
                final Object n = Stock.call(() -> {
                    switch (kind) {
                        case N_INTEGER:
                            return Integer.valueOf(text);
                        case N_LONG:
                            return Long.valueOf(text);
                        case N_FLOAT:
                            return Float.valueOf(text);
                        default:
                            return Double.valueOf(text);
                    }
                });
                Values.write(out, n);
                return Status.OK;
            }
            default:
                throw new ProtocolError("service 0 has no operation " + op);
        }
    }

    /**
     * FILE: u8 kind, str path; the operation on {@code new File(path)}. F_EXISTS, F_MKDIRS,
     * F_SET_READABLE_ALL ({@code setReadable(true, false)}) and F_SET_WRITABLE_ALL
     * ({@code setWritable(true, false)}) answer bool; F_ABSOLUTE_PATH answers
     * {@code getAbsolutePath()}, F_PATH {@code getPath()} (the normalized path),
     * F_TO_URI {@code toURI().toString()}. A Throwable
     * answers EXCEPTION.
     */
    private static int file(final In in, final Out out) throws Stock.Raised {
        final int kind = in.u8();
        final String path = in.strNonNull();
        in.end();
        if (kind > F_TO_URI) {
            throw new ProtocolError("unknown file operation " + kind);
        }
        // a Boolean or a String, by kind
        final Object r = Stock.call(() -> {
            final File f = new File(path);
            switch (kind) {
                case F_EXISTS:
                    return f.exists();
                case F_MKDIRS:
                    return f.mkdirs();
                case F_SET_READABLE_ALL:
                    return f.setReadable(true, false);
                case F_SET_WRITABLE_ALL:
                    return f.setWritable(true, false);
                case F_ABSOLUTE_PATH:
                    return f.getAbsolutePath();
                case F_PATH:
                    return f.getPath();
                default:
                    return f.toURI().toString();
            }
        });
        if (r instanceof Boolean) {
            out.bool((Boolean) r);
        } else {
            out.str((String) r);
        }
        return Status.OK;
    }

    /**
     * HANDSHAKE request: i32 protocol. Response: i32 protocol, i64 pid, u8 self-test, then the
     * strings java.runtime.version, java.home, java.class.path, rupicard.core, rupicard.route,
     * rupicard.launcher, sun.java.command, the boot jar location (where Boot was loaded from) and
     * the URL of the stock entry class resource, then i32 n and n application arguments.
     */
    private static int handshake(final In in, final Out out) {
        final int protocol = in.i32();
        in.end();
        if (protocol != Boot.PROTOCOL) {
            throw new ProtocolError("protocol " + protocol + " requested, the boot jar speaks " + Boot.PROTOCOL);
        }
        out.i32(Boot.PROTOCOL);
        out.i64(ProcessHandle.current().pid());
        out.bool(Boot.selfTest());
        out.str(System.getProperty("java.runtime.version"));
        out.str(System.getProperty("java.home"));
        out.str(System.getProperty("java.class.path"));
        out.str(System.getProperty("rupicard.core"));
        out.str(System.getProperty("rupicard.route"));
        out.str(System.getProperty("rupicard.launcher"));
        out.str(System.getProperty("sun.java.command"));
        final CodeSource cs = Boot.class.getProtectionDomain().getCodeSource();
        out.str(cs == null || cs.getLocation() == null ? null : cs.getLocation().toString());
        // a resource lookup: the class itself is neither loaded nor initialized
        final URL entry = Boot.class.getClassLoader().getResource("picard/cmdline/PicardCommandLine.class");
        out.str(entry == null ? null : entry.toString());
        final String[] args = Boot.appArgs();
        out.i32(args.length);
        for (final String a : args) {
            out.str(a);
        }
        return Status.OK;
    }

    /**
     * CHECK_FIELDS: i32 n, then n x (str class, str field, str type). Empty answer if each class
     * declares the field with this type; otherwise an internal error that names the first field
     * that doesn't fit. Initializes no class.
     */
    private static int checkFields(final In in) {
        final int n = in.count(12);
        for (int i = 0; i < n; i++) {
            final String cls = in.strNonNull();
            final String field = in.strNonNull();
            final String type = in.strNonNull();
            final String found;
            try {
                found = Class.forName(cls, false, Boot.class.getClassLoader()).getDeclaredField(field).getType().getName();
            } catch (final ReflectiveOperationException e) {
                throw new ProtocolError("the field " + cls + "." + field + " is missing: " + e);
            }
            if (!found.equals(type)) {
                throw new ProtocolError("the field " + cls + "." + field + " is a " + found + ", not a " + type);
            }
        }
        in.end();
        return Status.OK;
    }

    /** True when {@code c}, a superclass or an implemented interface has this binary name. */
    static boolean isInstance(final Class<?> c, final String name) {
        for (Class<?> k = c; k != null; k = k.getSuperclass()) {
            if (k.getName().equals(name)) {
                return true;
            }
            for (final Class<?> i : k.getInterfaces()) {
                if (isInstance(i, name)) {
                    return true;
                }
            }
        }
        return false;
    }

    /** A class that stock has loaded at this point. Initializes nothing. */
    private static Class<?> loaded(final String name) {
        try {
            return Class.forName(name, false, Boot.class.getClassLoader());
        } catch (final ClassNotFoundException e) {
            throw new ProtocolError("no class " + name);
        }
    }

    /**
     * NEW_THROWABLE: str class, u8 the constructor's arguments (A_MESSAGE, A_MESSAGE_AND_CAUSE,
     * A_CAUSE, A_SINGLE_CHILD or A_CHILDREN), then message, cause or counted child tokens. Answers OK with the new
     * token as an EXCEPTION carries it, or EXCEPTION when the constructor itself throws.
     */
    private static int newThrowable(final In in, final Out out) throws Stock.Raised {
        final String cls = in.strNonNull();
        final int kind = in.u8();
        if (kind > A_CHILDREN) {
            throw new ProtocolError("unknown constructor arguments " + kind);
        }
        final String message = kind >= A_CAUSE ? null : in.str();
        final Throwable cause = kind == A_MESSAGE || kind == A_CHILDREN ? null : Tokens.get(in.i64());
        final java.util.List<Throwable> children;
        if (kind == A_CHILDREN) {
            final int n = in.count(8);
            children = new java.util.ArrayList<>(n);
            for (int i = 0; i < n; i++) children.add(Tokens.get(in.i64()));
        } else {
            children = kind == A_SINGLE_CHILD ? java.util.List.of(cause) : null;
        }
        in.end();
        final ClassLoader loader = Boot.class.getClassLoader();
        final Class<?> c = Stock.call(() -> {
            try {
                return Class.forName(cls, true, loader);
            } catch (final ClassNotFoundException e) {
                throw new ProtocolError("no class " + cls);
            }
        });
        if (!Throwable.class.isAssignableFrom(c)) {
            throw new ProtocolError(cls + " is not a Throwable");
        }
        final Throwable t = Stock.call(() -> {
            try {
                switch (kind) {
                    case A_MESSAGE:
                        if (c == AssertionError.class) return new AssertionError((Object) message);
                        // Truncated BAI reads raise this exception without a message.
                        if (c == java.nio.BufferUnderflowException.class && message == null) {
                            return new java.nio.BufferUnderflowException();
                        }
                        return (Throwable) c.getConstructor(String.class).newInstance(message);
                    case A_CHILDREN:
                    case A_SINGLE_CHILD:
                        // Picard's worker exception is a package-private nested class.
                        final var constructor = c.getConstructor(java.util.List.class);
                        constructor.setAccessible(true);
                        return (Throwable) constructor.newInstance(children);
                    case A_MESSAGE_AND_CAUSE:
                        // Keep HTSJDK out of the handshake, even during class verification.
                        // The caller supplies the complete source-qualified text.
                        if (cls.equals("htsjdk.tribble.TribbleException$MalformedFeatureFile")) {
                            return (Throwable) c.getConstructor(String.class, String.class, Exception.class)
                                    .newInstance(message, null, (Exception) cause);
                        }
                        return (Throwable) c.getConstructor(String.class, Throwable.class).newInstance(message, cause);
                    default:
                        return (Throwable) c.getConstructor(Throwable.class).newInstance(cause);
                }
            } catch (final NoSuchMethodException e) {
                throw new ProtocolError(cls + " has no such public constructor: " + e.getMessage());
            } catch (final InvocationTargetException e) {
                throw e.getCause();
            } catch (final ReflectiveOperationException e) {
                throw new ProtocolError("cannot construct " + cls + ": " + e);
            }
        });
        Tokens.describe(out, Tokens.put(t), Tokens.NO_CONTEXT);
        return Status.OK;
    }

    static Effects.Effect decode(final int opcode, final In p) {
        switch (opcode) {
            case E_PRINT: {
                final int which = p.u8();
                stream(which);
                final int mode = p.u8();
                if (mode == 2) {
                    return () -> Stock.run(() -> stream(which).println());
                }
                final Object v = Values.read(p);
                if (mode == 0) {
                    return () -> Stock.run(() -> stream(which).print(String.valueOf(v)));
                }
                if (mode == 1) {
                    return () -> Stock.run(() -> stream(which).println(String.valueOf(v)));
                }
                throw new ProtocolError("print mode " + mode);
            }
            case E_FLUSH: {
                final int which = p.u8();
                stream(which);
                return () -> Stock.run(() -> stream(which).flush());
            }
            case E_LOG:
                return Family0Hts.logEffect(p);
            case E_SET_PROPERTY: {
                final String key = p.strNonNull();
                final String value = p.str();
                return () -> Stock.run(() -> {
                    if (value == null) {
                        System.clearProperty(key);
                    } else {
                        System.setProperty(key, value);
                    }
                });
            }
            case E_STACK_TRACE: {
                final Throwable error = Tokens.get(p.i64());
                return () -> Stock.run(error::printStackTrace);
            }
            case E_HTS_GLOBAL:
                return Family0Hts.globalEffect(p);
            default:
                throw new ProtocolError("service 0 has no effect " + opcode);
        }
    }

    /** System.out or System.err as they are now (an effect looks them up when it runs). */
    private static PrintStream stream(final int which) {
        if (which == OUT) {
            return System.out;
        }
        if (which == ERR) {
            return System.err;
        }
        throw new ProtocolError("stream " + which);
    }
}
