package org.rupicard.boot.svc;

import java.io.File;
import java.io.PrintStream;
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
    public int call(final int op, final long handle, final In in, final Out out) {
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

    // FILE kinds: u8 kind, str path; each on new File(path)
    static final int F_EXISTS = 0;
    static final int F_MKDIRS = 1;
    static final int F_SET_READABLE_ALL = 2;
    static final int F_SET_WRITABLE_ALL = 3;
    static final int F_ABSOLUTE_PATH = 4;
    static final int F_PATH = 5;
    static final int F_TO_URI = 6;

    // effects
    static final int E_PRINT = 0;
    static final int E_FLUSH = 1;
    static final int E_LOG = 2;
    static final int E_SET_PROPERTY = 3;
    static final int E_HTS_GLOBAL = 4;

    static final int OUT = 1;
    static final int ERR = 2;

    static int dispatch(final int op, final long handle, final In in, final Out out) {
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
            case HOSTNAME:
                in.end();
                try {
                    out.str(InetAddress.getLocalHost().getHostName());
                    return Status.OK;
                } catch (final Throwable t) {
                    return Tokens.raise(out, t);
                }
            case MEMORY: {
                in.end();
                final Runtime r = Runtime.getRuntime();
                out.i64(r.totalMemory());
                out.i64(r.freeMemory());
                out.i64(r.maxMemory());
                out.i32(r.availableProcessors());
                return Status.OK;
            }
            case FORMAT: {
                final String format = in.strNonNull();
                final Object[] args = Values.readArray(in);
                in.end();
                try {
                    out.str(String.format(format, args));
                    return Status.OK;
                } catch (final Throwable t) {
                    return Tokens.raise(out, t);
                }
            }
            case DECIMAL_FORMAT: {
                final String pattern = in.strNonNull();
                final double value = Double.longBitsToDouble(in.i64());
                in.end();
                try {
                    out.str(new DecimalFormat(pattern).format(value));
                    return Status.OK;
                } catch (final Throwable t) {
                    return Tokens.raise(out, t);
                }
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
                try {
                    out.str(String.valueOf(v));
                    return Status.OK;
                } catch (final Throwable t) {
                    return Tokens.raise(out, t);
                }
            }
            case FILE:
                return file(in, out);
            case DEFAULT_TMP_DIR:
                in.end();
                return Family0Hts.defaultTmpDir(out);
            case HTS_PATH:
                return Family0Hts.htsPath(in, out);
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
    private static int file(final In in, final Out out) {
        final int kind = in.u8();
        final String path = in.strNonNull();
        in.end();
        if (kind > F_TO_URI) {
            throw new ProtocolError("unknown file operation " + kind);
        }
        try {
            final File f = new File(path);
            switch (kind) {
                case F_EXISTS:
                    out.bool(f.exists());
                    break;
                case F_MKDIRS:
                    out.bool(f.mkdirs());
                    break;
                case F_SET_READABLE_ALL:
                    out.bool(f.setReadable(true, false));
                    break;
                case F_SET_WRITABLE_ALL:
                    out.bool(f.setWritable(true, false));
                    break;
                case F_ABSOLUTE_PATH:
                    out.str(f.getAbsolutePath());
                    break;
                case F_PATH:
                    out.str(f.getPath());
                    break;
                default:
                    out.str(f.toURI().toString());
                    break;
            }
            return Status.OK;
        } catch (final Throwable t) {
            return Tokens.raise(out, t);
        }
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

    /**
     * NEW_THROWABLE: str class, str message (nullable), i32 cause token (0 for none). Answers OK
     * with i32 token, or EXCEPTION when the constructor itself throws.
     */
    private static int newThrowable(final In in, final Out out) {
        final String cls = in.strNonNull();
        final String message = in.str();
        final int cause = in.i32();
        in.end();
        final Throwable causeT = cause == 0 ? null : Tokens.get(cause);
        final Class<?> c;
        try {
            c = Class.forName(cls, true, Boot.class.getClassLoader());
        } catch (final ClassNotFoundException e) {
            throw new ProtocolError("no class " + cls);
        } catch (final Throwable t) {
            return Tokens.raise(out, t);
        }
        if (!Throwable.class.isAssignableFrom(c)) {
            throw new ProtocolError(cls + " is not a Throwable");
        }
        try {
            final Throwable t;
            if (causeT == null) {
                t = (Throwable) c.getConstructor(String.class).newInstance(message);
            } else {
                t = (Throwable) c.getConstructor(String.class, Throwable.class).newInstance(message, causeT);
            }
            out.i32(Tokens.put(t));
            return Status.OK;
        } catch (final NoSuchMethodException e) {
            throw new ProtocolError(cls + " has no public (String" + (causeT == null ? "" : ", Throwable") + ") constructor");
        } catch (final java.lang.reflect.InvocationTargetException e) {
            return Tokens.raise(out, e.getCause());
        } catch (final ReflectiveOperationException e) {
            throw new ProtocolError("cannot construct " + cls + ": " + e);
        }
    }

    static Effects.Effect decode(final int opcode, final In p) {
        switch (opcode) {
            case E_PRINT: {
                final int which = p.u8();
                stream(which);
                final int mode = p.u8();
                if (mode == 2) {
                    return () -> stream(which).println();
                }
                final Object v = Values.read(p);
                if (mode == 0) {
                    return () -> stream(which).print(String.valueOf(v));
                }
                if (mode == 1) {
                    return () -> stream(which).println(String.valueOf(v));
                }
                throw new ProtocolError("print mode " + mode);
            }
            case E_FLUSH: {
                final int which = p.u8();
                stream(which);
                return () -> stream(which).flush();
            }
            case E_LOG:
                return Family0Hts.logEffect(p);
            case E_SET_PROPERTY: {
                final String key = p.strNonNull();
                final String value = p.str();
                return () -> {
                    if (value == null) {
                        System.clearProperty(key);
                    } else {
                        System.setProperty(key, value);
                    }
                };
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
