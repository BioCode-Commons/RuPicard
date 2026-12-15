package org.rupicard.boot.svc;

import java.lang.reflect.Constructor;
import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.util.Collections;
import java.util.Set;
import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.barclay.argparser.CommandLineArgumentParser;
import org.broadinstitute.barclay.argparser.CommandLineParser;
import org.broadinstitute.barclay.argparser.CommandLineParserOptions;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.barclay.argparser.LegacyCommandLineArgumentParser;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Tokens;
import org.rupicard.boot.Values;

/**
 * Service family 1, Arguments: the stock tool class as the argument carrier, stock Barclay
 * parsers over it, and reflective access to the carrier's fields (the parsed arguments and the
 * template's own fields such as {@code useLegacyParser}).
 */
public final class Family1 implements Family {
    /** Loaded by {@link Boot} through its name. */
    public Family1() {}

    @Override
    public int call(final int op, final long handle, final In in, final Out out) {
        return dispatch(op, handle, in, out);
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 1 has no effects");
    }

    static final int NEW_OBJECT = 0;
    static final int NEW_PARSER = 1;
    static final int PARSE = 2;
    static final int COMMAND_LINE = 3;
    static final int VERSION = 4;
    static final int USAGE = 5;
    static final int USAGE_PREAMBLE = 6;
    static final int FIELD_GET = 7;
    static final int FIELD_SET = 8;
    static final int CLASS_INFO = 9;
    static final int DISCOVER = 10;

    // DISCOVER: where the stock filter of PicardCommandLine.processAllCommandLinePrograms stopped
    static final int PASSED = 0;
    static final int IS_INTERFACE = 1;
    static final int IS_SYNTHETIC = 2;
    static final int IS_PRIMITIVE = 3;
    static final int IS_LOCAL = 4;
    static final int IS_ABSTRACT = 5;

    static int dispatch(final int op, final long handle, final In in, final Out out) {
        switch (op) {
            case NEW_OBJECT: {
                final String cls = in.strNonNull();
                in.end();
                return newObject(cls, out);
            }
            case NEW_PARSER: {
                final boolean legacy = in.bool();
                in.end();
                final Object carrier = Handles.get(handle);
                try {
                    final CommandLineParser p = legacy
                            ? new LegacyCommandLineArgumentParser(carrier)
                            : new CommandLineArgumentParser(carrier, Collections.emptyList(),
                                    Collections.singleton(CommandLineParserOptions.APPEND_TO_COLLECTIONS));
                    out.i64(Handles.put(p));
                    return Status.OK;
                } catch (final Throwable t) {
                    return Tokens.raise(out, t);
                }
            }
            case PARSE: {
                final String[] argv = in.strings(false);
                in.end();
                final CommandLineParser p = Handles.get(handle, CommandLineParser.class);
                try {
                    out.bool(p.parseArguments(System.err, argv));
                    return Status.OK;
                } catch (final Throwable t) {
                    return Tokens.raise(out, t);
                }
            }
            case COMMAND_LINE:
            case VERSION: {
                in.end();
                final CommandLineParser p = Handles.get(handle, CommandLineParser.class);
                try {
                    out.str(op == COMMAND_LINE ? p.getCommandLine() : p.getVersion());
                    return Status.OK;
                } catch (final Throwable t) {
                    return Tokens.raise(out, t);
                }
            }
            case USAGE: {
                final boolean common = in.bool();
                final boolean hidden = in.bool();
                in.end();
                final CommandLineParser p = Handles.get(handle, CommandLineParser.class);
                try {
                    out.str(p.usage(common, hidden));
                    return Status.OK;
                } catch (final Throwable t) {
                    return Tokens.raise(out, t);
                }
            }
            case USAGE_PREAMBLE: {
                final String cls = in.strNonNull();
                in.end();
                final CommandLineParser p = Handles.get(handle, CommandLineParser.class);
                try {
                    out.str(p.getStandardUsagePreamble(loadClass(cls, false)));
                    return Status.OK;
                } catch (final ProtocolError e) {
                    throw e;
                } catch (final Throwable t) {
                    return Tokens.raise(out, t);
                }
            }
            case FIELD_GET:
            case FIELD_SET:
                return field(op == FIELD_SET, handle, in, out);
            case CLASS_INFO: {
                final String cls = in.strNonNull();
                in.end();
                final Class<?> c = loadClass(cls, false);
                out.str(c.getName());
                out.str(c.getSimpleName());
                out.i32(c.getModifiers());
                return Status.OK;
            }
            case DISCOVER:
                return discover(in, out);
            default:
                throw new ProtocolError("service 1 has no operation " + op);
        }
    }

    /**
     * DISCOVER: the JVM-side half of stock's start-up and class scan (PicardCommandLine.main and
     * processAllCommandLinePrograms; helper H-DISCOVER ports the rest). Request: str main class
     * (nullable), i32 n and n package names, str base class.
     *
     * <p>In stock order: the main class is initialized (the JVM initializes stock's main class
     * before {@code main} runs); {@code new ClassFinder()}; the base class is loaded, not
     * initialized, as the class literal in stock's lambda loads it; {@code find(pkg, base)} for
     * each package; then, for each class of {@code getClasses()} in its iteration order, stock's
     * filter chain in its short-circuit order (isInterface, isSynthetic, isPrimitive,
     * isLocalClass, Modifier.isAbstract(getModifiers())) and, for a class that passes it,
     * {@code getAnnotation(CommandLineProgramProperties.class)} and, if present,
     * {@code omitFromCommandLine()}. Evaluating the chain here, call for call, keeps the JVM's
     * class loading what stock's is; Rust decides what the results mean.
     *
     * <p>Response: i32 n, then per class: str binary name, str simple name, u8 filter result
     * ({@link #PASSED} or the predicate that rejected the class); for PASSED: bool annotated,
     * and if annotated, bool omitFromCommandLine. A Throwable of the scan answers EXCEPTION.
     */
    private static int discover(final In in, final Out out) {
        final String mainClass = in.str();
        final String[] packages = in.strings(false);
        final String base = in.strNonNull();
        in.end();
        final ClassLoader loader = Family1.class.getClassLoader();
        try {
            if (mainClass != null) {
                Class.forName(mainClass, true, loader);
            }
            final ClassFinder finder = new ClassFinder();
            final Class<?> baseClass = Class.forName(base, false, loader);
            for (final String pkg : packages) {
                finder.find(pkg, baseClass);
            }
            final Set<Class<?>> classes = finder.getClasses();
            out.i32(classes.size());
            int n = 0;
            for (final Class<?> c : classes) {
                n++;
                out.str(c.getName());
                out.str(c.getSimpleName());
                final int stage;
                if (c.isInterface()) {
                    stage = IS_INTERFACE;
                } else if (c.isSynthetic()) {
                    stage = IS_SYNTHETIC;
                } else if (c.isPrimitive()) {
                    stage = IS_PRIMITIVE;
                } else if (c.isLocalClass()) {
                    stage = IS_LOCAL;
                } else if (Modifier.isAbstract(c.getModifiers())) {
                    stage = IS_ABSTRACT;
                } else {
                    stage = PASSED;
                }
                out.i8(stage);
                if (stage == PASSED) {
                    final CommandLineProgramProperties p = c.getAnnotation(CommandLineProgramProperties.class);
                    out.bool(p != null);
                    if (p != null) {
                        out.bool(p.omitFromCommandLine());
                    }
                }
            }
            if (n != classes.size()) {
                throw new ProtocolError("the class set changed while it was written");
            }
            return Status.OK;
        } catch (final ClassNotFoundException e) {
            throw new ProtocolError("DISCOVER: no class " + e.getMessage());
        } catch (final ProtocolError e) {
            throw e;
        } catch (final Throwable t) {
            return Tokens.raise(out, t);
        }
    }

    /** Loads a class by binary name from the class path; initializes it only if asked. */
    static Class<?> loadClass(final String name, final boolean initialize) {
        try {
            return Class.forName(name, initialize, Family1.class.getClassLoader());
        } catch (final ClassNotFoundException e) {
            throw new ProtocolError("no class " + name);
        }
    }

    /**
     * NEW_OBJECT: the public or declared no-argument constructor of a class, as
     * {@code clazz.getDeclaredConstructor().newInstance()} (stock's PicardCommandLine does this
     * for the tool class). Answers i64 handle, or EXCEPTION with the reflective exception stock
     * would see.
     */
    private static int newObject(final String cls, final Out out) {
        final Class<?> c;
        try {
            c = Class.forName(cls, false, Family1.class.getClassLoader());
        } catch (final ClassNotFoundException e) {
            throw new ProtocolError("no class " + cls);
        }
        try {
            final Constructor<?> k = c.getDeclaredConstructor();
            out.i64(Handles.put(k.newInstance()));
            return Status.OK;
        } catch (final Throwable t) {
            return Tokens.raise(out, t);
        }
    }

    /**
     * FIELD_GET / FIELD_SET: str declaring class, str field name, and for a set the value. The
     * handle is the object, or 0 for a static field. Private fields are reached with
     * setAccessible (class-path code, unnamed module). A get answers the value; an exception while
     * converting or assigning answers EXCEPTION.
     */
    private static int field(final boolean set, final long handle, final In in, final Out out) {
        final String cls = in.strNonNull();
        final String name = in.strNonNull();
        final Object value = set ? Values.read(in) : null;
        in.end();
        final Class<?> c = loadClass(cls, false);
        final Field f;
        try {
            f = c.getDeclaredField(name);
        } catch (final NoSuchFieldException e) {
            throw new ProtocolError(cls + " has no field " + name);
        }
        final boolean isStatic = Modifier.isStatic(f.getModifiers());
        if (isStatic != (handle == 0)) {
            throw new ProtocolError("field " + cls + "." + name + (isStatic ? " is static" : " needs an object"));
        }
        final Object target = isStatic ? null : Handles.get(handle);
        if (target != null && !c.isInstance(target)) {
            throw new ProtocolError("handle " + handle + " is not a " + cls);
        }
        try {
            f.setAccessible(true);
            if (set) {
                f.set(target, value);
            } else {
                Values.write(out, f.get(target));
            }
            return Status.OK;
        } catch (final IllegalArgumentException e) {
            throw new ProtocolError("field " + cls + "." + name + ": " + e.getMessage());
        } catch (final ExceptionInInitializerError e) {
            return Tokens.raise(out, e);
        } catch (final IllegalAccessException | RuntimeException e) {
            throw new ProtocolError("field " + cls + "." + name + ": " + e);
        }
    }
}
