package org.rupicard.boot.svc;

import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.List;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.ClassFinder;
import org.broadinstitute.barclay.argparser.CommandLineArgumentParser;
import org.broadinstitute.barclay.argparser.CommandLineParser;
import org.broadinstitute.barclay.argparser.CommandLineParserOptions;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.barclay.argparser.LegacyCommandLineArgumentParser;
import org.broadinstitute.barclay.argparser.NamedArgumentDefinition;
import org.rupicard.boot.Boot;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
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
    public int call(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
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
    static final int PARSED = 11;

    // DISCOVER: where the stock filter of PicardCommandLine.processAllCommandLinePrograms stopped
    static final int PASSED = 0;
    static final int IS_INTERFACE = 1;
    static final int IS_SYNTHETIC = 2;
    static final int IS_PRIMITIVE = 3;
    static final int IS_LOCAL = 4;
    static final int IS_ABSTRACT = 5;

    // PARSED: the shape of an argument's value
    static final int SCALAR = 0;
    static final int LIST = 1;
    static final int COLLECTION = 2;
    static final int OPAQUE = 3;

    static int dispatch(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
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
                final CommandLineParser p = Stock.call(() -> legacy
                        ? new LegacyCommandLineArgumentParser(carrier)
                        : new CommandLineArgumentParser(carrier, Collections.emptyList(),
                                Collections.singleton(CommandLineParserOptions.APPEND_TO_COLLECTIONS)));
                out.i64(Handles.put(p));
                return Status.OK;
            }
            case PARSE: {
                // one at a time, so that there is never a second set of the command's strings
                final String[] argv = new String[in.count(4)];
                for (int i = 0; i < argv.length; i++) {
                    argv[i] = Boot.own(i + 1, in.strNonNull()); // the tool's name is the first
                }
                in.end();
                final CommandLineParser p = Handles.get(handle, CommandLineParser.class);
                final boolean go = Stock.call(() -> p.parseArguments(System.err, argv));
                out.bool(go);
                return Status.OK;
            }
            case COMMAND_LINE:
            case VERSION: {
                in.end();
                final CommandLineParser p = Handles.get(handle, CommandLineParser.class);
                final String s = Stock.call(() -> op == COMMAND_LINE ? p.getCommandLine() : p.getVersion());
                out.str(s);
                return Status.OK;
            }
            case USAGE: {
                final boolean common = in.bool();
                final boolean hidden = in.bool();
                in.end();
                final CommandLineParser p = Handles.get(handle, CommandLineParser.class);
                final String s = Stock.call(() -> p.usage(common, hidden));
                out.str(s);
                return Status.OK;
            }
            case USAGE_PREAMBLE: {
                final String cls = in.strNonNull();
                in.end();
                final CommandLineParser p = Handles.get(handle, CommandLineParser.class);
                final Class<?> c = loadClass(cls, false);
                final String s = Stock.call(() -> p.getStandardUsagePreamble(c));
                out.str(s);
                return Status.OK;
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
            case PARSED:
                in.end();
                return parsed(Handles.get(handle, CommandLineParser.class), out);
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
    private static int discover(final In in, final Out out) throws Stock.Raised {
        final String mainClass = in.str();
        final String[] packages = in.strings(false);
        final String base = in.strNonNull();
        in.end();
        final List<Scanned> found = Stock.call(() -> scan(mainClass, packages, base));
        out.i32(found.size());
        for (final Scanned c : found) {
            out.str(c.name);
            out.str(c.simpleName);
            out.i8(c.stage);
            if (c.stage == PASSED) {
                out.bool(c.annotated);
                if (c.annotated) {
                    out.bool(c.omitted);
                }
            }
        }
        return Status.OK;
    }

    /** What the scan found out about one class. */
    private static final class Scanned {
        String name;
        String simpleName;
        int stage;
        boolean annotated;
        boolean omitted;
    }

    /** The scan of DISCOVER: stock's calls, in stock's order, and the list of their results. */
    private static List<Scanned> scan(final String mainClass, final String[] packages, final String base) {
        final ClassLoader loader = Family1.class.getClassLoader();
        final ClassFinder finder;
        final Class<?> baseClass;
        try {
            if (mainClass != null) {
                Class.forName(mainClass, true, loader);
            }
            finder = new ClassFinder();
            baseClass = Class.forName(base, false, loader);
        } catch (final ClassNotFoundException e) {
            throw new ProtocolError("DISCOVER: no class " + e.getMessage());
        }
        for (final String pkg : packages) {
            finder.find(pkg, baseClass);
        }
        final List<Scanned> found = new ArrayList<>();
        for (final Class<?> c : finder.getClasses()) {
            final Scanned s = new Scanned();
            s.name = c.getName();
            s.simpleName = c.getSimpleName();
            if (c.isInterface()) {
                s.stage = IS_INTERFACE;
            } else if (c.isSynthetic()) {
                s.stage = IS_SYNTHETIC;
            } else if (c.isPrimitive()) {
                s.stage = IS_PRIMITIVE;
            } else if (c.isLocalClass()) {
                s.stage = IS_LOCAL;
            } else if (Modifier.isAbstract(c.getModifiers())) {
                s.stage = IS_ABSTRACT;
            } else {
                s.stage = PASSED;
                final CommandLineProgramProperties p = c.getAnnotation(CommandLineProgramProperties.class);
                s.annotated = p != null;
                s.omitted = p != null && p.omitFromCommandLine();
            }
            found.add(s);
        }
        return found;
    }

    /** One argument as a parser holds it. */
    private static final class Held {
        final String name;
        final boolean set;
        final Object value;

        Held(final String name, final boolean set, final Object value) {
            this.name = name;
            this.set = set;
            this.value = value;
        }
    }

    /**
     * PARSED: reads named arguments in parser order, then the CompareSAMs positional pair if present. Answers
     * i32 n, then per argument: str long name (the modern parser's, also for the legacy parser),
     * bool set on the command line, u8 shape, and the value: {@link #SCALAR} one value,
     * {@link #LIST} and {@link #COLLECTION} (no order promised) a list value, {@link #OPAQUE} the
     * str class of an object that has no value form.
     */
    private static int parsed(final CommandLineParser p, final Out out) throws Stock.Raised {
        final List<Held> all;
        if (p instanceof CommandLineArgumentParser) {
            all = Stock.call(() -> modern((CommandLineArgumentParser) p));
        } else if (p instanceof LegacyCommandLineArgumentParser) {
            all = legacy((LegacyCommandLineArgumentParser) p);
        } else {
            throw new ProtocolError("PARSED of a " + p.getClass().getName());
        }
        out.i32(all.size());
        for (final Held h : all) {
            out.str(h.name);
            out.bool(h.set);
            final Object opaque = opaque(h.value);
            if (opaque != null) {
                out.i8(OPAQUE);
                out.str(opaque.getClass().getName());
            } else {
                out.i8(h.value instanceof List ? LIST : h.value instanceof Collection ? COLLECTION : SCALAR);
                Values.write(out, h.value);
            }
        }
        return Status.OK;
    }

    private static List<Held> modern(final CommandLineArgumentParser p) {
        final List<Held> all = new ArrayList<>();
        for (final NamedArgumentDefinition d : p.getNamedArgumentDefinitions()) {
            all.add(new Held(d.getLongName(), d.getHasBeenSet(), d.getArgumentValue()));
        }
        // CompareSAMs.java:91-92. Keep positional operands out of the
        // named-option grammar but include them in the before/after recheck.
        final var pair = p.getPositionalArgumentDefinition();
        if (pair != null && pair.getUnderlyingField().getDeclaringClass().getName().equals("picard.sam.CompareSAMs")
                && pair.getUnderlyingField().getName().equals("SAM_FILES")) {
            final Object files = pair.getArgumentValue();
            all.add(new Held("SAM_FILES", files instanceof List<?> list && !list.isEmpty(), files));
        }
        return all;
    }

    /** The legacy parser shows its definitions to nobody: private fields, by reflection. */
    private static List<Held> legacy(final LegacyCommandLineArgumentParser p) {
        final List<Held> all = new ArrayList<>();
        try {
            for (final Object d : (List<?>) member(LegacyCommandLineArgumentParser.class, "optionDefinitions").get(p)) {
                final Field f = (Field) member(d.getClass(), "field").get(d);
                final Argument a = f.getAnnotation(Argument.class);
                f.setAccessible(true);
                all.add(new Held(a.fullName().isEmpty() ? f.getName() : a.fullName(),
                        member(d.getClass(), "hasBeenSet").getBoolean(d),
                        f.get(member(d.getClass(), "parent").get(d))));
            }
            // Barclay 5.0.0 stores positionalArguments separately from
            // optionDefinitions. Include the same reviewed pair as modern().
            final Field pair = (Field) member(LegacyCommandLineArgumentParser.class, "positionalArguments").get(p);
            if (pair != null && pair.getDeclaringClass().getName().equals("picard.sam.CompareSAMs")
                    && pair.getName().equals("SAM_FILES")) {
                pair.setAccessible(true);
                final Object files = pair.get(member(LegacyCommandLineArgumentParser.class, "callerOptions").get(p));
                all.add(new Held("SAM_FILES", files instanceof List<?> list && !list.isEmpty(), files));
            }
        } catch (final ReflectiveOperationException e) {
            throw new ProtocolError("PARSED: the legacy parser cannot be read: " + e);
        }
        return all;
    }

    private static Field member(final Class<?> c, final String name) throws NoSuchFieldException {
        final Field f = c.getDeclaredField(name);
        f.setAccessible(true);
        return f;
    }

    /** The value itself or the first of its elements that has no value form, or null. */
    private static Object opaque(final Object value) {
        if (value instanceof Collection) {
            for (final Object e : (Collection<?>) value) {
                if (!Values.hasForm(e)) {
                    return e;
                }
            }
            return null;
        }
        return Values.hasForm(value) ? null : value;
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
    private static int newObject(final String cls, final Out out) throws Stock.Raised {
        final Class<?> c;
        try {
            c = Class.forName(cls, false, Family1.class.getClassLoader());
        } catch (final ClassNotFoundException e) {
            throw new ProtocolError("no class " + cls);
        }
        // the reflection is stock's own call here, so its exceptions are stock's as well
        final Object o = Stock.call(() -> c.getDeclaredConstructor().newInstance());
        out.i64(Handles.put(o));
        return Status.OK;
    }

    /**
     * FIELD_GET / FIELD_SET: str declaring class, str field name, and for a set the value. The
     * handle is the object, or 0 for a static field. Private fields are reached with
     * setAccessible (class-path code, unnamed module). A get answers the value; an exception while
     * converting or assigning answers EXCEPTION.
     */
    private static int field(final boolean set, final long handle, final In in, final Out out) throws Stock.Raised {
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
        f.setAccessible(true);
        // a static field may initialize its class, which is stock's code; the rest is ours
        final Object got = Stock.call(() -> {
            try {
                if (set) {
                    f.set(target, value);
                    return null;
                }
                return f.get(target);
            } catch (final IllegalArgumentException e) {
                throw new ProtocolError("field " + cls + "." + name + ": " + e.getMessage());
            } catch (final IllegalAccessException e) {
                throw new ProtocolError("field " + cls + "." + name + ": " + e);
            }
        });
        if (!set) {
            Values.write(out, got);
        }
        return Status.OK;
    }
}
