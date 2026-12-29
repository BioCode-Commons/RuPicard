import java.io.*;
import java.lang.invoke.MethodType;
import java.lang.reflect.*;
import java.nio.file.*;
import java.util.*;
import org.broadinstitute.barclay.argparser.*;

/**
 * Prints every argument definition of every Picard tool in a jar, one tab separated row each.
 * scripts/gen_args_schema.py --jar runs it and turns the rows into layout/args-definitions.tsv.
 *
 * Usage: java -cp picard.jar:DIR ArgumentDump OUTPUT
 *
 * The rows are in the order in which Barclay sees the fields: declared fields of the class and then
 * of its superclasses, with the fields of an ArgumentCollection in the place of that field.
 */
public final class ArgumentDump {
    private static final String CLP = "picard.cmdline.CommandLineProgram";

    static String escape(final Object o) {
        return o.toString().replace("\\", "\\\\").replace("\n", "\\n").replace("\t", "\\t").replace("\r", "\\r").replace("|", "\\p");
    }

    static List<Field> allFields(Class<?> c) {
        final List<Field> fields = new ArrayList<>();
        for (; c != null; c = c.getSuperclass()) fields.addAll(Arrays.asList(c.getDeclaredFields()));
        return fields;
    }

    static boolean isCollection(final Field f) {
        return Collection.class.isAssignableFrom(f.getType());
    }

    /** Barclay's getClassForUnderlyingField. */
    static Class<?> valueClass(final Field f) {
        if (isCollection(f)) {
            final Type t = ((ParameterizedType) f.getGenericType()).getActualTypeArguments()[0];
            return (Class<?>) (t instanceof ParameterizedType ? ((ParameterizedType) t).getRawType() : t);
        }
        return MethodType.methodType(f.getType()).wrap().returnType();
    }

    static String value(final Object v) {
        return escape(v instanceof Enum ? ((Enum<?>) v).name() : v);
    }

    static String constants(final Class<?> c) {
        final StringJoiner out = new StringJoiner("|");
        for (final Object v : c.getEnumConstants()) {
            out.add(((Enum<?>) v).name()).add(escape(v));
            if (v instanceof CommandLineParser.ClpEnum) out.add(escape(((CommandLineParser.ClpEnum) v).getHelpDoc()));
        }
        return out.toString();
    }

    static void row(final PrintStream out, final Object... cells) {
        final StringJoiner line = new StringJoiner("\t");
        for (final Object cell : cells) line.add(cell.toString());
        out.print(line + "\n");
    }

    static void walk(final Object object, final PrintStream out) throws IllegalAccessException {
        for (final Field f : allFields(object.getClass())) {
            final Argument a = f.getAnnotation(Argument.class);
            final PositionalArguments p = f.getAnnotation(PositionalArguments.class);
            if (a != null || p != null) argument(f, a, p, object, out);
            if (f.getAnnotation(ArgumentCollection.class) != null) {
                f.setAccessible(true);
                walk(f.get(object), out);
            }
        }
    }

    static void argument(final Field f, final Argument a, final PositionalArguments p, final Object object,
                         final PrintStream out) throws IllegalAccessException {
        f.setAccessible(true);
        final Object v = f.get(object);
        final Class<?> c = valueClass(f);
        final boolean clp = CommandLineParser.ClpEnum.class.isAssignableFrom(c);

        final StringJoiner flags = new StringJoiner(",");
        final StringJoiner bounds = new StringJoiner(",");
        if (p != null) flags.add("positional");
        if (f.getType().isPrimitive()) flags.add("primitive");
        if (Modifier.isFinal(f.getModifiers())) flags.add("final");
        if (f.isAnnotationPresent(Hidden.class)) flags.add("hidden");
        if (f.isAnnotationPresent(Advanced.class)) flags.add("advanced");
        if (a != null) {
            if (a.optional()) flags.add("optional");
            if (a.common()) flags.add("common");
            if (a.suppressFileExpansion()) flags.add("suppressFileExpansion");
            if (a.special()) flags.add("special");
            if (a.sensitive()) flags.add("sensitive");
            if (isLate(a, f, v)) flags.add("late");
            if (a.minValue() != Double.NEGATIVE_INFINITY) bounds.add("minValue=" + a.minValue());
            if (a.maxValue() != Double.POSITIVE_INFINITY) bounds.add("maxValue=" + a.maxValue());
            if (a.minRecommendedValue() != Double.NEGATIVE_INFINITY) bounds.add("minRecommendedValue=" + a.minRecommendedValue());
            if (a.maxRecommendedValue() != Double.POSITIVE_INFINITY) bounds.add("maxRecommendedValue=" + a.maxRecommendedValue());
        }
        final int min = a != null ? a.minElements() : p.minElements();
        final int max = a != null ? a.maxElements() : p.maxElements();
        if (min != 0) bounds.add("minElements=" + min);
        if (max != Integer.MAX_VALUE) bounds.add("maxElements=" + max);

        // "-" is null. A value follows "=", the elements of a collection are separated by "|".
        String initial = "-";
        if (v != null && !isCollection(f)) initial = "=" + value(v);
        if (v != null && isCollection(f)) {
            final StringJoiner elements = new StringJoiner("|", "=", "");
            for (final Object e : (Collection<?>) v) elements.add(value(e));
            initial = elements.toString();
        }
        final DeprecatedFeature deprecated = f.getAnnotation(DeprecatedFeature.class);
        row(out, "field", f.getDeclaringClass().getName(), f.getName(), c.getName(), c.getSimpleName(),
                c.isEnum() ? (clp ? "clp" : "enum") : "-", c.isEnum() ? constants(c) : "-",
                !isCollection(f) ? "-" : v == null ? "null" : v.getClass().getName(), initial,
                flags, bounds,
                a == null || a.fullName().isEmpty() ? "-" : a.fullName(),
                a == null || a.shortName().isEmpty() ? "-" : a.shortName(),
                a == null || a.mutex().length == 0 ? "-" : String.join(",", a.mutex()),
                deprecated == null ? "-" : "=" + escape(deprecated.detail()),
                "=" + escape(a != null ? a.doc() : p.doc()));
    }

    /** The parser, if the constructor of the tool makes it. It has seen only the fields initialised before. */
    private static CommandLineArgumentParser early;

    private static CommandLineArgumentParser parserOf(final Class<?> clp, final Object tool) throws Exception {
        final Field parser = clp.getDeclaredField("commandLineParser");
        parser.setAccessible(true);
        return (CommandLineArgumentParser) parser.get(tool);
    }

    private static boolean isLate(final Argument a, final Field f, final Object v) {
        if (early == null || a == null || v == null) return false;
        final String name = a.fullName().isEmpty() ? f.getName() : a.fullName();
        final String seen = early.getNamedArgumentDefinitionByAlias(name).getDefaultValueAsString();
        if (seen.equals("null") && !(v instanceof Collection && ((Collection<?>) v).isEmpty())) return true;
        if (!seen.equals("null") && !seen.equals(v.toString())) throw new IllegalStateException("review " + f);
        return false;
    }

    public static void main(final String[] args) throws Exception {
        final Class<?> clp = Class.forName(CLP);
        final ClassFinder finder = new ClassFinder();
        finder.find("picard", clp);
        final Map<String, Class<?>> tools = new TreeMap<>();
        for (final Class<?> c : finder.getClasses()) {
            if (Modifier.isAbstract(c.getModifiers()) || !c.isAnnotationPresent(CommandLineProgramProperties.class)) continue;
            if (tools.put(c.getSimpleName(), c) != null) throw new IllegalStateException("two tools named " + c.getSimpleName());
        }
        try (final PrintStream out = new PrintStream(Files.newOutputStream(Paths.get(args[0])), false, "UTF-8")) {
            row(out, "user.dir", escape(System.getProperty("user.dir")));
            for (final Class<?> c : tools.values()) {
                final Constructor<?> constructor = c.getDeclaredConstructor();
                constructor.setAccessible(true);
                row(out, "tool", c.getName(), c.getSimpleName(), c.getPackage().getName(),
                        c.getPackage().getImplementationVersion(),
                        c.isAnnotationPresent(ExperimentalFeature.class) ? "experimental" : c.isAnnotationPresent(BetaFeature.class) ? "beta" : "-",
                        escape(c.getAnnotation(CommandLineProgramProperties.class).summary()));
                final Object tool = constructor.newInstance();
                early = parserOf(clp, tool);
                walk(tool, out);
            }
        }
    }
}
