package org.rupicard.boot;

import java.io.File;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Date;
import java.util.List;

/**
 * Typed values (docs/BOUNDARY.md, "Values"): message parts, format arguments and field values
 * cross as a tag byte and a body, so that Java sees real Java objects (a Double is formatted by
 * the JVM) and Rust sees exactly what Java holds.
 */
public final class Values {
    private Values() {}

    public static final int NULL = 0;
    public static final int BOOLEAN = 1;
    public static final int BYTE = 2;
    public static final int CHAR = 3;
    public static final int SHORT = 4;
    public static final int INT = 5;
    public static final int LONG = 6;
    public static final int FLOAT = 7;
    public static final int DOUBLE = 8;
    public static final int STRING = 9;
    public static final int HANDLE = 10;
    public static final int TOKEN = 11;
    public static final int ENUM = 12;
    public static final int LIST = 13;
    /** Java to Rust only: an object without a value form, now under a handle. */
    public static final int OBJECT = 14;
    public static final int FILE = 15;
    /** Java to Rust only: an htsjdk HtsPath (or subclass): class and raw input string. */
    public static final int HTSPATH = 16;
    /** A date of exactly one of two classes: u8 class, i64 milliseconds. */
    public static final int DATE = 17;

    /** The class of a {@link #DATE}: {@code java.util.Date}. */
    public static final int JDK_DATE = 0;
    /** The class of a {@link #DATE}: HTSJDK's {@code Iso8601Date}. */
    public static final int ISO8601_DATE = 1;
    private static final String ISO8601_CLASS = "htsjdk.samtools.util.Iso8601Date";

    /** Deepest list nesting accepted or produced. */
    public static final int MAX_DEPTH = 32;

    public static Object read(final In in) {
        return read(in, 0);
    }

    private static Object read(final In in, final int depth) {
        if (depth > MAX_DEPTH) {
            throw new ProtocolError("values nested deeper than " + MAX_DEPTH);
        }
        final int tag = in.u8();
        switch (tag) {
            case NULL:
                return null;
            case BOOLEAN:
                return in.bool();
            case BYTE:
                return in.i8();
            case CHAR:
                return in.u16();
            case SHORT:
                return in.i16();
            case INT:
                return in.i32();
            case LONG:
                return in.i64();
            case FLOAT:
                return Float.intBitsToFloat(in.i32());
            case DOUBLE:
                return Double.longBitsToDouble(in.i64());
            case STRING:
                return in.strNonNull();
            case HANDLE:
                return Handles.get(in.i64());
            case TOKEN:
                return Tokens.get(in.i64());
            case ENUM:
                return enumConstant(in.strNonNull(), in.strNonNull());
            case LIST: {
                final int n = in.count(1);
                final List<Object> l = new ArrayList<>(n);
                for (int i = 0; i < n; i++) {
                    l.add(read(in, depth + 1));
                }
                return l;
            }
            case FILE:
                return new File(in.strNonNull());
            case DATE:
                return date(in.u8(), in.i64());
            default:
                throw new ProtocolError("value tag " + tag + " cannot be sent to Java");
        }
    }

    /** i32 count, then that many values. */
    public static Object[] readArray(final In in) {
        final int n = in.count(1);
        final Object[] a = new Object[n];
        for (int i = 0; i < n; i++) {
            a[i] = read(in);
        }
        return a;
    }

    private static Date date(final int kind, final long millis) {
        if (kind == JDK_DATE) {
            return new Date(millis);
        }
        if (kind != ISO8601_DATE) {
            throw new ProtocolError("date class " + kind);
        }
        final Date d;
        try {
            d = (Date) Class.forName(ISO8601_CLASS, true, Values.class.getClassLoader()).getConstructor(Date.class)
                    .newInstance(new Date(millis));
        } catch (final ReflectiveOperationException e) {
            throw new ProtocolError("cannot make an " + ISO8601_CLASS + ": " + e);
        }
        // the constructor drops the milliseconds below a second; stock's object may have them
        d.setTime(millis);
        return d;
    }

    private static Object enumConstant(final String className, final String name) {
        final Class<?> c;
        try {
            c = Class.forName(className, false, Values.class.getClassLoader());
        } catch (final ClassNotFoundException e) {
            throw new ProtocolError("no enum class " + className);
        }
        if (!c.isEnum()) {
            throw new ProtocolError(className + " is not an enum");
        }
        for (final Object k : c.getEnumConstants()) {
            if (((Enum<?>) k).name().equals(name)) {
                return k;
            }
        }
        throw new ProtocolError(className + " has no constant " + name);
    }

    public static void write(final Out out, final Object o) {
        write(out, o, 0);
    }

    /**
     * As {@link #write}, for null, a boxed primitive, a String or an enum constant; anything else is
     * refused. Runs no code of the value, so the columns of a batch may use it for an element that
     * stock hasn't come to yet (M12, L243).
     */
    public static void writePlain(final Out out, final Object o) {
        if (o == null) {
            out.i8(NULL);
        } else if (!plain(out, o)) {
            throw new ProtocolError("a " + o.getClass().getName() + " is not a plain value");
        }
    }

    /** Writes {@code o} if it is a boxed primitive, a String or an enum constant; otherwise nothing, and false. */
    private static boolean plain(final Out out, final Object o) {
        if (o instanceof Boolean) {
            out.i8(BOOLEAN);
            out.bool((Boolean) o);
        } else if (o instanceof Byte) {
            out.i8(BYTE);
            out.i8((Byte) o);
        } else if (o instanceof Character) {
            out.i8(CHAR);
            out.i16((Character) o);
        } else if (o instanceof Short) {
            out.i8(SHORT);
            out.i16((Short) o);
        } else if (o instanceof Integer) {
            out.i8(INT);
            out.i32((Integer) o);
        } else if (o instanceof Long) {
            out.i8(LONG);
            out.i64((Long) o);
        } else if (o instanceof Float) {
            out.i8(FLOAT);
            out.i32(Float.floatToRawIntBits((Float) o));
        } else if (o instanceof Double) {
            out.i8(DOUBLE);
            out.i64(Double.doubleToRawLongBits((Double) o));
        } else if (o instanceof String) {
            out.i8(STRING);
            out.str((String) o);
        } else if (o instanceof Enum) {
            out.i8(ENUM);
            out.str(((Enum<?>) o).getDeclaringClass().getName());
            out.str(((Enum<?>) o).name());
        } else {
            return false;
        }
        return true;
    }

    private static void write(final Out out, final Object o, final int depth) {
        if (o == null) {
            out.i8(NULL);
        } else if (plain(out, o)) {
            return;
        } else if (o instanceof Collection && depth < MAX_DEPTH) {
            final Collection<?> c = (Collection<?>) o;
            out.i8(LIST);
            out.i32(c.size());
            int n = 0;
            for (final Object e : c) {
                write(out, e, depth + 1);
                n++;
            }
            if (n != c.size()) {
                throw new ProtocolError("collection size changed while it was written");
            }
        } else if (o instanceof File) {
            out.i8(FILE);
            out.str(((File) o).getPath());
        } else if (isHtsPath(o.getClass())) {
            out.i8(HTSPATH);
            out.str(o.getClass().getName());
            out.str(rawInputString(o));
        } else if (isDate(o)) {
            // no other subclass: its text or its fields may say more than the milliseconds
            out.i8(DATE);
            out.i8(o.getClass() == Date.class ? JDK_DATE : ISO8601_DATE);
            out.i64(((Date) o).getTime());
        } else {
            out.i8(OBJECT);
            out.i64(Handles.put(o));
            out.str(o.getClass().getName());
        }
    }

    /** False for what {@link #write} would put under a handle, and for a list that holds such an object. */
    public static boolean hasForm(final Object o) {
        if (o instanceof Collection) {
            for (final Object e : (Collection<?>) o) {
                if (!hasForm(e)) {
                    return false;
                }
            }
            return true;
        }
        return o == null || o instanceof Boolean || o instanceof Byte || o instanceof Character || o instanceof Short
                || o instanceof Integer || o instanceof Long || o instanceof Float || o instanceof Double
                || o instanceof String || o instanceof Enum || o instanceof File || isHtsPath(o.getClass())
                || isDate(o);
    }

    private static boolean isDate(final Object o) {
        return o.getClass() == Date.class || o.getClass().getName().equals(ISO8601_CLASS);
    }

    /** {@code HtsPath.getRawInputString()}, called reflectively (Values links no HTSJDK class). */
    private static String rawInputString(final Object o) {
        try {
            return (String) o.getClass().getMethod("getRawInputString").invoke(o);
        } catch (final ReflectiveOperationException e) {
            throw new ProtocolError("cannot read the raw input string of a " + o.getClass().getName() + ": " + e);
        }
    }

    /** By name, so that Values never loads an HTSJDK class itself. */
    private static boolean isHtsPath(final Class<?> c) {
        for (Class<?> k = c; k != null; k = k.getSuperclass()) {
            if (k.getName().equals("htsjdk.io.HtsPath")) {
                return true;
            }
        }
        return false;
    }
}
