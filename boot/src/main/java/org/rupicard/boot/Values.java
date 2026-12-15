package org.rupicard.boot;

import java.io.File;
import java.util.ArrayList;
import java.util.Collection;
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
                return Tokens.get(in.i32());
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

    private static void write(final Out out, final Object o, final int depth) {
        if (o == null) {
            out.i8(NULL);
        } else if (o instanceof Boolean) {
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
        } else {
            out.i8(OBJECT);
            out.i64(Handles.put(o));
            out.str(o.getClass().getName());
        }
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
