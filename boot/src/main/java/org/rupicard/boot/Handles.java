package org.rupicard.boot;

import java.util.Arrays;

/**
 * Java objects that Rust names by integer handles (1, 2, ...; 0 is never a handle). Kept in an
 * array with a free list, never in a hash map, so no identity hash is taken.
 */
public final class Handles {
    private Handles() {}

    private static Object[] table = new Object[64];
    private static int[] free = new int[64];
    private static int freeCount;
    private static int next = 1;
    private static int live;
    private static int peak;

    public static synchronized long put(final Object o) {
        if (o == null) {
            throw new ProtocolError("a null object cannot get a handle");
        }
        final int h;
        if (freeCount > 0) {
            h = free[--freeCount];
        } else {
            if (next == Integer.MAX_VALUE) {
                throw new ProtocolError("handle table full");
            }
            h = next++;
            if (h >= table.length) {
                table = Arrays.copyOf(table, (int) Math.min(Integer.MAX_VALUE - 8L, 2L * table.length));
            }
        }
        table[h] = o;
        live++;
        peak = Math.max(peak, live);
        return h;
    }

    public static synchronized Object get(final long h) {
        if (h < 1 || h >= next || table[(int) h] == null) {
            throw new ProtocolError("unknown handle " + h);
        }
        return table[(int) h];
    }

    public static <T> T get(final long h, final Class<T> type) {
        final Object o = get(h);
        if (!type.isInstance(o)) {
            throw new ProtocolError("handle " + h + " is a " + o.getClass().getName() + ", not a " + type.getName());
        }
        return type.cast(o);
    }

    public static synchronized void release(final long h) {
        get(h);
        table[(int) h] = null;
        if (freeCount == free.length) {
            free = Arrays.copyOf(free, 2 * free.length);
        }
        free[freeCount++] = (int) h;
        live--;
    }

    public static synchronized int live() {
        return live;
    }

    public static synchronized int peak() {
        return peak;
    }
}
