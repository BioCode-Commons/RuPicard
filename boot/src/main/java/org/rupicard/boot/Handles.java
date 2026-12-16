package org.rupicard.boot;

import java.util.Arrays;

/**
 * Java objects that Rust names by handles (0 is never one). Kept in an array with a free list,
 * never in a hash map, so no identity hash is taken.
 *
 * <p>No handle is given out twice, so one that is used after its release never names another object
 * (L171): the low 32 bits of the number are the place in the array, the next 20 count how often the
 * place was released before, and above them stands its {@link Kind}.
 */
public final class Handles {
    private Handles() {}

    /** How often a place is given out, before a new one takes over. */
    static final int USES = 1 << (Kind.BITS - 32);

    private static Object[] table = new Object[64];
    /** Releases of each place. */
    private static int[] releases = new int[64];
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
                releases = Arrays.copyOf(releases, table.length);
            }
        }
        table[h] = o;
        live++;
        peak = Math.max(peak, live);
        return Kind.number(Kind.HANDLE, (long) releases[h] << 32 | h);
    }

    public static synchronized Object get(final long h) {
        final long count = Kind.count(Kind.HANDLE, h);
        final int at = (int) count;
        if (at < 1 || at >= next || table[at] == null || releases[at] != (int) (count >>> 32)) {
            throw new ProtocolError("unknown handle " + count);
        }
        return table[at];
    }

    public static <T> T get(final long h, final Class<T> type) {
        final Object o = get(h);
        if (!type.isInstance(o)) {
            throw new ProtocolError(Kind.text(h) + " is a " + o.getClass().getName() + ", not a " + type.getName());
        }
        return type.cast(o);
    }

    public static synchronized void release(final long h) {
        get(h);
        final int at = (int) h;
        table[at] = null;
        live--;
        if (++releases[at] == USES) {
            return; // the numbers of this place are used up
        }
        if (freeCount == free.length) {
            free = Arrays.copyOf(free, 2 * free.length);
        }
        free[freeCount++] = at;
    }

    public static synchronized int live() {
        return live;
    }

    public static synchronized int peak() {
        return peak;
    }
}
