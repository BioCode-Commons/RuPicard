package org.rupicard.boot.pull;

import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.ProtocolError;

/**
 * The window slots of one source (PLAN-v2 M11): the objects of the batch delivered last, named by
 * generation and index. The next batch starts a new generation, and an older name is then refused:
 * a {@link ProtocolError}, never another object. An object that must live longer gets a handle.
 */
public final class Slots {
    private Object[] objects = new Object[16];
    private int n;
    private int generation;

    /** Starts the next generation, forgetting the objects of the last one. */
    void next() {
        java.util.Arrays.fill(objects, 0, n, null);
        n = 0;
        generation++;
    }

    void add(final Object o) {
        if (n == objects.length) {
            objects = java.util.Arrays.copyOf(objects, 2 * n);
        }
        objects[n++] = o;
    }

    public int generation() {
        return generation;
    }

    /** The object of a slot of the current generation. */
    public Object get(final int gen, final int index) {
        if (gen != generation) {
            throw new ProtocolError("stale slot: generation " + gen + ", the source is at " + generation);
        }
        if (index < 0 || index >= n) {
            throw new ProtocolError("slot " + index + " of " + n);
        }
        return objects[index];
    }

    /**
     * Reads a reference to an object of class {@code type}: u8 0 and i64 handle (a retained
     * object), or u8 1, i64 handle of the source's slots, i32 generation, i32 index.
     */
    public static <T> T read(final In in, final Class<T> type) {
        final int kind = in.u8();
        final Object o;
        if (kind == 0) {
            o = Handles.get(in.i64());
        } else if (kind == 1) {
            final Slots s = Handles.get(in.i64(), Holder.class).slots();
            o = s.get(in.i32(), in.i32());
        } else {
            throw new ProtocolError("reference kind " + kind);
        }
        if (!type.isInstance(o)) {
            throw new ProtocolError("the reference names a " + o.getClass().getName() + ", not a " + type.getName());
        }
        return type.cast(o);
    }

    /** An object behind a handle that has slots. */
    public interface Holder {
        Slots slots();
    }
}
