package org.rupicard.boot.pull;

import java.util.function.Supplier;
import org.rupicard.boot.Boot;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.ProtocolError;

/**
 * The window slots of one source (PLAN-v2 M11): the objects of the batch delivered last, named by
 * generation and index. The next batch starts a new generation, and an older name is then refused:
 * a {@link ProtocolError}, never another object. An object that must live longer gets a handle.
 *
 * <p>A family may also keep slots for objects that its effects make ({@link #made}, L134). Rust counts
 * them, so it can name an object before it exists; an effect that uses one reads its reference with
 * {@link #readLater}. No cap counts what these slots hold. So a generation is one call of Rust's, which for
 * effects is one log: the first object of a later call drops those before it, and whoever needs one longer
 * gives it a handle (L281, L283).
 */
public final class Slots {
    private Object[] objects = new Object[16];
    private int n;
    /** Counted in 64 bits, so that no generation comes back (L171). */
    private long generation;
    /** Whether effects fill these slots; else a source does. */
    private final boolean made;

    private Slots(final boolean made) {
        this.made = made;
    }

    /** The slots of a source. */
    Slots() {
        this(false);
    }

    /** Slots that a family fills. The generation is the number of the call that filled them ({@link Boot#calls}). */
    public static Slots made() {
        return new Slots(true);
    }

    /** Drops the objects of a family's own slots. Their names are not given out again. */
    public void clear() {
        own();
        java.util.Arrays.fill(objects, 0, n, null);
    }

    /** Gives the object the next index in a family's own slots, after those of the same call. */
    public void add(final Object o) {
        own();
        final long call = Boot.calls();
        if (generation != call) {
            advance();
            generation = call;
        }
        put(o);
    }

    private void own() {
        if (!made) {
            throw new ProtocolError("only a source fills its own slots");
        }
    }

    /** Starts the next generation, forgetting the objects of the last one. */
    void advance() {
        java.util.Arrays.fill(objects, 0, n, null);
        n = 0;
        generation++;
    }

    void put(final Object o) {
        if (n == objects.length) {
            objects = java.util.Arrays.copyOf(objects, 2 * n);
        }
        objects[n++] = o;
    }

    public long generation() {
        return generation;
    }

    /** The object of a slot of the current generation. */
    public Object get(final long gen, final int index) {
        if (gen != generation) {
            throw new ProtocolError("stale slot: generation " + gen + ", the source is at " + generation);
        }
        if (index < 0 || index >= n) {
            throw new ProtocolError("slot " + index + " of " + n);
        }
        if (objects[index] == null) {
            throw new ProtocolError("slot " + index + " was emptied");
        }
        return objects[index];
    }

    /**
     * Reads a reference to an object of class {@code type}: u8 0 and i64 handle (a retained
     * object), or u8 1, i64 handle of the source's slots, i64 generation, i32 index.
     */
    public static <T> T read(final In in, final Class<T> type) {
        return readLater(in, type).get();
    }

    /**
     * Reads a reference as {@link #read} does, for an effect. An object that effects make is looked up
     * when the result is asked for it, which the effect does while it runs: an earlier effect of the same
     * log may make it, and none has run when the log is decoded. Everything else is looked up here, so
     * that a wrong name stops the log before any effect runs.
     */
    public static <T> Supplier<T> readLater(final In in, final Class<T> type) {
        final int kind = in.u8();
        if (kind == 0) {
            final T o = checked(Handles.get(in.i64()), type);
            return () -> o;
        }
        if (kind != 1) {
            throw new ProtocolError("reference kind " + kind);
        }
        final Slots s = Handles.get(in.i64(), Holder.class).slots();
        final long generation = in.i64();
        final int index = in.i32();
        if (!s.made) {
            final T o = checked(s.get(generation, index), type);
            return () -> o;
        }
        return () -> checked(s.get(generation, index), type);
    }

    private static <T> T checked(final Object o, final Class<T> type) {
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
