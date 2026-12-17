package org.rupicard.boot.svc;

import htsjdk.samtools.util.CollectionUtil;
import java.lang.reflect.Field;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import java.util.Map;
import java.util.Set;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
import org.rupicard.boot.Values;
import picard.annotation.Gene;
import picard.fingerprint.FingerprintIdDetails;

/**
 * ORDER: the iteration order of a real hash map or set (L19.2). For a new one (handle 0) u8 kind and
 * i32 capacity (-1: the constructor without one); then bool answer, i32 n and n x (u8 0 put or 1
 * remove, key). A key is u8 0 and a value, or u8 1 and a ticket (i32 id, i32 hash). Answers the
 * handle and, if asked, i32 m and for each key in iteration order the number of the step that
 * brought it, counted from 0 over the life of the object. Nothing here raises.
 */
final class Family4Order {
    private static final int HASH_MAP = 0;
    private static final int HASH_SET = 1;
    private static final int DEFAULTING_MAP = 2;

    private static final int PUT = 0;
    private static final int REMOVE = 1;

    /** A key that Rust holds: equal to itself only, with the hash code that Picard's class computes. */
    private static final class Ticket {
        private final int id;
        private final int hash;

        Ticket(final int id, final int hash) {
            this.id = id;
            this.hash = hash;
        }

        @Override
        public int hashCode() {
            return hash;
        }

        @Override
        public boolean equals(final Object o) {
            return o instanceof Ticket && ((Ticket) o).id == id;
        }
    }

    /** Stock's container: one of the two is null. */
    private final Map<Object, Integer> map;
    private final Set<Object> set;
    /** The step that brought each key that is in the container. */
    private final Map<Object, Integer> brought = new HashMap<>();
    private int steps;

    private Family4Order(final int kind, final int capacity) throws Stock.Raised {
        if (kind > DEFAULTING_MAP || capacity < -1 || kind == DEFAULTING_MAP && capacity != -1) {
            throw new ProtocolError("container " + kind + " with capacity " + capacity);
        }
        map = kind == HASH_SET ? null : Stock.call(() -> kind == DEFAULTING_MAP
                ? new CollectionUtil.DefaultingMap<>(Integer.valueOf(0))
                : capacity < 0 ? new HashMap<>() : new HashMap<>(capacity));
        set = kind != HASH_SET ? null : Stock.call(() -> capacity < 0 ? new HashSet<>() : new HashSet<>(capacity));
    }

    static int call(final long handle, final In in, final Out out) throws Stock.Raised {
        final Family4Order o = handle == 0 ? new Family4Order(in.u8(), in.i32()) : Handles.get(handle, Family4Order.class);
        final boolean answer = in.bool();
        final int n = Family4.items(in, 3);
        final boolean[] remove = new boolean[n];
        final Object[] keys = new Object[n];
        for (int i = 0; i < n; i++) {
            final int step = in.u8();
            if (step != PUT && step != REMOVE) {
                throw new ProtocolError("unknown step " + step);
            }
            remove[i] = step == REMOVE;
            keys[i] = key(in);
        }
        in.end();
        for (int i = 0; i < n; i++) {
            o.step(remove[i], keys[i]);
        }
        final int[] order = answer ? o.order() : null;
        out.i64(handle == 0 ? Handles.put(o) : handle);
        if (answer) {
            out.i32(order.length);
            for (final int s : order) {
                out.i32(s);
            }
        }
        return Status.OK;
    }

    /** A key of a request. */
    static Object key(final In in) {
        switch (in.u8()) {
            case 0: return Family4Hash.hashable(Values.read(in));
            case 1: return new Ticket(in.i32(), in.i32());
            case 2: return fingerprintKey(Values.readArray(in));
            case 3: return new Gene(in.strNonNull(), in.i32(), in.i32(), in.bool(), in.strNonNull());
            // Neither the enclosing gene nor exons participate in Transcript equality or hashing.
            case 4: return new Gene("", 1, 1, false, "").new Transcript(
                    in.strNonNull(), in.i32(), in.i32(), in.i32(), in.i32(), 0);
            default: throw new ProtocolError("unknown order key");
        }
    }

    // An empty carrier populated with the seven equality fields computed by
    // Rust. HashMap must see the real key class, including for hash collisions.
    private static FingerprintIdDetails fingerprintKey(final Object[] values) {
        final String[] names = {"platformUnit", "runBarcode", "runLane",
                "molecularBarcode", "library", "file", "sample"};
        if (values.length != names.length) throw new ProtocolError("fingerprint key size");
        final FingerprintIdDetails key = new FingerprintIdDetails();
        try {
            for (int i = 0; i < names.length; ++i) {
                final Field field = FingerprintIdDetails.class.getDeclaredField(names[i]);
                field.setAccessible(true);
                field.set(key, values[i]);
            }
            return key;
        } catch (ReflectiveOperationException e) {
            throw ProtocolError.of("fingerprint key", e);
        }
    }

    private void step(final boolean remove, final Object key) throws Stock.Raised {
        if (remove) {
            brought.remove(key);
        } else {
            brought.putIfAbsent(key, steps);
        }
        steps++;
        Stock.run(() -> {
            if (map != null) {
                if (remove) {
                    map.remove(key);
                } else {
                    map.put(key, 0);
                }
            } else if (remove) {
                set.remove(key);
            } else {
                set.add(key);
            }
        });
    }

    private int[] order() throws Stock.Raised {
        final Object[] keys = Stock.call(() -> {
            final Object[] k = new Object[map != null ? map.size() : set.size()];
            final Iterator<Object> it = map != null ? map.keySet().iterator() : set.iterator();
            for (int i = 0; i < k.length; i++) {
                k[i] = it.next();
            }
            return k;
        });
        if (keys.length != brought.size()) {
            throw new ProtocolError(keys.length + " keys of " + brought.size());
        }
        final int[] order = new int[keys.length];
        for (int i = 0; i < order.length; i++) {
            order[i] = brought.get(keys[i]);
        }
        return order;
    }
}
