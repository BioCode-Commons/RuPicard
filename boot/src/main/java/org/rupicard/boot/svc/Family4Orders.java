package org.rupicard.boot.svc;

import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * ORDERS: the iteration orders of small hash maps and sets that live for one request only, with what
 * ORDER has no step for: copies, bulk calls and the map of a collector. Answers n histories, each on
 * its own: i32 k and k keys as in ORDER; i32 m and m x (u8 step, its arguments); then i32 a and a x i32
 * container. Containers count from 0 in the order in which the steps make them, keys are named by
 * their place. Answers for each container asked i32 c and c x i32: for each element in iteration order
 * the place of the first key that equals it. The limit on items counts histories: a graph of
 * duplicates can have more nodes. Nothing here raises.
 */
final class Family4Orders {
    private static final int NEW_MAP = 0; // i32 capacity (-1: the constructor without one)
    private static final int NEW_SET = 1; // the same
    private static final int COPY = 2; // source: new HashSet<>(source), or new HashMap<>(map)
    private static final int TO_MAP = 3; // list: its stream through Collectors.toMap
    private static final int PUT = 4; // container, key
    private static final int REMOVE = 5; // container, key
    private static final int PUT_ALL = 6; // container, source: addAll, or putAll of a map into a map
    private static final int REMOVE_ALL = 7; // set, source

    private static final int GROUP_BY = 8; // list: Collectors.groupingBy on its keys

    private static final int DEFAULTING = 9; // keys visited through HTSJDK DefaultingMap.get
    private static final int COMPUTE_IF_ABSENT = 10; // map, key

    // a source: u8 and its argument
    private static final int LIST = 0; // i32 n, n x i32 key
    private static final int CONTAINER = 1; // i32

    private final In in;
    private final Object[] keys;
    /** Each a {@code Map<Object, ?>} or a {@code Set<Object>}. */
    private final List<Object> containers = new ArrayList<>();

    private Family4Orders(final In in) {
        this.in = in;
        keys = new Object[in.count(2)];
        for (int i = 0; i < keys.length; i++) {
            keys[i] = Family4Order.key(in);
        }
    }

    static int call(final In in, final Out out) throws Stock.Raised {
        final int n = Family4.items(in, 12);
        final List<int[]> answers = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            final Family4Orders h = new Family4Orders(in);
            for (int m = in.count(5); m > 0; m--) {
                h.step(in.u8());
            }
            for (int a = in.count(4); a > 0; a--) {
                answers.add(h.order(h.container()));
            }
        }
        in.end();
        for (final int[] order : answers) {
            out.i32(order.length);
            for (final int k : order) {
                out.i32(k);
            }
        }
        return Status.OK;
    }

    private void step(final int step) throws Stock.Raised {
        switch (step) {
            case NEW_MAP:
            case NEW_SET:
                create(step == NEW_MAP, in.i32());
                break;
            case COPY: {
                final Object from = source();
                containers.add(Stock.call(() -> from instanceof Map
                        ? new HashMap<>((Map<?, ?>) from) : new HashSet<>((Collection<?>) from)));
                break;
            }
            case DEFAULTING: {
                final List<Object> list = list();
                containers.add(Stock.call(() -> {
                    final var map = new htsjdk.samtools.util.CollectionUtil.DefaultingMap<Object, Integer>(k -> 0, true);
                    list.forEach(map::get);
                    return map;
                }));
                break;
            }
            case GROUP_BY: {
                final List<Object> list = list();
                containers.add(Stock.call(() -> list.stream().collect(Collectors.groupingBy(k -> k))));
                break;
            }
            case TO_MAP: {
                final List<Object> list = list();
                if (new HashSet<>(list).size() != list.size()) {
                    throw new ProtocolError("a key twice for a collector");
                }
                containers.add(Stock.call(() -> list.stream().collect(Collectors.toMap(k -> k, k -> 0))));
                break;
            }
            case COMPUTE_IF_ABSENT: {
                final Map<Object, Integer> to = map(container());
                final Object key = key();
                Stock.run(() -> to.computeIfAbsent(key, k -> 0));
                break;
            }
            case PUT:
            case REMOVE: {
                final Object to = container();
                final Object key = key();
                Stock.run(() -> {
                    if (to instanceof Map) {
                        if (step == PUT) {
                            map(to).put(key, 0);
                        } else {
                            map(to).remove(key);
                        }
                    } else if (step == PUT) {
                        set(to).add(key);
                    } else {
                        set(to).remove(key);
                    }
                });
                break;
            }
            case PUT_ALL: {
                final Object to = container();
                final Object from = source();
                if (to instanceof Map != from instanceof Map) {
                    throw new ProtocolError("a map and a collection in one step");
                }
                Stock.run(() -> {
                    if (to instanceof Map) {
                        map(to).putAll(map(from));
                    } else {
                        set(to).addAll((Collection<?>) from);
                    }
                });
                break;
            }
            case REMOVE_ALL: {
                final Object to = container();
                final Object from = source();
                if (to instanceof Map || from instanceof Map) {
                    throw new ProtocolError("removeAll with a map");
                }
                Stock.run(() -> set(to).removeAll((Collection<?>) from));
                break;
            }
            default:
                throw new ProtocolError("unknown step " + step);
        }
    }

    private void create(final boolean map, final int capacity) throws Stock.Raised {
        if (capacity < -1) {
            throw new ProtocolError("capacity " + capacity);
        }
        containers.add(Stock.call(() -> map
                ? capacity < 0 ? new HashMap<>() : new HashMap<>(capacity)
                : capacity < 0 ? new HashSet<>() : new HashSet<>(capacity)));
    }

    private Object source() {
        final int kind = in.u8();
        if (kind != LIST && kind != CONTAINER) {
            throw new ProtocolError("unknown source " + kind);
        }
        return kind == LIST ? list() : container();
    }

    private List<Object> list() {
        final int n = in.count(4);
        final List<Object> list = new ArrayList<>(n);
        for (int i = 0; i < n; i++) {
            list.add(key());
        }
        return list;
    }

    private Object key() {
        return keys[place(keys.length, "key")];
    }

    private Object container() {
        return containers.get(place(containers.size(), "container"));
    }

    private int place(final int of, final String what) {
        final int i = in.i32();
        if (i < 0 || i >= of) {
            throw new ProtocolError(what + " " + i + " of " + of);
        }
        return i;
    }

    private int[] order(final Object container) throws Stock.Raised {
        final Map<Object, Integer> places = new HashMap<>();
        for (int i = 0; i < keys.length; i++) {
            places.putIfAbsent(keys[i], i);
        }
        final Object[] elements = Stock.call(() -> {
            final List<Object> l = new ArrayList<>();
            for (final Object o : container instanceof Map ? map(container).keySet() : set(container)) {
                l.add(o);
            }
            return l.toArray();
        });
        final int[] order = new int[elements.length];
        for (int i = 0; i < order.length; i++) {
            order[i] = places.get(elements[i]);
        }
        return order;
    }

    @SuppressWarnings("unchecked")
    private static Map<Object, Integer> map(final Object o) {
        return (Map<Object, Integer>) o;
    }

    @SuppressWarnings("unchecked")
    private static Set<Object> set(final Object o) {
        return (Set<Object>) o;
    }
}
