package org.rupicard.boot.svc;

import java.util.PriorityQueue;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.Status;

/** PriorityQueue order for streams of pairs of integer keys. No records cross the boundary. */
final class Family4PriorityOrder {
    private static final class Keys implements Comparable<Keys> {
        final int id;
        final int[] first;
        final int[] second;
        int index;

        Keys(final int id, final int n, final In in) {
            this.id = id;
            first = new int[n];
            second = new int[n];
            for (int i = 0; i < n; i++) {
                first[i] = in.i32();
                second[i] = in.i32();
            }
        }

        @Override
        public int compareTo(final Keys other) {
            final int diff = first[index] - other.first[other.index];
            return diff != 0 ? diff : second[index] - other.second[other.index];
        }
    }

    private final PriorityQueue<Keys> queue = new PriorityQueue<>();

    static int call(final long handle, final In in, final Out out) {
        final Family4PriorityOrder state = handle == 0
                ? new Family4PriorityOrder() : Handles.get(handle, Family4PriorityOrder.class);
        final int limit = Family4.times(in);
        final int id = in.i32();
        final int n = Family4.items(in, 8);
        if (n != 0) state.queue.add(new Keys(id, n, in));
        in.end();
        out.i64(handle == 0 ? Handles.put(state) : handle);
        for (int i = 0; i < limit && !state.queue.isEmpty(); i++) {
            final Keys keys = state.queue.poll();
            out.i32(keys.id);
            // Stop before the next poll until the caller provides this
            // stream's next keys or confirms that it really is exhausted.
            if (++keys.index == keys.first.length) break;
            state.queue.add(keys);
        }
        return Status.OK;
    }
}
