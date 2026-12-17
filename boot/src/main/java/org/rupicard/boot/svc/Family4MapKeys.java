package org.rupicard.boot.svc;

import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import org.rupicard.boot.Caps;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
import org.rupicard.boot.Values;

/**
 * Like ORDER, but for long-lived maps whose keys are needed after many batches.
 * Keep only the current keys. A clear retains the same map for the next batch.
 */
final class Family4MapKeys {
    private final HashMap<Object, Boolean> map = new HashMap<>();
    private Iterator<Object> cursor;
    private boolean clear;

    static int call(final long handle, final In in, final Out out) throws Stock.Raised {
        final Family4MapKeys state = handle == 0 ? new Family4MapKeys()
                : Handles.get(handle, Family4MapKeys.class);
        final int op = in.u8();
        if ((op == 4) != (state.cursor != null)) throw new ProtocolError("map cursor");
        out.i64(handle == 0 ? Handles.put(state) : handle);
        if (op == 0) {
            final int n = Family4.items(in, 2);
            for (int i = 0; i < n; ++i) {
                final boolean put = in.bool();
                final Object key = Family4Hash.hashable(Values.read(in));
                if (put) state.map.put(key, Boolean.TRUE);
                else state.map.remove(key);
            }
            in.end();
            return Status.OK;
        }
        final int records = in.i32();
        final int bytes = in.i32();
        Caps.check(records, bytes);
        switch (op) {
            case 1:
            case 2:
                state.clear = op == 2;
                state.cursor = state.map.keySet().iterator();
                break;
            case 3:
                final HashSet<Object> set = Stock.call(() -> new HashSet<>(state.map.keySet()));
                if (in.bool()) set.add(Family4Hash.hashable(Values.read(in)));
                state.cursor = set.iterator();
                break;
            case 4:
                break;
            default:
                throw new ProtocolError("map operation " + op);
        }
        in.end();
        for (int i = 0; i < records && state.cursor.hasNext() && (i == 0 || out.size() < bytes); i++) {
            out.bool(true);
            Values.writePlain(out, state.cursor.next());
        }
        out.bool(false);
        out.bool(state.cursor.hasNext());
        if (!state.cursor.hasNext()) {
            state.cursor = null;
            if (state.clear) state.map.clear();
            state.clear = false;
        }
        return Status.OK;
    }
}
