package org.rupicard.boot;

import java.util.ArrayList;
import java.util.List;

/**
 * The Java dispatcher's own counters (provenance {@code java_tally}): calls per service and
 * operation, record batches per source kind, sessions opened and closed. The core counts the
 * same things on its side; the harness requires the two to agree.
 */
public final class Tally {
    private Tally() {}

    /** Calls whose service or op is outside 0..255 are counted here. */
    private static long invalidCalls;
    private static final long[][] calls = new long[256][];
    private static final List<String> sourceKinds = new ArrayList<>();
    /** Per source kind: batches, records, largest batch. */
    private static final List<long[]> sourceCounts = new ArrayList<>();
    private static long sessionsOpened;
    private static long sessionsClosed;

    public static synchronized void call(final int service, final int op) {
        if (service < 0 || service > 255 || op < 0 || op > 255) {
            invalidCalls++;
            return;
        }
        if (calls[service] == null) {
            calls[service] = new long[256];
        }
        calls[service][op]++;
    }

    /** One batch of {@code records} records delivered by a source of this kind. */
    public static synchronized void batch(final String kind, final int records) {
        int i = sourceKinds.indexOf(kind);
        if (i < 0) {
            sourceKinds.add(kind);
            sourceCounts.add(new long[3]);
            i = sourceKinds.size() - 1;
        }
        final long[] c = sourceCounts.get(i);
        c[0]++;
        c[1] += records;
        c[2] = Math.max(c[2], records);
    }

    public static synchronized void sessionOpened() {
        sessionsOpened++;
    }

    public static synchronized void sessionClosed() {
        sessionsClosed++;
    }

    /**
     * TALLY response: i64 invalid calls; i32 n, then n x (u8 service, u8 op, i64 count) in
     * service, op order (nonzero only); i32 m, then m x (str kind, i64 batches, i64 records, i64
     * largest) in first-seen order; i64 sessions opened, i64 closed; i32 peak handles, i32 live
     * handles, i32 peak tokens, i32 live tokens, i32 undelivered tickets.
     */
    public static synchronized void write(final Out out) {
        out.i64(invalidCalls);
        int n = 0;
        for (final long[] ops : calls) {
            if (ops != null) {
                for (final long c : ops) {
                    if (c != 0) {
                        n++;
                    }
                }
            }
        }
        out.i32(n);
        for (int s = 0; s < 256; s++) {
            if (calls[s] == null) {
                continue;
            }
            for (int o = 0; o < 256; o++) {
                if (calls[s][o] != 0) {
                    out.i8(s);
                    out.i8(o);
                    out.i64(calls[s][o]);
                }
            }
        }
        out.i32(sourceKinds.size());
        for (int i = 0; i < sourceKinds.size(); i++) {
            out.str(sourceKinds.get(i));
            final long[] c = sourceCounts.get(i);
            out.i64(c[0]);
            out.i64(c[1]);
            out.i64(c[2]);
        }
        out.i64(sessionsOpened);
        out.i64(sessionsClosed);
        out.i32(Handles.peak());
        out.i32(Handles.live());
        out.i32(Tokens.peak());
        out.i32(Tokens.live());
        out.i32(Tickets.live());
    }
}
