package org.rupicard.boot;

/**
 * Responses that did not fit the response buffer (RESPONSE_TOO_SMALL). The operation has run;
 * its response waits here until FETCH (service 0, op 0) delivers it once. Ticket ids are 1 to
 * 2^24 - 1 and are reused after delivery: no old one is ever used, because the call that gets a
 * ticket fetches the response before it returns, and shows the ticket to nobody. Arrays, never hash
 * maps.
 */
final class Tickets {
    private Tickets() {}

    static final int MAX = (1 << 24) - 1;

    private static int[] status = new int[16];
    private static Out[] parked = new Out[16];
    private static int live;

    static synchronized int park(final int st, final Out response) {
        for (int i = 1; i < parked.length; i++) {
            if (parked[i] == null) {
                return store(i, st, response);
            }
        }
        final int i = parked.length;
        if (i > MAX) {
            throw new ProtocolError("more than " + MAX + " undelivered responses");
        }
        final int n = Math.min(MAX + 1, 2 * parked.length);
        status = java.util.Arrays.copyOf(status, n);
        parked = java.util.Arrays.copyOf(parked, n);
        return store(i, st, response);
    }

    private static int store(final int i, final int st, final Out response) {
        status[i] = st;
        parked[i] = response;
        live++;
        return i;
    }

    /**
     * FETCH: copies the parked response into {@code out}'s buffer. If it still does not fit, the
     * ticket stays parked and RESPONSE_TOO_SMALL is answered again.
     */
    static synchronized long fetch(final long ticket, final Out out, final int capacity) {
        if (ticket < 1 || ticket >= parked.length || parked[(int) ticket] == null) {
            throw new ProtocolError("unknown ticket " + ticket);
        }
        final int t = (int) ticket;
        final Out response = parked[t];
        if (response.size() > capacity) {
            return Status.tooSmall(t, response.size());
        }
        parked[t] = null;
        live--;
        response.copyTo(out);
        return out.finish(status[t]);
    }

    static synchronized int live() {
        return live;
    }
}
