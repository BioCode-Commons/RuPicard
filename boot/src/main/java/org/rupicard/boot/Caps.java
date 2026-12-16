package org.rupicard.boot;

/** The caps the core may send with a request for records, loci or other elements (PLAN-v2 2.1). */
public final class Caps {
    private Caps() {}

    /** Largest number of elements per answer or window. */
    public static final int MAX_RECORDS = 65_536;
    /** Largest byte cap that a request may carry; the core's own are far smaller (batch.rs, L214). */
    public static final int MAX_BYTES = 32 << 20;

    /** Refuses caps the core never sends. */
    public static void check(final int records, final int bytes) {
        if (records < 1 || records > MAX_RECORDS) {
            throw new ProtocolError("record cap " + records + " outside 1.." + MAX_RECORDS);
        }
        if (bytes < 1 || bytes > MAX_BYTES) {
            throw new ProtocolError("byte cap " + bytes + " outside 1.." + MAX_BYTES);
        }
    }
}
