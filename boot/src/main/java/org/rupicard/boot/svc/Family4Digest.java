package org.rupicard.boot.svc;

import java.math.BigInteger;
import java.security.MessageDigest;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * DIGEST: for a new object (handle 0) str algorithm; then i32 n and n x (bool last, bytes). A
 * sequence is the pieces up to one marked last, which is {@code reset()}, {@code update(piece)}
 * for each and {@code new BigInteger(1, digest()).toString(16)}. Answers the handle, i32 m and the
 * m texts. Only {@code getInstance} raises.
 */
final class Family4Digest {
    private final MessageDigest digest;
    /** Whether the last piece was not the last one of its sequence. */
    private boolean open;

    private Family4Digest(final String algorithm) throws Stock.Raised {
        digest = Stock.call(() -> MessageDigest.getInstance(algorithm));
    }

    static int call(final long handle, final In in, final Out out) throws Stock.Raised {
        final String algorithm = handle == 0 ? in.strNonNull() : null;
        final int n = Family4.items(in, 5);
        final boolean[] last = new boolean[n];
        final byte[][] pieces = new byte[n][];
        for (int i = 0; i < n; i++) {
            last[i] = in.bool();
            pieces[i] = Family4.bytes(in);
            if (pieces[i] == null) {
                throw new ProtocolError("null bytes");
            }
        }
        in.end();
        final Family4Digest d = handle == 0 ? new Family4Digest(algorithm) : Handles.get(handle, Family4Digest.class);
        final String[] texts = new String[n];
        int m = 0;
        try {
            for (int i = 0; i < n; i++) {
                final byte[] piece = pieces[i];
                if (!d.open) {
                    Stock.run(d.digest::reset);
                }
                d.open = !last[i];
                Stock.run(() -> d.digest.update(piece));
                if (last[i]) {
                    texts[m++] = Stock.call(() -> new BigInteger(1, d.digest.digest()).toString(16));
                }
            }
        } catch (final Stock.Raised e) {
            // none of them declares one, and the digest has changed already: it can't be raised at its place
            throw ProtocolError.of("a digest failed", e.thrown());
        }
        out.i64(handle == 0 ? Handles.put(d) : handle);
        out.i32(m);
        for (int i = 0; i < m; i++) {
            out.str(texts[i]);
        }
        return Status.OK;
    }
}
