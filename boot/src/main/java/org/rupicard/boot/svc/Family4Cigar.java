package org.rupicard.boot.svc;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.util.CigarUtil;
import java.util.ArrayList;
import java.util.List;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * CIGAR_CLIP: n x (i32 from, elements), answered by n x elements, where elements are i32 m and m x
 * (i32 length, u8 operator as in BAM): {@code CigarUtil.softClipEndOfRead(from, elements)}.
 */
final class Family4Cigar {
    private Family4Cigar() {}

    /** Operators of BAM: 0 to 8, MIDNSHP=X. */
    private static final int OPERATORS = 9;

    static int softClipEnd(final In in, final Out out) throws Stock.Raised {
        final int n = Family4.items(in, 8);
        final int[] from = new int[n];
        final List<List<CigarElement>> cigars = new ArrayList<>(n);
        for (int i = 0; i < n; i++) {
            from[i] = in.i32();
            final int m = in.count(5);
            final List<CigarElement> cigar = new ArrayList<>(m);
            for (int k = 0; k < m; k++) {
                final int length = in.i32();
                final int operator = in.u8();
                if (length < 0 || operator >= OPERATORS) {
                    throw new ProtocolError("CIGAR element " + length + ", operator " + operator);
                }
                cigar.add(new CigarElement(length, CigarOperator.binaryToEnum(operator)));
            }
            cigars.add(cigar);
        }
        in.end();
        final List<List<CigarElement>> clipped = new ArrayList<>(n);
        final int[] at = new int[1];
        Family4.each(at, () -> {
            for (; at[0] < n; at[0]++) {
                clipped.add(CigarUtil.softClipEndOfRead(from[at[0]], cigars.get(at[0])));
            }
        });
        for (final List<CigarElement> cigar : clipped) {
            out.i32(cigar.size());
            for (final CigarElement e : cigar) {
                out.i32(e.getLength());
                out.i8(CigarOperator.enumToBinary(e.getOperator()));
            }
        }
        return Status.OK;
    }
}
