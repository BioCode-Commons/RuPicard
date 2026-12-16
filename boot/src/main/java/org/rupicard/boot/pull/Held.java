package org.rupicard.boot.pull;

import htsjdk.samtools.BAMRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.variant.variantcontext.GenotypesContext;
import htsjdk.variant.variantcontext.LazyGenotypesContext;
import htsjdk.variant.variantcontext.VariantContext;
import java.util.Map;
import org.rupicard.boot.ProtocolError;

/**
 * Estimates the bytes of heap an element holds while it waits in a window or a batch, so that the byte
 * cap bounds them: a batch of 65,536 reads of 100,000 bases would hold 16 GB. What counts is the element
 * after everything was asked of it, not as it was read: the columns and the loop's effects decode it while
 * it is kept (L215). May use accessors without an effect only (M12), for it runs ahead of the consumer,
 * and none that raises or that leaves another value in the element: what stock never looks at must not end
 * the run, and equals() and hashCode() see some of the fields.
 *
 * @param <T> the element type
 */
public interface Held<T> {
    long bytes(T element);

    /** What a batch or window holds for each element beside it: its slot and its marks, or two outcomes. */
    long BESIDE = 64L;
    /** A CIGAR operator: in the record's bytes or text, as an element, and the alignment block it makes. */
    int OPERATOR = 48;
    /** A CIGAR of more operators than BAM has room for stands in a tag, with two operators in its place. */
    int MOST_OPERATORS = 65_535;

    /**
     * A read. A BAM record keeps its bytes beside what was decoded from them. Its CIGAR and tags are not
     * decoded here: that can raise, and print.
     */
    static long read(final SAMRecord r) {
        final long n = r.getReadLength();
        final long fixed = 480L + 2L * r.getReadNameLength();
        if (r instanceof BAMRecord) {
            // -1 once something was set in it; only its other sizes are known then
            final long tags = r.getAttributesBinarySize();
            final long hidden = r.getCigarLength() == 2 && tags > 4L * MOST_OPERATORS ? OPERATOR / 4 * tags : 0L;
            return fixed + 7L * n / 2 + (long) OPERATOR * r.getCigarLength() + hidden
                    + (tags < 0 ? 1_000L + n : tags + Math.min(10L * tags, 1_000L + 2L * tags));
        }
        long tags = 0L;
        for (final SAMRecord.SAMTagAndValue t : r.getAttributes()) {
            tags += 64L + (t.value instanceof String ? ((String) t.value).length()
                    : t.value.getClass().isArray() ? 4L * java.lang.reflect.Array.getLength(t.value) : 0L);
        }
        return fixed + 2L * n + (long) OPERATOR * operators(cigar(r)) + tags;
    }

    /**
     * The text of the CIGAR, asked of a copy: a record that came without one (from CRAM) makes it from its
     * CIGAR and keeps it.
     */
    private static String cigar(final SAMRecord r) {
        try {
            return ((SAMRecord) r.clone()).getCigarString();
        } catch (final CloneNotSupportedException e) {
            throw ProtocolError.of("a read could not be copied", e);
        }
    }

    /** The operators in a CIGAR's text, which need not be a valid one. */
    private static int operators(final String cigar) {
        int n = 0;
        for (int i = 0; cigar != null && i < cigar.length(); i++) {
            n += cigar.charAt(i) > '9' ? 1 : 0;
        }
        return n;
    }

    /** A variant; genotypes that nobody has asked for are still one text. */
    static long variant(final VariantContext v) {
        long n = 800L + 160L * v.getNSamples();
        for (final Map.Entry<String, Object> a : v.getAttributes().entrySet()) {
            final Object x = a.getValue();
            n += 88L + (x instanceof String ? ((String) x).length() : 64L);
        }
        final GenotypesContext g = v.getGenotypes();
        final Object text = g instanceof LazyGenotypesContext
                ? ((LazyGenotypesContext) g).getUnparsedGenotypeData() : null;
        if (text instanceof String) {
            return n + ((String) text).length();
        }
        return n + (text instanceof byte[] ? ((byte[]) text).length : 0L);
    }
}
