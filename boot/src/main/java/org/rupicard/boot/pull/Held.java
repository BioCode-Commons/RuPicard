package org.rupicard.boot.pull;

import htsjdk.samtools.SAMRecord;
import htsjdk.variant.variantcontext.GenotypesContext;
import htsjdk.variant.variantcontext.LazyGenotypesContext;
import htsjdk.variant.variantcontext.VariantContext;
import java.util.Map;

/**
 * Estimates the bytes of heap an element holds while it waits in a window or a batch, so that the byte
 * cap bounds them: a batch of 65,536 reads of 100,000 bases would hold 16 GB. May use accessors without
 * an effect only (M12), for it runs ahead of the consumer.
 *
 * @param <T> the element type
 */
public interface Held<T> {
    long bytes(T element);

    /** A read, decoded or not. */
    static long read(final SAMRecord r) {
        return 128L + r.getReadNameLength() + 4L * r.getCigarLength() + 2L * r.getReadLength()
                + Math.max(0, r.getAttributesBinarySize());
    }

    /** A variant; genotypes that nobody has asked for are still one text. */
    static long variant(final VariantContext v) {
        long n = 512L;
        for (final Map.Entry<String, Object> a : v.getAttributes().entrySet()) {
            final Object x = a.getValue();
            n += 64L + (x instanceof String ? ((String) x).length() : 64L);
        }
        final GenotypesContext g = v.getGenotypes();
        final Object text = g instanceof LazyGenotypesContext
                ? ((LazyGenotypesContext) g).getUnparsedGenotypeData() : null;
        if (text instanceof String) {
            return n + ((String) text).length();
        }
        return n + (text instanceof byte[] ? ((byte[]) text).length : 256L * v.getNSamples());
    }
}
