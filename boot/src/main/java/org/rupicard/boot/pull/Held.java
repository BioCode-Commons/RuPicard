package org.rupicard.boot.pull;

import htsjdk.samtools.BAMRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.variant.bcf2.BCF2Codec;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypesContext;
import htsjdk.variant.variantcontext.LazyGenotypesContext;
import htsjdk.variant.variantcontext.VariantContext;
import java.util.List;
import java.util.Map;
import java.util.Set;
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
    /** What a session's window holds for each read beside that: its verdict, with a place of its own. */
    long VERDICT = 48L;
    /** A CIGAR operator: in the record's bytes or text, as an element, and the alignment block it makes. */
    int OPERATOR = 48;
    /** A CIGAR of more operators than BAM has room for stands in a tag, with two operators in its place. */
    int MOST_OPERATORS = 65_535;
    /** A tag of a decoded record beside its value. */
    int TAG = 24;
    /** An entry of a list, which has grown by halves and may have that much room left. */
    int LIST_ENTRY = 6;
    /** A decoded genotype with the fields that have a place of their own in it, beside their arrays. */
    int GENOTYPE = 80;
    /** Any other field of a decoded genotype: an entry in its map, with a short text. */
    int FIELD = 90;
    /** The fields that have a place of their own in a genotype, as a number or a text that others share. */
    Set<String> NUMBERS = Set.of("GT", "DP", "GQ", "FT");
    /** Those that have one as an array of numbers. */
    Set<String> ARRAYS = Set.of("AD", "PL", "GL");
    int[] NO_NUMBERS = {};

    /**
     * A read. A BAM record keeps its bytes beside what was decoded from them. Its CIGAR and tags are not
     * decoded here: that can raise, and print. In any other record each part has a length of its own: a
     * lenient reader accepts more or fewer qualities than bases.
     */
    static long read(final SAMRecord r) {
        if (r instanceof BAMRecord) {
            final long n = r.getReadLength();
            // -1 once something was set in it; only its other sizes are known then
            final long tags = r.getAttributesBinarySize();
            final long hidden = r.getCigarLength() == 2 && tags > 4L * MOST_OPERATORS ? OPERATOR / 4 * tags : 0L;
            return 480L + 2L * r.getReadNameLength() + 7L * n / 2 + (long) OPERATOR * r.getCigarLength() + hidden
                    + (tags < 0 ? 1_000L + n : tags + Math.min(10L * tags, 1_000L + 2L * tags));
        }
        final String cigar = cigar(r);
        long n = 480L + text(r.getReadName()) + text(r.getReferenceName()) + text(r.getMateReferenceName())
                + length(r.getReadBases()) + length(r.getBaseQualities())
                + text(cigar) + (long) OPERATOR * operators(cigar);
        for (final SAMRecord.SAMTagAndValue t : r.getAttributes()) {
            n += TAG + value(t.value);
        }
        return n;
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

    /** A variant. Genotypes that nobody has asked for are still one text, or the bytes of a BCF file. */
    static long variant(final VariantContext v) {
        long n = 700L + text(v.getID());
        for (final Allele a : v.getAlleles()) {
            n += 56L + length(a.getDisplayBases());
        }
        // the codec keeps the names
        n += 52L * v.getFilters().size();
        for (final Map.Entry<String, Object> a : v.getAttributes().entrySet()) {
            n += 88L + text(a.getKey()) + value(a.getValue());
        }
        final GenotypesContext g = v.getGenotypes();
        final Object text = g instanceof LazyGenotypesContext
                ? ((LazyGenotypesContext) g).getUnparsedGenotypeData() : null;
        if (text instanceof String) {
            return n + genotypes((String) text, g.size());
        }
        if (text instanceof BCF2Codec.LazyData) {
            final BCF2Codec.LazyData d = (BCF2Codec.LazyData) text;
            // its fields aren't named before it is decoded; a byte is a letter of a text or up to 4 of a number
            final int others = Math.max(0, d.nGenotypeFields - NUMBERS.size() - ARRAYS.size());
            return n + (GENOTYPE + (long) FIELD * others) * g.size() + 2L * length(d.bytes);
        }
        if (text != null) {
            throw new ProtocolError("genotypes of " + text.getClass());
        }
        // a file whose samples aren't in the order of their names: the codec has decoded them
        for (final Genotype x : g) {
            n += GENOTYPE + value(x.getAD()) + value(x.getPL());
            for (final Map.Entry<String, Object> a : x.getExtendedAttributes().entrySet()) {
                n += FIELD - value("") + value(a.getValue());
            }
        }
        return n;
    }

    /** The genotypes of one line once they are decoded: its first column names their fields. */
    private static long genotypes(final String text, final int samples) {
        final int end = text.indexOf('\t');
        long each = GENOTYPE;
        // two letters or more make a number of 4 bytes in an array
        int letters = 1;
        for (int i = 0, next; i <= end; i = next + 1) {
            final int colon = text.indexOf(':', i);
            next = colon < 0 || colon > end ? end : colon;
            final String field = text.substring(i, next);
            if (ARRAYS.contains(field)) {
                each += value(NO_NUMBERS);
                letters = 2;
            } else if (!NUMBERS.contains(field)) {
                each += FIELD;
            }
        }
        return each * samples + (letters == 1 ? text(text) : 2L * text.length());
    }

    /**
     * What the letters of a text hold, beside its 48 bytes: one each, or two each as soon as one of them is
     * outside of Latin-1 (L282). HotSpot finds the loop empty for the texts that have none.
     */
    static long text(final String s) {
        final int n = s == null ? 0 : s.length();
        for (int i = 0; i < n; i++) {
            if (s.charAt(i) > 0xFF) {
                return 2L * n;
            }
        }
        return n;
    }

    private static long length(final byte[] a) {
        return a == null ? 0L : a.length;
    }

    /** A value of a tag or an INFO field beside its entry: a text, an array, a list of values or a number. */
    private static long value(final Object x) {
        if (x instanceof String) {
            return 48L + text((String) x);
        }
        if (x instanceof List) {
            long n = 48L;
            for (final Object o : (List<?>) x) {
                n += LIST_ENTRY + value(o);
            }
            return n;
        }
        if (x instanceof byte[]) {
            return 24L + ((byte[]) x).length;
        }
        if (x instanceof short[]) {
            return 24L + 2L * ((short[]) x).length;
        }
        if (x instanceof int[]) {
            return 24L + 4L * ((int[]) x).length;
        }
        if (x instanceof float[]) {
            return 24L + 4L * ((float[]) x).length;
        }
        return 16L;
    }
}
