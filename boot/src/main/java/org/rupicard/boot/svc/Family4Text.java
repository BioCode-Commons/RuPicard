package org.rupicard.boot.svc;

import htsjdk.samtools.SAMUtils;
import htsjdk.samtools.util.CollectionUtil;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.SequenceUtil;
import htsjdk.samtools.util.SolexaQualityConverter;
import htsjdk.samtools.util.StringUtil;
import htsjdk.samtools.util.TrimmingUtil;
import htsjdk.utils.ValidationUtils;
import java.nio.file.Path;
import java.util.Arrays;
import org.apache.commons.lang3.StringUtils;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * TEXT: u8 call, i32 n, n x its arguments; n results. A null receiver (TO_UPPER_CASE,
 * EQUALS_IGNORE_CASE, GET_BYTES) is Picard's NullPointerException and no request; any other null
 * argument goes to stock's code.
 */
final class Family4Text {
    private Family4Text() {}

    static final int REVERSE_COMPLEMENT = 0;
    static final int REVERSE_STRING = 1;
    static final int FASTQ_READ_NAME = 2;
    static final int FILE_NAME_SAFE = 3;
    static final int EMPTY_IF_NULL = 4;
    static final int TO_UPPER_CASE = 5;
    static final int STRING_TO_BYTES = 6;
    static final int FASTQ_TO_PHRED = 7;
    static final int PHRED_TO_FASTQ = 8;
    static final int BYTES_TO_STRING = 9;
    static final int SOLEXA_TO_PHRED = 10;
    static final int SOLEXA_1_3_TO_PHRED = 11;
    static final int GC = 12;
    static final int TRIM_POINT = 13;
    static final int IS_BLANK = 14;
    static final int IS_NOT_BLANK = 15;
    static final int EQUALS_IGNORE_CASE = 16;
    static final int REPEAT = 17;
    static final int JOIN = 18;
    static final int BLOCK_COMPRESSED_NAME = 19;
    static final int GET_BYTES = 20;
    static final int INTS_TO_STRING = 21;
    static final int VALIDATE_ARG = 22;

    static int call(final In in, final Out out) throws Stock.Raised {
        final int call = in.u8();
        if (call > VALIDATE_ARG) {
            throw new ProtocolError("unknown text operation " + call);
        }
        final int n = Family4.items(in, 4);
        final Object[] results;
        switch (call) {
            case PHRED_TO_FASTQ:
            case BYTES_TO_STRING:
            case SOLEXA_TO_PHRED:
            case SOLEXA_1_3_TO_PHRED:
            case GC:
            case TRIM_POINT:
                results = ofBytes(call, n, in);
                break;
            case EQUALS_IGNORE_CASE:
            case REPEAT:
            case JOIN:
            case INTS_TO_STRING:
                results = ofSeveral(call, n, in);
                break;
            default:
                results = ofString(call, n, in);
        }
        for (final Object r : results) {
            write(out, r);
        }
        return Status.OK;
    }

    /** The calls with one string. */
    private static Object[] ofString(final int call, final int n, final In in) throws Stock.Raised {
        final String[] s = new String[n];
        final Path[] paths = new Path[call == BLOCK_COMPRESSED_NAME ? n : 0];
        for (int i = 0; i < n; i++) {
            s[i] = call == TO_UPPER_CASE || call == GET_BYTES ? in.strNonNull() : in.str();
            if (call == BLOCK_COMPRESSED_NAME && s[i] != null) {
                paths[i] = Path.of(s[i]); // stock has the Path already: a text that gives none is our error
            }
        }
        in.end();
        final Object[] r = new Object[call == VALIDATE_ARG ? 0 : n];
        final int[] at = new int[1];
        Family4.each(at, () -> {
            for (; at[0] < n; at[0]++) {
                final int i = at[0];
                switch (call) {
                    case REVERSE_COMPLEMENT: r[i] = SequenceUtil.reverseComplement(s[i]); break;
                    case REVERSE_STRING: r[i] = StringUtil.reverseString(s[i]); break;
                    case FASTQ_READ_NAME: r[i] = SequenceUtil.getSamReadNameFromFastqHeader(s[i]); break;
                    case FILE_NAME_SAFE: r[i] = IOUtil.makeFileNameSafe(s[i]); break;
                    case EMPTY_IF_NULL: r[i] = StringUtil.asEmptyIfNull(s[i]); break;
                    case TO_UPPER_CASE: r[i] = s[i].toUpperCase(); break;
                    case STRING_TO_BYTES: r[i] = StringUtil.stringToBytes(s[i]); break;
                    case FASTQ_TO_PHRED: r[i] = SAMUtils.fastqToPhred(s[i]); break;
                    case IS_BLANK: r[i] = StringUtil.isBlank(s[i]); break;
                    case IS_NOT_BLANK: r[i] = StringUtils.isNotBlank(s[i]); break;
                    case BLOCK_COMPRESSED_NAME: r[i] = IOUtil.hasBlockCompressedExtension(paths[i]); break;
                    case GET_BYTES: r[i] = s[i].getBytes(); break;
                    default: ValidationUtils.validateArg(false, s[i]); // raises
                }
            }
        });
        return r;
    }

    /** The calls with a byte array. The converters change it in place, and it is the result. */
    private static Object[] ofBytes(final int call, final int n, final In in) throws Stock.Raised {
        final byte[][] b = new byte[n][];
        final int[] quality = new int[call == TRIM_POINT ? n : 0];
        for (int i = 0; i < n; i++) {
            b[i] = Family4.bytes(in);
            if (call == TRIM_POINT) {
                quality[i] = in.i32();
            }
        }
        in.end();
        final Object[] r = new Object[n];
        final int[] at = new int[1];
        Family4.each(at, () -> {
            for (; at[0] < n; at[0]++) {
                final int i = at[0];
                switch (call) {
                    case PHRED_TO_FASTQ: r[i] = SAMUtils.phredToFastq(b[i]); break;
                    case BYTES_TO_STRING: r[i] = StringUtil.bytesToString(b[i]); break;
                    case SOLEXA_TO_PHRED:
                        SolexaQualityConverter.getSingleton().convertSolexaQualityCharsToPhredBinary(b[i]);
                        r[i] = b[i];
                        break;
                    case SOLEXA_1_3_TO_PHRED:
                        SolexaQualityConverter.getSingleton().convertSolexa_1_3_QualityCharsToPhredBinary(b[i]);
                        r[i] = b[i];
                        break;
                    case GC: r[i] = SequenceUtil.calculateGc(b[i]); break;
                    default: r[i] = TrimmingUtil.findQualityTrimPoint(b[i], quality[i]);
                }
            }
        });
        return r;
    }

    /** The calls with two arguments or a list. */
    private static Object[] ofSeveral(final int call, final int n, final In in) throws Stock.Raised {
        final String[] s = new String[n];
        final String[] other = new String[n];
        final String[][] lists = new String[n][];
        final int[][] numbers = new int[n][];
        final int[] times = new int[n];
        for (int i = 0; i < n; i++) {
            switch (call) {
                case EQUALS_IGNORE_CASE: s[i] = in.strNonNull(); other[i] = in.str(); break;
                case REPEAT: s[i] = in.str(); times[i] = in.i32(); break;
                case JOIN: lists[i] = in.strings(true); other[i] = in.str(); break;
                default:
                    numbers[i] = new int[in.count(4)];
                    for (int k = 0; k < numbers[i].length; k++) {
                        numbers[i][k] = in.i32();
                    }
            }
        }
        in.end();
        final Object[] r = new Object[n];
        final int[] at = new int[1];
        Family4.each(at, () -> {
            for (; at[0] < n; at[0]++) {
                final int i = at[0];
                switch (call) {
                    case EQUALS_IGNORE_CASE: r[i] = s[i].equalsIgnoreCase(other[i]); break;
                    case REPEAT: r[i] = StringUtils.repeat(s[i], times[i]); break;
                    case JOIN: r[i] = CollectionUtil.join(Arrays.asList(lists[i]), other[i]); break;
                    default: r[i] = StringUtil.intValuesToString(numbers[i]);
                }
            }
        });
        return r;
    }

    /** One result in its own form; null is the length -1, for a string and for a byte array. */
    private static void write(final Out out, final Object r) {
        if (r == null) {
            out.i32(-1);
        } else if (r instanceof String) {
            out.str((String) r);
        } else if (r instanceof byte[]) {
            final byte[] b = (byte[]) r;
            out.i32(b.length);
            out.bytes(b);
        } else if (r instanceof Boolean) {
            out.bool((Boolean) r);
        } else if (r instanceof Integer) {
            out.i32((Integer) r);
        } else {
            Family4.f64(out, (Double) r);
        }
    }
}
