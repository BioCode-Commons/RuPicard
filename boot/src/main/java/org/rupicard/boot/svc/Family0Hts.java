package org.rupicard.boot.svc;

import com.intel.gkl.compression.IntelDeflaterFactory;
import com.intel.gkl.compression.IntelInflaterFactory;
import htsjdk.io.HtsPath;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMFileWriterImpl;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.metrics.StringHeader;
import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.samtools.util.BlockGunzipper;
import htsjdk.samtools.util.CollectionUtil;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.Log;
import htsjdk.variant.variantcontext.writer.Options;
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder;
import java.io.ByteArrayInputStream;
import java.util.Arrays;
import java.util.stream.Collectors;
import org.apache.commons.lang3.StringUtils;
import picard.nio.PathProvider;
import org.rupicard.boot.Effects;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
import org.rupicard.boot.Tokens;
import org.rupicard.boot.Values;

/**
 * Family 0's operations on HTSJDK, GKL and Picard global state: the template's global settings
 * (CommandLineProgram.instanceMain, in stock order), their read-backs, logging through HTSJDK's
 * {@code Log}, and the small library methods that the template and RExecutor call (L194). A
 * separate class so that the handshake and the no-op probe never load a
 * third-party class.
 */
final class Family0Hts {
    private Family0Hts() {}

    // E_HTS_GLOBAL settings: u8 setting, then its argument
    static final int LOG_LEVEL = 0;
    static final int BGZF_COMPRESSION = 1;
    static final int IOUTIL_COMPRESSION = 2;
    static final int VCF_DEFAULT_OPTION = 3;
    static final int MAX_RECORDS_IN_RAM = 4;
    static final int CREATE_INDEX = 5;
    static final int CREATE_MD5 = 6;
    static final int INTEL_DEFLATER = 7;
    static final int INTEL_INFLATER = 8;
    static final int VALIDATION_STRINGENCY = 9;

    // HTS_QUERY questions: u8 question
    static final int Q_INDEX_MD5_DEFAULTS = 0;
    static final int Q_USING_INTEL = 1;
    static final int Q_PATH_PROVIDERS = 2;
    static final int Q_BGZF_MEMBER = 3;

    // JOIN methods: u8 method
    static final int J_COLLECTION_UTIL = 0;
    static final int J_COLLECTORS = 1;

    // HTS_PATH kinds: u8 kind, str argument
    static final int P_SCHEME = 0;
    static final int P_URI_STRING = 1;
    static final int P_IOUTIL_FILE = 2;

    // log levels, in Log.LogLevel order
    static final int ERROR = 0;
    static final int WARNING = 1;
    static final int INFO = 2;
    static final int DEBUG = 3;

    static Effects.Effect globalEffect(final In p) {
        final int setting = p.u8();
        switch (setting) {
            case LOG_LEVEL: {
                final Log.LogLevel level = Log.LogLevel.valueOf(p.strNonNull());
                return () -> Stock.run(() -> Log.setGlobalLogLevel(level));
            }
            case BGZF_COMPRESSION: {
                final int level = p.i32();
                return () -> Stock.run(() -> BlockCompressedOutputStream.setDefaultCompressionLevel(level));
            }
            case IOUTIL_COMPRESSION: {
                final int level = p.i32();
                return () -> Stock.run(() -> IOUtil.setCompressionLevel(level));
            }
            case VCF_DEFAULT_OPTION: {
                final Options option = Options.valueOf(p.strNonNull());
                return () -> Stock.run(() -> VariantContextWriterBuilder.setDefaultOption(option));
            }
            case MAX_RECORDS_IN_RAM: {
                final int n = p.i32();
                return () -> Stock.run(() -> SAMFileWriterImpl.setDefaultMaxRecordsInRam(n));
            }
            case CREATE_INDEX: {
                final boolean b = p.bool();
                return () -> Stock.run(() -> SAMFileWriterFactory.setDefaultCreateIndexWhileWriting(b));
            }
            case CREATE_MD5: {
                final boolean b = p.bool();
                return () -> Stock.run(() -> SAMFileWriterFactory.setDefaultCreateMd5File(b));
            }
            case INTEL_DEFLATER:
                return () -> Stock.run(() -> BlockCompressedOutputStream.setDefaultDeflaterFactory(new IntelDeflaterFactory()));
            case INTEL_INFLATER:
                return () -> Stock.run(() -> BlockGunzipper.setDefaultInflaterFactory(new IntelInflaterFactory()));
            case VALIDATION_STRINGENCY: {
                final ValidationStringency v = ValidationStringency.valueOf(p.strNonNull());
                return () -> Stock.run(() -> SamReaderFactory.setDefaultValidationStringency(v));
            }
            default:
                throw new ProtocolError("unknown global setting " + setting);
        }
    }

    /**
     * E_LOG: str class (binary name), u8 level, i64 token of a Throwable (0 for none), then the
     * message parts as values. Calls {@code Log.getInstance(class).<level>([throwable,] parts)}.
     */
    static Effects.Effect logEffect(final In p) {
        final String cls = p.strNonNull();
        final int level = p.u8();
        final long token = p.i64();
        final Object[] parts = Values.readArray(p);
        if (level > DEBUG) {
            throw new ProtocolError("log level " + level);
        }
        final Throwable t = token == 0 ? null : Tokens.get(token);
        final Class<?> c;
        try {
            c = Class.forName(cls, false, Family0Hts.class.getClassLoader());
        } catch (final ClassNotFoundException e) {
            throw new ProtocolError("no class " + cls);
        }
        return () -> Stock.run(() -> {
            final Log log = Log.getInstance(c);
            switch (level) {
                case ERROR:
                    if (t == null) {
                        log.error(parts);
                    } else {
                        log.error(t, parts);
                    }
                    break;
                case WARNING:
                    if (t == null) {
                        log.warn(parts);
                    } else {
                        log.warn(t, parts);
                    }
                    break;
                case INFO:
                    if (t == null) {
                        log.info(parts);
                    } else {
                        log.info(t, parts);
                    }
                    break;
                default:
                    if (t == null) {
                        log.debug(parts);
                    } else {
                        log.debug(t, parts);
                    }
                    break;
            }
        });
    }

    /**
     * HTS_QUERY: u8 question. Q_INDEX_MD5_DEFAULTS answers bool create-index, bool create-md5;
     * Q_USING_INTEL answers bool deflater, bool inflater (stock's banner test: the default
     * factory is a GKL factory that reports the Intel library in use); Q_PATH_PROVIDERS
     * initializes {@code PathProvider} as stock's banner does and answers i32 n, then n x (str
     * name, bool available), in {@code values()} order. Q_BGZF_MEMBER has the bytes of one BGZF
     * member as its argument: {@code BlockCompressedInputStream} reads it with the default inflater
     * factory. EXCEPTION, or the first byte as an i32 (-1 for an empty member).
     */
    static int query(final In in, final Out out) throws Stock.Raised {
        final int q = in.u8();
        final byte[] member = q == Q_BGZF_MEMBER ? in.rest() : null;
        in.end();
        switch (q) {
            case Q_BGZF_MEMBER: {
                final int first = Stock.call(() ->
                    new BlockCompressedInputStream(new ByteArrayInputStream(member), false).read());
                out.i32(first);
                return Status.OK;
            }
            case Q_INDEX_MD5_DEFAULTS: {
                final boolean[] b = Stock.call(() -> new boolean[] {
                    SAMFileWriterFactory.getDefaultCreateIndexWhileWriting(),
                    SAMFileWriterFactory.getDefaultCreateMd5File()});
                out.bool(b[0]);
                out.bool(b[1]);
                return Status.OK;
            }
            case Q_USING_INTEL: {
                final boolean[] b = Stock.call(() -> {
                    final Object d = BlockCompressedOutputStream.getDefaultDeflaterFactory();
                    final Object i = BlockGunzipper.getDefaultInflaterFactory();
                    return new boolean[] {
                        d instanceof IntelDeflaterFactory && ((IntelDeflaterFactory) d).usingIntelDeflater(),
                        i instanceof IntelInflaterFactory && ((IntelInflaterFactory) i).usingIntelInflater()};
                });
                out.bool(b[0]);
                out.bool(b[1]);
                return Status.OK;
            }
            case Q_PATH_PROVIDERS: {
                final PathProvider[] ps = Stock.call(PathProvider::values);
                out.i32(ps.length);
                for (final PathProvider p : ps) {
                    out.str(p.name());
                    out.bool(p.isAvailable);
                }
                return Status.OK;
            }
            default:
                throw new ProtocolError("unknown HTS query " + q);
        }
    }

    /** DEFAULT_TMP_DIR: {@code IOUtil.getDefaultTmpDir().getPath()}, or EXCEPTION. */
    static int defaultTmpDir(final Out out) throws Stock.Raised {
        final String path = Stock.call(() -> IOUtil.getDefaultTmpDir().getPath());
        out.str(path);
        return Status.OK;
    }

    /**
     * HTS_PATH: u8 kind, str argument. P_SCHEME answers {@code new HtsPath(raw).getScheme()},
     * P_URI_STRING {@code new HtsPath(raw).getURIString()} (both nullable strings), and
     * P_IOUTIL_FILE {@code IOUtil.getPath(uri).toFile().getPath()} for a URI string. A Throwable
     * (for P_IOUTIL_FILE also the IOException that PicardHtsPath.toPath wraps) answers
     * EXCEPTION. The boot jar never calls PicardHtsPath code: Rust ports it (PLAN-v2 M15).
     */
    static int htsPath(final In in, final Out out) throws Stock.Raised {
        final int kind = in.u8();
        final String arg = in.strNonNull();
        in.end();
        if (kind > P_IOUTIL_FILE) {
            throw new ProtocolError("unknown HtsPath operation " + kind);
        }
        final String s = Stock.call(() -> {
            switch (kind) {
                case P_SCHEME:
                    return new HtsPath(arg).getScheme();
                case P_URI_STRING:
                    return new HtsPath(arg).getURIString();
                default:
                    return IOUtil.getPath(arg).toFile().getPath();
            }
        });
        out.str(s);
        return Status.OK;
    }

    /**
     * STRING_HEADER: i32 n, n x str (nullable): {@code new StringHeader(text)} for each, in this
     * order. Empty answer, or EXCEPTION with the index of the text that it refused.
     */
    static int stringHeader(final In in) throws Stock.Raised {
        final String[] texts = in.strings(true);
        in.end();
        for (int i = 0; i < texts.length; i++) {
            final String text = texts[i];
            try {
                Stock.call(() -> new StringHeader(text));
            } catch (final Stock.Raised e) {
                throw e.at(i);
            }
        }
        return Status.OK;
    }

    /** NOT_BLANK: str text (nullable). Answers {@code StringUtils.isNotBlank(text)} (Commons Lang 3). */
    static int notBlank(final In in, final Out out) throws Stock.Raised {
        final String text = in.str();
        in.end();
        final boolean b = Stock.call(() -> StringUtils.isNotBlank(text));
        out.bool(b);
        return Status.OK;
    }

    /**
     * JOIN: u8 method, str separator, i32 n, n x str. Answers the texts joined by
     * {@code CollectionUtil.join(texts, separator)} of HTSJDK (it leaves the separator out while the
     * result is empty) or by {@code Collectors.joining(separator)}.
     */
    static int join(final In in, final Out out) throws Stock.Raised {
        final int method = in.u8();
        final String separator = in.strNonNull();
        final String[] texts = in.strings(false);
        in.end();
        if (method > J_COLLECTORS) {
            throw new ProtocolError("unknown way to join " + method);
        }
        final String s = Stock.call(() -> method == J_COLLECTION_UTIL
                ? CollectionUtil.join(Arrays.asList(texts), separator)
                : Arrays.stream(texts).collect(Collectors.joining(separator)));
        out.str(s);
        return Status.OK;
    }

    /** Batched SimpleDateFormat parse and ISO output. A null marks a parse failure. */
    static int isoDates(final In in, final Out out) throws Stock.Raised {
        final int n = in.count(12);
        for (int i = 0; i < n; i++) {
            final String pattern = in.strNonNull();
            final String zone = in.strNonNull();
            final String text = in.strNonNull();
            final String value = Stock.call(() -> {
                final java.text.SimpleDateFormat f = new java.text.SimpleDateFormat(pattern);
                if (!zone.isEmpty()) f.setTimeZone(java.util.TimeZone.getTimeZone(zone));
                try {
                    return new htsjdk.samtools.util.Iso8601Date(f.parse(text)).toString();
                } catch (final java.text.ParseException e) {
                    return null;
                }
            });
            out.str(value);
        }
        in.end();
        return Status.OK;
    }

    /** Inject on get, then group the values by the original string key. */
    static int defaultGroups(final In in, final Out out) throws Stock.Raised {
        final int n = in.count(4);
        final String[] keys = new String[n];
        for (int i = 0; i < n; i++) keys[i] = in.strNonNull();
        final int workers = in.remaining() == 0 ? 1 : in.i32();
        in.end();
        if (workers < 1 || workers > Runtime.getRuntime().availableProcessors()) {
            throw new ProtocolError("grouping worker count " + workers);
        }
        final String[] order = Stock.call(() -> {
            final var details = new java.util.ArrayList<String>();
            for (int i = 0; i < workers; i++) {
                final CollectionUtil.DefaultingMap<String, String> map =
                        new CollectionUtil.DefaultingMap<>(key -> key, true);
                for (final String key : keys) map.get(key);
                details.addAll(map.values());
            }
            return details.stream().collect(Collectors.groupingBy(key -> key))
                    .values().stream().map(group -> group.get(0)).toArray(String[]::new);
        });
        for (final String key : order) out.str(key);
        return Status.OK;
    }

    /** One HTSJDK FormatUtil for a batch of nullable scalar metric values. */
    static int metricValues(final In in, final Out out) throws Stock.Raised {
        final int n = in.count(1);
        final htsjdk.samtools.util.FormatUtil f = Stock.call(htsjdk.samtools.util.FormatUtil::new);
        for (int i = 0; i < n; i++) {
            final Object v = Values.read(in);
            out.str(Stock.call(() -> f.format(v)));
        }
        in.end();
        return Status.OK;
    }

    /** HTSJDK string histogram, including its key order and formatted counts. */
    static int stringHistogram(final In in, final Out out) throws Stock.Raised {
        final String bin = in.strNonNull();
        final String count = in.strNonNull();
        final int n = in.count(12);
        final String[] keys = new String[n];
        final double[] values = new double[n];
        for (int i = 0; i < n; ++i) {
            keys[i] = in.strNonNull();
            values[i] = Double.longBitsToDouble(in.i64());
        }
        in.end();
        out.str(Stock.call(() -> {
            final htsjdk.samtools.util.Histogram<String> histogram =
                    new htsjdk.samtools.util.Histogram<>(bin, count);
            for (int i = 0; i < n; ++i) histogram.increment(keys[i], values[i]);
            final htsjdk.samtools.metrics.MetricsFile<htsjdk.samtools.metrics.MetricBase, String> file =
                    new htsjdk.samtools.metrics.MetricsFile<>();
            file.setHistogram(histogram);
            final java.io.StringWriter writer = new java.io.StringWriter();
            file.write(writer);
            return writer.toString();
        }));
        return Status.OK;
    }
}
