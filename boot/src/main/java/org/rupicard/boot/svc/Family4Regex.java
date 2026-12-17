package org.rupicard.boot.svc;

import java.util.regex.Matcher;
import java.util.regex.Pattern;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * REGEX: u8 what, str regex, the limit (SPLIT_LIMIT, i32) or the replacement (REPLACE_ALL, str), then
 * the strings. A regex that does not compile raises without a context for MATCHES and GROUPS, where
 * stock compiles it apart, and at item 0 for the others, where it compiles it in the call.
 */
final class Family4Regex {
    private Family4Regex() {}

    static final int MATCHES = 0;
    static final int GROUPS = 1;
    static final int SPLIT_LIMIT = 2;
    static final int REPLACE_ALL = 3;
    static final int SPLIT = 4;

    /** The last patterns that Rust asked for. Nothing can be seen of that. */
    private static final Pattern[] COMPILED = new Pattern[8];
    private static final String[] REGEXES = new String[COMPILED.length];
    private static int next;

    static int call(final In in, final Out out) throws Stock.Raised {
        final int what = in.u8();
        final String regex = in.strNonNull();
        switch (what) {
            case MATCHES:
            case GROUPS:
                return match(what == GROUPS, regex, in, out);
            case SPLIT_LIMIT:
            case SPLIT:
                return split(what == SPLIT_LIMIT, regex, in, out);
            case REPLACE_ALL:
                return replaceAll(regex, in, out);
            default:
                throw new ProtocolError("unknown regex operation " + what);
        }
    }

    private static Pattern pattern(final String regex) throws Stock.Raised {
        for (int i = 0; i < REGEXES.length; i++) {
            if (regex.equals(REGEXES[i])) {
                return COMPILED[i];
            }
        }
        final Pattern p = Stock.call(() -> Pattern.compile(regex));
        COMPILED[next] = p;
        REGEXES[next] = regex;
        next = (next + 1) % COMPILED.length;
        return p;
    }

    /** {@code matches()} of each string: bool, or for GROUPS i32 n (-1: no match) and n groups. */
    private static int match(final boolean groups, final String regex, final In in, final Out out) throws Stock.Raised {
        final String[] s = new String[Family4.items(in, 4)];
        for (int i = 0; i < s.length; i++) {
            s[i] = in.str();
        }
        in.end();
        final Pattern p = pattern(regex);
        final String[][] found = new String[s.length][];
        final int[] at = new int[1];
        Family4.each(at, () -> {
            for (; at[0] < s.length; at[0]++) {
                final Matcher m = p.matcher(s[at[0]]);
                if (m.matches()) {
                    final String[] g = new String[groups ? m.groupCount() + 1 : 0];
                    for (int k = 0; k < g.length; k++) {
                        g[k] = m.group(k);
                    }
                    found[at[0]] = g;
                }
            }
        });
        for (final String[] g : found) {
            if (groups) {
                strings(out, g);
            } else {
                out.bool(g != null);
            }
        }
        return Status.OK;
    }

    private static int split(final boolean limited, final String regex, final In in, final Out out) throws Stock.Raised {
        final int limit = limited ? in.i32() : 0;
        final String[] s = receivers(in);
        final String[][] parts = new String[s.length][];
        final int[] at = new int[1];
        Family4.each(at, () -> {
            for (; at[0] < s.length; at[0]++) {
                parts[at[0]] = limited ? s[at[0]].split(regex, limit) : s[at[0]].split(regex);
            }
        });
        for (final String[] p : parts) {
            strings(out, p);
        }
        return Status.OK;
    }

    private static int replaceAll(final String regex, final In in, final Out out) throws Stock.Raised {
        final String replacement = in.strNonNull();
        final String[] s = receivers(in);
        final String[] replaced = new String[s.length];
        final int[] at = new int[1];
        Family4.each(at, () -> {
            for (; at[0] < s.length; at[0]++) {
                replaced[at[0]] = s[at[0]].replaceAll(regex, replacement);
            }
        });
        for (final String r : replaced) {
            out.str(r);
        }
        return Status.OK;
    }

    /** The strings whose method stock calls: a null one is Picard's NullPointerException, not ours. */
    private static String[] receivers(final In in) {
        final String[] s = new String[Family4.items(in, 4)];
        for (int i = 0; i < s.length; i++) {
            s[i] = in.strNonNull();
        }
        in.end();
        return s;
    }

    /** i32 n and n strings, or -1 for null. */
    private static void strings(final Out out, final String[] a) {
        if (a == null) {
            out.i32(-1);
            return;
        }
        out.i32(a.length);
        for (final String s : a) {
            out.str(s);
        }
    }
}
