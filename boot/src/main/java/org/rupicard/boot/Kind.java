package org.rupicard.boot;

/**
 * What kind of thing a number names that Rust holds: a handle, a session or a token. Bits 52 to 55
 * say it, and the bits below count within the kind. So a number in the place of another kind is
 * refused before anything is looked up, also when the same count is in use there (L199). No number
 * has more than 56 bits, because the outcome of a command has to carry a token ({@link Boot#finish}).
 */
final class Kind {
    private Kind() {}

    /** The bits that count. */
    static final int BITS = 52;
    static final long COUNT = (1L << BITS) - 1;

    static final long HANDLE = 1L << BITS;
    static final long SESSION = 2L << BITS;
    static final long TOKEN = 3L << BITS;

    /** The number of a kind with this count. */
    static long number(final long kind, final long count) {
        if (count < 1 || count > COUNT) {
            throw new ProtocolError("no " + name(kind) + " numbers are left");
        }
        return kind | count;
    }

    /** The count of a number that has to be of this kind. */
    static long count(final long kind, final long number) {
        if ((number & ~COUNT) != kind) {
            throw new ProtocolError(text(number) + " in the place of a " + name(kind));
        }
        return number & COUNT;
    }

    /** A number as messages show it: "handle 1", or "the number 1" if it has no kind. */
    static String text(final long number) {
        final String name = name(number & ~COUNT);
        return name == null ? "the number " + number : name + " " + (number & COUNT);
    }

    private static String name(final long kind) {
        return kind == HANDLE ? "handle" : kind == SESSION ? "session" : kind == TOKEN ? "token" : null;
    }
}
