package org.rupicard.boot.svc;

import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.SortingCollection;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Comparator;
import org.rupicard.boot.Caps;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
import picard.sam.markduplicates.util.ReadEndsForMarkDuplicates;
import picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesCodec;
import picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesWithBarcodes;
import picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesWithBarcodesCodec;

/**
 * MarkDuplicates lists whose coordinate differences may overflow. Let the pinned
 * SortingCollection perform both the individual sorts and the merge. Only private
 * spills are handled here. The command's readers, writers and grouping stay in Rust.
 */
public final class Family10 implements Family {
    // The nested class is package-private in Picard 3.5.0.
    @SuppressWarnings("unchecked")
    private static Comparator<ReadEndsForMarkDuplicates> comparator(final boolean barcodes) {
        try {
            final var ctor = Class.forName("picard.sam.markduplicates.MarkDuplicates$ReadEndsMDComparator")
                    .getDeclaredConstructor(boolean.class);
            ctor.setAccessible(true);
            return (Comparator<ReadEndsForMarkDuplicates>) ctor.newInstance(barcodes);
        } catch (ReflectiveOperationException e) {
            throw new ProtocolError("cannot construct Picard's read-end comparator: " + e);
        }
    }

    private static final class Ends {
        final boolean barcodes;
        final SortingCollection<ReadEndsForMarkDuplicates> sort;
        CloseableIterator<ReadEndsForMarkDuplicates> iterator;
        Stock.Raised pending;

        Ends(final boolean barcodes, final int limit, final String[] dirs) throws Stock.Raised {
            this.barcodes = barcodes;
            final var order = comparator(barcodes);
            final var codec = barcodes ? new ReadEndsForMarkDuplicatesWithBarcodesCodec()
                                       : new ReadEndsForMarkDuplicatesCodec();
            final var paths = Arrays.stream(dirs).map(Path::of).toList();
            sort = Stock.call(() -> SortingCollection.newInstanceFromPaths(
                    ReadEndsForMarkDuplicates.class, codec, order, limit, paths));
        }

        void add(final In in) throws Stock.Raised {
            final int n = in.count(barcodes ? 62 : 50);
            if (n < 1 || n > Caps.MAX_RECORDS) throw new ProtocolError("invalid read-end count");
            final var rows = new ReadEndsForMarkDuplicates[n];
            for (int i = 0; i < n; ++i) {
                rows[i] = barcodes ? new ReadEndsForMarkDuplicatesWithBarcodes() : new ReadEndsForMarkDuplicates();
            }
            for (var e : rows) e.libraryId = in.i16();
            for (var e : rows) e.read1ReferenceIndex = in.i32();
            for (var e : rows) e.read1Coordinate = in.i32();
            for (var e : rows) e.orientation = in.i8();
            for (var e : rows) e.read2ReferenceIndex = in.i32();
            for (var e : rows) e.read2Coordinate = in.i32();
            for (var e : rows) e.tile = in.i16();
            for (var e : rows) e.x = in.i32();
            for (var e : rows) e.y = in.i32();
            for (var e : rows) e.read1IndexInFile = in.i64();
            for (var e : rows) e.read2IndexInFile = in.i64();
            for (var e : rows) e.readGroup = in.i16();
            for (var e : rows) e.orientationForOpticalDuplicates = in.i8();
            for (var e : rows) e.score = in.i16();
            if (barcodes) {
                for (var e : rows) ((ReadEndsForMarkDuplicatesWithBarcodes) e).barcode = in.i32();
                for (var e : rows) ((ReadEndsForMarkDuplicatesWithBarcodes) e).readOneBarcode = in.i32();
                for (var e : rows) ((ReadEndsForMarkDuplicatesWithBarcodes) e).readTwoBarcode = in.i32();
            }
            in.end();
            Stock.run(() -> {
                for (var row : rows) sort.add(row);
            });
        }

        void next(final int cap, final Out out) throws Stock.Raised {
            if (pending != null) throw pending;
            if (cap < 1 || cap > Caps.MAX_RECORDS) throw new ProtocolError("invalid read-end cap");
            if (iterator == null) iterator = Stock.call(sort::iterator);
            final var rows = new ReadEndsForMarkDuplicates[cap];
            int n = 0;
            try {
                while (n < cap && Stock.call(iterator::hasNext)) {
                    rows[n] = Stock.call(iterator::next);
                    ++n;
                }
            } catch (Stock.Raised e) {
                if (n == 0) throw e;
                pending = e; // Let Rust process the preceding rows before raising this.
            }
            out.i32(n);
            for (int i = 0; i < n; ++i) out.i16(rows[i].libraryId);
            for (int i = 0; i < n; ++i) out.i32(rows[i].read1ReferenceIndex);
            for (int i = 0; i < n; ++i) out.i32(rows[i].read1Coordinate);
            for (int i = 0; i < n; ++i) out.i8(rows[i].orientation);
            for (int i = 0; i < n; ++i) out.i32(rows[i].read2ReferenceIndex);
            for (int i = 0; i < n; ++i) out.i32(rows[i].read2Coordinate);
            for (int i = 0; i < n; ++i) out.i16(rows[i].tile);
            for (int i = 0; i < n; ++i) out.i32(rows[i].x);
            for (int i = 0; i < n; ++i) out.i32(rows[i].y);
            for (int i = 0; i < n; ++i) out.i64(rows[i].read1IndexInFile);
            for (int i = 0; i < n; ++i) out.i64(rows[i].read2IndexInFile);
            for (int i = 0; i < n; ++i) out.i16(rows[i].readGroup);
            for (int i = 0; i < n; ++i) out.i8(rows[i].orientationForOpticalDuplicates);
            for (int i = 0; i < n; ++i) out.i16(rows[i].score);
            if (barcodes) {
                for (int i = 0; i < n; ++i) out.i32(((ReadEndsForMarkDuplicatesWithBarcodes) rows[i]).barcode);
                for (int i = 0; i < n; ++i) out.i32(((ReadEndsForMarkDuplicatesWithBarcodes) rows[i]).readOneBarcode);
                for (int i = 0; i < n; ++i) out.i32(((ReadEndsForMarkDuplicatesWithBarcodes) rows[i]).readTwoBarcode);
            }
        }
    }

    @Override
    public int call(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
        if (op == 0) {
            if (handle != 0) throw new ProtocolError("unexpected sort handle");
            final boolean barcodes = in.bool();
            final int limit = in.i32();
            final String[] dirs = in.strings(false);
            in.end();
            out.i64(Handles.put(new Ends(barcodes, limit, dirs)));
            return Status.OK;
        }
        final Ends ends = Handles.get(handle, Ends.class);
        switch (op) {
            case 1 -> ends.add(in);
            case 2 -> {
                in.end();
                Stock.run(ends.sort::doneAdding);
            }
            case 3 -> {
                final int cap = in.i32();
                in.end();
                ends.next(cap, out);
            }
            case 4 -> {
                in.end();
                Stock.run(ends.sort::cleanup);
            }
            default -> throw new ProtocolError("service 10 has no operation " + op);
        }
        return Status.OK;
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 10 has no effects");
    }
}
