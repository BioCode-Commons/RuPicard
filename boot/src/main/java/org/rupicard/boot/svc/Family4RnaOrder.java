package org.rupicard.boot.svc;

import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.OverlapDetector;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import java.util.Map;
import java.util.Set;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
import picard.annotation.Gene;

/**
 * One key graph per RNA accumulator. The coverage arrays stay in Rust, named
 * by the id of the first transcript to allocate them. No auxiliary table
 * hashes a Transcript or Gene to find its id.
 */
final class Family4RnaOrder {
    private record Name(String gene, String tx) {}
    private final Map<Name, Integer> ids = new HashMap<>();
    private final Map<Integer, Gene.Transcript> transcripts = new HashMap<>();
    private final ArrayList<Gene> genes = new ArrayList<>();
    private final OverlapDetector<Gene> detector = new OverlapDetector<>(0, 0);
    private final Map<Gene.Transcript, Integer> coverage = new HashMap<>();
    private final Map<Integer, Integer> aliases = new HashMap<>();
    private final Set<Gene> withTranscripts = new HashSet<>();
    private final Map<Gene.Transcript, Double> best = new HashMap<>();
    private final Map<Gene.Transcript, Integer> selected = new HashMap<>();
    private Iterator<Gene> candidates;

    private int id(final Gene.Transcript tx) {
        return ids.get(new Name(tx.getGene().getName(), tx.name));
    }

    private void addGene(final In in) throws Stock.Raised {
        final Gene gene = (Gene) Family4Order.key(in);
        genes.add(gene);
        Stock.run(() -> detector.addLhs(gene, gene));
    }

    private void addTranscript(final In in) throws Stock.Raised {
        final Gene gene = genes.get(genes.size() - 1);
        final int id = in.i32();
        final String name = in.strNonNull();
        final int start = in.i32(), end = in.i32(), cdsStart = in.i32(), cdsEnd = in.i32();
        final int n = in.count(8);
        final Gene.Transcript tx = Stock.call(() -> gene.addTranscript(name, start, end, cdsStart, cdsEnd, n));
        for (int i = 0; i < n; i++) {
            final int lo = in.i32(), hi = in.i32();
            Stock.run(() -> tx.addExon(lo, hi));
        }
        transcripts.put(id, tx);
        ids.put(new Name(gene.getName(), name), id);
    }

    // Rust has found the overlaps. One representative range reproduces the
    // HTSJDK set for a run of identical hits and block counts. Replay gets
    // even for blocks that cannot add a new key.
    private void overlaps(final In in) throws Stock.Raised {
        final String contig = genes.get(in.i32()).getContig();
        final int start = in.i32(), end = in.i32(), blocks = in.i32(), repeats = in.i32();
        Stock.run(() -> {
            final Interval range = new Interval(contig, start, end);
            for (int i = 0; i < repeats; i++) {
                final Set<Gene> hits = detector.getOverlaps(range);
                for (int j = 0; j < blocks; j++) {
                    for (final Gene gene : hits) {
                        for (final Gene.Transcript tx : gene) {
                            final Integer owner = coverage.get(tx);
                            if (owner == null) {
                                coverage.put(tx, id(tx));
                            } else if (transcripts.get(owner) != tx) {
                                aliases.put(id(tx), owner);
                            }
                        }
                    }
                }
            }
        });
    }

    private void candidates(final Out out) throws Stock.Raised {
        Stock.run(() -> {
            final Set<Gene> all = detector.getAll();
            for (final Gene.Transcript tx : coverage.keySet()) {
                if (all.contains(tx.getGene())) withTranscripts.add(tx.getGene());
            }
        });
        out.i32(aliases.size());
        aliases.forEach((key, owner) -> {
            out.i32(key);
            out.i32(owner);
        });
        for (final Gene gene : withTranscripts) {
            for (final Gene.Transcript tx : gene) out.i32(id(tx));
        }
        candidates = withTranscripts.iterator();
    }

    // Rust chose one id (or none) per gene. Interleave coverage lookups
    // and best-map writes in the original order, including short isoforms.
    private void best(final In in) throws Stock.Raised {
        final int id = in.i32();
        final double mean = Family4.f64(in);
        final Gene gene = candidates.next();
        Stock.run(() -> {
            for (final Gene.Transcript tx : gene) coverage.get(tx);
            if (id >= 0) best.put(transcripts.get(id), mean);
        });
    }

    private void step(final In in, final Out out) throws Stock.Raised {
        switch (in.u8()) {
            case 0 -> addGene(in);
            case 1 -> addTranscript(in);
            case 2 -> Stock.run(detector::getAll);
            case 3 -> overlaps(in);
            case 4 -> candidates(out);
            case 5 -> best(in);
            case 6 -> {
                if (candidates.hasNext()) throw new ProtocolError("missing gene decisions");
                out.i32(best.size());
                for (final double mean : best.values()) out.i64(Double.doubleToRawLongBits(mean));
                for (final var entry : best.entrySet()) out.i32(id(entry.getKey()));
            }
            case 7 -> {
                final Gene.Transcript tx = transcripts.get(in.i32());
                Stock.run(() -> selected.put(tx, coverage.get(tx)));
            }
            case 8 -> {
                for (final var entry : selected.entrySet()) {
                    out.i32(id(entry.getKey()));
                    out.i32(entry.getValue());
                }
            }
            default -> throw new ProtocolError("unknown RNA order step");
        }
    }

    static int call(final long handle, final In in, final Out out) throws Stock.Raised {
        final Family4RnaOrder order = handle == 0 ? new Family4RnaOrder() : Handles.get(handle, Family4RnaOrder.class);
        out.i64(handle == 0 ? Handles.put(order) : handle);
        final int n = Family4.items(in, 1);
        for (int i = 0; i < n; i++) order.step(in, out);
        in.end();
        return Status.OK;
    }
}
