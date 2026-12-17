<!-- Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard. -->

> **RuPicard B4J fix round (2026-12-15).** This document records RuGATK's model and evidence as
> imported. In rupicard-jdk: tree bins are a strict failure (`JdkUnsupported::Treeify`, lead
> ruling L19.2), not a JVM fallback, so the op log and `needsJvmFallback()` described below were
> removed; access order, `removeEldestEntry`, `putIfAbsent`, `compute`, `merge`,
> `computeIfPresent`, `replace`, `putAll`, the copy constructors, `clone` and `removeIf` were
> removed because no Phase 1a mapping row uses them (Astra M3/M4). The rules for the operations
> that remain are unchanged.
# java.util.HashMap iteration order on Temurin 17.0.21.1+2: inferred model

Clean room. The Javadoc does not specify HashMap iteration order. This model was derived only
from black-box observation of the reference JVM, through two public channels:

- iteration order of controlled key sets (`keySet()` order), and
- the table length, read from the documented serialized form ("@serialData The capacity of the
  HashMap (the length of the bucket array) is emitted (int), followed by the size"), by
  intercepting the public `ObjectOutputStream.writeInt` (tests/java/probe/Probe.java, `cap()`).

The raw observations are in docs/evidence/ (probe-output*.txt, E0–E16); each rule below names
the experiment that establishes it. The whole model is then verified by tests/hashmap_diff.rs
against real java.util collections (see the report at the end).

## State

- `table`: absent (not allocated) or an array of `n` buckets, `n` a power of two, `1 <= n <= 2^30`.
- `threshold` (int): when the table is absent, the pending length (0 means "use the default").
- `loadFactor` (float), `size`.
- Each bucket is a list of entries.

## Placement and iteration

- R1 (E1). A key with `hashCode()` `h` is in bucket `(h ^ (h >>> 16)) & (n - 1)`. Established
  per bit: a key with hash `1 << b` lands in bucket `1 << (b mod 16)` if that is `< n`, else 0, and
  bucket(h) is the XOR of the single-bit buckets on 2,000 random hashes per table length; the
  closed form matched 6,000/6,000.
- R2 (E1, E2). Iteration visits buckets `0 .. n-1` in order, each bucket front to back.
- R3 (E2). put-style insertion of a new key appends it to the end of its bucket. Replacing the
  value of an existing key does not move it. Remove + re-put moves the key to the end of its bucket.
- R4 (E2). Doubling the table moves each entry of bucket `j` to bucket `j` or `j + n`, keeping
  the relative order of entries (equivalently: re-insert all entries in old iteration order,
  appending).
- R5 (E9). compute-style insertion (`computeIfAbsent`, `compute`, `merge` adding a new key)
  inserts at the *head* of the bucket.

## Growth

- R6 (E4, E12). After a put-style insertion of a new key, `size` is incremented, and if
  `size > threshold` the table doubles (int comparison; a negative threshold always doubles).
- R7 (E4, E12, E12b). Doubling from length `n` to `2n`:
  - `n >= 2^30`: no growth, `threshold = Integer.MAX_VALUE`.
  - if `n >= 16` and `2n < 2^30`: `threshold = threshold << 1` (int shift, can overflow to a
    negative value: E12b, load factor 1e10, table doubles on every put after that);
  - otherwise, or if that gives 0: `threshold = (int)((float) 2n * loadFactor)`, or
    `Integer.MAX_VALUE` if `2n >= 2^30` or the float product `>= 2^30`.
  (E12: load factor 0.001 and 0.01 show the "doubled 0 is recomputed" case; E4 load factor 0.1
  from length 0 shows doubling rather than recomputing at 16 -> 32.)
- R8 (E3, E4). Allocation of an absent table: length = pending length if `> 0`, threshold =
  `(int)(length * loadFactor)` (same saturation rule); with no pending length, length 16 and
  threshold 12 regardless of the load factor (E14: a `clone()` of an empty map with load factor
  0.25 or 2.0 grows at 13 -> 32 like the default).
- R9 (E6, E5). Removal never shrinks the table. `clear()` keeps the table length and its threshold.

## Crowded buckets ("tree bins")

- R10 (E7). If a put-style insertion finds 8 or more entries already in the bucket, then after
  appending: if `n < 64` the table doubles (before the size check of R6, which can double it
  again); if `n >= 64` the bucket becomes a tree bin. For compute-style insertion the trigger is
  7 or more existing entries. `HashSet.add` behaves like `put`. Observed: with keys in one bucket,
  capacity steps `9:32 10:64` for put/putIfAbsent/HashSet.add and `8:32 9:64` for
  computeIfAbsent/compute/merge.
- R11 (E8, E13). At `n >= 64` the iteration order of that bucket changes at exactly that
  insertion (e.g. `u0..u7` becomes `u3,u0,u1,u2,u4,...` on the 9th put), and later orders depend
  on red-black tree structure and, for non-Comparable keys with equal hashes, on identity hash
  codes. This part is not modelled: the model raises `needsJvmFallback()` at that insertion and
  keeps it until `clear()`. Lists longer than 8 built at small lengths are not converted by
  resizing (E13); only the next qualifying insertion into the bucket matters.

## compute-family timing

- R12 (E9). `computeIfAbsent`, `compute` and `merge` first double the table if `size > threshold`
  (or allocate it if absent), even if the key exists or the function returns null. They do *not*
  check the threshold after inserting, so `size` may exceed it until the next put-style insertion
  or compute-family call. `computeIfPresent`, `get`, `containsKey`, `remove`, `replace` never
  resize.
- R13 (E9). `compute`/`merge`/`computeIfPresent` returning null remove the key (unlink).

## Allocation (E11)

The table is allocated by: put/putIfAbsent of any key, computeIfAbsent/compute/merge (even with a
null result), a non-empty putAll. It is not allocated by get, containsKey, remove, replace,
computeIfPresent, getOrDefault, an empty putAll, clear, iteration, removeIf, or copying/cloning an
empty map. (Observable because putAll presizes differently on an absent table.)

## Bulk operations

- R14 (E5, E11, E16). `putAll(m)` (and the copy constructor, and `clone()`), with `s = m.size()`:
  - `s == 0`: nothing.
  - table absent: `t = (int)((float) s / loadFactor + 1.0f)` (saturating at 2^30); if
    `t > threshold` the pending length becomes `tableSizeFor(t)`.
  - table allocated: while `s > threshold` and `n < 2^30`, double (E16: thresholds 1 -> 64/128/256
    depending on `s`, so it loops, not a single doubling).
  - then each entry of `m` is put (R3, R6, R10) in `m`'s iteration order.
- R15. `HashMap(Map m)`: default load factor, no pending length, then R14.
- R16 (E5, E11, E14). `clone()`: same load factor, table absent and no pending length, then R14
  with the clone's own entries; so a clone is sized from its size, not from the source's length
  (E5: 100 entries in length 256 with 90 removed: clone 16).
- R17 (E5). `HashSet(Collection c)` = `HashSet(Math.max((int)(c.size() / .75f) + 1, 16))` then one
  `add` per element in `c`'s order (duplicates counted in `c.size()`). `HashSet.addAll(c)` adds one
  by one with no presizing. `HashSet.clone()` clones the backing map (R16).
- R18 (E3). Constructors: `HashMap()` = load factor 0.75, no pending length.
  `HashMap(c)`/`HashMap(c, lf)`: `c < 0` -> IllegalArgumentException("Illegal initial capacity: "
  + c); `lf <= 0` or NaN -> IllegalArgumentException("Illegal load factor: " + lf); pending length =
  `tableSizeFor(min(c, 2^30))`, where `tableSizeFor(c)` is the least power of two `>= c`, at
  least 1 (0 -> 1, 1 -> 1, 3 -> 4, 1025 -> 2048, MAX_VALUE -> 2^30).
- R19. Iterator removal (`removeIf`, `entrySet().removeIf`, `keySet().removeIf`, `retainAll`)
  unlinks the current entry; in list buckets this equals `remove(key)`. (In tree bins it does not,
  which is why the fallback log records iterator removal separately; observed through the log
  replay check of the differential test.)

## Linked variants (E10)

`LinkedHashMap`/`LinkedHashSet` iterate in insertion order (re-insertion does not move) or, with
`accessOrder`, move an entry to the end on get, getOrDefault, put, putIfAbsent, computeIfAbsent,
computeIfPresent, compute, merge (when the entry exists afterwards), replace when it replaces
(also with an equal value), putAll per entry; not on containsKey, a failed conditional replace,
`Entry.setValue` or iteration. New keys (any method) go to the end. `removeEldestEntry` is
consulted after each new-key insertion with the new size, not during the copy constructor or
clone. Tree bins do not affect linked order, so no fallback is needed.

## Not modelled / hazards

- Tree-bin order (R11): fallback via the op log.
- `Set.of`/`Map.of`/`Set.copyOf` (immutable collections): iteration order differs between JVM runs
  (E15 printed `[d, c, b, a, h, g, f, e]` and `[h, g, f, e, d, c, b, a]` in two runs), so stock
  output cannot depend on it deterministically; ports must not use these for ordered output.
- Keys whose `hashCode` is the identity hash (enums, objects without `hashCode`): the command stays
  stock (plan v2).
- Null values: `putIfAbsent`/`computeIfAbsent` treat a key mapped to null as absent in Java; the
  Rust API has no null values (use `Option<V>` and handle that case explicitly if a port needs it).

## The fallback operation log

`HashMap::enableOpLog(encoder)` records, from construction, everything that affects order:
constructor (`0x01`-`0x05`), put-style insertion (`0x10`), compute-style insertion (`0x11`),
compute-style call with no structural change (`0x12`, it may still resize), compute/merge removal
(`0x13`), `remove` (`0x14`), `putAll` (`0x15` with the source in iteration order, or the source's own
log when the source is itself flagged), `clear` (`0x16`), iterator removal (`0x17`). Values are not
recorded. The byte format is documented on `OpLog` in src/java/util/HashMap.rs; the reference
replayer is tests/java/driver/OpLogReplayer.java. Replaying the log on a real `java.util.HashMap`
gives the stock iteration order, including after tree bins: verified on every HashMap/HashSet
sequence of the differential test (0 differences). For stand-in keys of GATK classes (`'H'` tag:
hash + id), tree-bin order also depends on the real class's `compareTo` or identity hash, which a
stand-in cannot reproduce; the replayer must use the real key objects (or a stand-in with the same
`compareTo`) in that case.

## Verification results

Differential test `tests/hashmap_diff.rs` (Rust model vs Temurin 17 driver `tests/java/driver/Driver.java`):
random operation sequences over HashMap, HashSet, LinkedHashMap (insertion and access order),
LinkedHashSet, TreeMap and an LRU LinkedHashMap (removeEldestEntry), with String (incl. "Aa"/"BB"
collision families), Integer, Long (incl. hashCode-0 longs), Double (incl. -0.0, NaN variants,
infinities) and stand-in user-hash keys; constructors with capacity/load factor, put, putIfAbsent,
computeIfAbsent, compute, computeIfPresent, merge, replace, remove, removeIf, retainAll, putAll,
copy constructor, clone, clear. Checkpoints compare a digest of the full iteration order; at the
end, capacity (serialized form) and size are compared and the op log is replayed on a real
java.util.HashMap.

- Gate run, sequences 0..10^6, lengths 1..10^4 (log-uniform): 1,082,573,126 operations,
  876,456,932 checkpoints, 0 unflagged mismatches, 0 size mismatches, 0 of 599,048 capacity checks
  differing; 106,235 sequences raised the treeify flag (45,015,577 treeify events), 29,723,052
  flagged checkpoints of which 25,741,415 (87%) had a different order in the model, so the flag is
  necessary; 650,025 op-log replays, 0 differences (docs/results/hashmap_diff_1e6.txt).
- Further runs with flag-precision statistics: sequences 10^6..1.1x10^6 (109M operations) and
  2x10^6..2x10^6+2000 with up to 10^5 operations: 0 unflagged mismatches, 0 log-replay differences; about 94% (9,874 of 10,550 and 261 of 277) of flagged
  sequences actually diverged in the model at some checkpoint.
