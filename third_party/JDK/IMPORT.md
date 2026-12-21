# Import record: clean-room JDK value semantics from RuGATK (B4J)

| | |
|---|---|
| Source repository | BioCode-Commons/RuGATK |
| Branch, commit | `origin/handoff/2026-12-14`, `5ad05b3da260ae03bf77e3fdacc23e5395262cbb` |
| Source paths | `staging/j1/src/java/lang/*.rs`, `staging/j2/src/java/{lang,util}/*.rs`, `staging/j2/docs/{HashMap,Random}-model.md` |
| Original licence | Apache-2.0 (as declared in the staging crates' `Cargo.toml`) |
| Licence here | MIT, like the rest of RuPicard (`LICENSE`) |
| Authority | The owner of both projects approved relicensing this code as MIT for RuPicard (RuPicard plan decision 9, 2026-12-15) |
| Imported by | work package B4J, branch `port/b4j` |

Both staging crates were written by the RuGATK project from the Java SE 17
specification (Javadoc), the Java Language Specification and black-box probes
of Temurin 17.0.21.1+2. No OpenJDK source was read, then or during this import.

Every imported file starts with the line

    // Imported from BioCode-Commons/RuGATK 5ad05b3 staging/<j1|j2>; relicensed MIT by the owner for RuPicard.

## Files

| RuGATK `staging/` | RuPicard `third_party/JDK/src/` |
|---|---|
| `j1/src/java/lang/Byte.rs` | `java/lang/byte.rs` |
| `j1/src/java/lang/Character.rs` | `java/lang/character.rs` |
| `j1/src/java/lang/CharacterData.rs` | `java/lang/character_data.rs` |
| `j1/src/java/lang/Double.rs` | `java/lang/double.rs` |
| `j1/src/java/lang/Float.rs` | `java/lang/float.rs` |
| `j1/src/java/lang/Integer.rs` | `java/lang/integer.rs` |
| `j1/src/java/lang/JStr.rs` | `java/lang/j_str.rs` |
| `j1/src/java/lang/Long.rs` | `java/lang/long.rs` |
| `j1/src/java/lang/Math.rs` | `java/lang/math.rs` |
| `j1/src/java/lang/Short.rs` | `java/lang/short.rs` |
| `j1/src/java/lang/Throwable.rs` | `java/lang/throwable.rs` |
| `j1/src/java/lang/jls.rs` | `java/lang/jls.rs` |
| `j2/src/java/lang/Object.rs` | `java/lang/object.rs` |
| `j2/src/java/lang/StrictMath.rs` | `java/util/random.rs`, private module `gaussian` (B4J fix round 2; was `java/lang/strict_math.rs`) |
| `j2/src/java/util/Collections.rs` | `java/util/collections.rs` |
| `j2/src/java/util/HashMap.rs` | `java/util/hash_map.rs` |
| `j2/src/java/util/HashSet.rs` | `java/util/hash_set.rs` |
| `j2/src/java/util/LinkedHashMap.rs` | `java/util/linked_hash_map.rs` |
| `j2/src/java/util/LinkedHashSet.rs` | `java/util/linked_hash_set.rs` |
| `j2/src/java/util/Random.rs` | `java/util/random.rs` |
| `j2/src/java/util/TreeMap.rs` | `java/util/tree_map.rs` |
| `j2/docs/HashMap-model.md` | `../docs/HashMap-model.md` (in `third_party/JDK/`) |
| `j2/docs/Random-model.md` | `../docs/Random-model.md` (in `third_party/JDK/`) |

The import itself is mechanical (script `rust-tests/jdk/import/import_rugatk.py`
in the verify worktree): snake_case file names (docs/LAYOUT.md), the header
line, `use` and inline module paths rewritten to the new names, and
`#![allow(non_snake_case)]` moved from the staging crates' `lib.rs`/`mod.rs`
into each file, because RuPicard generates `lib.rs` and `mod.rs`. The
`mod.rs` re-exports of J1 (`JString`, `JResult`, `JavaException`,
`NeedsJvm`) are gone for the same reason; use `java::lang::j_str::JStr` and
`java::lang::throwable::*`.

Not imported: `j1/src/java/lang/StringFormat.rs` (`String.format`), the crate
manifests and lock files, `j1/tools/GenCharacterData.java` and the test suites
(those moved to the verify worktree, `rust-tests/jdk/`).
The model documents cite `tests/...`, `docs/evidence/...` and
`docs/results/...` relative to the staging crate; in RuPicard these are
`rust-tests/jdk/j2/tests/...`, `rust-tests/jdk/j2/docs/evidence/...` and
`rust-tests/jdk/j2/docs/results/...` in the verify worktree.

The private module `gaussian` of `java/util/random.rs` contains a Rust
rendering of fdlibm 5.3's `e_log.c` (the algorithm the `StrictMath` Javadoc
requires). Its SunPro notice ("Permission to use, copy, modify, and distribute
this software is freely granted, provided that this notice is preserved") is
kept in the module's documentation; that portion stays under the fdlibm notice. fdlibm is
not OpenJDK source.

## Dropped after the import (outside the J1/J2 allowlists)

The allowlists are those of `manifest/check.py` in the verify repository:
J1 = java.lang value operations, `String.hashCode` and array clone; J2 =
java.util collection order and `Random` over Picard-owned values.

| Dropped | Where | Why |
|---|---|---|
| `StringFormat.rs`: `format`, `format_str`, `FmtArg`, `FormatError` | J1 | `String.format` is not on the J1 allowlist (its mapping row is OPEN); not imported |
| `JStr::split`, `split_limit`, `split_literal`, `literal_of_regex`, `is_regex_meta` | `j_str.rs` | lead note L1: regex and `String.split` stay JVM-executed (B4); `check.py` refuses `split` in J1 |
| `JStr::getBytes_UTF_8` | `j_str.rs` | `check.py` refuses `String.getBytes` in J1 (charset encoding) |
| `StrictMath::log`, `StrictMath::sqrt` made private to `Random.nextGaussian` (round 1: `pub(crate)` in `strict_math.rs`; round 2: private functions of random.rs's private `gaussian` module) | `random.rs` | transcendental; kept only because `Random.nextGaussian` (a Phase 1a J2 row) is specified with them |
| `Random::gatk`, `GATK_RANDOM_SEED` | `random.rs` | GATK's seed, not a Java member; use `Random::new(47382911)` |

Not imported from the staging tree either: `j2/examples/logcheck.rs` (a
StrictMath.log evidence tool).

## B4J fix round (2026-12-15): surface reduced to the mapping rows (Astra M3/M4)

Lead decision: every imported API that no Phase 1a J1/J2 mapping row (manifest/mapping.tsv,
site_mapping.tsv) allows and uses is deleted. The public surface that remains is listed, item by
item with the mapping rows it serves, in `rust-tests/jdk/checks/api_surface.tsv` (verify
repository); the gate check `api_surface.py` fails on any public item without a row. Removed from
the public surface (deleted, or kept `pub(crate)` where a remaining member needs it), by file:

| File | Removed |
|---|---|
| `java/lang/byte.rs` | `MIN_VALUE`, `MAX_VALUE`, `SIZE`, `BYTES`, `toString`, `parseByte_radix`, `parseByte`, `valueOf`, `valueOf_radix`, `compare`, `hashCode`, `toUnsignedInt`, `toUnsignedLong`, `compareUnsigned` |
| `java/lang/character.rs` | `MIN_RADIX`, `MAX_RADIX`, `MIN_VALUE`, `MAX_VALUE`, `MIN_HIGH_SURROGATE`, `MAX_HIGH_SURROGATE`, `MIN_LOW_SURROGATE`, `MAX_LOW_SURROGATE`, `MIN_SURROGATE`, `MAX_SURROGATE`, `MIN_SUPPLEMENTARY_CODE_POINT`, `MIN_CODE_POINT`, `MAX_CODE_POINT`, `SIZE`, `BYTES`, `isLetter`, `isLetterOrDigit`, `isWhitespace`, `isSpaceChar`, `isUpperCase`, `isAlphabetic`, `isWhitespace_codePoint`, `isSpaceChar_codePoint`, `isISOControl`, `digit`, `forDigit`, `isHighSurrogate`, `isLowSurrogate`, `isSurrogate`, `isSurrogatePair`, `isValidCodePoint`, `isBmpCodePoint`, `isSupplementaryCodePoint`, `charCount`, `toCodePoint`, `highSurrogate`, `lowSurrogate`, `toChars`, `toString`, `toString_codePoint`, `compare`, `hashCode`, `reverseBytes`, `toUpperCase`, `toLowerCase` |
| `java/lang/double.rs` | `POSITIVE_INFINITY`, `NEGATIVE_INFINITY`, `NaN`, `MAX_VALUE`, `MIN_NORMAL`, `MIN_VALUE`, `MAX_EXPONENT`, `MIN_EXPONENT`, `SIZE`, `BYTES`, `doubleToLongBits`, `doubleToRawLongBits`, `longBitsToDouble`, `isInfinite`, `isFinite`, `compare`, `hashCode`, `equals`, `sum`, `max`, `min` |
| `java/lang/float.rs` | `POSITIVE_INFINITY`, `NEGATIVE_INFINITY`, `NaN`, `MAX_VALUE`, `MIN_NORMAL`, `MIN_VALUE`, `MAX_EXPONENT`, `MIN_EXPONENT`, `SIZE`, `BYTES`, `parseFloat`, `valueOf`, `floatToIntBits`, `floatToRawIntBits`, `intBitsToFloat`, `isNaN`, `isInfinite`, `isFinite`, `compare`, `hashCode`, `equals`, `sum`, `max`, `min` |
| `java/lang/integer.rs` | `MIN_VALUE`, `MAX_VALUE`, `SIZE`, `BYTES`, `toString_radix`, `toUnsignedString`, `toUnsignedString_radix`, `toHexString`, `toOctalString`, `toBinaryString`, `parseInt_radix`, `valueOf`, `valueOf_radix`, `compareUnsigned`, `signum`, `bitCount`, `highestOneBit`, `lowestOneBit`, `numberOfLeadingZeros`, `numberOfTrailingZeros`, `reverse`, `reverseBytes`, `rotateLeft`, `rotateRight`, `hashCode`, `max`, `min`, `toUnsignedLong`, `divideUnsigned`, `remainderUnsigned` |
| `java/lang/j_str.rs` | `JStr::with_capacity`, `JStr::to_wtf8`, `JStr::from_wtf8`, `JStr::valueOf`, `JStr::is_latin1`, `JStr::codePointAt`, `JStr::indexOf_char_from`, `JStr::lastIndexOf_char_from`, `JStr::indexOf`, `JStr::indexOf_from`, `JStr::lastIndexOf`, `JStr::lastIndexOf_from`, `JStr::startsWith_offset`, `JStr::compareTo`, `JStr::compareToIgnoreCase`, `JStr::toLowerCase_ascii`, `JStr::strip`, `JStr::stripLeading`, `JStr::stripTrailing`, `JStr::isBlank`, `JStr::concat`, `JStr::repeat`, `JStr::join_nullable`, `impl JavaValueOf for i16`, `impl JavaValueOf for bool` |
| `java/lang/long.rs` | `MIN_VALUE`, `MAX_VALUE`, `SIZE`, `BYTES`, `toString`, `toString_radix`, `toUnsignedString`, `toUnsignedString_radix`, `toHexString`, `toOctalString`, `toBinaryString`, `parseLong`, `parseLong_radix`, `valueOf`, `valueOf_radix`, `compareUnsigned`, `signum`, `bitCount`, `highestOneBit`, `lowestOneBit`, `numberOfLeadingZeros`, `numberOfTrailingZeros`, `reverse`, `reverseBytes`, `rotateLeft`, `rotateRight`, `hashCode`, `sum`, `max`, `min`, `divideUnsigned`, `remainderUnsigned` |
| `java/lang/math.rs` | `E`, `PI`, `abs_i64`, `abs_f32`, `absExact_i32`, `absExact_i64`, `macro minmax!(max_f32, min_f32, f32)`, `rint_f64`, `round_f32`, `macro floor_divmod!(floorDiv_i32, floorMod_i32, i32)`, `macro floor_divmod!(floorDiv_i64, floorMod_i64, i64)`, `floorDiv_i64_i32`, `floorMod_i64_i32`, `addExact_i32`, `addExact_i64`, `subtractExact_i32`, `subtractExact_i64`, `multiplyExact_i32`, `multiplyExact_i64`, `multiplyExact_i64_i32`, `incrementExact_i32`, `incrementExact_i64`, `decrementExact_i32`, `decrementExact_i64`, `negateExact_i32`, `negateExact_i64`, `toIntExact`, `multiplyFull`, `multiplyHigh`, `signum_f64`, `signum_f32`, `copySign_f64`, `copySign_f32`, `getExponent_f64`, `getExponent_f32`, `ulp_f64`, `ulp_f32`, `nextUp_f64`, `nextDown_f64`, `nextUp_f32`, `nextDown_f32`, `nextAfter_f64`, `macro scalb_impl!(scalb_f64, f64, u64, 53, 1023, - 1074)`, `macro scalb_impl!(scalb_f32, f32, u32, 24, 127, - 149)` |
| `java/lang/mod.rs` | `mod byte`, `mod float`, `mod short` |
| `java/lang/object.rs` | `string_hash_utf16`, `long_hash`, `double_to_long_bits`, `float_to_int_bits`, `impl JavaHash for i16`, `impl JavaHash for i8`, `impl JavaHash for u16`, `impl JavaHash for i64`, `impl JavaHash for f64`, `impl JavaHash for f32`, `impl JavaHash for bool`, `impl JavaHash for char`, `impl JavaHash for [u16]`, `macro eq_by_partial_eq!(i8, i16, i32, i64, u16, u32, u64, usize, bool, char, str, String, [u16])`, `impl JavaEq for f64`, `impl JavaEq for f32`, `WithHash`, `WithHash.hash`, `WithHash.value`, `WithHash::new`, `impl JavaHash for WithHash<T>`, `impl JavaEq for WithHash<T>` |
| `java/lang/short.rs` | `MIN_VALUE`, `MAX_VALUE`, `SIZE`, `BYTES`, `toString`, `parseShort_radix`, `parseShort`, `valueOf`, `valueOf_radix`, `compare`, `hashCode`, `toUnsignedInt`, `toUnsignedLong`, `reverseBytes`, `compareUnsigned` |
| `java/lang/throwable.rs` | `NeedsJvm`, `NUMBER_FORMAT_EXCEPTION`, `ARITHMETIC_EXCEPTION`, `STRING_INDEX_OUT_OF_BOUNDS_EXCEPTION`, `ILLEGAL_ARGUMENT_EXCEPTION`, `NULL_POINTER_EXCEPTION`, `OUT_OF_MEMORY_ERROR`, `JavaException::new`, `JavaException::without_message`, `JavaException::number_format`, `JavaException::arithmetic`, `JavaException::for_input_string`, `JavaException::message_lossy`, `impl fmt::Display for NeedsJvm`, `impl std::error::Error for NeedsJvm` |
| `java/util/collections.rs` | `shuffle` |
| `java/util/hash_map.rs` | `DEFAULT_INITIAL_CAPACITY`, `DEFAULT_LOAD_FACTOR`, `MAXIMUM_CAPACITY`, `IllegalArgumentException`, `IllegalArgumentException::message_if_integral`, `tableSizeFor`, `RemoveEldest`, `KeyEncoder`, `OpLog`, `OpLog::bytes`, `OpLog::isComplete`, `OpLog::encoder`, `JavaKeyEncode`, `impl JavaKeyEncode for str`, `impl JavaKeyEncode for String`, `impl JavaKeyEncode for [u16]`, `impl JavaKeyEncode for crate::java::lang::j_str::JStr`, `impl JavaKeyEncode for i32`, `impl JavaKeyEncode for i64`, `impl JavaKeyEncode for f64`, `impl JavaKeyEncode for f32`, `impl JavaKeyEncode for bool`, `impl JavaKeyEncode for u16`, `impl JavaKeyEncode for & T`, `impl JavaKeyEncode for Box<T>`, `impl JavaKeyEncode for Option<T>`, `impl JavaKeyEncode for crate::java::lang::object::WithHash<T>`, `encoderFor`, `HashMap::withCapacityAndLoadFactor`, `HashMap::enableOpLog`, `HashMap::opLog`, `HashMap::needsJvmFallback`, `HashMap::treeifyEvents`, `HashMap::loadFactor`, `HashMap::threshold`, `HashMap::iter`, `HashMap::putIfAbsent`, `HashMap::computeIfPresent`, `HashMap::compute`, `HashMap::merge`, `HashMap::replace`, `HashMap::removeEntry`, `HashMap::removeIf`, `HashMap::retain`, `HashMap::putAllOrdered`, `HashMap::putAll`, `HashMap::fromOrdered`, `HashMap::fromMap`, `HashMap::javaClone`, `impl IntoIterator for &'a HashMap<K, V>` |
| `java/util/hash_set.rs` | `HashSet::withCapacityAndLoadFactor`, `HashSet::collectionCapacity`, `HashSet::enableOpLog`, `HashSet::opLog`, `HashSet::needsJvmFallback`, `HashSet::treeifyEvents`, `HashSet::backingMap`, `HashSet::fromCollectionLogged`, `HashSet::remove`, `HashSet::removeIf`, `HashSet::retain`, `HashSet::clear`, `HashSet::javaClone`, `HashSet::fromSet`, `impl IntoIterator for &'a HashSet<K>` |
| `java/util/linked_hash_map.rs` | `LinkedHashMap::withCapacity`, `LinkedHashMap::withCapacityAndLoadFactor`, `LinkedHashMap::withAccessOrder`, `LinkedHashMap::setRemoveEldestEntry`, `LinkedHashMap::isAccessOrder`, `LinkedHashMap::iter`, `LinkedHashMap::backingMap`, `LinkedHashMap::fromOrdered`, `LinkedHashMap::fromMap`, `LinkedHashMap::javaClone`, `LinkedHashMap::peek`, `LinkedHashMap::putIfAbsent`, `LinkedHashMap::computeIfPresent`, `LinkedHashMap::compute`, `LinkedHashMap::merge`, `LinkedHashMap::replace`, `LinkedHashMap::removeIf`, `LinkedHashMap::putAllOrdered` |
| `java/util/linked_hash_set.rs` | `impl Default for LinkedHashSet<K>`, `LinkedHashSet::new`, `LinkedHashSet::withCapacityAndLoadFactor`, `LinkedHashSet::fromCollection`, `LinkedHashSet::remove`, `LinkedHashSet::removeIf`, `LinkedHashSet::clear`, `LinkedHashSet::javaClone` |
| `java/util/mod.rs` | `mod collections` |
| `java/util/random.rs` | `IllegalArgumentException`, `IllegalArgumentException.message`, `Random::setSeed`, `Random::internalState`, `Random::next`, `Random::nextInt`, `Random::nextIntBounded`, `Random::nextIntRange`, `Random::streamNextInt`, `Random::ints`, `Random::intsUnbounded`, `Random::streamNextDouble`, `Random::doubles`, `Random::doublesUnbounded`, `Random::nextLong`, `Random::nextBoolean`, `Random::nextFloat`, `Random::nextBytes` |
| `java/util/tree_map.rs` | `Keyed`, `KeyRef`, `impl KeyRef<K, C>for Keyed<K, C>`, `impl Borrow<dyn KeyRef<K, C>+ 'a>for Keyed<K, C>`, `impl PartialEq for dyn KeyRef<K, C>+ _`, `impl Eq for dyn KeyRef<K, C>+ _`, `impl PartialOrd for dyn KeyRef<K, C>+ _`, `impl Ord for dyn KeyRef<K, C>+ _`, `impl PartialEq for Keyed<K, C>`, `impl Eq for Keyed<K, C>`, `impl PartialOrd for Keyed<K, C>`, `impl Ord for Keyed<K, C>`, `TreeMap::merge`, `TreeMap::firstKey`, `TreeMap::lastKey`, `TreeMap::pollFirstEntry`, `TreeMap::pollLastEntry`, `TreeMap::floorKey`, `TreeMap::lowerKey`, `TreeMap::ceilingKey`, `TreeMap::higherKey`, `TreeMap::iter`, `TreeMap::removeIf`, `NaturalInt`, `impl Comparator<i32>for NaturalInt`, `NaturalLong`, `impl Comparator<i64>for NaturalLong`, `NaturalDouble`, `impl Comparator<f64>for NaturalDouble`, `impl Comparator<str>for NaturalString`, `impl Comparator<& s str>for NaturalString`, `compareInt`, `compareLong`, `compareDouble`, `compareString` |

`java::lang::math::{max_f64, min_f64}` stay (now plain functions instead of the `minmax!` macro).
The layout rows of the deleted modules (`byte.rs`, `short.rs`, `float.rs`, `util/collections.rs`)
and macros (`minmax`, `floor_divmod`, `scalb_impl`) were removed in a separate `lead-rows:` commit.

Other changes in the fix round:
- Tree bins are a strict failure (lead ruling L19.2, Astra B1): `JdkUnsupported::Treeify` from
  `java/lang/throwable.rs` replaces RuGATK's `needsJvmFallback()` and operation log; a failed
  `HashMap`/`HashSet` refuses every later operation. `NeedsJvm` is gone.
- `String.join` past the VM's array limit returns `JdkUnsupported::StringTooLong` (Astra M2).
- Model documents `docs/HashMap-model.md` and `docs/Random-model.md` carry a note on what is no
  longer implemented.

## Provenance supplement (Astra nit)

- The verify-side test suites (`rust-tests/jdk/j1`, `rust-tests/jdk/j2`) come from RuGATK test-suite
  revisions `fd803b9` (j1) and `a2e545c` (j2), not from `5ad05b3`; RuPicard verify commit `dc9958c`
  records the import.
- Added in RuPicard, not imported (lead note L19.4): the `JavaHash`/`JavaEq` impls for `JStr` at the
  end of `java/lang/object.rs`. (The `JavaKeyEncode` impl for `JStr` that 56a4c69 added to
  `java/util/hash_map.rs` was removed with the operation log in the fix round.)
