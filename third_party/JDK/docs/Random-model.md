<!-- Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard. -->

> **RuPicard B4J fix round (2026-12-15).** rupicard-jdk keeps only `Random(long)`, `nextDouble`
> and `nextGaussian` (the Phase 1a J2 rows; Astra M3/M4). The other rules below are RuGATK's record
> and are not implemented here; `Collections.shuffle` was removed (no Phase 1a row).
# java.util.Random, Collections.shuffle and StrictMath.log: sources of each rule

## From the Java SE 17 Javadoc (java.util.Random, "implemented ... as if by")

- `setSeed(seed)`: `seed = (seed ^ 0x5DEECE66DL) & ((1L << 48) - 1)`, clears `haveNextNextGaussian`.
  `new Random(seed)` is the same state.
- `next(bits)`: `seed = (seed * 0x5DEECE66DL + 0xBL) & ((1L << 48) - 1)`; returns
  `(int)(seed >>> (48 - bits))`.
- `nextInt()` = `next(32)`; `nextInt(bound)`: power of two `(int)((bound * (long)next(31)) >> 31)`,
  else `bits = next(31); val = bits % bound` repeated while `bits - val + (bound-1) < 0`;
  `bound <= 0` throws IllegalArgumentException("bound must be positive").
- `nextLong()` = `((long)next(32) << 32) + next(32)`; `nextBoolean()` = `next(1) != 0`;
  `nextFloat()` = `next(24) / ((float)(1 << 24))`; `nextDouble()` =
  `(((long)next(26) << 27) + next(27)) / (double)(1L << 53)`.
- `nextBytes`: per 4 bytes one `nextInt()`, low byte first.
- `nextGaussian`: polar method with cached second value, `StrictMath.sqrt(-2 * StrictMath.log(s)/s)`.
- `doubles(n, origin, bound)`: `r = nextDouble() * (bound - origin) + origin`, `nextDown(bound)` if
  `r >= bound`.
- `Collections.shuffle(list, rnd)` (Collections Javadoc): for `i` from `size` down to 2, swap
  `i-1` with `rnd.nextInt(i)`.
- `StrictMath.log`: the StrictMath Javadoc requires fdlibm 5.3 results; `strict_log` in the private
  module `gaussian` of src/java/util/random.rs (B4J fix round 2; RuGATK's StrictMath.rs) is fdlibm's
  `__ieee754_log` (Sun's permissive notice kept). Only `nextGaussian` can call it (L19.1). On x86-64, `log` of a negative
  number gives the "indefinite" NaN `0xfff8000000000000` (observed).

## Derived by black-box comparison (docs/evidence/probe-random.txt, tests/java/probe/ProbeRandom.java)

The Javadoc does not fix these, so candidate algorithms built from the specified primitives were
compared output by output (8 draws each, ~4,000 random ranges per class, plus the generator state
afterwards):

| Method | power-of-two range | other positive range | range overflowing int |
|---|---|---|---|
| `nextInt(origin, bound)` (RandomGenerator default) | `(nextInt() & (n-1)) + origin`: 3999/3999; "nextInt(n)+origin" 132/3999 | `u = nextInt() >>> 1`, `r = u % n`, redraw while `u + (n-1) - r < 0`; `r + origin` (same values as `nextInt(n) + origin`): 3938/3938 | redraw `nextInt()` until in range: 4000/4000 |
| `ints(n, origin, bound)` | the same masking rule: 3996/3996; the Javadoc's "as if" `nextInt(n) + origin`: 120/3996 | identical under both rules: 3929/3929 | 4000/4000 |

So on Temurin 17 the `ints` stream does not follow the "as if" code of the `Random` Javadoc for
power-of-two ranges; it draws like `nextInt(origin, bound)`. The Rust `ints` follows the observed
behaviour. `doubles(n, origin, bound)` follows its Javadoc rule.

## GATK usage

`Utils.getRandomGenerator()` is one static `new Random(47382911L)` per JVM, shared by every caller
and never reset except by `Utils.resetRandomGenerator()` (`setSeed(47382911L)` plus
`randomDataGenerator.reSeed(47382911L)`), which only FilterMutectCalls calls (onTraversalStart).
A port that draws from it must reproduce every preceding draw in the same JVM, in order.
`Utils.getRandomDataGenerator()` is Commons Math `RandomDataGenerator(new Well19937c(47382911L))`
and stays Java.

### Phase 1 commands (grep survey of gatk-upstream @ 0cde69e, src/main/java)

- Only SelectVariants draws random numbers, and only with options:
  - `--select-random-fraction` < 1.0: `Utils.getRandomGenerator().nextDouble()` once per variant
    that reaches the check (SelectVariants.java:736, after the `excludeFiltered` test). Port with
    `Random::gatk()` plus every earlier draw in the same JVM.
  - `--remove-fraction-genotypes` > 0: a field `new Random()` with no seed (SelectVariants.java:546,
    1220-1221): not reproducible even in stock; keep stock or treat as nondeterministic.
- The other 30 Phase 1 commands use no RNG: ReadWalker, VariantWalker, ReferenceWalker and
  GATKTool do no downsampling and have no seed argument; no default read filter or transformer is
  random.
- Commons Math RNGs (stay Java): `Utils.getRandomDataGenerator()` (Well19937c, seed 47382911) only
  in `MathUtils.sampleIndicesWithoutReplacement` -> `nextPermutation`, used by LevelingDownsampler
  and AlleleBiasedDownsamplingUtils (locus/assembly-region downsampling, not Phase 1);
  `JDKRandomGenerator` in SomaticGenotypingEngine (unseeded), IntHistogram,
  InsertSizeDistributionShape; `RandomGeneratorFactory.createRandomGenerator(new Random(seed))` in
  GibbsSampler, KernelSegmenter, ExtractVariantAnnotations (Commons Math wrapper over a JDK Random;
  the wrapper's methods are Commons Math code).
- Other java.util.Random users (not Phase 1): ReservoirDownsampler `nextInt(n)`,
  FractionalDownsampler `nextInt(10000)`, QualByDepth and VQSR `nextGaussian`, VariantDataManager
  `Collections.shuffle(list, Utils.getRandomGenerator())`, VariantRecalibrator(Engine)
  `nextDouble`, GaussianMixtureModel/MultivariateGaussian, GetNormalArtifactData,
  DownsampleByDuplicateSet `new Random(142)`, PermutectDatasetEngine `new Random(1).nextInt(5, 20)`
  (the RandomGenerator two-argument form), mergealignment strategies `new Random(1)`,
  DUSTReadTransformer `setSeed(0)`, GermlineCNVCaller. Unseeded: FeaturizedReadSets
  `Collections.shuffle(list)`, GroundTruthReadsBuilder, StreamingProcessController, BunnyLog.
