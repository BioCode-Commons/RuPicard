# The boundary (S0A)

This document describes the interface between the Rust core and the pinned
Java runtime. The call signature, the wire format, the tokens, the effect
opcodes of families 0 and 1 and the provenance schema freeze at G1
(PLAN-v1 5.2). Code: `boot/` (Java), `crates/boundary` (transport core),
`crates/spi` (one client per service family), and `crates/rupicard/src/{native,platform,provenance}.rs`
(the core's entry).

## Process model

There is one JVM per command. On the native route the launcher replaces
itself with:

```
<pinned java> <user JVM options> -Drupicard.core=<core library> -Drupicard.route=<rule>:<table sha256>
    -Drupicard.launcher=<launcher path> -cp <boot jar>:<pinned picard.jar>
    org.rupicard.boot.Boot <Tool> <arguments>
```

The three `rupicard.*` properties come only from the launcher. If the user's
JVM options, or `JAVA_TOOL_OPTIONS`, `_JAVA_OPTIONS` or `JDK_JAVA_OPTIONS`,
already carry a `-Drupicard.` property, the invocation is never routed
natively (`launch::foreign_rupicard_property`). A fourth property,
`rupicard.selftest=true`, enables family 15 and the no-op probe. Only test
drivers set it.

A run goes like this:

1. `Boot.main` records the arguments, then `System.load`s the core.
2. It calls the core's single native entry once, on the main thread.
3. From then on Rust drives. It calls the static method `Boot.call` for every
   operation. Java never calls Rust.
4. The core returns an outcome, and `Boot.finish` ends the command as stock
   would. An exit outcome runs `System.exit(code)`. A rethrow outcome rethrows
   the original Throwable out of `main`, so the JVM prints it and exits 1.

If anything fails before the core runs, `Boot.main` prints
`rupicard: internal error: <reason>` and exits 70. That covers a missing
`rupicard.core`, a failed load, an unknown outcome and an unknown rethrow
token.

Not built yet: the native entry (JNI glue, cdylib), which waits for the user's
decision on the `unsafe` exception, and the launcher's native exec. Until then
the protocol is exercised through a test-only socket driver
(`rust-tests/s0a/java/Driver.java` in the verify worktree). The driver calls
the same `Boot.prepare`, `Boot.call` and `Boot.finish`, with direct buffers of
exactly the capacities the core asks for.

## The call

```java
public static long call(int service, int op, long handle, ByteBuffer req, ByteBuffer resp)
```

- `req` is a direct buffer: a `u32` payload length, then the payload. The
  length must fit the buffer.
- `resp` is a direct buffer that Java writes from index 0.
- `handle` is an object handle, ticket, session or token, as the operation
  defines.
- The result is the status word. `call` never throws. A boot-jar failure
  becomes PROTOCOL.

Rust side: `channel::Transport::call` is one call, and `channel::Channel`
drives it. The channel does three things:

- it flushes the effect log before every call;
- it grows the response buffer through tickets;
- it counts every call in its tally.

## Statuses

The status word is laid out as follows:

| bits | meaning |
|---|---|
| 63..56 | status |
| 55..32 | ticket (RESPONSE_TOO_SMALL only; 0 otherwise) |
| 31..0 | payload length, or bytes needed for RESPONSE_TOO_SMALL |

| code | status | payload |
|---|---|---|
| 0 | OK | the operation's result |
| 1 | EXCEPTION | a token (below) |
| 2 | RESPONSE_TOO_SMALL | none: the operation ran and its whole response waits under the ticket |
| 3 | NEED_INPUT | `i32 session`, then the session's demand |
| 0x7F | PROTOCOL | UTF-8 message; the call was malformed (a boundary bug, never stock behaviour) |

RESPONSE_TOO_SMALL never runs anything twice. Rust grows its buffer to at
least `needed` and calls family 0 FETCH (op 0, handle = ticket, empty
request). FETCH delivers the parked response once, with its original status.
Tickets run from 1 to 2^24-1, and a ticket is reused after delivery.

PROTOCOL becomes `Fault::Internal`. So does a malformed word or payload, or a
transport error. The command then ends with `rupicard: internal error: ...`
and exit 70.

## Wire format

Everything is little-endian. Each request is a `u32` length followed by the
payload. Readers on both sides check every bound. Java never allocates a size
taken from untrusted input before checking that the bytes exist.

- Integers: `u8`, `i16`, `u16` (Java `char`), `i32`, `i64`. A boolean is one
  byte, 0 or 1.
- Floating values travel as their raw bits, so the payload of a NaN survives.
- Counts are non-negative `i32`s. Each item must fit in what is left of the
  payload.
- A Java string is an `i32` length in UTF-16 units (-1 for null), a `u8`
  coder (0 Latin-1, 1 UTF-16LE), then the characters. Every Java string
  crosses unchanged, unpaired surrogates included. On the Rust side it is
  `wire::JavaString`.

### Values

A typed value is a `u8` tag followed by its body (`value::Value`). Lists are
nested at most 32 deep.

| tag | value | body |
|---|---|---|
| 0 | null | none |
| 1 | Boolean | bool |
| 2 | Byte | i8 |
| 3 | Character | u16 |
| 4 | Short | i16 |
| 5 | Integer | i32 |
| 6 | Long | i64 |
| 7 | Float | raw bits, i32 |
| 8 | Double | raw bits, i64 |
| 9 | String | string |
| 10 | object under a handle | i64 (Rust to Java only) |
| 11 | Throwable of a token | i32 (Rust to Java only) |
| 12 | enum | class, constant name |
| 13 | list | i32 n, then n values (Java iteration order) |
| 14 | object without a value form | i64 new handle, class (Java to Rust only) |
| 15 | java.io.File | path |
| 16 | htsjdk HtsPath | class, raw input string (Java to Rust only) |

## Handles, tokens

Java keeps its objects in arrays, never hash maps, so it takes no identity
hash. Handles start at 1, and 0 is never a handle. RELEASE (0.6) frees a
handle.

A token is a Throwable that stays in Java. The EXCEPTION payload is:

- `i32 context`: the index of the failing effect in a replay, or -1;
- `i32 token`;
- `i32 n`;
- `n` times: class, message (nullable), `toString()`, outermost first. The
  chain is cut at 64 levels or at a cycle.

Rust raises the token where stock would throw (`Fault::Thrown`). Rust can then
handle it three ways:

- test its type with `token_instanceof` (0.8), which matches by name and
  loads no class;
- release it (0.7);
- end the command with `Outcome::Rethrow(token)`, so that `Boot.main` throws
  the very same object.

NEW_THROWABLE (0.9) builds a Throwable with its `(String[, Throwable])`
constructor.

## Effects and replay

Effects are side effects with no result. Rust queues them in stock order with
`Channel::effect`. The log is `i32 count`, then per effect: `u8 service`,
`u8 opcode`, `i32 length`, payload. REPLAY (0.3) runs it in two phases:

1. Java decodes every effect and resolves every handle. A malformed log is
   PROTOCOL, and nothing runs.
2. Java runs the effects in order. It stops at the first Throwable: the
   effects before it took place, and it and those after it did not. The
   answer is EXCEPTION, with the effect's index as context.

The channel flushes the log at these points:

- before every other call, so the log never reorders against calls;
- when it reaches 4 MiB or 65,536 effects;
- at the end of the run.

Flushing early is unobservable, because effects only ever run in order.

## Sessions

A Java computation that pulls input from Rust runs on its session's pump
thread (PLAN-v2 2.2). The pump is a daemon thread with stack size 0, which
gives it the JVM's thread stack size, the same as main.

Main and pump hand control to each other through a rendezvous, so they are
never runnable at the same time. Sessions use these operations:

- **Open**: a family's open operation answers OK with `i32 session`.
- **RESUME (0.4)**: starts or continues the body with its input. It answers
  one of three ways:
  - NEED_INPUT(session, demand) when the body suspends;
  - OK(`i32 session`, result) when the body returns;
  - EXCEPTION when the body throws.
- **Task**: a family operation runs on the pump of a suspended session, for
  example an operation on an object the session's thread owns.
- **CLOSE_SESSION (0.5)**: every session must be closed. Closing a suspended
  session unwinds its body on the pump, so its `finally` blocks run there.

The tally counts sessions opened and closed on both sides, and the provenance
record requires the two counts to be equal.

## Batches

Each batch holds at most 65,536 records and at most 32 MiB. The byte cap is
also bounded by the window, `min(64 MiB, maxMemory / 16)`.

`RUPICARD_BATCH_SIZE` sets the record cap. It must be a positive decimal
integer; otherwise the run is an internal error. Values above 65,536 are
clamped. The harness's matrix cells are 1, 7, 4096 and the default.

The core sends the caps with every request: `i32 records, i32 bytes`. Java
fills the batch greedily and contiguously, and every batch holds at least one
record. A record that would overflow a non-empty batch waits for the next one.

If producing a record throws, the batch ends at the last good record, and the
next request raises the exception.

The response is `i32 n`, then `u8 flags` (bit 0: the source is exhausted),
then `n` times `(i32 length, bytes)`. Both sides count, per source kind, the
batches, the records and the largest batch.

## Handshake and platform checks

HANDSHAKE (0.1) takes `i32 protocol` (1). It answers with:

- `i32 protocol`, `i64 pid`, `bool selftest`;
- the strings `java.runtime.version`, `java.home`, `java.class.path`,
  `rupicard.core`, `rupicard.route`, `rupicard.launcher` and
  `sun.java.command`;
- the URL `Boot` was loaded from;
- the URL of the `picard/cmdline/PicardCommandLine.class` resource, looked up
  without loading the class;
- the application arguments.

The core then checks the following, reading `/proc/<pid>` where it needs to
(`platform::check`):

- `java.runtime.version` equals the pin.
- `/proc/<pid>/exe` is the pinned java (realpath), with its sha256.
- The only mapped `libjvm.so` is the pinned one, with its sha256.
- The class path is exactly `[boot jar, pinned jar]` by realpath, with
  absolute entries, and the pinned jar has its sha256.
- `Boot` came from that boot jar, and the Picard entry resource resolves into
  the pinned jar.
- In process: `rupicard.core` is the file that holds this code. The core
  finds that file in `/proc/self/maps` by a function's address.

Any failure is an internal error (exit 70), and nothing of the tool runs. The
JVM options for the record come from `/proc/<pid>/cmdline`: the words before
the main class, without the class path option. The core does not use
`RuntimeMXBean`, which would load `java.management`.

## Provenance (`rupicard-provenance/1`)

The record goes to `$RUPICARD_PROVENANCE_OUT`, with the nonce from
`$RUPICARD_PROVENANCE_NONCE`. The core writes it twice:

1. After the checks pass, the "begin" record.
2. Before the outcome, the "end" record, which replaces "begin" atomically
   (temporary file, then rename).

The fields follow the harness's `provschema.py`. Notes:

- `artifacts.launcher` is the file named by `-Drupicard.launcher`. That is a
  claim, not proof: the harness must cross-check it against the exec path and
  hash it captured.
- `routing` is `-Drupicard.route` split at its last colon.
- `services` and `batch.sources` are the core's tally. `java_tally` is
  family 0 TALLY (0.2), which runs last. The core refuses (exit 70) if the
  two differ.
- If the run fails after "begin", the end record says
  `route: internal-error` and exit 70. If the checks fail, no record is
  written, because nothing was verified.

## The no-op probe

`Boot ... rupicard-noop-probe [code]` takes the full path: handshake, checks,
records, the tally, and `System.exit(code)`. It loads no third-party class:
the family classes load by name only when used, and the handshake uses JDK
types only. It needs `-Drupicard.selftest=true`; without it, it is an internal
error.

The launcher never routes the probe. Through `rupicard` it behaves exactly
like stock with an unknown tool.

## Families

A family is `org.rupicard.boot.svc.Family<N>`, which implements
`org.rupicard.boot.Family`. `Boot.call` loads it by name on first use. Adding a
family edits no shared file. On the Rust side the client is
`crates/spi/src/<family>.rs`.

### Family 0, Runtime (`svc/Family0`, `svc/Family0Hts`; `spi::runtime`)

Operations:

| op | name | request | answer |
|---|---|---|---|
| 0 | FETCH | none (handle = ticket) | the parked response |
| 1 | HANDSHAKE | i32 protocol | see above |
| 2 | TALLY | none | i64 invalid calls; calls; sources; sessions opened, closed; handle peak, live; token peak, live; undelivered tickets |
| 3 | REPLAY | the effect log | i32 effects run, or EXCEPTION with context |
| 4 | RESUME | input bytes (handle = session) | NEED_INPUT, OK or EXCEPTION |
| 5 | CLOSE_SESSION | none (handle = session) | OK, or EXCEPTION from the unwinding |
| 6 | RELEASE | none (handle) | none |
| 7 | TOKEN_RELEASE | none (handle = token) | none |
| 8 | TOKEN_INSTANCEOF | class name | bool |
| 9 | NEW_THROWABLE | class, message?, i32 cause token or 0 | i32 token |
| 10 | GET_PROPERTY | key | string? |
| 11 | NOW | none | i64 millis, `Date.toString()` |
| 12 | DATE_STRING | i64 millis | `new Date(millis).toString()` |
| 13 | HOSTNAME | none | `InetAddress.getLocalHost().getHostName()`, or EXCEPTION |
| 14 | MEMORY | none | i64 total, free, max; i32 processors |
| 15 | FORMAT | format, values | `String.format`, or EXCEPTION |
| 16 | DECIMAL_FORMAT | pattern, double bits | `new DecimalFormat(p).format(v)` |
| 17 | GET_ENV | name | string? |
| 18 | HTS_QUERY | u8: 0 index/md5 defaults, 1 using Intel deflater/inflater, 2 PathProvider values | bools, or (name, available) list |
| 19 | TO_STRING | value | `String.valueOf` |

Effects:

| opcode | effect | payload |
|---|---|---|
| 0 | PRINT | u8 stream (1 out, 2 err), u8 mode (0 `print`, 1 `println`, 2 `println()`), value (modes 0 and 1) |
| 1 | FLUSH | u8 stream |
| 2 | LOG | class, u8 level (0 error, 1 warn, 2 info, 3 debug), i32 token or 0, values: `Log.getInstance(class).<level>([t,] parts)` |
| 3 | SET_PROPERTY | key, value? (null clears) |
| 4 | HTS_GLOBAL | u8 setting, then its argument (below) |

The settings, in the order CommandLineProgram.instanceMain makes them:

| setting | call |
|---|---|
| 0 | `Log.setGlobalLogLevel` (name) |
| 1 | `BlockCompressedOutputStream.setDefaultCompressionLevel` |
| 2 | `IOUtil.setCompressionLevel` |
| 3 | `VariantContextWriterBuilder.setDefaultOption` (name) |
| 4 | `SAMFileWriterImpl.setDefaultMaxRecordsInRam` |
| 5 | `SAMFileWriterFactory.setDefaultCreateIndexWhileWriting` |
| 6 | `SAMFileWriterFactory.setDefaultCreateMd5File` |
| 7 | Intel deflater factory |
| 8 | Intel inflater factory |
| 9 | `SamReaderFactory.setDefaultValidationStringency` (name) |

### Family 1, Arguments (`svc/Family1`; `spi::arguments`)

| op | name | request (handle) | answer |
|---|---|---|---|
| 0 | NEW_OBJECT | class | i64 handle; `Class.forName(name, false, ...)`, then `getDeclaredConstructor().newInstance()` as stock's PicardCommandLine does; reflective exceptions as tokens |
| 1 | NEW_PARSER | bool legacy (carrier) | i64 handle: `CommandLineArgumentParser(carrier, emptyList, {APPEND_TO_COLLECTIONS})` or `LegacyCommandLineArgumentParser(carrier)` |
| 2 | PARSE | strings (parser) | bool `parseArguments(System.err, argv)`, or EXCEPTION |
| 3 | COMMAND_LINE | none (parser) | `getCommandLine()` |
| 4 | VERSION | none (parser) | `getVersion()` |
| 5 | USAGE | bool common, bool hidden (parser) | `usage(common, hidden)` |
| 6 | USAGE_PREAMBLE | class (parser) | `getStandardUsagePreamble(class)` |
| 7 | FIELD_GET | declaring class, field (object, or 0 for static) | value |
| 8 | FIELD_SET | declaring class, field, value (object, or 0) | none |
| 9 | CLASS_INFO | class | name, simple name, modifiers (loaded, not initialized) |

Family 1 has no effects.

### Family 15, Tests (`svc/Family15`; `spi::selftest`)

Family 15 is available only with `-Drupicard.selftest=true`; otherwise every
call and effect of family 15 is PROTOCOL. Its operations:

| op | name | does |
|---|---|---|
| 0 | ECHO | answers the request; counts an execution |
| 1 | SIZED | answers n bytes; counts an execution |
| 2 | COUNTERS | executions, session finally-block runs |
| 3 | THROW | raises a chain of JDK Throwables |
| 4 | SESSION_OPEN | opens the test session |
| 5 | SESSION_TASK | runs a task on the pump |
| 6 | SOURCE_OPEN | opens a test record source |
| 7 | SOURCE_NEXT | the source's next batch |
| 8 | APPLIED | ids recorded by RECORD effects |

Its effects are RECORD (0) and FAIL (1).

## Threat model notes (L24)

The boot jar trusts nothing it reads from a request. A malformed request is
PROTOCOL, never a crash or an unbounded allocation; the self-tests fuzz every
family. Rust trusts nothing in a response: every payload is decoded with
bounds checks and checked for trailing bytes. Rust has no `unsafe` code in
these crates (`#![forbid(unsafe_code)]`).
