/**
 * RuPicard boot jar: the Java side of the in-process boundary (S0A).
 *
 * <p>{@link org.rupicard.boot.Boot} is the native route's main class and the one method the Rust
 * core calls ({@code Boot.call}). The service families live in {@code org.rupicard.boot.svc} and
 * load by name on first use. The interface is described in docs/BOUNDARY.md. Built by
 * {@code scripts/build_boot.sh} with Temurin 17 against the pinned Picard 3.5.0 jar.
 */
package org.rupicard.boot;
