/**
 * Reading ahead without being seen to (PLAN-v2 2.2, M11, M12; docs/BOUNDARY.md, "Reading ahead" and
 * "Pull sessions").
 *
 * <p>{@link org.rupicard.boot.pull.Ahead} performs an iterator's operations early and delivers
 * each outcome (an element, the end, or a Throwable, with what was printed meanwhile) at the
 * operation's own position. {@link org.rupicard.boot.pull.Shipment} carries elements to Rust with
 * the positions up to which their side effects may be committed. {@link
 * org.rupicard.boot.pull.Pull} runs an HTSJDK chain that asks Picard's filters for verdicts. {@link
 * org.rupicard.boot.pull.Rows} delivers the elements of a plain loop, and {@link
 * org.rupicard.boot.pull.Slots} names them until the next batch. Service families use these
 * classes; none of them is an operation by itself.
 */
package org.rupicard.boot.pull;
