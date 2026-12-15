//! Port of `picard/cmdline/CommandLineDefaults.java` (owner: S0C). Stock's
//! int and File readers are private and unused, so they have no port.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::runtime;

/// `getBooleanProperty(name, def)`: the property `picard.cmdline.<name>`,
/// with `Boolean.parseBoolean`.
fn boolean_property<T: Transport>(
    ch: &mut Channel<T>,
    name: &str,
    def: bool,
) -> Result<bool, Fault> {
    Ok(
        match runtime::property(ch, &format!("picard.cmdline.{name}"))? {
            None => def,
            Some(v) => v.to_string_lossy().eq_ignore_ascii_case("true"),
        },
    )
}

/// `COLOR_STATUS`: whether the front end colours its listing.
pub fn color_status<T: Transport>(ch: &mut Channel<T>) -> Result<bool, Fault> {
    boolean_property(ch, "color_status", true)
}
