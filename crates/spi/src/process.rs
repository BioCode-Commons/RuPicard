//! Family 9. The caller controls the order of copying a script, running
//! Rscript and deleting the script. Each operation can fail independently.
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::wire::JavaString;

pub const SERVICE: u8 = 9;

pub fn resource<T: Transport>(
    ch: &mut Channel<T>,
    name: &str,
) -> Result<Option<JavaString>, Fault> {
    ch.req().str(name)?;
    let mut r = ch.call_ok(SERVICE, 0, 0)?;
    let path = r.java_opt()?;
    r.end()?;
    Ok(path)
}

pub fn execute<T: Transport>(ch: &mut Channel<T>, command: &[JavaString]) -> Result<i32, Fault> {
    let w = ch.req();
    w.count(command.len())?;
    for arg in command {
        w.java(arg)?;
    }
    let mut r = ch.call_ok(SERVICE, 1, 0)?;
    let status = r.i32()?;
    r.end()?;
    Ok(status)
}

pub fn delete<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<(), Fault> {
    ch.req().java(path)?;
    Ok(ch.call_ok(SERVICE, 2, 0)?.end()?)
}
