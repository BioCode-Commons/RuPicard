//! Helper H-DISCOVER (owner: S0C). Donor: `picard/cmdline/PicardCommandLine.java`.
//! Members: extractCommandLineProgram.
//! Consumers: S0C,X-FRONT.
//!
//! The known-tool path of `extractCommandLineProgram`: the class scan stock
//! runs before every tool (in Java, with Barclay's ClassFinder), the
//! simple-name map and its checks, the lookup, and the tool's construction.
//! The listing, the suggestions and the coloured usage stay stock until
//! X-FRONT.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Filter, Found, Handle};
use rupicard_spi::runtime::{self, Join};

use crate::picard::cmdline::command_line_program::{self, ToolClass};
use crate::picard::picard_exception::{throwable, throwable_from};

const PICARD_COMMAND_LINE: &str = "picard.cmdline.PicardCommandLine";
/// `PicardCommandLine.getPackageList()`.
const PACKAGES: [&str; 1] = ["picard"];
const RUNTIME_EXCEPTION: &str = "java.lang.RuntimeException";

/// What the scan's classes make of the simple-name map.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Programs {
    /// The programs, by simple name (in scan order).
    Map(Vec<ToolClass>),
    /// Two programs have this simple name.
    Collision(JavaString),
    /// The simple names of classes without the annotation.
    Missing(Vec<JavaString>),
}

/// The consumer of `processAllCommandLinePrograms` and the check after it: a
/// collision throws at once, the missing annotations after the whole scan.
pub fn programs(found: &[Found]) -> Programs {
    let mut map: Vec<ToolClass> = Vec::new();
    let mut missing = Vec::new();
    for f in found {
        match f.filter {
            Filter::Passed {
                annotated: false, ..
            } => missing.push(f.simple_name.clone()),
            Filter::Passed {
                omit_from_command_line: false,
                ..
            } => {
                if map.iter().any(|t| t.simple_name == f.simple_name) {
                    return Programs::Collision(f.simple_name.clone());
                }
                map.push(ToolClass {
                    name: f.name.clone(),
                    simple_name: f.simple_name.clone(),
                });
            }
            _ => {}
        }
    }
    if missing.is_empty() {
        return Programs::Map(map);
    }
    Programs::Missing(missing)
}

/// `new RuntimeException(text + names)`.
fn failure<T: Transport>(ch: &mut Channel<T>, text: &str, names: &JavaString) -> Fault {
    let mut m = JavaString::of(text).0;
    m.extend_from_slice(names.units());
    throwable(ch, RUNTIME_EXCEPTION, Some(&JavaString(m)), None)
}

/// `extractCommandLineProgram(args, packageList, commandLineName)` for a
/// tool that exists: its class and the new tool object. None when stock
/// would print its listing (no such tool), which the native route does not
/// reach.
pub fn extract_command_line_program<T: Transport>(
    ch: &mut Channel<T>,
    tool: &JavaString,
) -> Result<Option<(ToolClass, Handle)>, Fault> {
    let found = arguments::discover(
        ch,
        Some(PICARD_COMMAND_LINE),
        &PACKAGES,
        command_line_program::CLASS,
    )?;
    let map = match programs(&found) {
        Programs::Map(m) => m,
        Programs::Collision(name) => {
            return Err(failure(ch, "Simple class name collision: ", &name));
        }
        Programs::Missing(names) => {
            let names = runtime::join(ch, Join::Collectors, &names, ", ")?;
            let m = "The following classes are missing the required CommandLineProgramProperties annotation: ";
            return Err(failure(ch, m, &names));
        }
    };
    let Some(class) = map.into_iter().find(|t| t.simple_name == *tool) else {
        return Ok(None);
    };
    let name = class
        .name
        .to_string_exact()
        .ok_or_else(|| Fault::Internal("the tool class name has a lone surrogate".to_string()))?;
    match arguments::new_object(ch, &name) {
        Ok(h) => Ok(Some((class, h))),
        // catch (InstantiationException | IllegalAccessException
        //        | InvocationTargetException | NoSuchMethodException e)
        //     throw new RuntimeException(e);
        Err(Fault::Thrown(t))
            if runtime::token_instanceof(ch, t.id, "java.lang.ReflectiveOperationException")? =>
        {
            Err(throwable_from(ch, RUNTIME_EXCEPTION, &t))
        }
        Err(f) => Err(f),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn found(name: &str, filter: Filter) -> Found {
        Found {
            name: JavaString::of(name),
            simple_name: JavaString::of(name.rsplit('.').next().unwrap()),
            filter,
        }
    }

    const OK: Filter = Filter::Passed {
        annotated: true,
        omit_from_command_line: false,
    };
    const MISSING: Filter = Filter::Passed {
        annotated: false,
        omit_from_command_line: false,
    };
    const OMITTED: Filter = Filter::Passed {
        annotated: true,
        omit_from_command_line: true,
    };

    #[test]
    fn map_collision_and_missing_annotations() {
        let p = programs(&[
            found("picard.a.One", OK),
            found("picard.a.Base", Filter::Abstract),
            found("picard.a.Hidden", OMITTED),
            found("picard.b.Hidden", OK),
        ]);
        let Programs::Map(m) = p else { panic!("{p:?}") };
        let names: Vec<String> = m.iter().map(|t| t.name.to_string_lossy()).collect();
        assert_eq!(names, ["picard.a.One", "picard.b.Hidden"]);
        // a collision throws before the missing annotations are reported
        assert_eq!(
            programs(&[
                found("picard.a.X", MISSING),
                found("picard.a.One", OK),
                found("picard.b.One", OK),
            ]),
            Programs::Collision(JavaString::of("One"))
        );
        assert_eq!(
            programs(&[
                found("a.X", MISSING),
                found("a.One", OK),
                found("a.Y", MISSING)
            ]),
            Programs::Missing(vec![JavaString::of("X"), JavaString::of("Y")])
        );
    }
}
