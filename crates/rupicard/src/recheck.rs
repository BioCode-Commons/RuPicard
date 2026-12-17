//! The second look at an invocation (PLAN-v2 2.4, item 3; L78). The launcher
//! admits a command by its tokens, before any JVM starts. Here, in the JVM,
//! the same rule has to admit it again, and what Barclay made of the tokens
//! has to be what the rule was asked about. Any difference is an internal
//! error (exit 70): no file was opened and no directory made.
//!
//! 1. [`Recheck::load`], before the tool object exists: the routing table is
//!    the one the launcher read (its sha256), it has the rule, the weak grammar
//!    recognises the tokens, and [`routing::rule_mismatch`] admits them.
//! 2. Before and after `parseArguments`: every argument that was given holds
//!    the value of its token (a collection: its default values, then one value
//!    for each token), and every other argument is what it was.
//!
//! The files themselves are the preflight's part, and aren't looked at twice.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_core::picard::cmdline::command_line_program::ParseCheck;
use rupicard_spi::arguments::{self, Handle, Held, Parsed};
use rupicard_spi::runtime::{self, Number};

use crate::argschema;
use crate::launch::{LoadContext, Tables};
use crate::routing::{self, Arg, Context, Invocation, NameDef, Table};
use crate::sha256;

/// The properties that only the launcher sets; they aren't the user's options.
const OWN_PROPERTIES: &str = "-Drupicard.";

/// The rule that admitted the command, with the tokens it admitted.
#[derive(Debug)]
pub struct Recheck {
    rule: String,
    names: Vec<NameDef>,
    given: Vec<Arg>,
    before: Vec<Parsed>,
}

impl Recheck {
    /// Looks the rule up again and asks it about the invocation. `route` is
    /// `rupicard.route`: the rule's id, a colon, and the table's sha256.
    pub fn load(
        route: Option<&str>,
        tool: &str,
        registry: &[&str],
        tables: &dyn Tables,
        context: &LoadContext<'_>,
        inv: &Invocation<'_>,
    ) -> Result<Recheck, String> {
        let (id, sha) = route
            .and_then(|r| r.rsplit_once(':'))
            .ok_or_else(|| format!("{tool}: no routing rule admitted this command"))?;
        let at = |m: String| format!("routing/{tool}.toml, rule {id}: {m}");
        let bytes = tables
            .read(tool)?
            .ok_or_else(|| at("the table is gone".into()))?;
        let found = sha256::hex_of(&bytes);
        if found != sha {
            return Err(at(format!(
                "the table's sha256 is {found}, but the launcher read {sha}"
            )));
        }
        let loaded = context()?;
        let table = routing::parse_table(
            &bytes,
            tool,
            &Context {
                registry,
                schema: &loaded.schema,
                io: &loaded.io,
                approvals: &loaded.approvals,
            },
        )
        .map_err(&at)?;
        Recheck::admit(&table, id, inv).map_err(at)
    }

    fn admit(table: &Table, id: &str, inv: &Invocation<'_>) -> Result<Recheck, String> {
        let rule = table
            .rules
            .iter()
            .find(|r| r.id == id)
            .ok_or("the table has no such rule")?;
        let options: Vec<_> = inv
            .jvm
            .iter()
            .filter(|o| !o.to_string_lossy().starts_with(OWN_PROPERTIES))
            .cloned()
            .collect();
        let jvm = routing::classify_jvm_options(&options)?;
        let (syntax, given) = routing::weak_grammar(inv.args, &table.names)?;
        if let Some(why) = routing::rule_mismatch(rule, &jvm, syntax, &given, inv) {
            return Err(why);
        }
        crate::preflight::modes(table, &given)?;
        Ok(Recheck {
            rule: rule.id.clone(),
            names: table.names.clone(),
            given,
            before: Vec::new(),
        })
    }

    fn differs(&self, name: &str, why: &str) -> Fault {
        Fault::Internal(format!("routing rule {}: {name}: {why}", self.rule))
    }

    /// The value that Barclay makes of a token of this argument.
    fn value<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        def: &NameDef,
        text: &str,
    ) -> Result<Value, Fault> {
        let token = JavaString::of(text);
        let number = match def.java_type.as_str() {
            "java.lang.String" => return Ok(Value::Str(token)),
            // new Boolean(text): anything but "true" is false
            "java.lang.Boolean" => return Ok(Value::Bool(text.eq_ignore_ascii_case("true"))),
            "java.io.File" => return Ok(Value::File(runtime::file_path(ch, &token)?)),
            "java.lang.Integer" => Number::Integer,
            "java.lang.Long" => Number::Long,
            "java.lang.Float" => Number::Float,
            "java.lang.Double" => Number::Double,
            t if argschema::is_path_type(t) => {
                return Ok(Value::HtsPath {
                    class: JavaString::of(t),
                    raw: token,
                });
            }
            t => {
                return Ok(Value::Enum {
                    class: JavaString::of(t),
                    name: token,
                });
            }
        };
        runtime::parse_number(ch, number, &token).map_err(|e| match e {
            Fault::Thrown(_) => {
                self.differs(&def.canonical, &format!("Java reads no number in {text:?}"))
            }
            e => e,
        })
    }

    /// One argument, before and after the parser ran.
    fn compare<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        was: &Parsed,
        is: &Parsed,
    ) -> Result<(), Fault> {
        let name = is.name.to_string_lossy();
        let given: Vec<&Arg> = self.given.iter().filter(|a| a.name == name).collect();
        if is.set != !given.is_empty() {
            return Err(self.differs(
                &name,
                if is.set {
                    "Barclay set it, but the command line doesn't"
                } else {
                    "the command line sets it, but Barclay didn't"
                },
            ));
        }
        if given.is_empty() {
            return if is.held == was.held {
                Ok(())
            } else {
                Err(self.differs(
                    &name,
                    "its value changed, but the command line doesn't set it",
                ))
            };
        }
        let Some(def) = self.names.iter().find(|d| d.canonical == name) else {
            return Err(self.differs(&name, "the table doesn't name it"));
        };
        let mut tokens = Vec::with_capacity(given.len());
        for a in &given {
            tokens.push(self.value(ch, def, &a.value)?);
        }
        let same = match (&was.held, &is.held, def.collection) {
            (_, Held::Scalar(v), false) => tokens == [v.clone()],
            (Held::List(d), Held::List(v), true) => {
                tokens.splice(0..0, d.iter().cloned());
                tokens == *v
            }
            (Held::Collection(d), Held::Collection(v), true) => {
                tokens.splice(0..0, d.iter().cloned());
                tokens.iter().all(|t| v.contains(t)) && v.iter().all(|t| tokens.contains(t))
            }
            _ => false,
        };
        if same {
            return Ok(());
        }
        let texts: Vec<&str> = given.iter().map(|a| a.value.as_str()).collect();
        Err(self.differs(
            &name,
            &format!("Barclay's value isn't what the command line says ({texts:?})"),
        ))
    }
}

impl<T: Transport> ParseCheck<T> for Recheck {
    fn before(&mut self, ch: &mut Channel<T>, parser: Handle) -> Result<(), Fault> {
        self.before = arguments::parsed(ch, parser)?;
        Ok(())
    }

    fn after(&mut self, ch: &mut Channel<T>, parser: Handle) -> Result<(), Fault> {
        let after = arguments::parsed(ch, parser)?;
        for a in &self.given {
            if !after.iter().any(|p| p.name.eq_str(&a.name)) {
                return Err(self.differs(&a.name, "Barclay has no such argument"));
            }
        }
        if self.before.len() != after.len() {
            return Err(self.differs("the parser", "its arguments changed"));
        }
        for (was, is) in self.before.iter().zip(&after) {
            if was.name != is.name {
                return Err(self.differs("the parser", "its arguments changed"));
            }
            self.compare(ch, was, is)?;
        }
        Ok(())
    }
}
