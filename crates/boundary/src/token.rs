//! Exception tokens (docs/BOUNDARY.md, "Tokens").
//!
//! A Java Throwable met inside an operation stays in Java; Rust receives a
//! token: its id, its context (the index of the failing effect when a replay
//! stopped), and the cause chain as class, message and `toString()` per
//! level. Rust raises it at the stock position. It can catch it (and release
//! it), or end the command by rethrowing the very same object from
//! `Boot.main`.

use crate::wire::{JavaString, Reader, WireError};

/// What a Throwable says when it is asked for a text: its class may compute the
/// text, and that may raise.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Said<T> {
    Text(T),
    Raises,
}

/// One level of a cause chain.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Level {
    class: JavaString,
    message: Said<Option<JavaString>>,
    text: Said<JavaString>,
}

impl Level {
    /// Binary class name.
    pub fn class(&self) -> &JavaString {
        &self.class
    }

    /// `getMessage()`, None for null. If it raises, stock's code would raise
    /// where it asks; Rust has no text to go on with, and the panic ends the
    /// command with exit 70.
    pub fn message(&self) -> Option<&JavaString> {
        match &self.message {
            Said::Text(m) => m.as_ref(),
            Said::Raises => panic!("getMessage() of a {} raises", self.class),
        }
    }

    /// `toString()`. If it raises: as for [`Level::message`].
    pub fn text(&self) -> &JavaString {
        match &self.text {
            Said::Text(t) => t,
            Said::Raises => panic!("toString() of a {} raises", self.class),
        }
    }
}

/// How the chain that Rust got ends. Only [`ChainEnd::Complete`] says that the
/// last level has no cause.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChainEnd {
    /// `getCause()` of the last level is null.
    Complete,
    /// There are more than [`MAX_CHAIN`] levels.
    TooLong,
    /// The cause of the last level is one of the levels.
    Cycle,
    /// `getCause()` of the last level raises.
    CauseRaises,
}

/// A Java Throwable held in Java.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Token {
    /// The token (never 0, and never used again in a JVM).
    pub id: i64,
    /// The failing effect's index, when the Throwable came from a replay.
    pub context: Option<u32>,
    /// The Throwable itself.
    own: Level,
    /// Its causes.
    causes: Vec<Level>,
    end: ChainEnd,
}

/// The longest chain Java ships.
pub const MAX_CHAIN: usize = 64;

impl Token {
    /// Decodes an EXCEPTION payload: i32 context (-1 none), i64 token, u8 how
    /// the chain ends, i32 its length (at least 1), then per level the class,
    /// the message and the toString, the last two each as u8 1 if it raises, or
    /// u8 0 and the string.
    pub fn read(r: &mut Reader<'_>) -> Result<Token, WireError> {
        let context = r.i32()?;
        let context = if context == -1 {
            None
        } else {
            Some(
                u32::try_from(context)
                    .map_err(|_| WireError(format!("token context {context}")))?,
            )
        };
        let id = r.i64()?;
        if id < 1 {
            return Err(WireError(format!("token id {id}")));
        }
        let end = match r.u8()? {
            0 => ChainEnd::Complete,
            1 => ChainEnd::TooLong,
            2 => ChainEnd::Cycle,
            3 => ChainEnd::CauseRaises,
            e => return Err(WireError(format!("the end {e} of a cause chain"))),
        };
        let n = r.count(6)?;
        if n == 0 || n > MAX_CHAIN {
            return Err(WireError(format!("cause chain of {n} levels")));
        }
        let own = level(r)?;
        let causes = (1..n).map(|_| level(r)).collect::<Result<_, _>>()?;
        r.end()?;
        Ok(Token {
            id,
            context,
            own,
            causes,
            end,
        })
    }

    /// The Throwable's own class.
    pub fn class(&self) -> &JavaString {
        &self.own.class
    }

    /// `getMessage()`: see [`Level::message`].
    pub fn message(&self) -> Option<&JavaString> {
        self.own.message()
    }

    /// `toString()`: see [`Level::text`].
    pub fn text(&self) -> &JavaString {
        self.own.text()
    }

    /// The causes that Java shipped, outermost first, and how the chain ends.
    /// Whoever decides something by a cause that is not there has to look at
    /// the second value: only a complete chain has no more causes.
    pub fn causes(&self) -> (&[Level], ChainEnd) {
        (&self.causes, self.end)
    }

    /// True when the Throwable's own class has this binary name (exact
    /// class; use the runtime service for `instanceof`).
    pub fn is_class(&self, name: &str) -> bool {
        self.class().eq_str(name)
    }

    /// For a message of ours: the `toString()`, or the class if that raises.
    pub fn describe(&self) -> String {
        match &self.own.text {
            Said::Text(t) => t.to_string_lossy(),
            Said::Raises => format!("{} (its toString() raises)", self.own.class),
        }
    }
}

fn level(r: &mut Reader<'_>) -> Result<Level, WireError> {
    let class = r.java()?;
    let message = if r.bool()? {
        Said::Raises
    } else {
        Said::Text(r.java_opt()?)
    };
    let text = if r.bool()? {
        Said::Raises
    } else {
        Said::Text(r.java()?)
    };
    Ok(Level {
        class,
        message,
        text,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::wire::Writer;

    /// Class, message and toString of a level; None where it raises.
    type Row<'a> = (&'a str, Option<Option<&'a str>>, Option<&'a str>);

    fn payload(ctx: i32, id: i64, end: u8, levels: &[Row<'_>]) -> Vec<u8> {
        let mut w = Writer::new();
        w.i32(ctx).i64(id).u8(end).i32(levels.len() as i32);
        for (c, m, t) in levels {
            w.str(c).unwrap().bool(m.is_none());
            if let Some(m) = m {
                w.str_opt(*m).unwrap();
            }
            w.bool(t.is_none());
            if let Some(t) = t {
                w.str(t).unwrap();
            }
        }
        w.take()
    }

    fn read(b: &[u8]) -> Result<Token, WireError> {
        Token::read(&mut Reader::new(b))
    }

    const A: Row<'static> = ("a", Some(None), Some("a"));
    const SILENT: Row<'static> = ("b.Silent", None, None);

    #[test]
    fn decodes_a_chain() {
        let outer = (
            "java.lang.RuntimeException",
            Some(Some("outer")),
            Some("java.lang.RuntimeException: outer"),
        );
        let io = ("java.io.IOException", Some(None), Some("x"));
        let t = read(&payload(3, 7, 0, &[outer, io])).unwrap();
        assert_eq!((t.id, t.context), (7, Some(3)));
        assert!(t.is_class("java.lang.RuntimeException"));
        assert_eq!(t.message().unwrap().to_string_lossy(), "outer");
        assert_eq!(
            t.text().to_string_lossy(),
            "java.lang.RuntimeException: outer"
        );
        let (causes, end) = t.causes();
        assert_eq!((causes.len(), end), (1, ChainEnd::Complete));
        assert!(causes[0].class().eq_str("java.io.IOException"));
        assert_eq!(causes[0].message(), None);
    }

    #[test]
    fn a_chain_says_why_it_ends() {
        for (b, want) in [
            (0, ChainEnd::Complete),
            (1, ChainEnd::TooLong),
            (2, ChainEnd::Cycle),
            (3, ChainEnd::CauseRaises),
        ] {
            assert_eq!(
                read(&payload(-1, 1, b, &[A])).unwrap().causes(),
                (&[][..], want)
            );
        }
        assert!(read(&payload(-1, 1, 4, &[A])).is_err());
    }

    #[test]
    fn a_throwable_without_texts_can_be_raised() {
        let t = read(&payload(-1, 9, 0, &[SILENT])).unwrap();
        assert!(t.is_class("b.Silent"));
        assert_eq!(
            crate::channel::Fault::Thrown(t).to_string(),
            "Java exception b.Silent (its toString() raises)"
        );
    }

    #[test]
    #[should_panic(expected = "getMessage() of a b.Silent raises")]
    fn a_message_that_raises_is_refused() {
        let _ = read(&payload(-1, 9, 0, &[SILENT])).unwrap().message();
    }

    #[test]
    #[should_panic(expected = "toString() of a b.Silent raises")]
    fn a_text_that_raises_is_refused() {
        let _ = read(&payload(-1, 9, 0, &[SILENT])).unwrap().text();
    }

    #[test]
    fn refuses_bad_tokens() {
        assert!(read(&payload(-1, 1, 0, &[A; MAX_CHAIN])).is_ok());
        assert!(read(&payload(-1, 1, 0, &[A; MAX_CHAIN + 1])).is_err());
        assert!(read(&payload(-1, 1, 0, &[])).is_err());
        assert!(read(&payload(-1, 0, 0, &[A])).is_err());
        assert!(read(&payload(-5, 1, 0, &[A])).is_err());
        let mut b = payload(-1, 1, 0, &[A]);
        b.push(0);
        assert!(read(&b).is_err());
    }
}
