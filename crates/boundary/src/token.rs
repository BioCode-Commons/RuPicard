//! Exception tokens (docs/BOUNDARY.md, "Tokens").
//!
//! A Java Throwable met inside an operation stays in Java; Rust receives a
//! token: its id, its context (the index of the failing effect when a replay
//! stopped), and the cause chain as class, message and `toString()` per
//! level. Rust raises it at the stock position. It can catch it (and release
//! it), or end the command by rethrowing the very same object from
//! `Boot.main`.

use crate::wire::{JavaString, Reader, WireError};

/// One level of a cause chain.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Level {
    /// Binary class name.
    pub class: JavaString,
    /// `getMessage()`, None for null.
    pub message: Option<JavaString>,
    /// `toString()`.
    pub to_string: JavaString,
}

/// A Java Throwable held in Java.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Token {
    /// The token (never 0, and never used again in a JVM).
    pub id: i64,
    /// The failing effect's index, when the Throwable came from a replay.
    pub context: Option<u32>,
    /// The cause chain, outermost first. It is cut at 64 levels, at a cycle, and
    /// before a level whose `getMessage()`, `toString()` or `getCause()` raises:
    /// empty if that is the Throwable itself.
    pub chain: Vec<Level>,
}

/// The longest chain Java ships.
pub const MAX_CHAIN: usize = 64;

impl Token {
    /// Decodes an EXCEPTION payload: i32 context (-1 none), i64 token, i32
    /// chain length, then per level class, message, toString.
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
        let n = r.count(15)?;
        if n > MAX_CHAIN {
            return Err(WireError(format!("cause chain of {n} levels")));
        }
        let mut chain = Vec::with_capacity(n);
        for _ in 0..n {
            chain.push(Level {
                class: r.java()?,
                message: r.java_opt()?,
                to_string: r.java()?,
            });
        }
        r.end()?;
        Ok(Token { id, context, chain })
    }

    /// The Throwable's own level. Without one its text can't be had: stock's
    /// code would raise here, so going on with another text would be wrong, and
    /// the panic ends the command with exit 70. Raising the token needs no text.
    fn own(&self) -> &Level {
        match self.chain.first() {
            Some(l) => l,
            None => panic!(
                "token {}: its Throwable raises when it is asked for its text",
                self.id
            ),
        }
    }

    /// The Throwable's own class.
    pub fn class(&self) -> &JavaString {
        &self.own().class
    }

    /// `getMessage()`, None for null.
    pub fn message(&self) -> Option<&JavaString> {
        self.own().message.as_ref()
    }

    /// `toString()`.
    pub fn text(&self) -> &JavaString {
        &self.own().to_string
    }

    /// True when the Throwable's own class has this binary name (exact
    /// class; use the runtime service for `instanceof`).
    pub fn is_class(&self, name: &str) -> bool {
        self.class().eq_str(name)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::wire::Writer;

    fn payload(ctx: i32, id: i64, levels: &[(&str, Option<&str>, &str)]) -> Vec<u8> {
        let mut w = Writer::new();
        w.i32(ctx).i64(id).i32(levels.len() as i32);
        for (c, m, t) in levels {
            w.str(c).unwrap().str_opt(*m).unwrap().str(t).unwrap();
        }
        w.take()
    }

    #[test]
    fn decodes_a_chain() {
        let b = payload(
            3,
            7,
            &[
                (
                    "java.lang.RuntimeException",
                    Some("outer"),
                    "java.lang.RuntimeException: outer",
                ),
                ("java.io.IOException", None, "java.io.IOException"),
            ],
        );
        let t = Token::read(&mut Reader::new(&b)).unwrap();
        assert_eq!(t.id, 7);
        assert_eq!(t.context, Some(3));
        assert!(t.is_class("java.lang.RuntimeException"));
        assert_eq!(t.chain[1].message, None);
    }

    /// Its Throwable raises when it is asked for its text.
    fn silent() -> Token {
        Token::read(&mut Reader::new(&payload(-1, 9, &[]))).unwrap()
    }

    #[test]
    fn a_token_without_texts_can_be_raised() {
        assert_eq!(silent().id, 9);
        let f = crate::channel::Fault::Thrown(silent());
        assert_eq!(f.to_string(), "Java exception (token 9, no text)");
    }

    #[test]
    #[should_panic(expected = "token 9: its Throwable raises when it is asked for its text")]
    fn the_text_of_a_token_without_texts_is_refused() {
        silent().message();
    }

    #[test]
    fn refuses_bad_tokens() {
        assert!(Token::read(&mut Reader::new(&payload(-1, 0, &[("a", None, "a")]))).is_err());
        let long = vec![("a", None, "a"); MAX_CHAIN + 1];
        assert!(Token::read(&mut Reader::new(&payload(-1, 1, &long))).is_err());
        assert!(Token::read(&mut Reader::new(&payload(-5, 1, &[("a", None, "a")]))).is_err());
        let mut b = payload(-1, 1, &[("a", None, "a")]);
        b.push(0);
        assert!(Token::read(&mut Reader::new(&b)).is_err());
    }
}
