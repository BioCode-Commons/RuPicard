//! Numeric and text rows shared by the WGS, duplication and BAF metrics.
//! Based on the private SinglePassSamProgram sink. These tools also need
//! nullable fields, non-finite numbers, and histograms after bean rows.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};

use rupicard_boundary::batch::{self, Caps};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::throwable;

pub(crate) fn caps<T: Transport>(ch: &mut Channel<T>) -> Result<Caps, Fault> {
    let setting = std::env::var_os(batch::ENV);
    let request = batch::requested(&setting.as_deref().into_iter().collect::<Vec<_>>())
        .map_err(Fault::Internal)?;
    Ok(batch::caps(request, runtime::memory(ch)?.max as u64))
}

pub(crate) struct Metrics<'a, T: Transport> {
    ch: &'a mut Channel<T>,
    out: BufWriter<File>,
    pattern: String,
    args: Vec<Value>,
    decimals: BTreeMap<u64, JavaString>,
}

fn write_error(error: std::io::Error) -> Fault {
    // There is no service to replay a write failure on this open descriptor.
    Fault::Internal(format!("writing open metrics file: {error}"))
}

impl<'a, T: Transport> Metrics<'a, T> {
    pub(crate) fn open(clp: &'a mut Clp<'_, T>, path: &JavaString) -> Result<Self, Fault> {
        let file = match File::create(path.to_string_lossy()) {
            Ok(file) => file,
            Err(err) => {
                // Only a failed open goes to FileWriter for the JVM's cause.
                match bytes::write_text(clp.ch, bytes::Write::FileWriter, path, &[]) {
                    Err(Fault::Thrown(ioe))
                        if runtime::token_instanceof(clp.ch, ioe.id, "java.io.IOException")? =>
                    {
                        let mut msg = JavaString::of("Could not write metrics to file: ");
                        msg.0.extend(runtime::file_absolute_path(clp.ch, path)?.0);
                        return Err(throwable(
                            clp.ch,
                            "htsjdk.samtools.SAMException",
                            Some(&msg),
                            Some(&ioe),
                        ));
                    }
                    Err(other) => return Err(other),
                    Ok(()) => {
                        return Err(Fault::Internal(format!("metrics open changed after {err}")));
                    }
                }
            }
        };
        let mut out = BufWriter::new(file);
        for header in clp.default_headers() {
            writeln!(
                out,
                "## htsjdk.samtools.metrics.StringHeader\n# {}",
                header.to_string_lossy()
            )
            .map_err(write_error)?;
        }
        writeln!(out).map_err(write_error)?;
        Ok(Self {
            ch: clp.ch,
            out,
            pattern: String::new(),
            args: vec![],
            decimals: BTreeMap::new(),
        })
    }

    pub(crate) fn bean(&mut self, class: &str, columns: &str) -> Result<(), Fault> {
        writeln!(self.out, "## METRICS CLASS\t{class}\n{columns}").map_err(write_error)
    }

    // HTSJDK FormatUtil uses '?' for NaN and infinity, and HALF_DOWN
    // at six places. At a binary-exact tie 128*abs(x) is an odd integer.
    fn decimal(&mut self, bits: u64) -> Result<JavaString, Fault> {
        if let Some(s) = self.decimals.get(&bits) {
            return Ok(s.clone());
        }
        let mut x = f64::from_bits(bits);
        if !x.is_finite() {
            return Ok(JavaString::of(if x.is_infinite() && x.is_sign_negative() {
                "-?"
            } else {
                "?"
            }));
        }
        if (x.abs() * 128.0) % 2.0 == 1.0 {
            x = x.abs().next_down().copysign(x);
        }
        let s = runtime::decimal_format(self.ch, "0.######", x)?;
        self.decimals.insert(bits, s.clone());
        Ok(s)
    }

    pub(crate) fn row(&mut self, values: impl IntoIterator<Item = Value>) -> Result<(), Fault> {
        for (i, value) in values.into_iter().enumerate() {
            if i != 0 {
                self.pattern.push('\t');
            }
            let arg = match value {
                Value::Null => continue,
                Value::Double(bits) => Value::Str(self.decimal(bits)?),
                other => other,
            };
            self.pattern.push_str(if matches!(arg, Value::Str(_)) {
                "%s"
            } else {
                "%d"
            });
            self.args.push(arg);
        }
        self.pattern.push('\n');
        if self.args.len() >= 512 {
            self.flush_rows()?;
        }
        Ok(())
    }

    fn flush_rows(&mut self) -> Result<(), Fault> {
        if !self.pattern.is_empty() {
            let text = runtime::format(self.ch, &self.pattern, &self.args)?;
            self.out
                .write_all(text.to_string_lossy().as_bytes())
                .map_err(write_error)?;
            self.pattern.clear();
            self.args.clear();
        }
        Ok(())
    }

    pub(crate) fn histogram(&mut self, labels: &str) -> Result<(), Fault> {
        self.typed_histogram("java.lang.Integer", labels)
    }

    pub(crate) fn typed_histogram(&mut self, class: &str, labels: &str) -> Result<(), Fault> {
        self.flush_rows()?;
        writeln!(self.out, "\n## HISTOGRAM\t{class}\n{labels}").map_err(write_error)
    }

    pub(crate) fn finish(mut self, histogram: bool) -> Result<(), Fault> {
        self.flush_rows()?;
        self.out
            .write_all(if histogram { b"\n" } else { b"\n\n" })
            .map_err(write_error)?;
        self.out.flush().map_err(write_error)
    }
}
