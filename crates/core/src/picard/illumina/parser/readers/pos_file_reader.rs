//! Native implementation of picard.illumina.parser.readers.PosFileReader.
use super::abstract_illumina_position_file_reader::{
    AbstractIlluminaPositionFileReader, PositionInfo, PositionReader,
};
use crate::helpers::exceptions::{self, Outcome};
use crate::picard::util::{
    abstract_input_parser::InputParser, basic_input_parser::BasicInputParser,
};
use rupicard_jdk::java::lang::{double::parseFloat, j_str::JStr, throwable::JavaException};
use std::path::Path;

const NUMBER_FORMAT: &str = "java.lang.NumberFormatException";

pub struct PosFileReader {
    base: AbstractIlluminaPositionFileReader,
    parser: BasicInputParser,
}

impl PosFileReader {
    pub fn new(file: impl AsRef<Path>) -> Outcome<Self> {
        let base = AbstractIlluminaPositionFileReader::new(&file)?;
        let parser = BasicInputParser::files(true, &[file.as_ref().to_string_lossy().into_owned()])
            .map_err(|error| error.exception())?;
        Ok(Self { base, parser })
    }

    pub fn close(&mut self) {
        self.parser.close();
    }
}

impl PositionReader for PosFileReader {
    fn unsafe_next_info(&mut self) -> Outcome<PositionInfo> {
        let row = self
            .parser
            .next_fields()
            .map_err(|error| error.exception())?;
        if row.len() != 2 {
            return Err(exceptions::picard_error(format!(
                "Pos file number of values != 2, found ({}){}",
                row.len(),
                self.make_exception_msg()
            ))
            .into());
        }
        let bad = |cause: JavaException| {
            let message = format!("Bad x or y value in {}", self.make_exception_msg());
            exceptions::caused(exceptions::picard_error(message), cause)
        };
        let coord = |field: &Option<String>| {
            let value = field.as_deref().map(JStr::from);
            parseFloat(value.as_ref()).map_err(|error| match error.class {
                NUMBER_FORMAT => bad(error),
                _ => error.into(),
            })
        };
        let x = coord(&row[0])?;
        let y = coord(&row[1])?;
        if x < 0.0 || y < 0.0 {
            return Err(bad(exceptions::error(
                NUMBER_FORMAT,
                "X and Y pos values cannot be negative!",
            )));
        }
        Ok(PositionInfo::new(
            x,
            y,
            self.base.get_lane(),
            self.base.get_tile(),
        )?)
    }

    fn make_exception_msg(&self) -> String {
        format!(
            "pos file( {} ) on line number( {} ) with current line = {}",
            self.parser.getFileName(),
            self.parser.getCurrentLineNumber(),
            self.parser.getCurrentLine().unwrap_or("null")
        )
    }

    fn has_next(&mut self) -> Outcome<bool> {
        self.parser.has_next().map_err(|error| error.exception())
    }
}

#[cfg(test)]
mod tests {
    use super::{JStr, PosFileReader, PositionReader, parseFloat};

    #[test]
    fn errors_have_their_causes() {
        let folder = std::env::temp_dir().join(format!("positions-{}", std::process::id()));
        std::fs::create_dir(&folder).unwrap();
        let path = folder.join("s_1_1101_pos.txt");
        let number = "java.lang.NumberFormatException: ";
        for (line, cause) in [
            ("5\tabc", "For input string: \"abc\""),
            ("1..2 3", "multiple points"),
            ("5\t-1", "X and Y pos values cannot be negative!"),
        ] {
            std::fs::write(&path, format!("1.5 2\n{line}\n")).unwrap();
            let mut reader = PosFileReader::new(&path).unwrap();
            assert_eq!(reader.next().unwrap().x_qseq_coord, 1015);
            let error = reader.next().unwrap_err();
            assert_eq!(error.class(), "picard.PicardException");
            let message = error.getMessage().unwrap().to_string();
            assert!(
                message.starts_with("Bad x or y value in pos file( "),
                "{message}"
            );
            let found = error.getCause().unwrap().toString().to_string();
            assert_eq!(found, format!("{number}{cause}"));
        }
        for (text, class, cause) in [
            (
                "1 2\n1 2 3\n",
                "picard.PicardException",
                Some("java.lang.ArrayIndexOutOfBoundsException"),
            ),
            ("1 2\n17\n", "java.lang.NullPointerException", None),
        ] {
            std::fs::write(&path, text).unwrap();
            let mut reader = PosFileReader::new(&path).unwrap();
            // The parser reads a row ahead.
            let error = reader.next().err();
            let error = error.unwrap_or_else(|| reader.next().unwrap_err());
            assert_eq!(error.class(), class);
            assert_eq!(error.getCause().map(|cause| cause.class()), cause);
        }
        std::fs::remove_dir_all(folder).unwrap();
    }

    #[test]
    fn java_float_literal_boundaries() {
        for (token, bits) in [
            ("-0.0F", 0x8000_0000),
            ("+0X.8P1d", 0x3f80_0000),
            ("0x1.000001p0", 0x3f80_0000),
            ("0x1.00000100000000000000000000001p0", 0x3f80_0001),
            ("0x1.000003p0", 0x3f80_0002),
            ("0x1p-150", 0),
            ("0x1.000000000001p-150", 1),
            ("0x01p+999999999999999999999999999", 0x7f80_0000),
            ("-NaN", 0x7fc0_0000),
            ("0x0p9999", 0),
            ("1.000000059604644775390626D", 0x3f80_0001),
        ] {
            let value = parseFloat(&JStr::from(token)).unwrap();
            assert_eq!(value.to_bits(), bits, "{token}");
        }
        for token in [
            "inf",
            "NaNF",
            "-nan",
            "0xf",
            "1_0",
            "0x.p1",
            "0x1p",
            "--5",
            "0x1p-+4",
            "InfinityD",
        ] {
            assert!(parseFloat(&JStr::from(token)).is_err(), "{token}");
        }
    }
}
