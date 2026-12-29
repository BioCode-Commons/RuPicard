//! Port of picard.arrays.illumina.IlluminaAdpcFileWriter.
#![allow(non_snake_case)]

use super::illumina_genotype::IlluminaGenotype;
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use std::{
    borrow::Borrow,
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

const HEADER: &[u8; 16] = b"1234567890123456";

#[derive(Debug)]
pub struct IlluminaAdpcFileWriter {
    output: Option<BufWriter<File>>,
}

impl IlluminaAdpcFileWriter {
    pub fn new(file: impl AsRef<Path>) -> NativeResult<Self> {
        let output = BufWriter::with_capacity(8192, File::create(file)?);
        let mut writer = Self {
            output: Some(output),
        };
        writer.writeHeaderData()?;
        Ok(writer)
    }

    fn stream(&mut self) -> NativeResult<&mut BufWriter<File>> {
        self.output
            .as_mut()
            .ok_or_else(|| exceptions::error("java.io.IOException", "Stream Closed").into())
    }

    fn writeHeaderData(&mut self) -> NativeResult<()> {
        self.stream()?.write_all(HEADER)?;
        Ok(())
    }

    pub fn writeAll(
        &mut self,
        records: impl IntoIterator<Item = impl Borrow<Record>>,
    ) -> NativeResult<()> {
        for record in records {
            self.write(record.borrow())?;
        }
        Ok(())
    }

    pub fn write(&mut self, record: &Record) -> NativeResult<()> {
        record.write(self.stream()?)
    }

    pub fn close(&mut self) -> NativeResult<()> {
        if let Some(mut output) = self.output.take() {
            output.flush()?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Record {
    pub aIntensity: i32,
    pub bIntensity: i32,
    pub aNormalizedIntensity: f32,
    pub bNormalizedIntensity: f32,
    pub gcScore: f32,
    pub genotype: Option<IlluminaGenotype>,
}

impl Record {
    pub fn new(
        a_intensity: i32,
        b_intensity: i32,
        a_normalized_intensity: Option<f32>,
        b_normalized_intensity: Option<f32>,
        gc_score: f32,
        genotype: impl Into<Option<IlluminaGenotype>>,
    ) -> Self {
        Self {
            aIntensity: a_intensity,
            bIntensity: b_intensity,
            aNormalizedIntensity: a_normalized_intensity.unwrap_or(f32::NAN),
            bNormalizedIntensity: b_normalized_intensity.unwrap_or(f32::NAN),
            gcScore: gc_score,
            genotype: genotype.into(),
        }
    }

    pub fn write(&self, output: &mut impl Write) -> NativeResult<()> {
        // Validate immediately before writing each field. An invalid second
        // intensity still leaves the first two bytes in the output stream.
        for value in [self.aIntensity, self.bIntensity] {
            let raw = u16::try_from(value).map_err(|_| {
                exceptions::error(
                    "picard.PicardException",
                    format!("Value {value} is out of range for a unsigned short"),
                )
            })?;
            output.write_all(&raw.to_le_bytes())?;
        }
        for value in [
            self.aNormalizedIntensity,
            self.bNormalizedIntensity,
            self.gcScore,
        ] {
            // InfiniumDataFile.floatToByteArray uses Float.floatToIntBits.
            let bits = if value.is_nan() {
                0x7fc0_0000
            } else {
                value.to_bits()
            };
            output.write_all(&bits.to_le_bytes())?;
        }
        let genotype = self.genotype.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot read field \"value\" because \"this.genotype\" is null",
            )
        })?;
        output.write_all(&genotype.value().to_le_bytes())?;
        Ok(())
    }
}
