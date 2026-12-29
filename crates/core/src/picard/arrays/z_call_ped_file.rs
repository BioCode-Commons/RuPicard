//! Port of picard.arrays.ZCallPedFile.
#![allow(non_snake_case)]

use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use std::{collections::HashMap, path::Path};

#[derive(Default, Debug)]
pub struct ZCallPedFile {
    calls: HashMap<String, String>,
}

impl ZCallPedFile {
    const OFFSET: i32 = 6;

    fn addAllele(&mut self, snp: &str, alleles: String) {
        self.calls.insert(snp.to_owned(), alleles);
    }

    pub fn getAlleles(&self, snp: &str) -> Option<&str> {
        self.calls.get(snp).map(String::as_str)
    }

    pub fn fromFile(ped_file: impl AsRef<Path>, map_file: impl AsRef<Path>) -> NativeResult<Self> {
        let ped_file = ped_file.as_ref();
        // Both File overloads use FileInputStream even for a .gz filename.
        if IOUtil::slurpLinesFile(ped_file)?.len() > 1 {
            return Err(exceptions::error(
                "picard.PicardException",
                "Only single-sample .ped files are supported.",
            )
            .into());
        }
        let contents = IOUtil::slurpFile(ped_file)?;
        let fields = split(&contents, false);
        let lines = IOUtil::slurpLinesFile(map_file)?;
        let mut calls = Self::default();
        for (i, line) in lines.iter().enumerate() {
            let index = (i as i32).wrapping_mul(2).wrapping_add(Self::OFFSET);
            let mut pair = String::with_capacity(2);
            for n in [index, index.wrapping_add(1)] {
                let allele = at(&fields, n)?;
                if allele.encode_utf16().count() != 1 {
                    return Err(exceptions::error(
                        "picard.PicardException",
                        "Malformed file: each allele should be a single character.",
                    )
                    .into());
                }
                pair.push_str(allele);
            }
            calls.addAllele(at(&split(line, false), 1)?, pair);
        }
        Ok(calls)
    }
}

// String.split("\\s") matches *one* ASCII whitespace character. Adjacent
// delimiters produce empty fields, and a zero limit discards trailing empties.
pub(super) fn split(text: &str, tabs_only: bool) -> Vec<&str> {
    let mut fields = text
        .split(|c| c == '\t' || (!tabs_only && matches!(c, ' ' | '\n'..='\r')))
        .collect::<Vec<_>>();
    if !text.is_empty() {
        while fields.last() == Some(&"") {
            fields.pop();
        }
    }
    fields
}

pub(super) fn at<'a>(fields: &[&'a str], index: i32) -> NativeResult<&'a str> {
    fields.get(index as usize).copied().ok_or_else(|| {
        exceptions::error(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {index} out of bounds for length {}", fields.len()),
        )
        .into()
    })
}
