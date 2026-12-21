//! Port of picard.pedigree.PedFile.
#![allow(non_snake_case)]

use super::sex::Sex;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::{IOUtil, Log};
use rupicard_jdk::java::lang::{double::parseDouble, integer::parseInt, j_str::JStr};
use std::{collections::BTreeMap, fmt, io::Write, path::Path};

/// The two Number classes Picard uses for PED phenotypes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Phenotype {
    Integer(i32),
    Double(f64),
}

impl fmt::Display for Phenotype {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Integer(n) => write!(f, "{n}"),
            Self::Double(value) => f.write_str(&rupicard_jdk::java::lang::double::toString(*value)),
        }
    }
}

#[derive(Clone, Debug)]
pub struct PedFile {
    is_tab_mode: bool,
    // TreeMap<String, ...> compares UTF-16 units, not Unicode scalars.
    people: BTreeMap<JStr, PedTrio>,
}

impl PedFile {
    pub const NO_PHENO: Phenotype = Phenotype::Integer(-9);
    pub const UNKNOWN_SEX: Sex = Sex::Unknown;

    pub fn new(is_tab_mode: bool) -> Self {
        Self {
            is_tab_mode,
            people: BTreeMap::new(),
        }
    }

    // Pattern.split with limit 0 preserves a leading empty field for a
    // positive-width match and discards all trailing empty fields. Java's
    // default \s includes vertical tab, but not Unicode space characters.
    fn split<'a>(&self, text: &'a str) -> Vec<&'a str> {
        if text.is_empty() {
            return vec![text];
        }
        let mut fields = Vec::new();
        let mut start = 0;
        for (i, b) in text.bytes().enumerate() {
            if b == b'\t' || (!self.is_tab_mode && matches!(b, b' ' | b'\n'..=b'\r')) {
                if self.is_tab_mode || i == 0 || start != i {
                    fields.push(&text[start..i]);
                }
                start = i + 1;
            }
        }
        fields.push(&text[start..]);
        while fields.last() == Some(&"") {
            fields.pop();
        }
        fields
    }

    pub fn add(&mut self, trio: PedTrio) {
        self.people.insert(JStr::from(trio.getIndividualId()), trio);
    }

    pub fn values(&self) -> impl DoubleEndedIterator<Item = &PedTrio> + ExactSizeIterator {
        self.people.values()
    }

    pub fn into_values(self) -> impl DoubleEndedIterator<Item = PedTrio> + ExactSizeIterator {
        self.people.into_values()
    }

    pub fn get(&self, individual: &str) -> Option<&PedTrio> {
        self.people.get(&JStr::from(individual))
    }

    pub fn len(&self) -> usize {
        self.people.len()
    }

    pub fn is_empty(&self) -> bool {
        self.people.is_empty()
    }

    pub fn write(&self, file: impl AsRef<Path>) -> NativeResult<()> {
        let file = file.as_ref();
        IOUtil::assertFileIsWritable(file).map_err(|e| format!("{}: {e}", e.className()))?;
        let mut out = IOUtil::openFileForBufferedWriting(file)
            .map_err(|e| format!("{}: {e}", e.className()))?;
        let error = |_: std::io::Error| {
            let path = std::path::absolute(file).unwrap_or_else(|_| file.to_owned());
            format!(
                "htsjdk.samtools.util.RuntimeIOException: IOException while writing to file {}",
                path.display()
            )
        };
        for trio in self.values() {
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}",
                trio.getFamilyId(),
                trio.getIndividualId(),
                trio.getPaternalId(),
                trio.getMaternalId(),
                trio.getSex().toCode(),
                trio.getPhenotype()
            )
            .map_err(error)?;
        }
        out.flush().map_err(error)?;
        out.get_mut().close().map_err(error)?;
        Ok(())
    }

    pub fn fromFile(file: impl AsRef<Path>, is_tab_mode: bool) -> NativeResult<Self> {
        let mut ped = Self::new(is_tab_mode);
        let file = file.as_ref();
        IOUtil::assertFileIsReadable(file).map_err(|e| format!("{}: {e}", e.className()))?;
        let log = Log::getInstance("picard.pedigree.PedFile");
        for line in IOUtil::readLines(file).map_err(|e| format!("{}: {e}", e.className()))? {
            let line = line.map_err(|e| format!("{}: {e}", e.className()))?;
            let fields = ped.split(&line);
            let [family, child, father, mother, code, pheno] = fields.as_slice() else {
                log.error([
                    "Ped file line contained invalid number of fields, skipping: ",
                    &line,
                ]);
                continue;
            };
            let sex = Sex::fromCode(parseInt(&JStr::from(*code))?);
            // The conditional expression promotes parseInt to double BEFORE
            // boxing it as Number. Hence an input "-9" writes back as "-9.0".
            let number = JStr::from(*pheno);
            let value = if pheno.contains('.') {
                parseDouble(&number)?
            } else {
                f64::from(parseInt(&number)?)
            };
            let trio = PedTrio::new(
                &ped,
                family,
                child,
                father,
                mother,
                sex,
                Phenotype::Double(value),
            )?;
            ped.add(trio);
        }
        Ok(ped)
    }

    pub fn removeIncompleteTrios(&mut self) -> &mut Self {
        self.people.retain(|_, trio| trio.hasBothParents());
        self
    }

    pub fn fromSexMap<K: AsRef<str>>(
        sample_sexes: impl IntoIterator<Item = (K, Sex)>,
    ) -> NativeResult<Self> {
        let mut ped = Self::new(true);
        for (key, sex) in sample_sexes {
            let name = key.as_ref();
            let trio = PedTrio::new(&ped, name, name, ".", ".", sex, Self::NO_PHENO)?;
            ped.add(trio);
        }
        Ok(ped)
    }
}

#[derive(Clone, Debug)]
pub struct PedTrio {
    pub family: String,
    pub child: String,
    pub father: String,
    pub mother: String,
    pub sex: Sex,
    phenotype: Phenotype,
}

pub type Trio = PedTrio;

impl PedTrio {
    pub fn new(
        ped: &PedFile,
        family: &str,
        child: &str,
        father: &str,
        mother: &str,
        sex: Sex,
        phenotype: Phenotype,
    ) -> NativeResult<Self> {
        for (label, id) in [
            ("FamilyID    ", family),
            ("IndividualID", child),
            ("PaternalID  ", father),
            ("MaternalID  ", mother),
        ] {
            if ped.split(id).len() != 1 {
                let delimiter = if ped.is_tab_mode {
                    "tabs"
                } else {
                    "whitespace"
                };
                return Err(format!(
                    "java.lang.IllegalArgumentException: {label} cannot contain {delimiter}: [{id}]"
                )
                .into());
            }
        }
        Ok(Self {
            family: family.into(),
            child: child.into(),
            father: father.into(),
            mother: mother.into(),
            sex,
            phenotype,
        })
    }

    pub fn hasBothParents(&self) -> bool {
        // The Java constructor passes both IDs to Pattern.split, which
        // rejects null before construction. Empty strings, "." and "0" are
        // actual parent IDs for this test. Both Rust fields are non-null.
        true
    }

    pub fn getFamilyId(&self) -> &str {
        &self.family
    }
    pub fn getIndividualId(&self) -> &str {
        &self.child
    }
    pub fn getPaternalId(&self) -> &str {
        &self.father
    }
    pub fn getMaternalId(&self) -> &str {
        &self.mother
    }
    pub fn getSex(&self) -> Sex {
        self.sex
    }
    pub fn getPhenotype(&self) -> Phenotype {
        self.phenotype
    }
}
