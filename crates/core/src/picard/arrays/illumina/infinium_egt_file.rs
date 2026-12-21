//! Port of picard.arrays.illumina.InfiniumEGTFile.
#![allow(non_snake_case)]

use super::{
    infinium_data_file::{Error, IO, InfiniumDataFile, Input, PICARD, Parsed},
    infinium_vcf_fields::InfiniumVcfFields,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use std::{
    collections::{BTreeMap, HashMap},
    fs::File,
    io::Cursor,
    ops::{Deref, DerefMut},
    path::Path,
};

const WIDTH: usize = InfiniumVcfFields::NUM_GENOTYPE_VALUES as usize;

pub struct InfiniumEGTFile {
    data: InfiniumDataFile,
    pub gencallVersion: String,
    pub clusterVersion: String,
    pub callVersion: String,
    pub normalizationVersion: String,
    pub dateCreated: String,
    pub isWGT: bool,
    pub n: Vec<[i32; WIDTH]>,
    pub meanR: Vec<[f32; WIDTH]>,
    pub meanTheta: Vec<[f32; WIDTH]>,
    pub devR: Vec<[f32; WIDTH]>,
    pub devTheta: Vec<[f32; WIDTH]>,
    pub totalScore: Vec<f32>,
    pub rsNames: Vec<String>,
    pub manifestName: String,
    pub numCodes: i32,
    pub rsNameToIndex: HashMap<String, i32>,
}

impl Deref for InfiniumEGTFile {
    type Target = InfiniumDataFile;

    fn deref(&self) -> &Self::Target {
        &self.data
    }
}

impl DerefMut for InfiniumEGTFile {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.data
    }
}

impl InfiniumEGTFile {
    pub const EXTENSION: &'static str = "egt";
    const VALID_GENTRAIN_DATA_TYPE: i32 = 9;
    const INVALID_FILE_VERSION: i32 = 2;

    pub fn new(path: impl AsRef<Path>) -> NativeResult<Self> {
        let path = path.as_ref();
        let file = File::open(path).map_err(|e| {
            let description = e.to_string();
            let reason = description
                .split(" (os error ")
                .next()
                .unwrap_or(&description);
            format!(
                "java.io.FileNotFoundException: {} ({reason})",
                path.display()
            )
        })?;
        if file.metadata()?.is_dir() {
            return Err(format!(
                "java.io.FileNotFoundException: {} (Is a directory)",
                path.display()
            )
            .into());
        }
        // The uncached FileInputStream performs one read per string payload.
        Self::parse(InfiniumDataFile::new(file, false)?)
    }

    pub fn close(&mut self) -> NativeResult<()> {
        self.data.close()
    }

    fn parse(data: InfiniumDataFile) -> NativeResult<Self> {
        let mut file = Self {
            data,
            gencallVersion: String::new(),
            clusterVersion: String::new(),
            callVersion: String::new(),
            normalizationVersion: String::new(),
            dateCreated: String::new(),
            isWGT: false,
            n: Vec::new(),
            meanR: Vec::new(),
            meanTheta: Vec::new(),
            devR: Vec::new(),
            devTheta: Vec::new(),
            totalScore: Vec::new(),
            rsNames: Vec::new(),
            manifestName: String::new(),
            numCodes: 0,
            rsNameToIndex: HashMap::new(),
        };
        let result = file.readHeaderData().and_then(|()| file.readFileData());
        // parse() closes quietly in a finally block, including on failure.
        let _ = file.close();
        result?;
        Ok(file)
    }

    fn readFileData(&mut self) -> NativeResult<()> {
        let version = self.data.parseInt()?;
        if version > Self::VALID_GENTRAIN_DATA_TYPE {
            return Err(format!(
                "java.io.IOException: Error. Cannot read file - unknown version {version} for gentrain data type"
            ).into());
        }
        // There are two manifest names. Picard exposes the second one.
        self.manifestName = self.data.parseString()?;
        self.numCodes = self.data.parseInt()?;
        self.initializeArrays(self.numCodes)?;
        for _ in 0..self.numCodes {
            self.n.push(Self::parseInts(&mut self.data)?);
            self.devR.push(Self::parseFloats(&mut self.data)?);
            self.meanR.push(Self::parseFloats(&mut self.data)?);
            self.devTheta.push(Self::parseFloats(&mut self.data)?);
            self.meanTheta.push(Self::parseFloats(&mut self.data)?);
            self.data.skipFloats(15)?;
        }
        for _ in 0..self.numCodes {
            self.data.skipFloat()?;
            self.totalScore.push(self.data.parseFloat()?);
            self.data.skipFloat()?;
            self.data.skipBoolean()?;
        }
        for _ in 0..self.numCodes {
            self.data.skipString()?;
        }
        for i in 0..self.numCodes {
            let name = self.data.parseString()?;
            if self.rsNameToIndex.insert(name.clone(), i).is_some() {
                return Err(format!(
                    "picard.PicardException: Non-unique rsName '{name}' found in cluster file"
                )
                .into());
            }
            self.rsNames.push(name);
        }
        Ok(())
    }

    fn initializeArrays(&mut self, count: i32) -> NativeResult<()> {
        if count < 0 {
            return Err(format!("java.lang.NegativeArraySizeException: {count}").into());
        }
        if count == i32::MAX {
            return Err("java.lang.OutOfMemoryError: Requested array size exceeds VM limit".into());
        }
        // Grow as records arrive instead of trusting an unverified file size.
        let n = (count as usize).min(8192);
        self.n.reserve(n);
        self.devR.reserve(n);
        self.meanR.reserve(n);
        self.devTheta.reserve(n);
        self.meanTheta.reserve(n);
        self.totalScore.reserve(n);
        self.rsNames.reserve(n);
        self.rsNameToIndex.reserve(n);
        Ok(())
    }

    fn parseInts(input: &mut InfiniumDataFile) -> NativeResult<[i32; WIDTH]> {
        let mut array = [0; WIDTH];
        for value in &mut array {
            *value = input.parseInt()?;
        }
        Ok(array)
    }

    fn parseFloats(input: &mut InfiniumDataFile) -> NativeResult<[f32; WIDTH]> {
        let mut array = [0.0; WIDTH];
        for value in &mut array {
            *value = input.parseFloat()?;
        }
        Ok(array)
    }

    fn readHeaderData(&mut self) -> NativeResult<()> {
        let version = self.data.parseInt()?;
        self.data.setFileVersion(version);
        self.gencallVersion = self.data.parseString()?;
        self.clusterVersion = self.data.parseString()?;
        self.callVersion = self.data.parseString()?;
        self.normalizationVersion = self.data.parseString()?;
        self.dateCreated = self.data.parseString()?;
        self.isWGT = self.data.parseByte()? != 0;
        if self.data.getFileVersion() == Self::INVALID_FILE_VERSION {
            return Err(format!("java.io.IOException: Version '{version}' unsupported").into());
        }
        self.manifestName = self.data.parseString()?;
        Ok(())
    }

    pub fn getManifestName(&self) -> &str {
        &self.manifestName
    }
}

// The GTC and extended-manifest consumers still expect a row-oriented
// representation. Both adapters use the same native parser as the CLI.
pub(in crate::picard::arrays) struct Cluster {
    pub n: [i32; WIDTH],
    pub dev_r: [f32; WIDTH],
    pub mean_r: [f32; WIDTH],
    pub dev_theta: [f32; WIDTH],
    pub mean_theta: [f32; WIDTH],
    pub score: f32,
}

pub(in crate::picard::arrays) struct Egt {
    pub clusters: Vec<Cluster>,
    pub names: BTreeMap<String, usize>,
}

pub(in crate::picard::arrays) fn parse(f: Input<'_>) -> Parsed<Egt> {
    let file = InfiniumDataFile::new(Cursor::new(f.0.to_vec()), false)
        .and_then(InfiniumEGTFile::parse)
        .map_err(|e| {
            let message = e.to_string();
            if message == "java.io.EOFException" {
                return Error::Eof;
            }
            for class in [
                IO,
                PICARD,
                "java.lang.NegativeArraySizeException",
                "java.lang.OutOfMemoryError",
            ] {
                if let Some(detail) = message
                    .strip_prefix(class)
                    .and_then(|s| s.strip_prefix(": "))
                {
                    return Error::Message(class, detail.to_owned());
                }
            }
            Error::Message(IO, message)
        })?;
    let clusters = file
        .totalScore
        .iter()
        .enumerate()
        .map(|(i, &score)| Cluster {
            n: file.n[i],
            dev_r: file.devR[i],
            mean_r: file.meanR[i],
            dev_theta: file.devTheta[i],
            mean_theta: file.meanTheta[i],
            score,
        })
        .collect();
    let names = file
        .rsNames
        .into_iter()
        .enumerate()
        .map(|(i, name)| (name, i))
        .collect();
    Ok(Egt { clusters, names })
}
