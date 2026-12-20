//! Port of `picard/arrays/illumina/InfiniumEGTFile.java` (owner: T32A).

use super::infinium_data_file::{Error, IO, Input, PICARD, Parsed};
use std::collections::BTreeMap;

#[derive(Default)]
pub(in crate::picard::arrays) struct Cluster {
    pub n: [i32; 3],
    pub dev_r: [f32; 3],
    pub mean_r: [f32; 3],
    pub dev_theta: [f32; 3],
    pub mean_theta: [f32; 3],
    pub score: f32,
}
pub(in crate::picard::arrays) struct Egt {
    pub clusters: Vec<Cluster>,
    pub names: BTreeMap<String, usize>,
}
pub(super) fn scores(f: Input<'_>) -> Parsed<Vec<f32>> {
    Ok(parse(f)?.clusters.into_iter().map(|c| c.score).collect())
}
pub(in crate::picard::arrays) fn parse(mut f: Input<'_>) -> Parsed<Egt> {
    let version = f.int()?;
    f.strings(5)?;
    f.byte()?;
    if version == 2 {
        return Err(Error::Message(IO, "Version '2' unsupported".into()));
    }
    f.string()?;
    let version = f.int()?;
    if version > 9 {
        return Err(Error::number(
            IO,
            "Error. Cannot read file - unknown version %d for gentrain data type",
            version,
        ));
    }
    f.string()?;
    let n = f.count()?;

    let mut clusters = Vec::new();
    for _ in 0..n {
        let mut c = Cluster::default();
        for x in &mut c.n {
            *x = f.int()?;
        }
        for values in [
            &mut c.dev_r,
            &mut c.mean_r,
            &mut c.dev_theta,
            &mut c.mean_theta,
        ] {
            for v in values {
                *v = f.float()?;
            }
        }
        f.skip(15 * 4);
        clusters.push(c);
    }
    for c in &mut clusters {
        f.skip(4);
        c.score = f.float()?;
        f.skip(5);
    }
    for _ in 0..n {
        let size = f.byte()?;
        f.skip(size);
    }
    let mut names = BTreeMap::new();
    for i in 0..n {
        let name = f.string()?;
        if names.insert(name.clone(), i).is_some() {
            return Err(Error::Message(
                PICARD,
                format!("Non-unique rsName '{name}' found in cluster file"),
            ));
        }
    }
    Ok(Egt { clusters, names })
}
