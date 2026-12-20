//! Port of `picard/arrays/illumina/InfiniumGTCFile.java` (owner: T32A).

//! Resolve GTC offsets from the start of the cached file. Only the count,
//! ploidy and ploidy type are inline. The remaining fields can be in any order.
use super::{
    illumina_bpm_file,
    infinium_data_file::{self as data, Error, Input, PICARD, Parsed},
};
use crate::helpers::{hts_records::exception, hts_wgs::caps};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::functions::{Function, math};
use std::collections::{BTreeMap, BTreeSet};

pub(in crate::picard::arrays) enum Field {
    Scalar(Value),
    Integers(Vec<i32>),
    Bases(Vec<[u8; 2]>),
    Floats(Vec<f32>),
}
use Field::*;

#[derive(Default)]
pub(in crate::picard::arrays) struct Gtc {
    pub fields: BTreeMap<&'static str, Field>,
    transforms: Option<Vec<[f32; 6]>>,
    pub snps: i32,
    pub calls: i32,
    genotypes: [i32; 3],
}

fn short(f: &mut Input<'_>) -> Parsed<i32> {
    Ok(u16::from_le_bytes(f.take(2)?.try_into().unwrap()) as i32)
}

fn parse(mut f: Input<'_>) -> Parsed<Gtc> {
    let raw = f.0;
    let id = f.take(3)?;
    if id != b"gtc" {
        return Err(Error::Message(
            PICARD,
            format!(
                "Invalid identifier '{}' for GTC file",
                String::from_utf8_lossy(id)
            ),
        ));
    }
    f.byte()?;
    let n = f.count()?;
    let mut toc = vec![];
    for _ in 0..n {
        toc.push((short(&mut f)?, f.int()?));
    }
    let mut g = Gtc::default();
    let a = &mut g.fields;
    a.insert("Identifier", Scalar(Value::str("gtc")));
    for k in [
        "Ploidy",
        "PloidyType",
        "PmtGreen",
        "PmtRed",
        "Dx",
        "NumNoCalls",
        "NumIntensityOnly",
    ] {
        a.insert(k, Scalar(Value::Int(0)));
    }
    for k in ["LogRDev", "P10GC", "P50GC"] {
        a.insert(k, Scalar(Value::Float(0)));
    }
    a.insert("CallRate", Scalar(Value::Double(0)));
    for (tag, offset) in toc {
        let mut f = Input(raw);
        f.skip(offset);
        match tag {
            1 => g.snps = offset,
            2 | 3 => {
                a.insert(
                    if tag == 2 { "Ploidy" } else { "PloidyType" },
                    Scalar(Value::Int(offset)),
                );
            }
            10..=12 | 100 | 101 | 200 | 201 | 300 | 1016 => {
                let key = match tag {
                    10 => "SampleName",
                    11 => "SamplePlate",
                    12 => "SampleWell",
                    200 => "ImagingDate",
                    201 => "AutoCallDate",
                    100 => "ClusterFile",
                    101 => "SnpManifest",
                    300 => "AutoCallVersion",
                    _ => "SentrixBarcode",
                };
                a.insert(key, Scalar(Value::str(&f.string()?)));
            }
            400 => {
                let mut transforms = vec![];
                for _ in 0..f.count()? {
                    f.int()?;
                    transforms.push([
                        f.float()?,
                        f.float()?,
                        f.float()?,
                        f.float()?,
                        f.float()?,
                        f.float()?,
                    ]);
                    f.take(24)?;
                }
                g.transforms = Some(transforms);
            }
            500 | 501 | 1000 | 1001 => {
                let key = match tag {
                    500 => "RawControlXIntensities",
                    501 => "RawControlYIntensities",
                    1000 => "RawXIntensities",
                    _ => "RawYIntensities",
                };
                let values = (0..f.count()?)
                    .map(|_| short(&mut f))
                    .collect::<Parsed<_>>()?;
                a.insert(key, Integers(values));
            }
            1002 => {
                let n = f.count()?;
                let mut values = vec![];
                for &b in f.take(n)? {
                    if (1..=3).contains(&b) {
                        let v = &mut g.genotypes[b as usize - 1];
                        *v = v.wrapping_add(1);
                    }
                    values.push(b as i32);
                }
                a.insert("GenotypeBytes", Integers(values));
            }
            1003 => {
                let n = f.count()?;
                let mut calls = vec![];
                for pair in f.take(n * 2)?.as_chunks::<2>().0 {
                    calls.push([pair[0], pair[1]].map(|b| if b == 0 { b'-' } else { b }));
                }
                a.insert("BaseCalls", Bases(calls));
            }
            1004 | 1012 | 1013 => {
                let key = match tag {
                    1004 => "GenotypeScores",
                    1012 => "bAlleleFreqs",
                    _ => "LogRRatios",
                };
                let values = (0..f.count()?).map(|_| f.float()).collect::<Parsed<_>>()?;
                a.insert(key, Floats(values));
            }
            1005 => {
                a.insert("ScannerName", Scalar(Value::str(&f.string()?)));
                a.insert("PmtGreen", Scalar(Value::Int(f.int()?)));
                a.insert("PmtRed", Scalar(Value::Int(f.int()?)));
                a.insert("ScannerVersion", Scalar(Value::str(&f.string()?)));
                a.insert("ImagingUser", Scalar(Value::str(&f.string()?)));
            }
            1006 => {
                a.insert("CallRate", Scalar(Value::double(f.float()? as f64)));
            }
            1007 => {
                let c = f.0.first().map_or(0xffff, |b| *b as u16);
                a.insert("Gender", Scalar(Value::Str(JavaString(vec![c]))));
            }
            1008 | 1009 => {
                a.insert(
                    if tag == 1008 { "LogRDev" } else { "P10GC" },
                    Scalar(Value::Float(f.float()?.to_bits())),
                );
            }
            1010 => {
                a.insert("Dx", Scalar(Value::Int(f.int()?)));
            }
            1011 => {
                a.insert("P50GC", Scalar(Value::Float(f.float()?.to_bits())));
                g.calls = f.int()?;
                a.insert("NumNoCalls", Scalar(Value::Int(f.int()?)));
                a.insert("NumIntensityOnly", Scalar(Value::Int(f.int()?)));
            }
            1014 | 1015 => {
                for k in if tag == 1014 {
                    ["P05Red", "P50Red", "P95Red"]
                } else {
                    ["P05Green", "P50Green", "P95Green"]
                } {
                    a.insert(k, Scalar(Value::Int(short(&mut f)?)));
                }
            }
            _ => {}
        }
    }
    let [aa, ab, bb] = g.genotypes;
    if g.calls == 0 {
        g.calls = aa.wrapping_add(ab).wrapping_add(bb);
    }
    a.insert("AaCalls", Scalar(Value::Long(aa.into())));
    a.insert("AbCalls", Scalar(Value::Int(ab)));
    a.insert("BbCalls", Scalar(Value::Long(bb.into())));
    a.insert("NumberOfSnps", Scalar(Value::Int(g.snps)));
    a.insert("NumCalls", Scalar(Value::Int(g.calls)));
    a.insert(
        "HetPercent",
        Scalar(Value::double(ab as f64 / g.calls as f64)),
    );
    Ok(g)
}

impl Gtc {
    fn normalize<T: Transport>(&mut self, ch: &mut Channel<T>, norms: &[i32]) -> Result<(), Fault> {
        let limits = caps(ch)?;
        let n = usize::try_from(self.snps).map_err(|_| {
            Error::number("java.lang.NegativeArraySizeException", "%d", self.snps).fault(ch)
        })?;
        let npe = |ch: &mut Channel<T>, msg: &str| {
            exception(ch, "java.lang.NullPointerException", Some(msg.into()))
        };
        let Some(Integers(xs)) = self.fields.get("RawXIntensities") else {
            return Err(npe(
                ch,
                r#"Cannot read the array length because "this.rawXIntensities" is null"#,
            ));
        };
        let ids: Vec<_> = norms
            .iter()
            .copied()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let angles: Vec<_> = self
            .transforms
            .iter()
            .flatten()
            .map(|v| v[5] as f64)
            .collect();
        let sin = math(ch, &limits, Function::Sin, &angles)?;
        let cos = math(ch, &limits, Function::Cos, &angles)?;
        let (mut nx, mut ny) = (vec![], vec![]);
        for (i, &x) in xs.iter().enumerate() {
            let Some(Integers(ys)) = self.fields.get("RawYIntensities") else {
                return Err(npe(
                    ch,
                    r#"Cannot load from int array because "this.rawYIntensities" is null"#,
                ));
            };
            let y = *ys
                .get(i)
                .ok_or_else(|| Error::Bounds(i as i32, ys.len()).fault(ch))?;
            let (x, y) = if let Some(id) = norms.get(i) {
                let k = ids.binary_search(id).unwrap();
                let transforms=self.transforms.as_ref().ok_or_else(||npe(ch,r#"Cannot load from object array because "this.normalizationTransformations" is null"#))?;
                let &[ox, oy, sx, sy, shear, _] = transforms
                    .get(k)
                    .ok_or_else(|| Error::Bounds(k as i32, transforms.len()).fault(ch))?;
                let (x, y) = ((x as f32 - ox) as f64, (y as f32 - oy) as f64);
                let y2 = -sin[k] * x + cos[k] * y;
                let x3 = cos[k] * x + sin[k] * y - shear as f64 * y2;
                let clamp = |x: f64| if x < 0. { 0. } else { x };
                (
                    (clamp(x3) / sx as f64) as f32,
                    (clamp(y2) / sy as f64) as f32,
                )
            } else {
                (x as f32, y as f32)
            };
            if i >= n {
                return Err(Error::Bounds(i as i32, n).fault(ch));
            }
            nx.push(x);
            ny.push(y);
        }
        // A corrupt inline count can be much bigger than the file.
        if n as u64 * 16 > runtime_heap(ch)? {
            return Err(exception(
                ch,
                "java.lang.OutOfMemoryError",
                Some("Java heap space".into()),
            ));
        }
        nx.resize(n, 0.);
        ny.resize(n, 0.);
        let mut theta = vec![];
        let mut radii = vec![];
        for (x, y) in nx.chunks(4096).zip(ny.chunks(4096)) {
            let ratios: Vec<_> = x
                .iter()
                .zip(y)
                .map(|(&x, &y)| y as f64 / x as f64)
                .collect();
            theta.extend(
                math(ch, &limits, Function::Atan, &ratios)?
                    .into_iter()
                    .map(|a| (2. * (a / std::f64::consts::PI)) as f32),
            );
            radii.extend(x.iter().zip(y).map(|(&x, &y)| x + y));
        }
        for (k, v) in [
            ("NormalizedXIntensities", nx),
            ("NormalizedYIntensities", ny),
            ("ThetaIlmn", theta),
            ("RIlmn", radii),
        ] {
            self.fields.insert(k, Floats(v));
        }
        Ok(())
    }
}

fn runtime_heap<T: Transport>(ch: &mut Channel<T>) -> Result<u64, Fault> {
    Ok(rupicard_spi::runtime::memory(ch)?.max as u64)
}

pub(in crate::picard::arrays) fn load<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    bpm: &JavaString,
) -> Result<Gtc, Fault> {
    let bytes = data::read(ch, path)?;
    let norms: Vec<_> = illumina_bpm_file::load(ch, bpm)?
        .into_iter()
        .map(|l| l.norm)
        .collect();
    let mut g = parse(Input(&bytes)).map_err(|e| e.fault(ch))?;
    g.normalize(ch, &norms)?;
    Ok(g)
}
