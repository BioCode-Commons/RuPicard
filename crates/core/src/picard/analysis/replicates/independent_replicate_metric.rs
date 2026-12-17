//! Port of `picard/analysis/replicates/IndependentReplicateMetric.java` (owner: T30).

use crate::helpers::hts_metrics2::{open_metrics, write_metrics};
use crate::picard::cmdline::command_line_program::Clp;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Default)]
pub(super) struct Counts {
    pub sites: i32,
    pub third: i32,
    pub reads: i32,
    pub sets: i32,
    pub triples: i32,
    pub doubles: i32,
    pub big: i32,
    pub diff2: i32,
    pub reference2: i32,
    pub alternate2: i32,
    pub diff3: i32,
    pub mismatch2: i32,
    pub reference3: i32,
    pub alternate3: i32,
    pub mismatch3: i32,
    pub reference: i32,
    pub alternate: i32,
    pub umi_diff_diff: i32,
    pub umi_same_diff: i32,
    pub umi_diff_same: i32,
    pub umi_same_same: i32,
    pub co: i32,
    pub contra: i32,
    pub bad: i32,
    pub good: i32,
}

impl Counts {
    fn columns(&self) -> [(&'static str, i32); 25] {
        [
            ("nSites", self.sites),
            ("nThreeAllelesSites", self.third),
            ("nTotalReads", self.reads),
            ("nDuplicateSets", self.sets),
            ("nExactlyTriple", self.triples),
            ("nExactlyDouble", self.doubles),
            ("nReadsInBigSets", self.big),
            ("nDifferentAllelesBiDups", self.diff2),
            ("nReferenceAllelesBiDups", self.reference2),
            ("nAlternateAllelesBiDups", self.alternate2),
            ("nDifferentAllelesTriDups", self.diff3),
            ("nMismatchingAllelesBiDups", self.mismatch2),
            ("nReferenceAllelesTriDups", self.reference3),
            ("nAlternateAllelesTriDups", self.alternate3),
            ("nMismatchingAllelesTriDups", self.mismatch3),
            ("nReferenceReads", self.reference),
            ("nAlternateReads", self.alternate),
            ("nMismatchingUMIsInDiffBiDups", self.umi_diff_diff),
            ("nMatchingUMIsInDiffBiDups", self.umi_same_diff),
            ("nMismatchingUMIsInSameBiDups", self.umi_diff_same),
            ("nMatchingUMIsInSameBiDups", self.umi_same_same),
            ("nMismatchingUMIsInCoOrientedBiDups", self.co),
            ("nMismatchingUMIsInContraOrientedBiDups", self.contra),
            ("nBadBarcodes", self.bad),
            ("nGoodBarcodes", self.good),
        ]
    }

    pub fn merge(&mut self, other: &Self) {
        self.sites = self.sites.wrapping_add(other.sites);
        self.third = self.third.wrapping_add(other.third);
        self.reads = self.reads.wrapping_add(other.reads);
        self.sets = self.sets.wrapping_add(other.sets);
        self.triples = self.triples.wrapping_add(other.triples);
        self.doubles = self.doubles.wrapping_add(other.doubles);
        self.big = self.big.wrapping_add(other.big);
        self.diff2 = self.diff2.wrapping_add(other.diff2);
        self.reference2 = self.reference2.wrapping_add(other.reference2);
        self.alternate2 = self.alternate2.wrapping_add(other.alternate2);
        self.diff3 = self.diff3.wrapping_add(other.diff3);
        self.mismatch2 = self.mismatch2.wrapping_add(other.mismatch2);
        self.reference3 = self.reference3.wrapping_add(other.reference3);
        self.alternate3 = self.alternate3.wrapping_add(other.alternate3);
        self.mismatch3 = self.mismatch3.wrapping_add(other.mismatch3);
        self.reference = self.reference.wrapping_add(other.reference);
        self.alternate = self.alternate.wrapping_add(other.alternate);
        self.umi_diff_diff = self.umi_diff_diff.wrapping_add(other.umi_diff_diff);
        self.umi_same_diff = self.umi_same_diff.wrapping_add(other.umi_same_diff);
        self.umi_diff_same = self.umi_diff_same.wrapping_add(other.umi_diff_same);
        self.umi_same_same = self.umi_same_same.wrapping_add(other.umi_same_same);
        self.co = self.co.wrapping_add(other.co);
        self.contra = self.contra.wrapping_add(other.contra);
        self.bad = self.bad.wrapping_add(other.bad);
        self.good = self.good.wrapping_add(other.good);
    }

    fn derived(&self) -> [(&'static str, f64); 10] {
        let bi = self.diff2 as f64 / (self.diff2 + self.alternate2 + self.reference2) as f64;
        let tri = self.diff3 as f64 / (self.diff3 + self.alternate3 + self.reference3) as f64;
        let mismatch = self.umi_diff_diff + self.umi_diff_same;
        // Picard subtracts the doubletons twice here.
        let large = self.sets - self.doubles - self.doubles;
        [
            ("biSiteHeterogeneityRate", bi),
            ("triSiteHeterogeneityRate", tri),
            ("biSiteHomogeneityRate", 1. - bi),
            ("triSiteHomogeneityRate", 1. - tri),
            ("independentReplicationRateFromBiDups", 2. * bi),
            (
                "independentReplicationRateFromTriDups",
                2. * (1. - (1. - tri).sqrt()),
            ),
            (
                "pSameUmiInIndependentBiDup",
                self.umi_same_diff as f64 / (self.umi_diff_diff + self.umi_same_diff) as f64,
            ),
            (
                "pSameAlleleWhenMismatchingUmi",
                self.umi_diff_same as f64 / mismatch as f64,
            ),
            (
                "independentReplicationRateFromUmi",
                mismatch as f64 / self.doubles as f64,
            ),
            (
                "replicationRateFromReplicateSets",
                (self.doubles + self.triples * 2 + self.big - large) as f64 / self.reads as f64,
            ),
        ]
    }
}

#[derive(Default)]
pub(super) struct Metrics {
    pub counts: Counts,
    pub balance: BTreeMap<i8, i64>,
    pub diff: BTreeMap<i8, i64>,
    pub same: BTreeMap<i8, i64>,
    pub confusion: BTreeMap<(String, String), (i64, i8)>,
}

fn header<T: Transport>(clp: &Clp<'_, T>) -> String {
    let mut text = String::new();
    for h in clp.default_headers() {
        text.push_str(&format!("## htsjdk.samtools.metrics.StringHeader\n# {h}\n"));
    }
    text.push('\n');
    text
}

fn decimal<T: Transport>(ch: &mut Channel<T>, x: f64) -> Result<JavaString, Fault> {
    if !x.is_finite() {
        return Ok(JavaString::of(if x == f64::NEG_INFINITY {
            "-?"
        } else {
            "?"
        }));
    }
    // As in hts_metrics2::format_row, select HALF_DOWN at exact ties.
    let n = if x.abs() == 0.0000005 {
        x.abs().next_up().copysign(x)
    } else if (x.abs() * 128.) % 2. == 1. {
        x.abs().next_down().copysign(x)
    } else {
        x
    };
    runtime::decimal_format(ch, "0.######", n)
}

impl Metrics {
    // MetricsFile uses the first nonempty histogram for the key label,
    // and a sorted union of keys across nonempty columns. The keys here
    // are Byte and ComparableTuple, unlike Report's Integer columns.
    pub fn write<T: Transport>(
        &self,
        clp: &mut Clp<'_, T>,
        output: &JavaString,
        matrix: Option<&JavaString>,
    ) -> Result<(), Fault> {
        let out = open_metrics(clp.ch, output)?;
        let mut text = header(clp);
        text.push_str("## METRICS CLASS\tpicard.analysis.replicates.IndependentReplicateMetric\n");
        let mut columns = Vec::new();
        let mut fmt = Vec::new();
        let mut values = Vec::new();
        for (key, v) in self.counts.columns() {
            columns.push(key);
            fmt.push("%d");
            values.push(Value::Int(v));
        }
        for (key, v) in self.counts.derived() {
            columns.push(key);
            fmt.push("%s");
            values.push(Value::Str(decimal(clp.ch, v)?));
        }
        text.push_str(&columns.join("\t"));
        text.push('\n');
        text.push_str(&runtime::format(clp.ch, &fmt.join("\t"), &values)?.to_string_lossy());
        text.push_str("\n\n");
        let histograms = [
            ("alleleBalanceCount", &self.balance),
            ("diffAllelesCount", &self.diff),
            ("sameAllelesCount", &self.same),
        ];
        let mut bins = BTreeSet::new();
        let mut formats = vec!["%d"];
        for (label, h) in histograms {
            if h.is_empty() {
                continue;
            }
            if bins.is_empty() {
                text.push_str("## HISTOGRAM\tjava.lang.Byte\n");
                text.push_str(if self.balance.is_empty() {
                    "editDistance"
                } else {
                    "alleleBalance"
                });
            }
            text.push('\t');
            text.push_str(label);
            formats.push("%d");
            bins.extend(h.keys().copied());
        }
        if !bins.is_empty() {
            text.push('\n');
        }
        let fmt = formats.join("\t") + "\n";
        for k in bins {
            let mut row = vec![Value::Int(i32::from(k))];
            for (_, h) in histograms {
                if !h.is_empty() {
                    row.push(Value::Long(*h.get(&k).unwrap_or(&0)));
                }
            }
            text.push_str(&runtime::format(clp.ch, &fmt, &row)?.to_string_lossy());
        }
        text.push('\n');
        write_metrics(out, &text)?;
        if let Some(path) = matrix {
            let out = open_metrics(clp.ch, path)?;
            let mut text = header(clp);
            text.push('\n');
            if !self.confusion.is_empty() {
                text.push_str("## HISTOGRAM\thtsjdk.samtools.util.ComparableTuple\nConfusionUMI\tCount\tEditDistance\n");
                for ((a, b), &(count, distance)) in &self.confusion {
                    text.push_str(
                        &runtime::format(
                            clp.ch,
                            "[%s, %s]\t%d\t%d\n",
                            &[
                                Value::Str(JavaString::of(a)),
                                Value::Str(JavaString::of(b)),
                                Value::Long(count),
                                Value::Int(i32::from(distance)),
                            ],
                        )?
                        .to_string_lossy(),
                    );
                }
            }
            text.push('\n');
            write_metrics(out, &text)?;
        }
        Ok(())
    }
}
