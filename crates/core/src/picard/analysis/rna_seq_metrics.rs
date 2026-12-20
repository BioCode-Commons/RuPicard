//! Port of `picard/analysis/RnaSeqMetrics.java` (owner: T29).
use rupicard_boundary::value::Value;

pub(super) const COLUMNS: &str = concat!(
    "PF_BASES\tPF_ALIGNED_BASES\tRIBOSOMAL_BASES\tCODING_BASES\tUTR_BASES\tINTRONIC_BASES\tINTERGENIC_BASES\tIGNORED_READS\t",
    "CORRECT_STRAND_READS\tINCORRECT_STRAND_READS\tNUM_R1_TRANSCRIPT_STRAND_READS\tNUM_R2_TRANSCRIPT_STRAND_READS\tNUM_UNEXPLAINED_READS\t",
    "PCT_R1_TRANSCRIPT_STRAND_READS\tPCT_R2_TRANSCRIPT_STRAND_READS\tPCT_RIBOSOMAL_BASES\tPCT_CODING_BASES\tPCT_UTR_BASES\tPCT_INTRONIC_BASES\tPCT_INTERGENIC_BASES\t",
    "PCT_MRNA_BASES\tPCT_USABLE_BASES\tPCT_CORRECT_STRAND_READS\tMEDIAN_CV_COVERAGE\tMEDIAN_5PRIME_BIAS\tMEDIAN_3PRIME_BIAS\tMEDIAN_5PRIME_TO_3PRIME_BIAS\tSAMPLE\tLIBRARY\tREAD_GROUP"
);

#[derive(Default)]
pub(crate) struct Counts {
    pub pf: i64,
    pub aligned: i64,
    pub ribosomal: i64,
    pub coding: i64,
    pub utr: i64,
    pub intronic: i64,
    pub intergenic: i64,
    pub ignored: i64,
    pub correct: i64,
    pub incorrect: i64,
    pub r1: i64,
    pub r2: i64,
    pub unexplained: i64,
}
impl Counts {
    pub fn row(&self, ribo: bool, medians: [f64; 4]) -> Vec<Value> {
        let fraction = |n: i64, d: i64| if d > 0 { n as f64 / d as f64 } else { 0. };
        let pct = |n| fraction(n, self.aligned);
        let examined = self.r1 + self.r2;
        let mut values = vec![
            Value::Long(self.pf),
            Value::Long(self.aligned),
            if ribo {
                Value::Long(self.ribosomal)
            } else {
                Value::Null
            },
        ];
        values.extend(
            [
                self.coding,
                self.utr,
                self.intronic,
                self.intergenic,
                self.ignored,
                self.correct,
                self.incorrect,
                self.r1,
                self.r2,
                self.unexplained,
            ]
            .map(Value::Long),
        );
        values.push(Value::double(fraction(self.r1, examined)));
        values.push(Value::double(fraction(self.r2, examined)));
        values.push(if ribo && self.aligned > 0 {
            Value::double(pct(self.ribosomal))
        } else {
            Value::Null
        });
        values.extend(
            [
                pct(self.coding),
                pct(self.utr),
                pct(self.intronic),
                pct(self.intergenic),
                pct(self.coding) + pct(self.utr),
                fraction(self.coding + self.utr, self.pf),
                fraction(self.correct, self.correct + self.incorrect),
            ]
            .map(Value::double),
        );
        values.extend(medians.map(Value::double));
        values
    }
}
