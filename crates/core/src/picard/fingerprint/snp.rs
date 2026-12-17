//! Port of `picard/fingerprint/Snp.java` (owner: U-FP).

use crate::helpers::hts_records::exception;
use rupicard_boundary::channel::{Channel, Fault, Transport};

#[derive(Clone)]
pub(super) struct Snp {
    pub chrom: String,
    pub pos: i32,
    pub name: String,
    pub alleles: [u8; 2],
    pub maf: f64,
    pub panels: String,
}

impl Snp {
    // Snp constructs the three DiploidGenotypes in this order. The
    // genotype lookup key is the sum in DiploidGenotype.fromBases.
    pub fn validate<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        let [a, b] = self.alleles;
        self.alleles.make_ascii_uppercase();
        for (x, y) in [(a, a), (a, b), (b, b)] {
            let sum =
                i16::from(x.to_ascii_uppercase() as i8) + i16::from(y.to_ascii_uppercase() as i8);
            if !b"ACGT"
                .iter()
                .any(|&l| b"ACGT".iter().any(|&r| i16::from(l + r) == sum))
            {
                return Err(exception(
                    ch,
                    "java.lang.IllegalArgumentException",
                    Some(format!(
                        "Unknown genotype string [{}{}], any pair of ACTG case insensitive is acceptable",
                        char::from(x),
                        char::from(y)
                    )),
                ));
            }
        }
        Ok(())
    }

    pub fn genotype(&self, index: usize) -> String {
        let [a, b] = self.alleles;
        let [x, y] = match index {
            0 => [a, a],
            1 => [a.min(b), a.max(b)],
            _ => [b, b],
        };
        format!("{}{}", char::from(x), char::from(y))
    }

    pub fn allele_string(&self) -> String {
        format!(
            "{}{}",
            char::from(self.alleles[0]),
            char::from(self.alleles[1].to_ascii_lowercase())
        )
    }
}
