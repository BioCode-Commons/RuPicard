//! Port of `picard/fastq/Casava18ReadNameEncoder.java` (owner: T33C).

use super::read_name_encoder::{ReadNameEncoder, require_cluster};
use crate::picard::illumina::parser::cluster_data::ClusterData;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::borrow::Cow;
use std::sync::LazyLock;
use std::sync::atomic::{AtomicUsize, Ordering};

const INT_CACHE_LIMIT: i32 = 5000;
static INT_STRINGS: LazyLock<Vec<String>> =
    LazyLock::new(|| (0..INT_CACHE_LIMIT).map(|n| n.to_string()).collect());

pub struct Casava18ReadNameEncoder {
    name_base: String,
    buffer_size: AtomicUsize,
}

impl Casava18ReadNameEncoder {
    pub fn new(
        instrument_name: Option<&str>,
        run_id: Option<&str>,
        flowcell_id: Option<&str>,
    ) -> Self {
        let name_base = format!(
            "{}:{}:{}:",
            instrument_name.unwrap_or("null"),
            run_id.unwrap_or("null"),
            flowcell_id.unwrap_or("null"),
        );
        Self {
            buffer_size: AtomicUsize::new(name_base.len()),
            name_base,
        }
    }

    fn encode_int(i: i32) -> Cow<'static, str> {
        if (0..INT_CACHE_LIMIT).contains(&i) {
            Cow::Borrowed(&INT_STRINGS[i as usize])
        } else {
            Cow::Owned(i.to_string())
        }
    }
}

impl ReadNameEncoder for Casava18ReadNameEncoder {
    fn generate_read_name(
        &self,
        cluster: Option<&ClusterData>,
        pair_number: Option<i32>,
    ) -> JResult<String> {
        let cluster = require_cluster(cluster)?;
        let mut name = self.generate_short_name(Some(cluster))?;
        name.push(' ');
        if let Some(pair) = pair_number {
            name.push_str(&Self::encode_int(pair));
        }
        name.push(':');
        // The filter field is Y for a failed read. Java unboxes the nullable Boolean here.
        name.push(match cluster.is_pf() {
            Some(true) => 'N',
            Some(false) => 'Y',
            None => return Err(JavaException {
                class: "java.lang.NullPointerException",
                message: Some(
                    r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#
                        .into(),
                ),
            }),
        });
        name.push_str(":0:");
        if let Some(barcode) = cluster.get_matched_barcode() {
            name.push_str(barcode);
        }

        // Capacity is a hint in UTF-8 bytes, shared by subsequent full and short names.
        if name.len() > self.buffer_size.load(Ordering::Relaxed) {
            self.buffer_size.fetch_max(name.len(), Ordering::Relaxed);
        }
        Ok(name)
    }

    fn generate_short_name(&self, cluster: Option<&ClusterData>) -> JResult<String> {
        let cluster = require_cluster(cluster)?;
        let mut name = String::with_capacity(self.buffer_size.load(Ordering::Relaxed));
        name.push_str(&self.name_base);
        name.push_str(&Self::encode_int(cluster.get_lane()));
        for field in [cluster.get_tile(), cluster.get_x(), cluster.get_y()] {
            name.push(':');
            name.push_str(&Self::encode_int(field));
        }
        Ok(name)
    }
}
