//! Port of `picard/fastq/IlluminaReadNameEncoder.java` (owner: T33C).

use super::read_name_encoder::{ReadNameEncoder, require_cluster};
use crate::picard::illumina::parser::cluster_data::ClusterData;
use rupicard_jdk::java::lang::throwable::JResult;

pub struct IlluminaReadNameEncoder {
    run_barcode: Option<String>,
}

impl IlluminaReadNameEncoder {
    pub fn new(run_barcode: Option<&str>) -> Self {
        Self {
            run_barcode: run_barcode.map(str::to_owned),
        }
    }

    fn generate_pair_number_suffix(pair_number: Option<i32>) -> String {
        pair_number.map_or_else(String::new, |n| format!("/{n}"))
    }
}

impl ReadNameEncoder for IlluminaReadNameEncoder {
    fn generate_read_name(
        &self,
        cluster: Option<&ClusterData>,
        pair_number: Option<i32>,
    ) -> JResult<String> {
        Ok(self.generate_short_name(cluster)? + &Self::generate_pair_number_suffix(pair_number))
    }

    fn generate_short_name(&self, cluster: Option<&ClusterData>) -> JResult<String> {
        let cluster = require_cluster(cluster)?;
        Ok(format!(
            "{}:{}:{}:{}:{}",
            self.run_barcode.as_deref().unwrap_or("null"),
            cluster.get_lane(),
            cluster.get_tile(),
            cluster.get_x(),
            cluster.get_y(),
        ))
    }
}
