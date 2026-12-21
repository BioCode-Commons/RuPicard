//! Port of `picard/fastq/ReadNameEncoder.java` (owner: T33C).

use crate::picard::illumina::parser::cluster_data::ClusterData;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

/// Read names for writing FASTQ records and short names for sorting them.
pub trait ReadNameEncoder {
    fn generate_read_name(
        &self,
        cluster: Option<&ClusterData>,
        pair_number: Option<i32>,
    ) -> JResult<String>;

    fn generate_short_name(&self, cluster: Option<&ClusterData>) -> JResult<String>;
}

/// Both encoders first dereference the cluster to read the lane.
pub(super) fn require_cluster(cluster: Option<&ClusterData>) -> JResult<&ClusterData> {
    cluster.ok_or_else(|| JavaException {
        class: "java.lang.NullPointerException",
        message: Some(
            r#"Cannot invoke "picard.illumina.parser.ClusterData.getLane()" because "cluster" is null"#
                .into(),
        ),
    })
}
