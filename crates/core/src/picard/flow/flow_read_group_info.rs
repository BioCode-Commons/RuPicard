//! Read-group attributes interpreted as in picard.flow.FlowReadGroupInfo.
use super::flow_based_read::FlowBasedRead;
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMReadGroupRecord, util::SequenceUtil};
use std::sync::OnceLock;
#[derive(Debug)]
pub struct FlowReadGroupInfo {
    pub flow_order: Option<String>,
    pub max_class: i32,
    pub is_flow_platform: bool,
    reversed_flow_order: OnceLock<String>,
}
#[allow(non_snake_case)]
impl FlowReadGroupInfo {
    pub fn new(group: &SAMReadGroupRecord) -> NativeResult<Self> {
        let platform = group.getPlatform();
        let is_flow_platform = matches!(platform, Some("ULTIMA" | "LS454"));
        let max_class = if is_flow_platform {
            match group.getAttribute(FlowBasedRead::MAX_CLASS_READ_GROUP_TAG) {
                Some(mc) => mc.parse::<i32>().map_err(|_| {
                    exceptions::error(
                        "java.lang.NumberFormatException",
                        format!("For input string: \"{mc}\""),
                    )
                })?,
                None => FlowBasedRead::MAX_CLASS,
            }
        } else {
            0
        };
        let flow_order = group.getFlowOrder().map(str::to_owned);
        if platform == Some("ULTIMA") && flow_order.is_none() {
            return Err(exceptions::error(
                "java.lang.RuntimeException",
                format!(
                    "Malformed Ultima read group identified, aborting: {}",
                    group.getSAMString()
                ),
            )
            .into());
        }
        Ok(Self {
            flow_order,
            max_class,
            is_flow_platform,
            reversed_flow_order: OnceLock::new(),
        })
    }
    pub fn getReversedFlowOrder(&self) -> NativeResult<&str> {
        let order = self.flow_order.as_deref().ok_or_else(|| {
            exceptions::error("java.lang.NullPointerException", "flowOrder is null")
        })?;
        Ok(self
            .reversed_flow_order
            .get_or_init(|| SequenceUtil::reverseComplement(order)))
    }
}
