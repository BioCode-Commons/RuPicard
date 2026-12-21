//! Convert base calls and per-base scores to the flow order in Picard 3.5.0.
use super::flow_read_group_info::FlowReadGroupInfo;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_boundary::wire::JavaString;
use std::{
    collections::HashMap,
    sync::{Arc, LazyLock, Mutex},
};

// The upstream static cache is indexed by group ID only, even across headers.
static GROUPS: LazyLock<Mutex<HashMap<String, Arc<FlowReadGroupInfo>>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));
pub struct FlowBasedKeyCodec;
#[allow(non_snake_case)]
impl FlowBasedKeyCodec {
    pub fn baseArrayToKey(bases: &[u8], flow_order: &str) -> NativeResult<Vec<i32>> {
        let order = flow_order.as_bytes();
        let mut key = Vec::with_capacity(bases.len());
        let (mut start, mut guard) = (0, 0);
        while start < bases.len() {
            if order.is_empty() {
                return Err("ArithmeticException: / by zero".into());
            }
            let flow = order[key.len() % order.len()];
            let mut end = start;
            while end < bases.len() && (bases[end] == flow || bases[end] == b'N') {
                end += 1;
            }
            key.push((end - start) as i32);
            if start == end {
                guard += 1;
                if guard > order.len() {
                    return Err(format!("baseArrayToKey periodGuard tripped, on {}, flowOrder: {flow_order} This probably indicates the presence of a base (value) in the sequence that is not included in the provided flow order",String::from_utf8_lossy(bases)).into());
                }
            } else {
                guard = 0;
            }
            start = end;
        }
        Ok(key)
    }
    pub fn getKeyToBase(key: &[i32]) -> NativeResult<Vec<i32>> {
        if key.is_empty() {
            return Err(
                "ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
            );
        }
        let mut last = -1i32;
        Ok(key
            .iter()
            .map(|&n| {
                let pos = last;
                last = last.wrapping_add(n);
                pos
            })
            .collect())
    }
    pub fn getFlowToBase(order: &str, expected_length: i32) -> NativeResult<Vec<u8>> {
        let n = usize::try_from(expected_length).map_err(|_| "NegativeArraySizeException")?;
        if n > 0 && order.is_empty() {
            return Err("ArithmeticException: / by zero".into());
        }
        Ok(order
            .encode_utf16()
            .map(|v| v as u8)
            .cycle()
            .take(n)
            .collect())
    }
    pub fn keyAsString(key: &[i32]) -> JavaString {
        JavaString(
            key.iter()
                .map(|&n| n.wrapping_add(if n < 10 { 48 } else { 55 }) as u16)
                .collect(),
        )
    }
    pub fn baseArrayToKeySpace(
        bases: &[u8],
        key_length: i32,
        values: &[i8],
        default_qual: i8,
        order: &str,
    ) -> NativeResult<Vec<i8>> {
        if bases.len() != values.len() {
            return Err("IllegalArgumentException: Read and qual arrays do not match".into());
        }
        let mut result =
            vec![0; usize::try_from(key_length).map_err(|_| "NegativeArraySizeException")?];
        let order = order.as_bytes();
        let mut loc = 0;
        let mut i = 0;
        let mut last = default_qual;
        while loc < bases.len() {
            if order.is_empty() {
                return Err("ArithmeticException: / by zero".into());
            }
            let flow = order[i % order.len()];
            let start = loc;
            while loc < bases.len() && (bases[loc] == flow || bases[loc] == b'N') {
                loc += 1;
            }
            if let Some(&v) = values[start..loc].iter().min() {
                last = v;
            }
            *result
                .get_mut(i)
                .ok_or("ArrayIndexOutOfBoundsException: key length")? = last;
            i += 1;
        }
        Ok(result)
    }
    pub fn getReadGroupInfo(
        header: &SAMFileHeader,
        read: &SAMRecord,
    ) -> NativeResult<Arc<FlowReadGroupInfo>> {
        let name = read
            .getReadGroup()?
            .and_then(|g| g.getReadGroupId())
            .ok_or("NullPointerException: getReadGroup() is null")?;
        let mut groups = GROUPS.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(info) = groups.get(name) {
            return Ok(Arc::clone(info));
        }
        let group = header
            .getReadGroup(name)
            .ok_or("NullPointerException: read group is null")?;
        let info = Arc::new(FlowReadGroupInfo::new(group)?);
        groups.insert(name.to_owned(), Arc::clone(&info));
        Ok(info)
    }
    pub fn findLeftClipping(n: i32, flow2base: &[i32], key: &[i32]) -> NativeResult<[i32; 2]> {
        Self::clip(n, flow2base, key)
    }
    pub fn findRightClipping(n: i32, r_flow2base: &[i32], r_key: &[i32]) -> NativeResult<[i32; 2]> {
        Self::clip(n, r_flow2base, r_key)
    }
    fn clip(n: i32, offsets: &[i32], key: &[i32]) -> NativeResult<[i32; 2]> {
        if n == 0 {
            return Ok([0, 0]);
        }
        let mut stop = 0;
        for (i, &offset) in offsets.iter().enumerate() {
            if offset.wrapping_add(*key.get(i).ok_or("ArrayIndexOutOfBoundsException: key")?) >= n {
                stop = i;
                break;
            }
        }
        let base = offsets
            .get(stop)
            .ok_or("ArrayIndexOutOfBoundsException: flow2base")?;
        Ok([stop as i32, n.wrapping_sub(*base).wrapping_sub(1)])
    }
}
