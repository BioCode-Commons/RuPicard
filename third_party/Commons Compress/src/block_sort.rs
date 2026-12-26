// Licensed to the Apache Software Foundation (ASF) under one or more
// contributor license agreements. See the NOTICE file distributed with
// this work for additional information regarding copyright ownership.
// The ASF licenses this file to You under the Apache License, Version 2.0
// (the "License"). You may not use this file except in compliance with the
// License. You may obtain a copy of the License at
//
//     https://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// Modified from Commons Compress 1.26.2 for in-memory CRAM encoding in Rust.

#![allow(non_snake_case)]

use crate::constants::NUM_OVERSHOOT_BYTES;

// Both paths sort cyclic suffixes. Exact ties can change origPtr even
// when the resulting byte column is identical, so retain both sorts.
pub fn blockSort(block: &[u8]) -> (usize, Vec<u8>) {
    debug_assert!(!block.is_empty());
    let n = block.len();
    let fmap = if n < 10_000 {
        fallbackSort(block)
    } else {
        mainSort(block).unwrap_or_else(|| fallbackSort(block))
    };
    let mut origPtr = 0;
    let mut last = Vec::with_capacity(n);
    for (i, &p) in fmap.iter().enumerate() {
        if p == 0 {
            origPtr = i;
        }
        last.push(block[if p == 0 { n - 1 } else { p - 1 }]);
    }
    (origPtr, last)
}

fn fallbackSort(block: &[u8]) -> Vec<usize> {
    let n = block.len();
    let mut ftab = [0usize; 256];
    for &b in block {
        ftab[b as usize] += 1;
    }
    for i in 1..256 {
        ftab[i] += ftab[i - 1];
    }
    let mut fmap = vec![0; n];
    let mut bhtab = vec![false; n + 1];
    bhtab[n] = true;
    for (i, &b) in block[n - 1..].iter().chain(&block[..n - 1]).enumerate() {
        ftab[b as usize] -= 1;
        fmap[ftab[b as usize]] = i;
    }
    for pos in ftab {
        bhtab[pos] = true;
    }
    let mut eclass = vec![0; n];
    let mut stack = Vec::with_capacity(24);
    let mut h = 1;
    while h <= n {
        let mut start = 0;
        for (i, &offset) in fmap.iter().enumerate() {
            if bhtab[i] {
                start = i;
            }
            eclass[if offset < h {
                offset + n - h
            } else {
                offset - h
            }] = start;
        }
        let mut lo = 0;
        let mut done = true;
        while lo < n {
            let mut end = lo + 1;
            while !bhtab[end] {
                end += 1;
            }
            if end > lo + 1 {
                done = false;
                fallbackQSort3(&mut fmap, &eclass, lo, end, &mut stack);
                for i in lo + 1..end {
                    if eclass[fmap[i]] != eclass[fmap[i - 1]] {
                        bhtab[i] = true;
                    }
                }
            }
            lo = end;
        }
        if done {
            break;
        }
        h *= 2;
    }
    // Undo the one-byte shift of the initial fallback radix sort.
    for p in &mut fmap {
        *p = if *p == 0 { n - 1 } else { *p - 1 };
    }
    fmap
}

// Half-open ranges avoid negative indexes when a partition is empty.
// The pivot sequence, partition order and tie ordering affect origPtr on
// periodic input even when every byte of the last column is unchanged.
fn fallbackQSort3(
    fmap: &mut [usize],
    eclass: &[usize],
    lo: usize,
    end: usize,
    stack: &mut Vec<(usize, usize)>,
) {
    let mut r = 0;
    stack.push((lo, end));
    while let Some((lo, end)) = stack.pop() {
        if end - lo <= 10 {
            fallbackSimpleSort(&mut fmap[lo..end], eclass);
            continue;
        }
        r = (r * 7621 + 1) % 32768;
        let pivot = match r % 3 {
            0 => lo,
            1 => (lo + end - 1) / 2,
            _ => end - 1,
        };
        let med = eclass[fmap[pivot]];
        let (n, m) = partition3(fmap, lo, end, med, |i| eclass[i]);
        let left = (lo, n);
        let right = (m, end);
        if left.1 - lo > end - right.0 {
            stack.extend([left, right]);
        } else {
            stack.extend([right, left]);
        }
    }
}

fn partition3<T: Ord + Copy>(
    fmap: &mut [usize],
    lo: usize,
    end: usize,
    med: T,
    key: impl Fn(usize) -> T,
) -> (usize, usize) {
    let (mut unLo, mut ltLo, mut unHi, mut gtHi) = (lo, lo, end, end);
    loop {
        while unLo < unHi && key(fmap[unLo]) <= med {
            if key(fmap[unLo]) == med {
                fmap.swap(unLo, ltLo);
                ltLo += 1;
            }
            unLo += 1;
        }
        while unLo < unHi && key(fmap[unHi - 1]) >= med {
            unHi -= 1;
            if key(fmap[unHi]) == med {
                gtHi -= 1;
                fmap.swap(unHi, gtHi);
            }
        }
        if unLo == unHi {
            break;
        }
        unHi -= 1;
        fmap.swap(unLo, unHi);
        unLo += 1;
    }
    let n = (ltLo - lo).min(unLo - ltLo);
    for i in 0..n {
        fmap.swap(lo + i, unLo - n + i);
    }
    let m = (end - gtHi).min(gtHi - unHi);
    for i in 0..m {
        fmap.swap(unHi + i, end - m + i);
    }
    (lo + (unLo - ltLo), end - (gtHi - unHi))
}

struct MainSort {
    block: Vec<u8>,
    quadrant: Vec<u16>,
    n: usize,
    workDone: usize,
}

fn mainSort(input: &[u8]) -> Option<Vec<usize>> {
    let n = input.len();
    let mut block = Vec::with_capacity(n + NUM_OVERSHOOT_BYTES + 1);
    block.push(input[n - 1]);
    block.extend_from_slice(input);
    block.extend_from_slice(&input[..NUM_OVERSHOOT_BYTES]);
    let mut state = MainSort {
        block,
        quadrant: vec![0; n + NUM_OVERSHOOT_BYTES],
        n,
        workDone: 0,
    };
    let mut fmap = vec![0; n];
    let mut ftab = vec![0; 65537];
    let pair = |i: usize| (usize::from(state.block[i + 1]) << 8) | usize::from(state.block[i + 2]);
    for i in 0..n {
        ftab[pair(i)] += 1;
    }
    for i in 1..ftab.len() {
        ftab[i] += ftab[i - 1];
    }
    for i in 0..n {
        let bucket = pair(i);
        ftab[bucket] -= 1;
        fmap[ftab[bucket]] = i;
    }
    let mut runningOrder: [usize; 256] = std::array::from_fn(|i| i);
    let size = |b: usize| ftab[(b + 1) << 8] - ftab[b << 8];
    for h in [121, 40, 13, 4, 1] {
        for i in h..256 {
            let v = runningOrder[i];
            let mut j = i;
            while j >= h && size(runningOrder[j - h]) > size(v) {
                runningOrder[j] = runningOrder[j - h];
                j -= h;
            }
            runningOrder[j] = v;
        }
    }
    let mut bigDone = [false; 256];
    let mut copy = [0; 256];
    let mut stack = Vec::with_capacity(32);
    for (i, &ss) in runningOrder.iter().enumerate() {
        let start = ftab[ss << 8];
        let end = ftab[(ss + 1) << 8];
        for (j, &done) in bigDone.iter().enumerate() {
            if !done {
                let sb = (ss << 8) + j;
                let (lo, hi) = (ftab[sb], ftab[sb + 1]);
                if hi > lo + 1 {
                    state.mainQSort3(&mut fmap, lo, hi, &mut stack)?;
                }
            }
            copy[j] = ftab[(j << 8) + ss];
        }
        // Populate the preceding symbol buckets in their current order.
        for j in start..end {
            let k = fmap[j];
            let prev = usize::from(state.block[k]);
            if !bigDone[prev] {
                fmap[copy[prev]] = if k == 0 { n - 1 } else { k - 1 };
                copy[prev] += 1;
            }
        }
        bigDone[ss] = true;
        if i < 255 {
            let mut shifts = 0;
            while (end - start) >> shifts > 65534 {
                shifts += 1;
            }
            for (j, &p) in fmap[start..end].iter().enumerate() {
                let qVal = (j >> shifts) as u16;
                state.quadrant[p] = qVal;
                if p < NUM_OVERSHOOT_BYTES {
                    state.quadrant[p + n] = qVal;
                }
            }
        }
    }
    Some(fmap)
}

impl MainSort {
    fn mainQSort3(
        &mut self,
        fmap: &mut [usize],
        lo: usize,
        end: usize,
        stack: &mut Vec<(usize, usize, usize)>,
    ) -> Option<()> {
        stack.push((lo, end, 2));
        while let Some((lo, end, d)) = stack.pop() {
            if end - lo <= 20 || d > 10 {
                self.mainSimpleSort(&mut fmap[lo..end], d)?;
                continue;
            }
            let key = |p: usize| self.block[p + d + 1];
            let a = key(fmap[lo]);
            let b = key(fmap[end - 1]);
            let c = key(fmap[(lo + end - 1) / 2]);
            let med = a.max(b).min(a.min(b).max(c));
            let (n, m) = partition3(fmap, lo, end, med, key);
            stack.extend([(lo, n, d), (n, m, d + 1), (m, end, d)]);
        }
        Some(())
    }

    fn mainSimpleSort(&mut self, fmap: &mut [usize], d: usize) -> Option<()> {
        const INCS: [usize; 13] = [
            1, 4, 13, 40, 121, 364, 1093, 3280, 9841, 29524, 88573, 265720, 797161,
        ];
        for h in INCS.into_iter().rev() {
            for i in h..fmap.len() {
                let v = fmap[i];
                let mut j = i;
                while j >= h && self.mainGtU(fmap[j - h] + d, v + d) {
                    fmap[j] = fmap[j - h];
                    j -= h;
                }
                fmap[j] = v;
                if self.workDone > 30 * (self.n - 1) {
                    // The Java fallback also discards this partial ordering.
                    return None;
                }
            }
        }
        Some(())
    }

    fn mainGtU(&mut self, mut a: usize, mut b: usize) -> bool {
        for k in 1..=6 {
            if self.block[a + k] != self.block[b + k] {
                return self.block[a + k] > self.block[b + k];
            }
        }
        a += 6;
        b += 6;
        for _ in (0..self.n - 1).step_by(4) {
            for k in 0..4 {
                if self.block[a + k + 1] != self.block[b + k + 1] {
                    return self.block[a + k + 1] > self.block[b + k + 1];
                }
                if self.quadrant[a + k] != self.quadrant[b + k] {
                    return self.quadrant[a + k] > self.quadrant[b + k];
                }
            }
            a += 4;
            b += 4;
            if a >= self.n {
                a -= self.n;
            }
            if b >= self.n {
                b -= self.n;
            }
            self.workDone += 1;
        }
        false
    }
}

fn fallbackSimpleSort(fmap: &mut [usize], eclass: &[usize]) {
    for step in [4, 1] {
        for i in (0..fmap.len().saturating_sub(step)).rev() {
            let tmp = fmap[i];
            let mut j = i;
            while j + step < fmap.len() && eclass[tmp] > eclass[fmap[j + step]] {
                fmap[j] = fmap[j + step];
                j += step;
            }
            fmap[j] = tmp;
        }
    }
}
