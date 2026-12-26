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

//! In-memory BZip2 member used by HTSJDK. This port takes the default 900 kB
//! block size and writes immediately to a byte vector, without Java stream I/O.
#![allow(non_snake_case)]

use crate::{block_sort, constants::*, crc};

pub struct BZip2CompressorOutputStream {
    out: Vec<u8>,
    bsBuff: u64,
    bsLive: u8,
    combinedCRC: u32,
}

type Lengths = [u8; MAX_ALPHA_SIZE];
type Codes = [u32; MAX_ALPHA_SIZE];

impl BZip2CompressorOutputStream {
    pub fn compress(input: &[u8]) -> Vec<u8> {
        let mut encoder = Self {
            out: b"BZh9".to_vec(),
            bsBuff: 0,
            bsLive: 0,
            combinedCRC: 0,
        };
        let mut block = Vec::with_capacity(input.len().min(9 * BASEBLOCKSIZE));
        let mut start = 0;
        let mut i = 0;
        while i < input.len() {
            // The Java test is on last, which is one less than the block length.
            if block.len() > 9 * BASEBLOCKSIZE - 20 {
                encoder.endBlock(&input[start..i], &block);
                block.clear();
                start = i;
            }
            let b = input[i];
            let mut len = 1;
            while len < 255 && i + len < input.len() && input[i + len] == b {
                len += 1;
            }
            Self::writeRun(&mut block, b, len);
            i += len;
        }
        if !block.is_empty() {
            encoder.endBlock(&input[start..], &block);
        }
        encoder.endCompression()
    }

    fn writeRun(block: &mut Vec<u8>, b: u8, len: usize) {
        if len < 4 {
            block.extend_from_slice(&[b; 3][..len]);
        } else {
            block.extend_from_slice(&[b, b, b, b, (len - 4) as u8]);
        }
    }

    fn endBlock(&mut self, input: &[u8], block: &[u8]) {
        let blockCRC = crc::update(input);
        self.combinedCRC = self.combinedCRC.rotate_left(1) ^ blockCRC;
        self.bsW(24, 0x314159);
        self.bsW(24, 0x265359);
        self.bsW(32, blockCRC);
        self.bsW(1, 0);
        let (origPtr, last) = block_sort::blockSort(block);
        self.bsW(24, origPtr as u32);
        let mut inUse = [false; 256];
        for &b in block {
            inUse[b as usize] = true;
        }
        let (sfmap, alphaSize) = generateMTFValues(&last, &inUse);
        self.sendMTFValues(&sfmap, alphaSize, &inUse);
    }

    fn endCompression(mut self) -> Vec<u8> {
        self.bsW(24, 0x177245);
        self.bsW(24, 0x385090);
        self.bsW(32, self.combinedCRC);
        if self.bsLive > 0 {
            self.out.push((self.bsBuff << (8 - self.bsLive)) as u8);
        }
        self.out
    }

    #[inline]
    fn bsW(&mut self, n: u8, v: u32) {
        self.bsBuff = (self.bsBuff << n) | u64::from(v);
        self.bsLive += n;
        while self.bsLive >= 8 {
            self.bsLive -= 8;
            self.out.push((self.bsBuff >> self.bsLive) as u8);
        }
    }

    fn sendMTFValues(&mut self, sfmap: &[u16], alphaSize: usize, inUse: &[bool; 256]) {
        let nGroups = match sfmap.len() {
            0..200 => 2,
            200..600 => 3,
            600..1200 => 4,
            1200..2400 => 5,
            _ => 6,
        };
        let mut len = [[15; MAX_ALPHA_SIZE]; N_GROUPS];
        let len = &mut len[..nGroups];
        sendMTFValues0(len, alphaSize, sfmap);
        let selector = sendMTFValues1(len, alphaSize, sfmap);
        let selectorMtf = sendMTFValues2(&selector);
        let mut code = [[0; MAX_ALPHA_SIZE]; N_GROUPS];
        for t in 0..nGroups {
            hbAssignCodes(&mut code[t], &len[t][..alphaSize]);
        }
        self.sendMTFValues4(inUse);
        self.sendMTFValues5(nGroups, &selectorMtf);
        self.sendMTFValues6(len, alphaSize);
        self.sendMTFValues7(sfmap, &selector, len, &code);
    }

    fn sendMTFValues4(&mut self, inUse: &[bool; 256]) {
        let mut groups = [0u32; 16];
        for (bits, chunk) in groups.iter_mut().zip(inUse.as_chunks::<16>().0) {
            for &used in chunk {
                *bits = (*bits << 1) | u32::from(used);
            }
            self.bsW(1, u32::from(*bits != 0));
        }
        for bits in groups {
            if bits != 0 {
                self.bsW(16, bits);
            }
        }
    }

    fn sendMTFValues5(&mut self, nGroups: usize, selectorMtf: &[u8]) {
        self.bsW(3, nGroups as u32);
        self.bsW(15, selectorMtf.len() as u32);
        for &s in selectorMtf {
            self.bsW(s + 1, (2u32 << s) - 2);
        }
    }

    fn sendMTFValues6(&mut self, len: &[Lengths], alphaSize: usize) {
        for row in len {
            let mut curr = row[0];
            self.bsW(5, u32::from(curr));
            for &target in &row[..alphaSize] {
                while curr < target {
                    self.bsW(2, 2);
                    curr += 1;
                }
                while curr > target {
                    self.bsW(2, 3);
                    curr -= 1;
                }
                self.bsW(1, 0);
            }
        }
    }

    fn sendMTFValues7(
        &mut self,
        sfmap: &[u16],
        selector: &[usize],
        len: &[Lengths],
        code: &[Codes],
    ) {
        for (chunk, &t) in sfmap.chunks(G_SIZE).zip(selector) {
            for &s in chunk {
                self.bsW(len[t][s as usize], code[t][s as usize]);
            }
        }
    }
}

fn generateMTFValues(last: &[u8], inUse: &[bool; 256]) -> (Vec<u16>, usize) {
    let mut yy = [0u8; 256];
    let mut nInUse = 0;
    for (b, &used) in inUse.iter().enumerate() {
        if used {
            yy[nInUse] = b as u8;
            nInUse += 1;
        }
    }
    let mut sfmap = Vec::with_capacity(last.len() + 1);
    let mut zPend = 0;
    fn flush(sfmap: &mut Vec<u16>, mut run: usize) {
        while run != 0 {
            run -= 1;
            sfmap.push(if run & 1 == 0 { RUNA } else { RUNB });
            run >>= 1;
        }
    }
    for &b in last {
        if yy[0] == b {
            zPend += 1;
        } else {
            flush(&mut sfmap, zPend);
            zPend = 0;
            let mut j = 1;
            while yy[j] != b {
                j += 1;
            }
            yy.copy_within(0..j, 1);
            yy[0] = b;
            sfmap.push((j + 1) as u16);
        }
    }
    flush(&mut sfmap, zPend);
    sfmap.push((nInUse + 1) as u16);
    (sfmap, nInUse + 2)
}

fn sendMTFValues0(len: &mut [Lengths], alphaSize: usize, sfmap: &[u16]) {
    let mut mtfFreq = [0; MAX_ALPHA_SIZE];
    for &sym in sfmap {
        mtfFreq[sym as usize] += 1usize;
    }
    let mut remF = sfmap.len();
    let mut gs = 0;
    for nPart in (1..=len.len()).rev() {
        let tFreq = remF / nPart;
        let mut end = gs;
        let mut aFreq = 0;
        while aFreq < tFreq && end < alphaSize {
            aFreq += mtfFreq[end];
            end += 1;
        }
        if end > gs + 1 && nPart != len.len() && nPart != 1 && (len.len() - nPart) & 1 != 0 {
            end -= 1;
            aFreq -= mtfFreq[end];
        }
        len[nPart - 1][gs..end].fill(0);
        gs = end;
        remF -= aFreq;
    }
}

fn sendMTFValues1(len: &mut [Lengths], alphaSize: usize, sfmap: &[u16]) -> Vec<usize> {
    let mut selector = Vec::with_capacity(sfmap.len().div_ceil(G_SIZE));
    for _ in 0..N_ITERS {
        selector.clear();
        let mut rfreq = [[0u32; MAX_ALPHA_SIZE]; N_GROUPS];
        for chunk in sfmap.chunks(G_SIZE) {
            // The original visits the highest-numbered table first. On
            // equal cost it keeps that choice for the next iteration.
            let mut bt = 0;
            let mut bc = u32::MAX;
            for t in (0..len.len()).rev() {
                let row = &len[t];
                let cost = chunk
                    .iter()
                    .map(|&s| u32::from(row[s as usize]))
                    .sum::<u32>();
                if cost < bc {
                    bc = cost;
                    bt = t;
                }
            }
            selector.push(bt);
            for &s in chunk {
                rfreq[bt][s as usize] += 1;
            }
        }
        for (row, freq) in len.iter_mut().zip(&rfreq) {
            hbMakeCodeLengths(&mut row[..alphaSize], &freq[..alphaSize], 20);
        }
    }
    selector
}

fn sendMTFValues2(selector: &[usize]) -> Vec<u8> {
    let mut pos = [0, 1, 2, 3, 4, 5];
    let mut selectorMtf = Vec::with_capacity(selector.len());
    for &t in selector {
        let mut j = 0;
        while pos[j] != t {
            j += 1;
        }
        pos.copy_within(0..j, 1);
        pos[0] = t;
        selectorMtf.push(j as u8);
    }
    selectorMtf
}

fn hbAssignCodes(code: &mut Codes, length: &[u8]) {
    let mut vec = 0;
    for n in 1..=20 {
        for (i, &l) in length.iter().enumerate() {
            if n == l {
                code[i] = vec;
                vec += 1;
            }
        }
        vec <<= 1;
    }
}

fn hbMakeCodeLengths(len: &mut [u8], freq: &[u32], maxLen: u8) {
    let mut heap = [0usize; MAX_ALPHA_SIZE + 1];
    let mut weight = [0u32; 2 * MAX_ALPHA_SIZE];
    let mut parent = [0usize; 2 * MAX_ALPHA_SIZE];
    let alphaSize = len.len();
    for (i, &f) in freq.iter().enumerate() {
        weight[i + 1] = f.max(1) << 8;
    }
    loop {
        let mut nNodes = alphaSize;
        let mut nHeap = 0;
        for i in 1..=alphaSize {
            upheap(&mut heap, &weight, &mut nHeap, i);
        }
        while nHeap > 1 {
            let n1 = downheap(&mut heap, &weight, &mut nHeap);
            let n2 = downheap(&mut heap, &weight, &mut nHeap);
            nNodes += 1;
            parent[n1] = nNodes;
            parent[n2] = nNodes;
            let (a, b) = (weight[n1], weight[n2]);
            weight[nNodes] = ((a & !255) + (b & !255)) | (1 + (a & 255).max(b & 255));
            upheap(&mut heap, &weight, &mut nHeap, nNodes);
        }
        let mut tooLong = false;
        for (i, length) in len.iter_mut().enumerate() {
            let mut k = i + 1;
            let mut depth = 0;
            while k != nNodes {
                k = parent[k];
                depth += 1;
            }
            *length = depth;
            tooLong |= depth > maxLen;
        }
        if !tooLong {
            return;
        }
        // 1.26.2 excludes the last leaf in its rescaling loop.
        for w in &mut weight[1..alphaSize] {
            *w = (1 + (*w >> 9)) << 8;
        }
    }
}

fn upheap(heap: &mut [usize], weight: &[u32], size: &mut usize, node: usize) {
    *size += 1;
    let mut k = *size;
    while weight[node] < weight[heap[k / 2]] {
        heap[k] = heap[k / 2];
        k /= 2;
    }
    heap[k] = node;
}

fn downheap(heap: &mut [usize], weight: &[u32], size: &mut usize) -> usize {
    let top = heap[1];
    let tmp = heap[*size];
    *size -= 1;
    let mut k = 1;
    while 2 * k <= *size {
        let mut child = 2 * k;
        if child < *size && weight[heap[child + 1]] < weight[heap[child]] {
            child += 1;
        }
        if weight[tmp] < weight[heap[child]] {
            break;
        }
        heap[k] = heap[child];
        k = child;
    }
    heap[k] = tmp;
    top
}
