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

// Same forward (non-reflected) table and initial/final complements as CRC.java.
const CRC32_TABLE: [u32; 256] = {
    let mut table = [0; 256];
    let mut i = 0;
    while i < 256 {
        let mut bits = (i as u32) << 24;
        let mut j = 0;
        while j < 8 {
            bits = if bits >> 31 == 0 {
                bits << 1
            } else {
                (bits << 1) ^ 0x04c11db7
            };
            j += 1;
        }
        table[i] = bits;
        i += 1;
    }
    table
};

pub fn update(bytes: &[u8]) -> u32 {
    let mut crc = u32::MAX;
    for &b in bytes {
        crc = (crc << 8) ^ CRC32_TABLE[((crc >> 24) as u8 ^ b) as usize];
    }
    !crc
}
