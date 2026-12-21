// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Commons Math 3.6.1 integer, uniform and permutation streams.
use crate::error::MathError;
const N: usize = 624;
const INIT: u32 = 1_812_433_253;
const HIGH: u32 = 0x8000_0000;

pub trait RandomGenerator {
    fn next_u32(&mut self) -> u32;
    /// Commons Math BitsStreamGenerator uses two groups of 26 bits.
    fn next_double(&mut self) -> f64 {
        let top = u64::from(self.next_u32() >> 6);
        let low = u64::from(self.next_u32() >> 6);
        ((top << 26) | low) as f64 / ((1_u64 << 52) as f64)
    }
    fn next_int(&mut self, bound: i32) -> Result<i32, MathError> {
        if bound < 1 {
            return Err(MathError::NonPositiveSize);
        }
        let n = bound as u32;
        loop {
            let bits = self.next_u32() >> 1;
            if n.is_power_of_two() {
                return Ok(((u64::from(bits) * u64::from(n)) >> 31) as i32);
            }
            let value = bits % n;
            if bits - value + (n - 1) < HIGH {
                return Ok(value as i32);
            }
        }
    }
    /// Shuffle the entire range and retain its prefix, even for small k.
    fn next_permutation(&mut self, n: i32, k: i32) -> Result<Vec<i32>, MathError> {
        if k > n {
            return Err(MathError::SampleTooLarge);
        }
        if k <= 0 {
            return Err(MathError::NonPositiveSize);
        }
        let mut values: Vec<_> = (0..n).collect();
        for i in (1..n).rev() {
            let j = self.next_int(i + 1)?;
            values.swap(i as usize, j as usize);
        }
        values.truncate(k as usize);
        Ok(values)
    }
}

#[derive(Debug, Clone)]
pub struct Well19937c {
    v: [u32; N],
    index: usize,
}
impl Well19937c {
    pub fn from_i64(seed: i64) -> Self {
        Self::init(&[(seed >> 32) as u32, seed as u32])
    }
    pub fn from_i32(seed: i32) -> Self {
        Self::init(&[seed as u32])
    }
    fn init(words: &[u32]) -> Self {
        let mut v = [0; N];
        v[..words.len()].copy_from_slice(words);
        for i in words.len()..N {
            // Java promotes a signed int to long before the arithmetic shift.
            let x = v[i - words.len()] as i32;
            v[i] = ((x ^ (x >> 30)) as u32)
                .wrapping_mul(INIT)
                .wrapping_add(i as u32);
        }
        Self { v, index: 0 }
    }
}
impl RandomGenerator for Well19937c {
    fn next_u32(&mut self) -> u32 {
        let i = self.index;
        let prev = (i + N - 1) % N;
        let prev2 = (i + N - 2) % N;
        let a = self.v[i];
        let b = self.v[(i + 70) % N];
        let c = self.v[(i + 179) % N];
        let d = self.v[(i + 449) % N];
        let z0 = (self.v[prev] & HIGH) | (self.v[prev2] & !HIGH);
        let z1 = a ^ (a << 25) ^ b ^ (b >> 27);
        let z2 = (c >> 9) ^ d ^ (d >> 1);
        let z3 = z1 ^ z2;
        let mut z = z0 ^ z1 ^ (z1 << 9) ^ z2 ^ (z2 << 21) ^ z3 ^ (z3 >> 21);
        self.v[i] = z3;
        self.v[prev] = z;
        self.v[prev2] &= HIGH;
        self.index = prev;
        z ^= (z << 7) & 0xe46e_1700;
        z ^ ((z << 15) & 0x9b86_8000)
    }
}

#[derive(Debug, Clone)]
pub struct MersenneTwister {
    v: [u32; N],
    index: usize,
}
impl MersenneTwister {
    /// Match the Java int overload used by Picard fingerprint metrics.
    pub fn from_i32(seed: i32) -> Self {
        let mut v = [0; N];
        v[0] = seed as u32;
        let mut x = i64::from(seed);
        for (i, word) in v.iter_mut().enumerate().skip(1) {
            *word = ((x ^ (x >> 30)) as u32)
                .wrapping_mul(INIT)
                .wrapping_add(i as u32);
            x = i64::from(*word);
        }
        Self { v, index: N }
    }
    /// A long seed always uses the two-word initialization, even for 42L.
    pub fn from_i64(seed: i64) -> Self {
        let words = [(seed >> 32) as u32, seed as u32];
        let mut mt = Self::from_i32(19650218);
        let v = &mut mt.v;
        let mut i = 1;
        for step in 0..(2 * N - 1) {
            let x = v[i - 1] ^ (v[i - 1] >> 30);
            v[i] = if step < N {
                let j = step % 2;
                (v[i] ^ x.wrapping_mul(1664525))
                    .wrapping_add(words[j])
                    .wrapping_add(j as u32)
            } else {
                (v[i] ^ x.wrapping_mul(1566083941)).wrapping_sub(i as u32)
            };
            i += 1;
            if i == N {
                v[0] = v[N - 1];
                i = 1;
            }
        }
        v[0] = HIGH;
        mt
    }
}
impl RandomGenerator for MersenneTwister {
    fn next_u32(&mut self) -> u32 {
        if self.index == N {
            for i in 0..N {
                let joined = (self.v[i] & HIGH) | (self.v[(i + 1) % N] & !HIGH);
                self.v[i] = self.v[(i + 397) % N]
                    ^ (joined >> 1)
                    ^ if joined & 1 == 1 { 0x9908_b0df } else { 0 };
            }
            self.index = 0;
        }
        let mut x = self.v[self.index];
        self.index += 1;
        x ^= x >> 11;
        x ^= (x << 7) & 0x9d2c_5680;
        x ^= (x << 15) & 0xefc6_0000;
        x ^ (x >> 18)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn known_streams() {
        let mut w = Well19937c::from_i64(51);
        assert_eq!([w.next_u32(), w.next_u32()], [2678396412, 485812939]);
        assert_eq!(Well19937c::from_i64(51).next_double(), 0.6236127482818385);
        assert_eq!(MersenneTwister::from_i32(42).next_u32(), 1608637542);
        assert_eq!(MersenneTwister::from_i64(42).next_u32(), 1863668629);
    }
    #[test]
    fn int_and_long_diverge() {
        let mut a = MersenneTwister::from_i32(42);
        let mut b = MersenneTwister::from_i64(42);
        assert_eq!(a.next_permutation(2, 3), Err(MathError::SampleTooLarge));
        for rng in [&mut a, &mut b] {
            assert_eq!(rng.next_permutation(3, 3).unwrap(), [2, 1, 0]);
        }
        assert_eq!(a.next_permutation(3, 3).unwrap(), [1, 0, 2]);
        assert_eq!(b.next_permutation(3, 3).unwrap(), [2, 0, 1]);
    }
}
