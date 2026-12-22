//! Stable ordering for object arrays whose comparison results can wrap.
//!
//! An overflowing subtraction can break transitivity. In that case even the
//! order of comparisons matters, including where the Java sort rejects a run.
//! Use a permutation so no object is cloned or moved until the sort succeeds.
use crate::java::lang::throwable::{JResult, JavaException};

const MIN_MERGE: usize = 32;
const GALLOP: usize = 7;

pub fn sort_by<T>(items: &mut [T], compare: impl Fn(&T, &T) -> i32) -> JResult<()> {
    let n = items.len();
    if n < 2 {
        return Ok(());
    }
    let mut order: Vec<usize> = (0..n).collect();
    let mut sorter = Sorter {
        cmp: |a: usize, b: usize| compare(&items[a], &items[b]),
        threshold: GALLOP,
        scratch: Vec::new(),
    };
    sorter.sort(&mut order)?;
    // order[d] is the source position for destination d.
    for start in 0..n {
        let mut dest = start;
        while order[dest] != start {
            let src = order[dest];
            items.swap(dest, src);
            order[dest] = dest;
            dest = src;
        }
        order[dest] = dest;
    }
    Ok(())
}

fn min_run(mut n: usize) -> usize {
    let mut tail = 0;
    while n >= MIN_MERGE {
        tail |= n & 1;
        n >>= 1
    }
    n + tail
}
fn invalid() -> JavaException {
    JavaException {
        class: "java.lang.IllegalArgumentException",
        message: Some("Comparison method violates its general contract!".into()),
    }
}

struct Sorter<F> {
    cmp: F,
    threshold: usize,
    scratch: Vec<usize>,
}
impl<F: Fn(usize, usize) -> i32> Sorter<F> {
    fn sort(&mut self, values: &mut [usize]) -> JResult<()> {
        let target = min_run(values.len());
        let mut runs: Vec<(usize, usize)> = Vec::new();
        let mut base = 0;
        while base < values.len() {
            let len = self.run(&mut values[base..], target);
            runs.push((base, len));
            base += len;
            while runs.len() >= 2 {
                let mut k = runs.len() - 2;
                let len = |i: usize| runs[i].1;
                if k >= 1 && len(k - 1) <= len(k) + len(k + 1)
                    || k >= 2 && len(k - 2) <= len(k - 1) + len(k)
                {
                    if len(k - 1) < len(k + 1) {
                        k -= 1
                    }
                } else if len(k) > len(k + 1) {
                    break;
                }
                self.combine(values, &mut runs, k)?;
            }
        }
        while runs.len() >= 2 {
            let mut k = runs.len() - 2;
            if k > 0 && runs[k - 1].1 < runs[k + 1].1 {
                k -= 1
            }
            self.combine(values, &mut runs, k)?;
        }
        Ok(())
    }
    fn run(&self, values: &mut [usize], target: usize) -> usize {
        if values.len() < 2 {
            return values.len();
        }
        let descending = (self.cmp)(values[1], values[0]) < 0;
        let mut end = 2;
        while end < values.len() && ((self.cmp)(values[end], values[end - 1]) < 0) == descending {
            end += 1
        }
        if descending {
            values[..end].reverse()
        }
        while end < target.min(values.len()) {
            let pivot = values[end];
            let (mut lo, mut hi) = (0, end);
            while lo < hi {
                let middle = (lo + hi) / 2;
                if (self.cmp)(pivot, values[middle]) < 0 {
                    hi = middle
                } else {
                    lo = middle + 1
                }
            }
            values[lo..=end].rotate_right(1);
            end += 1;
        }
        end
    }
    fn combine(
        &mut self,
        values: &mut [usize],
        runs: &mut Vec<(usize, usize)>,
        k: usize,
    ) -> JResult<()> {
        let start = runs[k].0;
        let (mid, right) = runs.remove(k + 1);
        runs[k].1 += right;
        let lo = start + self.bound(values[mid], &values[start..mid], true, false);
        if lo == mid {
            return Ok(());
        }
        let hi = mid + self.bound(values[mid - 1], &values[mid..mid + right], false, true);
        if hi == mid {
            return Ok(());
        }
        let count = mid - lo;
        if count <= hi - mid {
            self.forward(&mut values[lo..hi], count)
        } else {
            self.backward(&mut values[lo..hi], count)
        }
    }
    // Exponential search from one end followed by binary search on the
    // bracket. Upper bounds include equal keys, lower bounds exclude them.
    fn bound(&self, key: usize, run: &[usize], upper: bool, from_end: bool) -> usize {
        let before = |i: usize| {
            let c = (self.cmp)(key, run[i]);
            if upper { c >= 0 } else { c > 0 }
        };
        let n = run.len();
        if n == 0 {
            return 0;
        }
        let (mut lo, mut hi) = (0, n);
        let mut step = 1;
        if from_end {
            if before(n - 1) {
                return n;
            }
            hi = n - 1;
            while step < n {
                let x = n - 1 - step;
                if before(x) {
                    lo = x + 1;
                    break;
                }
                hi = x;
                step = step * 2 + 1;
            }
        } else {
            if !before(0) {
                return 0;
            }
            lo = 1;
            while step < n {
                if !before(step) {
                    hi = step;
                    break;
                }
                lo = step + 1;
                step = step * 2 + 1;
            }
        }
        while lo < hi {
            let x = (lo + hi) / 2;
            if before(x) { lo = x + 1 } else { hi = x }
        }
        lo
    }
    fn forward(&mut self, a: &mut [usize], mid: usize) -> JResult<()> {
        self.scratch.clear();
        self.scratch.extend_from_slice(&a[..mid]);
        let left = &self.scratch;
        let (mut i, mut j, mut d) = (0, mid, 0);
        a[d] = a[j];
        d += 1;
        j += 1;
        let mut g = self.threshold;
        'outer: while j < a.len() && mid - i > 1 {
            let (mut l, mut r) = (0, 0);
            while (l | r) < g {
                if (self.cmp)(a[j], left[i]) < 0 {
                    a[d] = a[j];
                    d += 1;
                    j += 1;
                    r += 1;
                    l = 0;
                    if j == a.len() {
                        break 'outer;
                    }
                } else {
                    a[d] = left[i];
                    i += 1;
                    d += 1;
                    l += 1;
                    r = 0;
                    if mid - i == 1 {
                        break 'outer;
                    }
                }
            }
            loop {
                l = self.bound(a[j], &left[i..], true, false);
                a[d..d + l].copy_from_slice(&left[i..i + l]);
                i += l;
                d += l;
                if mid - i <= 1 {
                    break 'outer;
                }
                a[d] = a[j];
                j += 1;
                d += 1;
                if j == a.len() {
                    break 'outer;
                }
                r = self.bound(left[i], &a[j..], false, false);
                a.copy_within(j..j + r, d);
                j += r;
                d += r;
                if j == a.len() {
                    break 'outer;
                }
                a[d] = left[i];
                i += 1;
                d += 1;
                if mid - i == 1 {
                    break 'outer;
                }
                g = g.saturating_sub(1);
                if l < GALLOP && r < GALLOP {
                    break;
                }
            }
            g += 2;
        }
        self.threshold = g.max(1);
        if i == mid {
            return Err(invalid());
        }
        if mid - i == 1 {
            a.copy_within(j.., d);
            a[a.len() - 1] = left[i];
        } else {
            a[d..].copy_from_slice(&left[i..])
        }
        Ok(())
    }
    fn backward(&mut self, a: &mut [usize], mid: usize) -> JResult<()> {
        self.scratch.clear();
        self.scratch.extend_from_slice(&a[mid..]);
        let right = &self.scratch;
        let (mut i, mut j, mut d) = (mid, right.len(), a.len());
        d -= 1;
        i -= 1;
        a[d] = a[i];
        let mut g = self.threshold;
        'outer: while i > 0 && j > 1 {
            let (mut l, mut r) = (0, 0);
            while (l | r) < g {
                d -= 1;
                if (self.cmp)(right[j - 1], a[i - 1]) < 0 {
                    i -= 1;
                    a[d] = a[i];
                    l += 1;
                    r = 0;
                    if i == 0 {
                        break 'outer;
                    }
                } else {
                    j -= 1;
                    a[d] = right[j];
                    r += 1;
                    l = 0;
                    if j == 1 {
                        break 'outer;
                    }
                }
            }
            loop {
                l = i - self.bound(right[j - 1], &a[..i], true, true);
                d -= l;
                a.copy_within(i - l..i, d);
                i -= l;
                if i == 0 {
                    break 'outer;
                }
                d -= 1;
                j -= 1;
                a[d] = right[j];
                if j == 1 {
                    break 'outer;
                }
                r = j - self.bound(a[i - 1], &right[..j], false, true);
                d -= r;
                a[d..d + r].copy_from_slice(&right[j - r..j]);
                j -= r;
                if j <= 1 {
                    break 'outer;
                }
                d -= 1;
                i -= 1;
                a[d] = a[i];
                if i == 0 {
                    break 'outer;
                }
                g = g.saturating_sub(1);
                if l < GALLOP && r < GALLOP {
                    break;
                }
            }
            g += 2;
        }
        self.threshold = g.max(1);
        if j == 0 {
            return Err(invalid());
        }
        if j == 1 {
            a.copy_within(..i, 1);
            a[0] = right[0];
        } else {
            a[..d].copy_from_slice(&right[..j])
        }
        Ok(())
    }
}
