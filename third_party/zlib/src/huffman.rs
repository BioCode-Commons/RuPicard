//! RFC 1951 block emission for the BFQ gzip stream. Errors can leave output
//! ending between blocks. Matching the reference requires the same tree ties,
//! the same block choice, and the same complete bytes at each such boundary.

#[derive(Clone, Copy, Debug)]
pub(crate) enum Token {
    Literal(u8),
    Match { len: u16, distance: u16 },
}

const END: usize = 256;
const LENGTHS: usize = 286;
const DISTANCES: usize = 30;
const ORDER: [usize; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

#[derive(Default, Clone, Copy)]
struct Code {
    value: u16,
    width: u8,
}

// DEFLATE sends Huffman codes most significant bit first inside a stream
// otherwise packed least significant bit first.
const fn canonical<const N: usize>(widths: &[u8; N]) -> [Code; N] {
    let mut next = [0u16; 16];
    let mut i = 0;
    while i < N {
        next[widths[i] as usize] += 1;
        i += 1;
    }
    let mut first = 0u16;
    i = 1;
    while i < next.len() {
        let count = next[i];
        next[i] = first;
        first = (first + count) << 1;
        i += 1;
    }
    let mut codes = [Code { value: 0, width: 0 }; N];
    i = 0;
    while i < N {
        let width = widths[i];
        if width != 0 {
            let bits = next[width as usize];
            codes[i] = Code {
                value: bits.reverse_bits() >> (16 - width),
                width,
            };
            next[width as usize] += 1;
        }
        i += 1;
    }
    codes
}

const FIXED: [Code; 288] = {
    let mut widths = [8; 288];
    let mut i = 144;
    while i < 256 {
        widths[i] = 9;
        i += 1;
    }
    while i < 280 {
        widths[i] = 7;
        i += 1;
    }
    canonical(&widths)
};
const FIXED_DIST: [Code; 32] = canonical(&[5; 32]);

#[derive(Default, Clone, Copy)]
struct Node {
    weight: u32,
    height: u8,
    parent: usize,
    width: u8,
}

// A heap with explicit ties is needed here. The shorter subtree wins for
// equal weights. A parent stays put on a tie with both children, but the
// right child wins a tie between the children when moving up.
fn sift(heap: &mut [usize], nodes: &[Node], mut at: usize) {
    let key = |i: usize| (nodes[i].weight, nodes[i].height);
    let item = heap[at];
    while 2 * at + 1 < heap.len() {
        let mut child = 2 * at + 1;
        if child + 1 < heap.len() && key(heap[child + 1]) <= key(heap[child]) {
            child += 1;
        }
        if key(item) <= key(heap[child]) {
            break;
        }
        heap[at] = heap[child];
        at = child;
    }
    heap[at] = item;
}

// The result includes zero-width gaps, up to and including the final leaf.
fn tree<const N: usize>(counts: &[u32; N], limit: u8) -> ([u8; N], usize) {
    let mut nodes = [Node::default(); 2 * LENGTHS - 1];
    let mut heap = Vec::with_capacity(N);
    let mut used = 0;
    for (i, &weight) in counts.iter().enumerate() {
        if weight != 0 {
            nodes[i].weight = weight;
            heap.push(i);
            used = i + 1;
        }
    }
    // Two codes are emitted even for an unused distance alphabet. These
    // dummy leaves do not contribute to the payload cost.
    while heap.len() < 2 {
        let dummy = if used < 3 { used } else { 0 };
        used = used.max(dummy + 1);
        nodes[dummy].weight = 1;
        heap.push(dummy);
    }
    for at in (0..heap.len() / 2).rev() {
        sift(&mut heap, &nodes, at);
    }
    let mut order = Vec::with_capacity(2 * heap.len() - 2);
    let mut parent = N;
    while heap.len() > 1 {
        let a = heap.swap_remove(0);
        sift(&mut heap, &nodes, 0);
        let b = heap[0];
        nodes[parent].weight = nodes[a].weight + nodes[b].weight;
        nodes[parent].height = 1 + nodes[a].height.max(nodes[b].height);
        nodes[a].parent = parent;
        nodes[b].parent = parent;
        order.extend([a, b]);
        heap[0] = parent;
        parent += 1;
        sift(&mut heap, &nodes, 0);
    }
    let mut widths = [0u8; N];
    let mut levels = [0usize; 16];
    let mut excess = 0i32;
    for &i in order.iter().rev() {
        let width = nodes[nodes[i].parent].width + 1;
        if width > limit {
            excess += 1;
        }
        nodes[i].width = width.min(limit);
        if i < N {
            widths[i] = nodes[i].width;
            levels[usize::from(widths[i])] += 1;
        }
    }
    if excess > 0 {
        // Clamping overlong paths counts both leaves and interior nodes.
        // Split the deepest shorter code into two and remove one overfull
        // leaf at the limit. Reassign the widths in heap removal order.
        let deepest = usize::from(limit);
        while excess > 0 {
            let mut level = deepest - 1;
            while levels[level] == 0 {
                level -= 1;
            }
            levels[level] -= 1;
            levels[level + 1] += 2;
            levels[deepest] -= 1;
            excess -= 2;
        }
        let mut leaves = order.into_iter().filter(|&i| i < N);
        for width in (1..=limit).rev() {
            for _ in 0..levels[usize::from(width)] {
                widths[leaves.next().expect("leaf for each code")] = width;
            }
        }
    }
    (widths, used)
}

#[derive(Clone, Copy)]
struct Symbol {
    index: usize,
    extra: Code,
}

impl Symbol {
    fn new(index: usize, value: u16, width: u8) -> Self {
        Self {
            index,
            extra: Code { value, width },
        }
    }

    // Consecutive length ranges come in groups of four, distances in pairs.
    // Each new group consumes one more low bit as extra payload.
    fn range(v: u16, group_bits: u8, offset: usize) -> Self {
        let width = (v.max(1).ilog2() as u8).saturating_sub(group_bits);
        let index = offset + (usize::from(width) << group_bits) + usize::from(v >> width);
        Self::new(index, v & ((1 << width) - 1), width)
    }
    fn pair(len: u16, distance: u16) -> (Self, Self) {
        let length = if len == 258 {
            Self::new(285, 0, 0)
        } else {
            Self::range(len - 3, 2, 257)
        };
        (length, Self::range(distance - 1, 1, 0))
    }
}

// Each alphabet is run-length encoded separately. The first nonzero width
// is explicit. Code 16 repeats it 3..6 times, while 17 and 18 encode zeros.
fn describe(mut widths: &[u8], out: &mut Vec<Symbol>) {
    while let Some(&width) = widths.first() {
        let mut n = widths.iter().take_while(|&&w| w == width).count();
        widths = &widths[n..];
        if width == 0 {
            while n >= 11 {
                let run = n.min(138);
                out.push(Symbol::new(18, (run - 11) as u16, 7));
                n -= run;
            }
            if n >= 3 {
                out.push(Symbol::new(17, (n - 3) as u16, 3));
                n = 0;
            }
        } else {
            out.push(Symbol::new(usize::from(width), 0, 0));
            n -= 1;
            while n >= 3 {
                let run = n.min(6);
                out.push(Symbol::new(16, (run - 3) as u16, 2));
                n -= run;
            }
        }
        for _ in 0..n {
            out.push(Symbol::new(usize::from(width), 0, 0));
        }
    }
}

fn cost(counts: &[u32], codes: &[Code]) -> usize {
    counts
        .iter()
        .zip(codes)
        .map(|(&n, c)| n as usize * usize::from(c.width))
        .sum()
}

#[derive(Default)]
pub(crate) struct Bits {
    bytes: Vec<u8>,
    carry: u32,
    used: u8,
}

impl Bits {
    fn push(&mut self, value: u16, width: u8) {
        self.carry |= u32::from(value) << self.used;
        self.used += width;
        while self.used >= 8 {
            self.bytes.push(self.carry as u8);
            self.carry >>= 8;
            self.used -= 8;
        }
    }
    fn code(&mut self, code: Code) {
        self.push(code.value, code.width);
    }
    fn write(&mut self, symbol: Symbol, codes: &[Code]) {
        self.code(codes[symbol.index]);
        self.code(symbol.extra);
    }
    // One length/distance pair occupies at most 15+5+15+13 bits.
    // The previous symbol left at most seven low bits, so the pair and
    // its carry fit in one word. Only publish complete bytes, even when
    // this is the final pair before a failed BFQ conversion.
    #[inline]
    fn write_match(&mut self, len: Code, len_extra: Code, dist: Code, dist_extra: Code) {
        let lo = u64::from(len.value) | (u64::from(len_extra.value) << len.width);
        let hi = u64::from(dist.value) | (u64::from(dist_extra.value) << dist.width);
        let low_width = len.width + len_extra.width;
        let bits = self.used + low_width + dist.width + dist_extra.width;
        let word = u64::from(self.carry) | ((lo | (hi << low_width)) << self.used);
        let full = usize::from(bits / 8);
        let start = self.bytes.len();
        self.bytes.extend_from_slice(&word.to_le_bytes());
        self.bytes.truncate(start + full);
        self.carry = (word >> (8 * full)) as u32;
        self.used = bits % 8;
    }
    fn align(&mut self) {
        if self.used > 0 {
            self.bytes.push(self.carry as u8);
        }
        self.carry = 0;
        self.used = 0;
    }
    pub(crate) fn drain(&mut self) -> Vec<u8> {
        // A non-final flush publishes every complete byte, but fewer than
        // eight pending bits are carried over to the next block.
        std::mem::take(&mut self.bytes)
    }
    pub(crate) fn stored(&mut self, raw: &[u8], last: bool) {
        let size = u16::try_from(raw.len()).expect("stored block length fits u16");
        self.push(u16::from(last), 3);
        self.align();
        self.bytes.extend(size.to_le_bytes());
        self.bytes.extend((!size).to_le_bytes());
        self.bytes.extend_from_slice(raw);
    }
    pub(crate) fn block(&mut self, tokens: &[Token], raw: Option<&[u8]>, last: bool) {
        let mut ll = [0u32; LENGTHS];
        let mut dd = [0u32; DISTANCES];
        ll[END] = 1;
        let mut extra = 0usize;
        for &token in tokens {
            match token {
                Token::Literal(b) => ll[usize::from(b)] += 1,
                Token::Match { len, distance } => {
                    let (l, d) = Symbol::pair(len, distance);
                    ll[l.index] += 1;
                    dd[d.index] += 1;
                    extra += usize::from(l.extra.width + d.extra.width);
                }
            }
        }
        let (lw, nl) = tree(&ll, 15);
        let (dw, nd) = tree(&dd, 15);
        let mut runs = Vec::with_capacity(nl + nd);
        describe(&lw[..nl], &mut runs);
        describe(&dw[..nd], &mut runs);
        let mut cc = [0u32; 19];
        let mut header = 14usize;
        for r in &runs {
            cc[r.index] += 1;
            header += usize::from(r.extra.width);
        }
        let (cw, _) = tree(&cc, 7);
        let nc = ORDER
            .iter()
            .rposition(|&i| cw[i] != 0)
            .map_or(4, |i| (i + 1).max(4));
        let lengths = canonical(&lw);
        let distances = canonical(&dw);
        let codes = canonical(&cw);
        header += 3 * nc + cost(&cc, &codes);
        // The encoder compares rounded byte costs, including the three block
        // bits but independent of the current bit offset. Ties favor fixed.
        let fixed = (3 + extra + cost(&ll, &FIXED) + cost(&dd, &FIXED_DIST)).div_ceil(8);
        let dynamic =
            (3 + extra + header + cost(&ll, &lengths) + cost(&dd, &distances)).div_ceil(8);
        if let Some(data) = raw
            && data.len() <= usize::from(u16::MAX)
            && data.len() + 4 <= fixed.min(dynamic)
        {
            self.stored(data, last);
            return;
        }
        self.bytes.reserve(fixed.min(dynamic) + 8);
        let (lc, dc): (&[Code], &[Code]) = if fixed <= dynamic {
            self.push(2 | u16::from(last), 3);
            (&FIXED, &FIXED_DIST)
        } else {
            self.push(4 | u16::from(last), 3);
            self.push((nl - 257) as u16, 5);
            self.push((nd - 1) as u16, 5);
            self.push((nc - 4) as u16, 4);
            for &i in &ORDER[..nc] {
                self.push(u16::from(cw[i]), 3);
            }
            for r in runs {
                self.write(r, &codes);
            }
            (&lengths, &distances)
        };
        let mut pending = tokens;
        while let Some((&token, tail)) = pending.split_first() {
            pending = tail;
            match token {
                Token::Literal(a) => {
                    // Three literal codes and the preceding carry occupy
                    // at most 3 * 15 + 7 bits in the existing word writer.
                    if let [Token::Literal(b), Token::Literal(c), rest @ ..] = tail {
                        self.write_match(
                            lc[usize::from(a)],
                            lc[usize::from(*b)],
                            lc[usize::from(*c)],
                            Code::default(),
                        );
                        pending = rest;
                    } else {
                        self.code(lc[usize::from(a)]);
                    }
                }
                Token::Match { len, distance } => {
                    let (l, d) = Symbol::pair(len, distance);
                    self.write_match(lc[l.index], l.extra, dc[d.index], d.extra);
                }
            }
        }
        self.code(lc[END]);
        if last {
            self.align();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn match_preserves_complete_bytes_and_partial_tail() {
        for start in 0..8 {
            let mut scalar = Bits::default();
            let mut packed = Bits::default();
            for b in [&mut scalar, &mut packed] {
                b.push((1 << start) - 1, start);
            }
            for len in 3..=258 {
                for dist in [
                    1, 2, 3, 4, 5, 8, 127, 128, 129, 256, 257, 4096, 16385, 32768,
                ] {
                    let (l, d) = Symbol::pair(len, dist);
                    scalar.write(l, &FIXED);
                    scalar.write(d, &FIXED_DIST);
                    packed.write_match(FIXED[l.index], l.extra, FIXED_DIST[d.index], d.extra);
                    assert_eq!(packed.bytes, scalar.bytes);
                    assert_eq!((packed.carry, packed.used), (scalar.carry, scalar.used));
                    packed.bytes.clear();
                    scalar.bytes.clear();
                }
            }
        }
    }

    #[test]
    fn match_covers_dynamic_tree_widths_at_every_offset() {
        let ones = |width: u8| Code {
            value: (1u16 << width) - 1,
            width,
        };
        for start in 0..8 {
            for a in 1..=15 {
                for b in 1..=15 {
                    for x in 0..=5 {
                        for y in 0..=13 {
                            let mut scalar = Bits::default();
                            let mut packed = Bits::default();
                            scalar.push(0, start);
                            packed.push(0, start);
                            let codes = [ones(a), ones(x), ones(b), ones(y)];
                            for code in codes {
                                scalar.code(code);
                            }
                            packed.write_match(codes[0], codes[1], codes[2], codes[3]);
                            assert_eq!(packed.bytes, scalar.bytes);
                            assert_eq!((packed.carry, packed.used), (scalar.carry, scalar.used));
                        }
                    }
                }
            }
        }
    }
}
