//! Port of `picard/annotation/Gene.java` (owner: T29).
use super::locus_function::LocusFunction;
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};
use rupicard_spi::functions::{Container, Key, Order, Step};

pub(crate) struct Gene {
    pub name: String,
    pub chr: String,
    pub start: i32,
    pub end: i32,
    pub negative: bool,
    pub transcripts: Vec<usize>,
}
impl Gene {
    pub fn key(&self) -> Key {
        Key::Gene(
            JavaString::of(&self.chr),
            self.start,
            self.end,
            self.negative,
            JavaString::of(&self.name),
        )
    }
}

pub(crate) struct Transcript {
    pub gene: usize,
    pub name: String,
    pub start: i32,
    pub end: i32,
    pub coding_start: i32,
    pub coding_end: i32,
    pub exons: Vec<(i32, i32)>,
    pub length: usize,
}
impl Transcript {
    pub fn add_block(&self, start: i32, functions: &mut [LocusFunction], coverage: &mut [i32]) {
        use LocusFunction::*;
        let end = start + functions.len() as i32 - 1;
        for i in start.max(self.start)..=end.min(self.end) {
            let f = &mut functions[(i - start) as usize];
            *f = (*f).max(Intronic);
        }
        let mut offset = 0;
        for &(lo, hi) in &self.exons {
            if lo > end {
                break;
            }
            for i in start.max(lo)..=end.min(hi) {
                if (self.start..=self.end).contains(&i) {
                    let f = &mut functions[(i - start) as usize];
                    *f = (*f).max(if (self.coding_start..=self.coding_end).contains(&i) {
                        Coding
                    } else {
                        Utr
                    });
                }
                // Gene.Transcript.addCoverageCounts uses an exclusive upper
                // bound even though the caller passes the inclusive block end.
                if i < end {
                    let v = &mut coverage[offset + (i - lo) as usize];
                    *v = v.wrapping_add(1);
                }
            }
            offset += (hi - lo + 1) as usize;
        }
    }
}

// Return indices of the insertions retained by the actual JVM map or set.
pub(crate) fn iteration<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    kind: Container,
    keys: impl Iterator<Item = Key>,
) -> Result<Vec<usize>, Fault> {
    let steps: Vec<_> = keys.map(Step::Put).collect();
    if steps.len() < 2 {
        return Ok((0..steps.len()).collect());
    }
    let mut container = Order::new(kind);
    let result = container.after(ch, caps, &steps)?;
    container.release(ch)?;
    Ok(result.into_iter().map(|i| i as usize).collect())
}

use super::annotation_exception::AnnotationException;

use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{
    cell::{Cell, RefCell},
    ops::Deref,
    rc::Rc,
    sync::Arc,
};

fn failure(class: &'static str, message: impl Into<JStr>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}
fn null(message: &str) -> JavaException {
    failure("java.lang.NullPointerException", message)
}
fn bounds(index: i32, len: usize) -> JavaException {
    failure(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {len}"),
    )
}
fn hash_step(prev: i32, value: i32) -> i32 {
    prev.wrapping_mul(31).wrapping_add(value)
}
fn text(value: Option<&JStr>) -> JStr {
    value.cloned().unwrap_or_else(|| "null".into())
}

/// Transcripts retain the enclosing interval. Only the transcript state is
/// stored in its map so this relationship does not create a reference cycle.
#[derive(Clone)]
pub struct PicardGene(Rc<GeneState>);
struct GeneState {
    sequence: Option<JStr>,
    start: i32,
    end: i32,
    negative: bool,
    name: Option<JStr>,
    transcripts: RefCell<TranscriptMap>,
}
#[allow(non_snake_case)]
impl PicardGene {
    pub fn new(
        sequence: Option<JStr>,
        start: i32,
        end: i32,
        negative: bool,
        name: Option<JStr>,
    ) -> Self {
        Self(Rc::new(GeneState {
            sequence,
            start,
            end,
            negative,
            name,
            transcripts: RefCell::default(),
        }))
    }
    pub fn getName(&self) -> Option<&JStr> {
        self.0.name.as_ref()
    }
    pub fn getContig(&self) -> Option<&JStr> {
        self.0.sequence.as_ref()
    }
    pub fn getStart(&self) -> i32 {
        self.0.start
    }
    pub fn getEnd(&self) -> i32 {
        self.0.end
    }
    pub fn isNegativeStrand(&self) -> bool {
        self.0.negative
    }
    pub fn isPositiveStrand(&self) -> bool {
        !self.0.negative
    }
    pub fn ptr_eq(&self, other: &Self) -> bool {
        Rc::ptr_eq(&self.0, &other.0)
    }
    pub fn addTranscript(
        &self,
        name: Option<JStr>,
        ts: i32,
        te: i32,
        cs: i32,
        ce: i32,
        n: i32,
    ) -> JResult<GeneTranscript> {
        let mut map = self.0.transcripts.borrow_mut();
        if map.contains(&name) {
            let mut message = JStr::from("Transcript ");
            message.push_jstr(&text(name.as_ref()));
            message.push_str(" for gene ");
            message.push_jstr(&text(self.getName()));
            message.push_str(" appears more than once");
            return Err(AnnotationException::new(Some(Arc::new(message))).as_exception());
        }
        let t = GeneTranscript::new(self, name, ts, te, cs, ce, n)?;
        map.put(t.state.clone());
        Ok(t)
    }
    pub fn iterator(&self) -> GeneIterator {
        let map = self.0.transcripts.borrow();
        GeneIterator {
            gene: self.clone(),
            expected: map.version,
            entries: map.values().into_iter(),
            last: None,
        }
    }
    pub fn compareTo(&self, other: Option<&Self>) -> JResult<i32> {
        let Some(that) = other else { return Ok(-1) };
        let a=self.getContig().ok_or_else(||null("Cannot invoke \"String.compareTo(String)\" because the return value of \"htsjdk.samtools.util.Interval.getContig()\" is null"))?.as_units();
        let b = that
            .getContig()
            .ok_or_else(|| null("Cannot read field \"value\" because \"<parameter1>\" is null"))?
            .as_units();
        for (&l, &r) in a.iter().zip(b) {
            if l != r {
                return Ok(i32::from(l) - i32::from(r));
            }
        }
        if a.len() != b.len() {
            return Ok(a.len() as i32 - b.len() as i32);
        }
        for (l, r) in [
            (self.getStart(), that.getStart()),
            (self.getEnd(), that.getEnd()),
        ] {
            if l != r {
                return Ok(l.wrapping_sub(r));
            }
        }
        Ok(i32::from(self.isPositiveStrand()) - i32::from(that.isPositiveStrand()))
    }
    pub fn equals(&self, other: Option<&Self>) -> JResult<bool> {
        let Some(that) = other else { return Ok(false) };
        Ok(self.ptr_eq(that) || self.compareTo(Some(that))? == 0)
    }
    pub fn hashCode(&self) -> JResult<i32> {
        let seq=self.getContig().ok_or_else(||null("Cannot invoke \"String.hashCode()\" because the return value of \"htsjdk.samtools.util.Interval.getContig()\" is null"))?;
        Ok(hash_step(
            hash_step(seq.hashCode(), self.getStart()),
            self.getEnd(),
        ))
    }
}
use rupicard_jdk::java::util::hash_map::StringValueMap;
#[derive(Default)]
struct TranscriptMap {
    rows: StringValueMap<Rc<TranscriptState>>,
    version: u32,
}
impl TranscriptMap {
    fn contains(&self, key: &Option<JStr>) -> bool {
        self.rows.contains(key)
    }
    fn put(&mut self, t: Rc<TranscriptState>) {
        self.rows.put(t.name.clone(), t);
        self.version = self.version.wrapping_add(1);
    }
    fn values(&self) -> Vec<Rc<TranscriptState>> {
        self.rows.values().cloned().collect()
    }
}
pub struct GeneIterator {
    gene: PicardGene,
    expected: u32,
    entries: std::vec::IntoIter<Rc<TranscriptState>>,
    last: Option<Rc<TranscriptState>>,
}
impl GeneIterator {
    fn check(&self, map: &TranscriptMap) -> JResult<()> {
        if map.version != self.expected {
            Err(JavaException {
                class: "java.util.ConcurrentModificationException",
                message: None,
            })
        } else {
            Ok(())
        }
    }
    pub fn has_next(&self) -> bool {
        self.entries.len() != 0
    }
    pub fn next_java(&mut self) -> JResult<GeneTranscript> {
        self.check(&self.gene.0.transcripts.borrow())?;
        let state = self.entries.next().ok_or(JavaException {
            class: "java.util.NoSuchElementException",
            message: None,
        })?;
        self.last = Some(state.clone());
        Ok(GeneTranscript {
            gene: self.gene.clone(),
            state,
        })
    }
    pub fn remove(&mut self) -> JResult<()> {
        let t = self.last.as_ref().ok_or(JavaException {
            class: "java.lang.IllegalStateException",
            message: None,
        })?;
        let mut map = self.gene.0.transcripts.borrow_mut();
        self.check(&map)?;
        map.rows.remove_from_iterator(&t.name);
        map.version = map.version.wrapping_add(1);
        self.expected = map.version;
        self.last = None;
        Ok(())
    }
}
impl Iterator for GeneIterator {
    type Item = JResult<GeneTranscript>;
    fn next(&mut self) -> Option<Self::Item> {
        self.has_next().then(|| self.next_java())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Exon {
    pub start: i32,
    pub end: i32,
}
impl Exon {
    pub fn new(start: i32, end: i32) -> Self {
        Self { start, end }
    }
    fn size(self) -> i32 {
        self.end.wrapping_sub(self.start).wrapping_add(1)
    }
}

#[derive(Clone)]
pub struct GeneTranscript {
    gene: PicardGene,
    state: Rc<TranscriptState>,
}
#[allow(non_snake_case)]
pub struct TranscriptState {
    pub name: Option<JStr>,
    pub transcriptionStart: i32,
    pub transcriptionEnd: i32,
    pub codingStart: i32,
    pub codingEnd: i32,
    exons: RefCell<Vec<Option<Exon>>>,
    length: Cell<i32>,
}
impl Deref for GeneTranscript {
    type Target = TranscriptState;
    fn deref(&self) -> &Self::Target {
        &self.state
    }
}
#[allow(non_snake_case)]
impl GeneTranscript {
    pub fn new(
        gene: &PicardGene,
        name: Option<JStr>,
        ts: i32,
        te: i32,
        cs: i32,
        ce: i32,
        n: i32,
    ) -> JResult<Self> {
        if n < 0 {
            return Err(failure(
                "java.lang.NegativeArraySizeException",
                n.to_string(),
            ));
        }
        if n >= i32::MAX - 1 {
            return Err(failure(
                "java.lang.OutOfMemoryError",
                "Requested array size exceeds VM limit",
            ));
        }
        let state = Rc::new(TranscriptState {
            name,
            transcriptionStart: ts,
            transcriptionEnd: te,
            codingStart: cs,
            codingEnd: ce,
            exons: RefCell::new(vec![None; n as usize]),
            length: Cell::new(0),
        });
        Ok(Self {
            gene: gene.clone(),
            state,
        })
    }
    pub fn ptr_eq(&self, other: &Self) -> bool {
        Rc::ptr_eq(&self.state, &other.state)
    }
    pub fn exons(&self) -> Vec<Option<Exon>> {
        self.exons.borrow().clone()
    }
    /// A write to a public array slot does not recalculate the cached length.
    pub fn set_exon(&self, index: i32, exon: Option<Exon>) -> JResult<()> {
        let mut a = self.exons.borrow_mut();
        let n = a.len();
        *a.get_mut(index as usize).ok_or_else(|| bounds(index, n))? = exon;
        Ok(())
    }
    pub fn addExon(&self, start: i32, end: i32) -> JResult<Exon> {
        let mut a = self.exons.borrow_mut();
        let slot = a.iter_mut().find(|x| x.is_none()).ok_or_else(|| {
            failure(
                "java.lang.IllegalStateException",
                "Attempting to add more exons that exist for transcript.",
            )
        })?;
        let e = Exon::new(start, end);
        *slot = Some(e);
        self.length.set(self.length().wrapping_add(e.size()));
        Ok(e)
    }
    pub fn start(&self) -> JResult<i32> {
        let a = self.exons.borrow();
        let first = a.first().ok_or_else(|| bounds(0, 0))?;
        Ok(first
            .ok_or_else(|| null("Cannot read field \"start\" because \"this.exons[0]\" is null"))?
            .start)
    }
    pub fn end(&self) -> JResult<i32> {
        let a = self.exons.borrow();
        let last = a.last().ok_or_else(|| bounds(-1, 0))?;
        Ok(last
            .ok_or_else(|| null("Cannot read field \"end\" because \"this.exons[...]\" is null"))?
            .end)
    }
    pub fn length(&self) -> i32 {
        self.length.get()
    }
    pub fn isSoloTranscript(&self) -> bool {
        self.gene.0.transcripts.borrow().rows.len() == 1
    }
    pub fn getGene(&self) -> PicardGene {
        self.gene.clone()
    }
    pub fn assignLocusFunctionForRange(
        &self,
        start: i32,
        functions: Option<&mut [Option<LocusFunction>]>,
    ) -> JResult<()> {
        let a = functions.ok_or_else(|| {
            null("Cannot read the array length because \"locusFunctions\" is null")
        })?;
        let limit = self
            .transcriptionEnd
            .min(start.wrapping_add(a.len() as i32).wrapping_sub(1));
        let mut pos = start.max(self.transcriptionStart);
        let n = a.len();
        while pos <= limit {
            let i = pos.wrapping_sub(start);
            let dst = a.get_mut(i as usize).ok_or_else(|| bounds(i, n))?;
            let prev=dst.ok_or_else(||null("Cannot invoke \"picard.annotation.LocusFunction.ordinal()\" because \"locusFunctions[...]\" is null"))?;
            if prev <= LocusFunction::Coding {
                let next = if !self.inExon(pos)? {
                    LocusFunction::Intronic
                } else if self.utr(pos) {
                    LocusFunction::Utr
                } else {
                    LocusFunction::Coding
                };
                if next > prev {
                    *dst = Some(next)
                }
            }
            pos = pos.wrapping_add(1);
        }
        Ok(())
    }
    pub fn addCoverageCounts(
        &self,
        genome_start: i32,
        genome_end: i32,
        mut coverage: Option<&mut [i32]>,
    ) -> JResult<()> {
        for i in genome_start..genome_end {
            let base = self.getTranscriptCoordinate(i)?;
            if base > 0 {
                let a = coverage.as_deref_mut().ok_or_else(|| {
                    null("Cannot load from int array because \"coverage\" is null")
                })?;
                let n = a.len();
                let x = a
                    .get_mut((base - 1) as usize)
                    .ok_or_else(|| bounds(base - 1, n))?;
                *x = x.wrapping_add(1);
            }
        }
        Ok(())
    }
    pub fn getTranscriptCoordinate(&self, pos: i32) -> JResult<i32> {
        let mut offset = 0i32;
        for e in self.exons.borrow().iter() {
            let e = e.ok_or_else(|| null("Cannot read field \"start\" because \"e\" is null"))?;
            if pos >= e.start && pos <= e.end {
                return Ok(pos
                    .wrapping_sub(e.start)
                    .wrapping_add(1)
                    .wrapping_add(offset));
            }
            offset = offset.wrapping_add(e.size());
        }
        Ok(-1)
    }
    pub fn utr(&self, locus: i32) -> bool {
        locus < self.codingStart || locus > self.codingEnd
    }
    pub fn inExon(&self, locus: i32) -> JResult<bool> {
        for e in self.exons.borrow().iter() {
            let e =
                e.ok_or_else(|| null("Cannot read field \"start\" because \"exon\" is null"))?;
            if e.start > locus {
                return Ok(false);
            }
            if self.inRange(e.start, e.end, locus) {
                return Ok(true);
            }
        }
        Ok(false)
    }
    pub fn inRange(&self, start: i32, end: i32, locus: i32) -> bool {
        locus >= start && locus <= end
    }
    pub fn equals(&self, other: Option<&Self>) -> JResult<bool> {
        let Some(that) = other else { return Ok(false) };
        if self.ptr_eq(that) {
            return Ok(true);
        }
        if self.codingEnd != that.codingEnd
            || self.codingStart != that.codingStart
            || self.transcriptionEnd != that.transcriptionEnd
            || self.transcriptionStart != that.transcriptionStart
        {
            return Ok(false);
        }
        let name = self.name.as_ref().ok_or_else(|| {
            null("Cannot invoke \"String.equals(Object)\" because \"this.name\" is null")
        })?;
        Ok(name.equals(that.name.as_ref()))
    }
    pub fn hashCode(&self) -> JResult<i32> {
        let name = self.name.as_ref().ok_or_else(|| {
            null("Cannot invoke \"String.hashCode()\" because \"this.name\" is null")
        })?;
        Ok([
            self.transcriptionStart,
            self.transcriptionEnd,
            self.codingStart,
            self.codingEnd,
        ]
        .into_iter()
        .fold(name.hashCode(), hash_step))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn gene() -> PicardGene {
        PicardGene::new(Some("chr".into()), 5, 8, false, Some("h".into()))
    }
    #[test]
    fn compare_excludes_names_but_distinguishes_strands() {
        let g = gene();
        assert_eq!(g.hashCode().unwrap(), 94636560);
        assert_eq!(g.compareTo(None).unwrap(), -1);
        let other = PicardGene::new(Some("chr".into()), 5, 8, true, None);
        assert_eq!(g.compareTo(Some(&other)).unwrap(), 1);
        let same = PicardGene::new(Some("chr".into()), 5, 8, false, None);
        assert!(g.equals(Some(&same)).unwrap());
        let empty = PicardGene::new(None, 0, 0, false, None);
        assert!(empty.equals(Some(&empty)).unwrap());
        assert!(empty.compareTo(Some(&empty)).is_err());
    }
    #[test]
    fn transcript_identity_cache_and_iterator_invalidation() {
        let g = gene();
        let t = g.addTranscript(None, 1, 10, 2, 6, 2).unwrap();
        let e = t.addExon(5, 7).unwrap();
        let mut it = g.iterator();
        assert!(it.next_java().unwrap().ptr_eq(&t));
        let err = g.addTranscript(None, 1, 10, 2, 6, -2).err().unwrap();
        assert_eq!(err.class, "picard.annotation.AnnotationException");
        it.remove().unwrap();
        assert!(!t.isSoloTranscript());
        let u = g.addTranscript(None, 1, 10, 2, 6, 2).unwrap();
        assert!(t.isSoloTranscript());
        assert!(!u.ptr_eq(&t));
        assert!(u.getGene().ptr_eq(&g));
        t.set_exon(1, Some(e)).unwrap();
        assert_eq!(t.length(), 3);
        let mut other = g.iterator();
        g.addTranscript(Some("q".into()), 0, 0, 0, 0, 0).unwrap();
        assert_eq!(
            other.next_java().err().unwrap().class,
            "java.util.ConcurrentModificationException"
        );
        assert_eq!(
            other.remove().unwrap_err().class,
            "java.lang.IllegalStateException"
        );
    }
    #[test]
    fn null_exons_short_circuit_and_errors_keep_partial_writes() {
        let t = gene()
            .addTranscript(Some("x".into()), 2, 12, 4, 10, 2)
            .unwrap();
        t.addExon(3, 6).unwrap();
        assert_eq!(t.getTranscriptCoordinate(4).unwrap(), 2);
        assert!(!t.inExon(2).unwrap());
        assert!(t.getTranscriptCoordinate(2).is_err());
        use LocusFunction::*;
        let mut f = [Some(Intergenic); 6];
        f[0] = Some(Ribosomal);
        assert!(t.assignLocusFunctionForRange(2, Some(&mut f)).is_err());
        assert_eq!(
            f,
            [Ribosomal, Utr, Coding, Coding, Coding, Intergenic].map(Some)
        );
        let mut counts = [i32::MAX, 0];
        let e = t.addCoverageCounts(3, 6, Some(&mut counts)).unwrap_err();
        assert_eq!(e.class, "java.lang.ArrayIndexOutOfBoundsException");
        assert_eq!(counts, [i32::MIN, 1]);
    }
    #[test]
    fn entry_equality_excludes_interval_and_exons() {
        let a = gene()
            .addTranscript(Some("tx".into()), 1, 4, 1, 2, 1)
            .unwrap();
        let b = GeneTranscript::new(&gene(), Some("tx".into()), 1, 4, 1, 2, 0).unwrap();
        a.addExon(i32::MIN, i32::MAX).unwrap();
        assert_eq!(a.length(), 0);
        assert!(a.equals(Some(&b)).unwrap());
        assert_eq!(a.hashCode().unwrap(), b.hashCode().unwrap());
        assert_eq!(
            b.end().unwrap_err().message,
            Some("Index -1 out of bounds for length 0".into())
        );
    }
    #[test]
    fn coverage_is_half_open_and_coordinates_follow_array_order() {
        let g = PicardGene::new(None, 3, 10, true, None);
        let t = g.addTranscript(None, 3, 10, 4, 6, 2).unwrap();
        t.addExon(7, 10).unwrap();
        t.addExon(3, 5).unwrap();
        assert_eq!(t.getTranscriptCoordinate(3).unwrap(), 5);
        assert!(!t.inExon(3).unwrap());
        let mut counts = [0; 7];
        t.addCoverageCounts(4, 9, Some(&mut counts)).unwrap();
        assert_eq!(counts, [1, 1, 0, 0, 0, 1, 1]);
    }
}
