//! The gzip outputs of the BFQ writer.
//!
//! An explicit finish completes a member, so a failed pair retains its partial output. With more
//! than one thread the pool compresses, a job for each of the two files, while the calling thread
//! reads. EQP-BFQ-GZIP in docs/EQUIVALENCES.md says why the files are those of a single thread,
//! also after a failure.
use ruhtsjdk::htsjdk::samtools::util::parallelism::Ordered;
use rupicard_zlib::gzip::GzipWriter;
use std::{
    cell::RefCell,
    io::{self, Write},
    mem::take,
    rc::Rc,
};

/// Bytes of both files that are collected before the pool gets them.
const BATCH: usize = if cfg!(test) { 1 << 12 } else { 1 << 18 };

/// What the calls of `write` had, with the number of each call and its end.
#[derive(Default)]
struct Calls {
    bytes: Vec<u8>,
    ends: Vec<(u64, usize)>,
}
struct Lane<W> {
    file: W,
    /// It is missing while a job has it.
    gzip: Option<GzipWriter<Vec<u8>>>,
    calls: Calls,
}
/// The compressed bytes with the number of the call that let them out.
type Pieces = Vec<(u64, Vec<u8>)>;

// Equivalence: EQP-BFQ-GZIP
/// The two files of a chunk, written with the help of the pool.
pub(crate) struct Lanes<W> {
    lanes: [Option<Lane<W>>; 2],
    /// Calls so far, for both files.
    number: u64,
    collected: usize,
    jobs: Ordered<(usize, GzipWriter<Vec<u8>>, io::Result<Pieces>)>,
    /// A write to a file has failed. A single thread would have stopped there.
    stopped: bool,
    /// The result of the next call of `write`.
    pub(crate) failure: Option<io::Error>,
}

impl<W: Write> Lanes<W> {
    pub(crate) fn new() -> Self {
        Self {
            lanes: [None, None],
            number: 0,
            collected: 0,
            jobs: Ordered::new(),
            stopped: false,
            failure: None,
        }
    }
    fn open(&mut self, lane: usize, mut file: W, level: i32) -> io::Result<()> {
        let mut gzip = GzipWriter::new(Vec::new(), level)?;
        file.write_all(&take(gzip.get_mut()))?;
        self.lanes[lane] = Some(Lane {
            file,
            gzip: Some(gzip),
            calls: Calls::default(),
        });
        Ok(())
    }
    fn write(&mut self, lane: usize, bytes: &[u8]) -> io::Result<()> {
        if let Some(failure) = self.failure.take() {
            return Err(failure);
        }
        let Some(lane) = &mut self.lanes[lane] else {
            return Err(io::Error::new(io::ErrorKind::BrokenPipe, "Stream closed"));
        };
        self.number += 1;
        lane.calls.bytes.extend_from_slice(bytes);
        let end = lane.calls.bytes.len();
        lane.calls.ends.push((self.number, end));
        self.collected += bytes.len();
        if self.collected >= BATCH {
            self.collect()?;
            self.submit();
        }
        Ok(())
    }
    /// Give the pool the calls so far. The jobs before must have been collected.
    fn submit(&mut self) {
        self.collected = 0;
        for (index, lane) in self.lanes.iter_mut().enumerate() {
            let Some(lane) = lane.as_mut().filter(|lane| !lane.calls.ends.is_empty()) else {
                continue;
            };
            let calls = take(&mut lane.calls);
            let mut gzip = lane.gzip.take().expect("no job has the encoder");
            self.jobs.submit(move || {
                let pieces = compress(&mut gzip, &calls);
                (index, gzip, pieces)
            });
        }
    }
    /// Wait for the jobs and write their bytes in the order of the calls.
    fn collect(&mut self) -> io::Result<()> {
        let mut pieces = Vec::new();
        while let Some((index, gzip, found)) = self.jobs.take() {
            pieces.extend(found?.into_iter().map(|(call, bytes)| (call, index, bytes)));
            if let Some(lane) = &mut self.lanes[index] {
                lane.gzip = Some(gzip);
            }
        }
        pieces.sort_by_key(|&(call, _, _)| call);
        for (_, index, bytes) in pieces {
            if let Some(lane) = &mut self.lanes[index]
                && let Err(error) = lane.file.write_all(&bytes)
            {
                self.stopped = true;
                return Err(error);
            }
        }
        Ok(())
    }
    /// Bring the files to the state that a single thread leaves after the calls so far. After a
    /// failed write they have it already.
    pub(crate) fn settle(&mut self) -> io::Result<()> {
        if self.stopped {
            return Ok(());
        }
        self.collect()?;
        self.submit();
        self.collect()
    }
    fn finish(&mut self, lane: usize) -> io::Result<()> {
        self.settle()?;
        let Some(lane) = &mut self.lanes[lane] else {
            return Ok(());
        };
        let gzip = lane.gzip.as_mut().expect("no job has the encoder");
        gzip.finish()?;
        lane.file.write_all(&take(gzip.get_mut()))?;
        lane.file.flush()
    }
}
fn compress(gzip: &mut GzipWriter<Vec<u8>>, calls: &Calls) -> io::Result<Pieces> {
    let mut pieces = Vec::new();
    let mut start = 0;
    for &(call, end) in &calls.ends {
        gzip.write_all(&calls.bytes[start..end])?;
        start = end;
        let bytes = take(gzip.get_mut());
        if !bytes.is_empty() {
            pieces.push((call, bytes));
        }
    }
    Ok(pieces)
}

/// One gzip output. Dropping it without `finish` leaves an incomplete member.
pub(crate) enum BfqGzip<W: Write> {
    Alone(GzipWriter<W>),
    Lane(Rc<RefCell<Lanes<W>>>, usize),
}
impl<W: Write> BfqGzip<W> {
    /// `lanes` are those of the pair, if the pool compresses.
    pub(crate) fn new(
        file: W,
        level: i32,
        lanes: Option<&Rc<RefCell<Lanes<W>>>>,
        lane: usize,
    ) -> io::Result<Self> {
        Ok(match lanes {
            Some(lanes) => {
                lanes.borrow_mut().open(lane, file, level)?;
                Self::Lane(lanes.clone(), lane)
            }
            None => Self::Alone(GzipWriter::new(file, level)?),
        })
    }
    pub(crate) fn finish(&mut self) -> io::Result<()> {
        match self {
            Self::Alone(gzip) => gzip.finish(),
            Self::Lane(lanes, lane) => lanes.borrow_mut().finish(*lane),
        }
    }
}
impl<W: Write> Write for BfqGzip<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match self {
            Self::Alone(gzip) => return gzip.write(bytes),
            Self::Lane(lanes, lane) => lanes.borrow_mut().write(*lane, bytes)?,
        }
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A file on a disk with little space
    struct Disk {
        file: Rc<RefCell<Vec<u8>>>,
        space: Rc<RefCell<usize>>,
    }
    impl Write for Disk {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            let mut space = self.space.borrow_mut();
            let n = bytes.len().min(*space);
            if n == 0 && !bytes.is_empty() {
                return Err(io::Error::other("full"));
            }
            *space -= n;
            self.file.borrow_mut().extend_from_slice(&bytes[..n]);
            Ok(n)
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    /// Writes the same calls to two files. The result is the first error with its call, and what
    /// is in the files at the end.
    fn run(
        calls: &[(usize, Vec<u8>)],
        level: i32,
        space: usize,
        finish: bool,
        pool: bool,
    ) -> (Option<String>, [Vec<u8>; 2]) {
        let space = Rc::new(RefCell::new(space));
        let files = [0, 1].map(|_| Rc::new(RefCell::new(Vec::new())));
        let lanes = pool.then(|| Rc::new(RefCell::new(Lanes::new())));
        let write = || -> io::Result<()> {
            let open = |lane: usize| {
                let (file, space) = (files[lane].clone(), space.clone());
                BfqGzip::new(Disk { file, space }, level, lanes.as_ref(), lane)
            };
            let mut outputs = [open(0)?, open(1)?];
            let result = calls.iter().try_for_each(|(lane, bytes)| {
                assert_eq!(outputs[*lane].write(bytes)?, bytes.len());
                Ok(())
            });
            let settled = lanes.as_ref().map_or(Ok(()), |l| l.borrow_mut().settle());
            result.and(settled)?;
            if finish {
                outputs.iter_mut().try_for_each(BfqGzip::finish)?;
            }
            Ok(())
        };
        let error = write().err().map(|e| e.to_string());
        (error, files.map(|file| file.borrow().clone()))
    }

    #[test]
    fn the_pool_leaves_the_files_of_a_single_thread() {
        let mut state = 5u64;
        let mut below = |n: usize| {
            state = state.wrapping_mul(0x5851_f42d_4c95_7f2d).wrapping_add(11);
            (state >> 33) as usize % n
        };
        let (mut failed, mut complete) = (0, 0);
        for round in 0..24 {
            let letters = [2, 5, 256][below(3)];
            let one = below(4) == 0;
            let calls: Vec<_> = (0..below(1500))
                .map(|_| {
                    let lane = if one { 0 } else { below(2) };
                    let n = [4, 1, 100, 151][below(4)];
                    (lane, (0..n).map(|_| below(letters) as u8).collect())
                })
                .collect();
            let level = below(10) as i32;
            let finish = below(3) > 0;
            let all = run(&calls, level, usize::MAX, finish, false);
            assert!(all.0.is_none());
            assert_eq!(run(&calls, level, usize::MAX, finish, true), all);
            let size: usize = all.1.iter().map(Vec::len).sum();
            for _ in 0..3 {
                let space = below(size + 10);
                let expected = run(&calls, level, space, finish, false);
                assert_eq!(expected.0.is_some(), space < size);
                let found = run(&calls, level, space, finish, true);
                assert_eq!(found, expected, "round {round}, {space} of {size}");
                *(if space < size {
                    &mut failed
                } else {
                    &mut complete
                }) += 1;
            }
        }
        assert!(failed > 50 && complete > 0, "{failed} {complete}");
    }
}
