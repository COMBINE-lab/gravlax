//! Parallel, single-read scan of a BGZF-compressed BAM file.
//!
//! The file is cut into fixed power-of-two slices. A worker owns one slice at a time: it reads the
//! bytes, hashes them, finds the BGZF blocks that begin inside the slice, then inflates, checksums
//! and parses those blocks one after another in a small rolling buffer. The file identity and the
//! alignment records therefore come from the same bytes, read once.
//!
//! BGZF and BAM are both chained formats, so a worker that starts in the middle of the file has to
//! guess where the first block and the first record begin. No result depends on such a guess. A
//! committer walks the slices in file order and proves each one: the block chain of the previous
//! slice must end exactly where this slice's first block starts, and the bytes left over from the
//! previous slice followed by the bytes this slice skipped must split into whole records. A slice
//! that fails either test is processed again from the proven boundary, and only proven output is
//! delivered.

use crate::record::RawRecord;
use anyhow::{anyhow, bail, Context, Result};
use blake3::hazmat::{
    merge_subtrees_non_root, merge_subtrees_root, ChainingValue, HasherExt, Mode,
};
use flate2::{Crc, Decompress, FlushDecompress, Status};
use std::collections::BTreeMap;
use std::fs::File;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Condvar, Mutex};

/// Default slice: 4 MiB of compressed input, about 80,000 short-read alignments.
pub const DEFAULT_SLICE_BYTES: u64 = 1 << 22;
/// A BGZF block, compressed or not, never exceeds 64 KiB.
const MAX_BLOCK: usize = 1 << 16;
const BLOCK_HEADER: usize = 18;
/// Consecutive plausible records required before a guessed boundary is used.
const PLAUSIBLE_RUN: usize = 4;

/// Consumes the records of one slice at a time.
pub trait RecordVisitor {
    type Output: Send;
    fn record(&mut self, record: &RawRecord<'_>) -> Result<()>;
    /// Take everything accumulated since the previous call. A visitor must keep all of its effects
    /// in this value: the scanner discards the output of a slice whose boundary guess was wrong.
    fn finish(&mut self) -> Result<Self::Output>;
}

/// An open BAM positioned at its first alignment record.
#[derive(Clone, Copy)]
pub struct ScanInput<'a> {
    pub file: &'a File,
    /// File length in bytes, taken from the held file's metadata.
    pub len: u64,
    /// Compressed offset of the block holding the first alignment record.
    pub first_block: u64,
    /// Offset of the first alignment record inside that inflated block.
    pub first_offset: usize,
    /// Reference sequence lengths, used only to judge whether a guessed boundary is plausible.
    pub reference_lengths: &'a [u32],
}

#[derive(Clone, Copy)]
pub struct ScanOptions {
    pub threads: usize,
    /// Hash the complete file while scanning it.
    pub hash: bool,
    /// Must be a power of two and a multiple of 1024 (a BLAKE3 subtree).
    pub slice_bytes: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct ScanReport {
    pub blake3: Option<blake3::Hash>,
    pub bytes: u64,
    pub records: u64,
    /// Slices whose boundary guess was wrong and which were processed again.
    pub repeated_slices: u64,
}

/// Read exactly `buffer.len()` bytes at `offset` without moving a shared file cursor.
pub fn read_exact_at(file: &File, buffer: &mut [u8], offset: u64) -> std::io::Result<()> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::FileExt;
        file.read_exact_at(buffer, offset)
    }
    #[cfg(windows)]
    {
        use std::os::windows::fs::FileExt;
        let mut read = 0usize;
        while read < buffer.len() {
            let n = file.seek_read(&mut buffer[read..], offset + read as u64)?;
            if n == 0 {
                return Err(std::io::ErrorKind::UnexpectedEof.into());
            }
            read += n;
        }
        Ok(())
    }
    #[cfg(not(any(unix, windows)))]
    {
        use std::io::{Read, Seek, SeekFrom};
        let mut file = file.try_clone()?;
        file.seek(SeekFrom::Start(offset))?;
        file.read_exact(buffer)
    }
}

/// Total size of the BGZF block at the start of `bytes`, if its header is one.
fn block_size(bytes: &[u8]) -> Option<usize> {
    if bytes.len() < BLOCK_HEADER || bytes[..4] != [0x1f, 0x8b, 0x08, 0x04] {
        return None;
    }
    let extra = u16::from_le_bytes([bytes[10], bytes[11]]) as usize;
    let mut fields = bytes.get(12..12 + extra)?;
    while fields.len() >= 4 {
        let len = u16::from_le_bytes([fields[2], fields[3]]) as usize;
        let value = fields.get(4..4 + len)?;
        if fields[..2] == *b"BC" && len == 2 {
            let size = u16::from_le_bytes([value[0], value[1]]) as usize + 1;
            return (size >= 12 + extra + 8).then_some(size);
        }
        fields = &fields[4 + len..];
    }
    None
}

/// First offset below `limit` where a chain of BGZF block headers begins.
fn guess_block(bytes: &[u8], limit: usize) -> Option<usize> {
    let mut start = 0usize;
    while start < limit {
        start += bytes[start..limit].iter().position(|&b| b == 0x1f)?;
        let mut at = start;
        let mut links = 0;
        while links < 4 {
            match block_size(&bytes[at..]) {
                Some(size) if at + size < bytes.len() => at += size,
                // The chain leaves the buffer (or ends with the file); nothing contradicts it.
                Some(_) => links = 4,
                None => break,
            }
            links += 1;
        }
        // A partial header at the very end of the buffer cannot be judged either way.
        if links >= 4 || (links > 0 && bytes.len() - at < BLOCK_HEADER) {
            return Some(start);
        }
        start += 1;
    }
    None
}

enum Boundary {
    At(usize),
    NeedMore,
}

/// Smallest offset in `data` from which records chain plausibly.
fn guess_record(data: &[u8], reference_lengths: &[u32], complete: bool) -> Boundary {
    for start in 0..data.len() {
        let (mut at, mut run) = (start, 0usize);
        let verdict = loop {
            if run >= PLAUSIBLE_RUN {
                break true;
            }
            let rest = &data[at..];
            if rest.len() < 36 {
                // Out of bytes with nothing contradicted: useful only once the slice is exhausted.
                break complete && run > 0;
            }
            let size = u32::from_le_bytes(rest[..4].try_into().unwrap()) as usize;
            if !RawRecord::plausible(size, &rest[4..], reference_lengths) {
                break false;
            }
            if rest.len() < 4 + size {
                break complete && run > 0;
            }
            at += 4 + size;
            run += 1;
        };
        if verdict {
            return Boundary::At(start);
        }
    }
    Boundary::NeedMore
}

/// Visit every whole record at the front of `data`; returns the bytes consumed.
fn visit_records<V: RecordVisitor>(
    data: &[u8],
    visitor: &mut V,
    records: &mut u64,
) -> Result<usize> {
    let mut at = 0usize;
    while data.len() - at >= 4 {
        let size = u32::from_le_bytes(data[at..at + 4].try_into().unwrap()) as usize;
        if size < 32 {
            bail!("BAM record declares {size} bytes, fewer than its fixed fields");
        }
        let Some(body) = data.get(at + 4..at + 4 + size) else {
            break;
        };
        visitor.record(&RawRecord::parse(body)?)?;
        *records += 1;
        at += 4 + size;
    }
    Ok(at)
}

/// Where a slice begins, when that is already proven rather than guessed.
struct Known {
    block: u64,
    /// Bytes at the start of the inflated stream that precede the first record (the BAM header).
    skip: usize,
    /// Record bytes carried over from the previous slice.
    prefix: Vec<u8>,
}

struct SliceOut<T> {
    hash: Option<ChainingValue>,
    first_block: Option<u64>,
    /// Compressed offset just past the last block that begins in this slice.
    end_block: u64,
    /// Inflated bytes before the first (guessed) record boundary.
    head: Vec<u8>,
    /// Visitor output and trailing partial record, absent when no boundary was found.
    body: Option<(T, Vec<u8>)>,
    records: u64,
}

struct Scratch {
    compressed: Vec<u8>,
    data: Vec<u8>,
    inflate: Decompress,
}

impl Scratch {
    fn new() -> Self {
        Self {
            compressed: Vec::new(),
            data: Vec::new(),
            inflate: Decompress::new(false),
        }
    }
}

/// Inflate the block at the front of `block`, appending to `data`. Returns nothing but errors:
/// the size, the checksum and the end of the deflate stream are all verified.
fn inflate_block(block: &[u8], inflate: &mut Decompress, data: &mut Vec<u8>) -> Result<()> {
    let extra = u16::from_le_bytes([block[10], block[11]]) as usize;
    let trailer = block.len() - 8;
    let payload = block
        .get(12 + extra..trailer)
        .context("BGZF block is shorter than its header")?;
    let crc = u32::from_le_bytes(block[trailer..trailer + 4].try_into().unwrap());
    let size = u32::from_le_bytes(block[trailer + 4..].try_into().unwrap()) as usize;
    if size > MAX_BLOCK {
        bail!("BGZF block declares {size} inflated bytes");
    }
    if size == 0 {
        return Ok(());
    }
    let start = data.len();
    data.resize(start + size, 0);
    inflate.reset(false);
    let status = inflate
        .decompress(payload, &mut data[start..], FlushDecompress::Finish)
        .context("inflating BGZF block")?;
    if status != Status::StreamEnd || inflate.total_out() != size as u64 {
        bail!("BGZF block does not inflate to its declared size");
    }
    let mut check = Crc::new();
    check.update(&data[start..]);
    if check.sum() != crc {
        bail!("BGZF block checksum mismatch");
    }
    Ok(())
}

struct Scanner<'a> {
    input: ScanInput<'a>,
    options: ScanOptions,
}

impl Scanner<'_> {
    fn slices(&self) -> u64 {
        self.input.len.div_ceil(self.options.slice_bytes)
    }

    fn process<V: RecordVisitor>(
        &self,
        index: u64,
        known: Option<Known>,
        visitor: &mut V,
        scratch: &mut Scratch,
    ) -> Result<SliceOut<V::Output>> {
        let start = index * self.options.slice_bytes;
        let end = (start + self.options.slice_bytes).min(self.input.len);
        let read_end = (end + MAX_BLOCK as u64).min(self.input.len);
        let limit = (end - start) as usize;
        scratch.compressed.resize((read_end - start) as usize, 0);
        read_exact_at(self.input.file, &mut scratch.compressed, start)
            .with_context(|| format!("reading BAM bytes at offset {start}"))?;
        let compressed = scratch.compressed.as_slice();
        let hash = (self.options.hash && self.slices() > 1).then(|| {
            blake3::Hasher::new()
                .set_input_offset(start)
                .update(&compressed[..limit])
                .finalize_non_root()
        });
        let mut out = SliceOut {
            hash,
            first_block: None,
            end_block: start,
            head: Vec::new(),
            body: None,
            records: 0,
        };
        // Slices that hold only BAM header blocks are hashed but carry no records.
        if end <= self.input.first_block {
            return Ok(out);
        }

        let (at, mut skip, prefix) = match known {
            Some(known) if known.block >= end => {
                out.end_block = known.block;
                out.body = Some((visitor.finish()?, known.prefix));
                return Ok(out);
            }
            Some(known) => (
                Some((known.block - start) as usize),
                known.skip,
                Some(known.prefix),
            ),
            None => (guess_block(compressed, limit), 0, None),
        };
        let Some(mut at) = at else {
            return Ok(out);
        };
        out.first_block = Some(start + at as u64);

        let data = &mut scratch.data;
        data.clear();
        let mut aligned = prefix.is_some();
        data.extend_from_slice(prefix.as_deref().unwrap_or_default());
        // `skip` counts stream bytes, which begin after any carried prefix. The two never occur
        // together: only the slice holding the end of the BAM header has something to skip.
        debug_assert!(skip == 0 || data.is_empty());
        while at < limit {
            let size = block_size(&compressed[at..]).with_context(|| {
                format!("invalid BGZF block header at offset {}", start + at as u64)
            })?;
            let block = compressed.get(at..at + size).with_context(|| {
                format!(
                    "BAM is truncated inside the BGZF block at offset {}",
                    start + at as u64
                )
            })?;
            inflate_block(block, &mut scratch.inflate, data)
                .with_context(|| format!("BGZF block at offset {}", start + at as u64))?;
            at += size;
            if skip > 0 {
                if data.len() < skip {
                    bail!("BAM header ends beyond its BGZF block");
                }
                data.drain(..skip);
                skip = 0;
            }
            if !aligned {
                match guess_record(data, self.input.reference_lengths, at >= limit) {
                    Boundary::At(offset) => {
                        out.head = data[..offset].to_vec();
                        data.drain(..offset);
                        aligned = true;
                    }
                    Boundary::NeedMore => continue,
                }
            }
            let used = visit_records(data, visitor, &mut out.records)?;
            // The remainder is at most one partial record, so this move is short.
            let rest = data.len() - used;
            data.copy_within(used.., 0);
            data.truncate(rest);
        }
        out.end_block = start + at as u64;
        if aligned {
            out.body = Some((visitor.finish()?, data.clone()));
        } else {
            out.head = data.clone();
        }
        Ok(out)
    }
}

/// Root of the BLAKE3 tree over consecutive equal-sized subtrees (the last may be shorter).
fn merge_root(values: &[ChainingValue]) -> blake3::Hash {
    fn node(values: &[ChainingValue]) -> ChainingValue {
        if values.len() == 1 {
            return values[0];
        }
        let left = left_len(values.len());
        merge_subtrees_non_root(&node(&values[..left]), &node(&values[left..]), Mode::Hash)
    }
    let left = left_len(values.len());
    merge_subtrees_root(&node(&values[..left]), &node(&values[left..]), Mode::Hash)
}

/// Largest power of two strictly below `n`.
fn left_len(n: usize) -> usize {
    debug_assert!(n > 1);
    1 << (n - 1).ilog2()
}

struct Commit<V: RecordVisitor> {
    next: u64,
    ready: BTreeMap<u64, Result<SliceOut<V::Output>>>,
    hashes: Vec<ChainingValue>,
    /// Proven start of the next slice's block chain.
    next_block: u64,
    /// Proven partial record left over from the slices committed so far.
    carry: Vec<u8>,
    records: u64,
    repeated: u64,
    visitor: V,
    scratch: Scratch,
}

impl<V: RecordVisitor> Commit<V> {
    /// Prove slice `index` and return its output, preceded by any record that straddled into it.
    fn prove(
        &mut self,
        scanner: &Scanner<'_>,
        index: u64,
        result: Result<SliceOut<V::Output>>,
    ) -> Result<Vec<(u64, V::Output)>> {
        let slice = scanner.options.slice_bytes;
        let end = ((index + 1) * slice).min(scanner.input.len);
        let mut delivered = Vec::new();
        let mut accepted = None;
        // Header-only slices carry no proof obligations beyond their hash.
        if end <= scanner.input.first_block {
            if let Some(hash) = result?.hash {
                self.hashes.push(hash);
            }
            return Ok(delivered);
        }
        if let Ok(out) = &result {
            let expected = (self.next_block < end).then_some(self.next_block);
            let exact_start = index == scanner.input.first_block / slice;
            if out.first_block == expected && out.first_block.is_some() && !exact_start {
                let mut joined = std::mem::take(&mut self.carry);
                let carried = joined.len();
                joined.extend_from_slice(&out.head);
                let mut records = 0u64;
                // Errors here only mean that the guess was wrong or that the exact pass below will
                // report the same problem with its true location.
                match visit_records(&joined, &mut self.visitor, &mut records) {
                    Ok(used) if out.body.is_none() || used == joined.len() => {
                        let straddling = self.visitor.finish()?;
                        if records > 0 {
                            self.records += records;
                            delivered.push((2 * index, straddling));
                        }
                        joined.drain(..used);
                        self.carry = joined;
                        accepted = Some(());
                    }
                    _ => {
                        self.visitor.finish()?;
                        joined.truncate(carried);
                        self.carry = joined;
                    }
                }
            } else if out.first_block == expected && exact_start {
                accepted = Some(());
            }
        }
        let out = match accepted {
            Some(()) => result?,
            None => {
                self.repeated += u64::from(self.next_block < end);
                let known = Known {
                    block: self.next_block,
                    skip: 0,
                    prefix: std::mem::take(&mut self.carry),
                };
                scanner.process(index, Some(known), &mut self.visitor, &mut self.scratch)?
            }
        };
        if let Some(hash) = out.hash {
            self.hashes.push(hash);
        }
        self.next_block = self.next_block.max(out.end_block);
        self.records += out.records;
        if let Some((output, tail)) = out.body {
            self.carry = tail;
            delivered.push((2 * index + 1, output));
        }
        Ok(delivered)
    }
}

/// Visit every alignment record once.
///
/// `make_visitor` is called once per worker. `deliver` receives each proven output exactly once,
/// from any worker and in no particular order, with a key that increases in file order.
pub fn scan<V, M, D>(
    input: ScanInput<'_>,
    options: ScanOptions,
    make_visitor: M,
    deliver: D,
) -> Result<ScanReport>
where
    V: RecordVisitor + Send,
    M: Fn() -> V + Sync,
    D: Fn(u64, V::Output) -> Result<()> + Sync,
{
    if !options.slice_bytes.is_power_of_two() || options.slice_bytes % 1024 != 0 {
        bail!("scan slice size must be a power of two and a multiple of 1024");
    }
    let scanner = Scanner { input, options };
    let slices = scanner.slices();
    let threads = options.threads.max(1);
    let window = 4 * threads as u64;
    let claimed = AtomicU64::new(0);
    let failed = AtomicBool::new(false);
    let commit = Mutex::new(Commit {
        next: 0,
        ready: BTreeMap::new(),
        hashes: Vec::new(),
        next_block: input.first_block,
        carry: Vec::new(),
        records: 0,
        repeated: 0,
        visitor: make_visitor(),
        scratch: Scratch::new(),
    });
    let advanced = Condvar::new();
    let error: Mutex<Option<anyhow::Error>> = Mutex::new(None);
    let fail = |e: anyhow::Error| {
        error.lock().unwrap().get_or_insert(e);
        failed.store(true, Ordering::Release);
        advanced.notify_all();
    };

    let worker = || {
        let mut visitor = make_visitor();
        let mut scratch = Scratch::new();
        loop {
            let index = claimed.fetch_add(1, Ordering::Relaxed);
            if index >= slices || failed.load(Ordering::Acquire) {
                return;
            }
            // Bound the output waiting behind a slow slice. The owner of slice `next` is always
            // running, so this wait ends.
            {
                let mut state = commit.lock().unwrap();
                while index >= state.next + window && !failed.load(Ordering::Acquire) {
                    state = advanced.wait(state).unwrap();
                }
            }
            let known = (index == input.first_block / options.slice_bytes).then(|| Known {
                block: input.first_block,
                skip: input.first_offset,
                prefix: Vec::new(),
            });
            let result = scanner.process(index, known, &mut visitor, &mut scratch);
            if result.is_err() {
                // Drop whatever a failed (possibly misaligned) slice accumulated.
                if let Err(e) = visitor.finish() {
                    return fail(e);
                }
            }
            let mut delivered = Vec::new();
            {
                let mut state = commit.lock().unwrap();
                state.ready.insert(index, result);
                loop {
                    let next = state.next;
                    let Some(result) = state.ready.remove(&next) else {
                        break;
                    };
                    match state.prove(&scanner, next, result) {
                        Ok(outputs) => delivered.extend(outputs),
                        Err(e) => {
                            drop(state);
                            return fail(e);
                        }
                    }
                    state.next += 1;
                }
            }
            advanced.notify_all();
            for (key, output) in delivered {
                if let Err(e) = deliver(key, output) {
                    return fail(e);
                }
            }
        }
    };
    if threads == 1 {
        worker();
    } else {
        rayon::scope(|scope| {
            for _ in 0..threads {
                scope.spawn(|_| worker());
            }
        });
    }

    if let Some(e) = error.into_inner().unwrap() {
        return Err(e);
    }
    let state = commit.into_inner().unwrap();
    if state.next != slices {
        return Err(anyhow!("BAM scan stopped early"));
    }
    if state.next_block != input.len {
        bail!("BAM ends inside a BGZF block");
    }
    if !state.carry.is_empty() {
        bail!("BAM ends inside an alignment record");
    }
    let blake3 = if !options.hash {
        None
    } else if state.hashes.len() > 1 {
        Some(merge_root(&state.hashes))
    } else {
        let mut bytes = vec![0u8; usize::try_from(input.len)?];
        read_exact_at(input.file, &mut bytes, 0)?;
        Some(blake3::hash(&bytes))
    };
    Ok(ScanReport {
        blake3,
        bytes: input.len,
        records: state.records,
        repeated_slices: state.repeated,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::sync::atomic::AtomicUsize;

    static NEXT: AtomicUsize = AtomicUsize::new(0);

    struct Temp(std::path::PathBuf);
    impl Temp {
        fn new(bytes: &[u8]) -> Self {
            let path = std::env::temp_dir().join(format!(
                "gravlax-scan-{}-{}.bam",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            std::fs::write(&path, bytes).unwrap();
            Temp(path)
        }
    }
    impl Drop for Temp {
        fn drop(&mut self) {
            std::fs::remove_file(&self.0).ok();
        }
    }

    fn bgzf_block(data: &[u8]) -> Vec<u8> {
        let mut encoder =
            flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::new(1));
        encoder.write_all(data).unwrap();
        let payload = encoder.finish().unwrap();
        let mut crc = Crc::new();
        crc.update(data);
        let size = payload.len() + 26;
        let mut out = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0];
        out.extend_from_slice(&((size - 1) as u16).to_le_bytes());
        out.extend_from_slice(&payload);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&(data.len() as u32).to_le_bytes());
        out
    }

    fn record(id: u64, pad: usize) -> Vec<u8> {
        let name = format!("read:{id}\0");
        let mut body = Vec::new();
        body.extend_from_slice(&0i32.to_le_bytes());
        body.extend_from_slice(&((id % 1000) as i32).to_le_bytes());
        body.push(name.len() as u8);
        body.push(255);
        body.extend_from_slice(&0u16.to_le_bytes());
        body.extend_from_slice(&1u16.to_le_bytes());
        body.extend_from_slice(&0u16.to_le_bytes());
        body.extend_from_slice(&(pad as u32).to_le_bytes());
        body.extend_from_slice(&(-1i32).to_le_bytes());
        body.extend_from_slice(&(-1i32).to_le_bytes());
        body.extend_from_slice(&0i32.to_le_bytes());
        body.extend_from_slice(name.as_bytes());
        body.extend_from_slice(&((pad as u32) << 4).to_le_bytes());
        let mut state = id.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        for _ in 0..pad.div_ceil(2) + pad {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            body.push(state as u8);
        }
        let mut out = (body.len() as u32).to_le_bytes().to_vec();
        out.extend_from_slice(&body);
        out
    }

    #[derive(Default)]
    struct Names(Vec<Vec<u8>>);
    impl RecordVisitor for Names {
        type Output = Vec<Vec<u8>>;
        fn record(&mut self, record: &RawRecord<'_>) -> Result<()> {
            self.0.push(record.name().to_vec());
            Ok(())
        }
        fn finish(&mut self) -> Result<Self::Output> {
            Ok(std::mem::take(&mut self.0))
        }
    }

    /// A stream of `lengths.len()` records behind a 100-byte header, cut into blocks of
    /// `block` inflated bytes regardless of record boundaries.
    fn fixture(lengths: &[usize], block: usize) -> (Vec<u8>, u64, usize, Vec<Vec<u8>>) {
        let mut stream = vec![7u8; 100];
        let mut names = Vec::new();
        for (id, &pad) in lengths.iter().enumerate() {
            stream.extend_from_slice(&record(id as u64, pad));
            names.push(format!("read:{id}").into_bytes());
        }
        let mut file = Vec::new();
        let (mut first_block, mut first_offset) = (0u64, 100usize);
        for (i, part) in stream.chunks(block).enumerate() {
            if i == 100 / block {
                first_block = file.len() as u64;
                first_offset = 100 % block;
            }
            file.extend_from_slice(&bgzf_block(part));
        }
        file.extend_from_slice(&bgzf_block(&[]));
        (file, first_block, first_offset, names)
    }

    fn run(
        bytes: &[u8],
        first_block: u64,
        first_offset: usize,
        slice_bytes: u64,
        threads: usize,
    ) -> Result<(ScanReport, Vec<Vec<u8>>)> {
        let temp = Temp::new(bytes);
        let file = File::open(&temp.0)?;
        let parts = Mutex::new(BTreeMap::new());
        let report = scan(
            ScanInput {
                file: &file,
                len: bytes.len() as u64,
                first_block,
                first_offset,
                reference_lengths: &[1_000_000],
            },
            ScanOptions {
                threads,
                hash: true,
                slice_bytes,
            },
            Names::default,
            |key, names| {
                assert!(parts.lock().unwrap().insert(key, names).is_none());
                Ok(())
            },
        )?;
        let names = parts
            .into_inner()
            .unwrap()
            .into_values()
            .flatten()
            .collect();
        Ok((report, names))
    }

    #[test]
    fn every_record_is_seen_once_in_order_for_any_slicing() {
        let mut lengths: Vec<usize> = (0..4000).map(|i| 20 + (i * 37) % 180).collect();
        // Records longer than a block, and one longer than several slices.
        lengths[17] = 70_000;
        lengths[1800] = 9_000;
        lengths[2500] = 400_000;
        for block in [777usize, 5000, 60_000] {
            let (file, first_block, first_offset, names) = fixture(&lengths, block);
            for (slice, threads) in [(1024u64, 3), (4096, 1), (65_536, 4), (1 << 22, 2)] {
                let (report, seen) = run(&file, first_block, first_offset, slice, threads).unwrap();
                assert_eq!(seen, names, "block {block} slice {slice}");
                assert_eq!(report.records, names.len() as u64);
                assert_eq!(report.blake3.unwrap(), blake3::hash(&file));
            }
        }
    }

    #[test]
    fn a_misleading_boundary_is_detected_and_repaired() {
        // The payload of each long record contains a chain of well-formed records, so a slice that
        // begins inside one finds a perfectly plausible, wrong boundary.
        let decoys: Vec<u8> = (0..3000).flat_map(|i| record(900_000 + i, 30)).collect();
        let mut stream = vec![7u8; 100];
        let mut names = Vec::new();
        for id in 0..40u64 {
            let mut long = record(id, decoys.len());
            let at = long.len() - decoys.len();
            long[at..].copy_from_slice(&decoys);
            stream.extend_from_slice(&long);
            stream.extend_from_slice(&record(1000 + id, 50));
            names.push(format!("read:{id}").into_bytes());
            names.push(format!("read:{}", 1000 + id).into_bytes());
        }
        let mut file = Vec::new();
        for part in stream.chunks(30_000) {
            file.extend_from_slice(&bgzf_block(part));
        }
        file.extend_from_slice(&bgzf_block(&[]));
        let (report, seen) = run(&file, 0, 100, 16_384, 4).unwrap();
        assert_eq!(seen, names);
        assert!(report.repeated_slices > 0);
        assert_eq!(report.blake3.unwrap(), blake3::hash(&file));
    }

    #[test]
    fn truncation_and_corruption_are_errors() {
        let lengths = vec![100usize; 2000];
        let (file, first_block, first_offset, _) = fixture(&lengths, 5000);
        for cut in [file.len() - 40, file.len() / 2, file.len() / 3 + 11] {
            assert!(run(&file[..cut], first_block, first_offset, 4096, 3).is_err());
        }
        for at in [file.len() / 4, file.len() / 2, file.len() - 60] {
            let mut damaged = file.clone();
            damaged[at] ^= 0x55;
            assert!(
                run(&damaged, first_block, first_offset, 4096, 3).is_err(),
                "{at}"
            );
        }
    }

    #[test]
    fn merged_subtrees_equal_the_serial_hash() {
        let bytes: Vec<u8> = (0..70_000u32).map(|i| ((i * 31) >> 3) as u8).collect();
        for slice in [1024usize, 2048, 8192, 65_536] {
            for len in [
                slice + 1,
                2 * slice,
                3 * slice - 7,
                5 * slice,
                7 * slice + 1,
            ] {
                if len > bytes.len() {
                    continue;
                }
                let values: Vec<_> = bytes[..len]
                    .chunks(slice)
                    .enumerate()
                    .map(|(i, part)| {
                        blake3::Hasher::new()
                            .set_input_offset((i * slice) as u64)
                            .update(part)
                            .finalize_non_root()
                    })
                    .collect();
                assert_eq!(merge_root(&values), blake3::hash(&bytes[..len]));
            }
        }
    }
}
