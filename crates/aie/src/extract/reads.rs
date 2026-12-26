//! The scan stage: BAM records to compact, partitioned read items.
//!
//! Every worker reduces a slice of the file to byte-coded items and nothing else survives the
//! slice. Uniquely mapped reads are partitioned by cell, because reduction is per cell; the
//! alignments of multimapped reads are partitioned by read name, because they first have to be
//! joined. An item costs about ten bytes, so the evidence of a whole run fits in memory long before
//! its reads would.

use super::barcode::{CellResolver, Pending, Resolution};
use super::intern::Interner;
use super::tail::{self, RawTailSignal};
use anyhow::{Context, Result};
use evidence_io::archive::put_varint;
use evidence_io::umi;
use ingest::record::{
    aligned_blocks, RawRecord, TagValue, FLAG_SECONDARY, FLAG_SUPPLEMENTARY, FLAG_UNMAPPED,
};
use ingest::scan::RecordVisitor;
use rayon::prelude::*;
use std::hash::Hasher;
use std::sync::atomic::{AtomicU8, Ordering};
use std::sync::Mutex;

/// Provisional chain word for an unspliced read; interned chains are offset by one.
pub(super) const NO_CHAIN: u32 = 0;
/// Partitions that share one allocation per slice, and are therefore released together.
pub(super) const GROUPS: usize = 16;

/// Which SAM tags carry the barcode and the UMI.
#[derive(Clone, Copy)]
pub(super) struct TagNames {
    pub(super) cell: [u8; 2],
    pub(super) umi: [u8; 2],
    /// Barcode qualities, used only by whitelist correction.
    pub(super) qual: Option<[u8; 2]>,
}

/// State shared by all scan workers. Workers only add to it; everything order-sensitive is
/// canonicalized after the scan.
pub(super) struct Shared {
    pub(super) cells: CellResolver,
    pub(super) tags: TagNames,
    pub(super) chains: Interner<u32>,
    pub(super) umi_len: AtomicU8,
    pub(super) partition_bits: u32,
    pub(super) terminal_tails: bool,
    pub(super) unique: Vec<Mutex<Vec<(u64, Piece)>>>,
    pub(super) multi: Vec<Mutex<Vec<(u64, Piece)>>>,
    /// Byte-coded [`WaitingRead`]s of each slice.
    pub(super) waiting: Mutex<Vec<Vec<u8>>>,
}

/// One slice's items for a group of consecutive partitions.
pub(super) struct Piece {
    ends: Box<[u32]>,
    bytes: Box<[u8]>,
}

impl Piece {
    pub(super) fn part(&self, index: usize) -> &[u8] {
        let start = index.checked_sub(1).map_or(0, |i| self.ends[i]);
        &self.bytes[start as usize..self.ends[index] as usize]
    }

    /// Concatenate `buffers` group by group, leaving them empty but allocated.
    pub(super) fn pack(buffers: &mut [ItemBuffer]) -> Result<Vec<Option<Piece>>> {
        buffers
            .chunks_mut(buffers.len().div_ceil(GROUPS))
            .map(|group| {
                let total: usize = group.iter().map(|b| b.bytes.len()).sum();
                if total == 0 {
                    return Ok(None);
                }
                u32::try_from(total).context("one scan slice produced over 4 GiB of evidence")?;
                let mut bytes = Vec::with_capacity(total);
                let ends = group
                    .iter_mut()
                    .map(|buffer| {
                        bytes.extend_from_slice(&buffer.bytes);
                        buffer.reset();
                        bytes.len() as u32
                    })
                    .collect();
                Ok(Some(Piece {
                    ends,
                    bytes: bytes.into_boxed_slice(),
                }))
            })
            .collect()
    }
}

/// Byte-coded items whose positions are deltas while they stay on one chromosome.
#[derive(Default)]
pub(super) struct ItemBuffer {
    pub(super) bytes: Vec<u8>,
    place: Option<(u32, u32)>,
}

impl ItemBuffer {
    fn reset(&mut self) {
        self.bytes.clear();
        self.place = None;
    }

    /// Write a placement and `flags` (at most `bits` wide) as a single small integer whenever the
    /// input is coordinate-sorted. Unsorted input costs bytes, not correctness.
    pub(super) fn put_place(&mut self, chrom: u32, pos: u32, flags: u32, bits: u32) {
        match self.place {
            Some((c, p)) if c == chrom && pos >= p => {
                put_varint(
                    &mut self.bytes,
                    ((pos - p) as u64) << (bits + 1) | (flags as u64) << 1,
                );
            }
            _ => {
                put_varint(&mut self.bytes, (flags as u64) << 1 | 1);
                put_varint(&mut self.bytes, chrom as u64);
                put_varint(&mut self.bytes, pos as u64);
            }
        }
        self.place = Some((chrom, pos));
    }

    pub(super) fn put(&mut self, value: u32) {
        put_varint(&mut self.bytes, value as u64);
    }
}

/// Reads items this process wrote moments ago, so malformed bytes are a bug and may panic.
pub(super) struct ItemReader<'a> {
    bytes: &'a [u8],
    place: (u32, u32),
}

impl<'a> ItemReader<'a> {
    pub(super) fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            place: (0, 0),
        }
    }

    pub(super) fn is_empty(&self) -> bool {
        self.bytes.is_empty()
    }

    pub(super) fn remaining(&self) -> usize {
        self.bytes.len()
    }

    pub(super) fn wide(&mut self) -> u64 {
        let (mut value, mut shift) = (0u64, 0);
        loop {
            let (&byte, rest) = self.bytes.split_first().expect("evidence item is complete");
            self.bytes = rest;
            value |= ((byte & 0x7f) as u64) << shift;
            if byte < 0x80 {
                return value;
            }
            shift += 7;
        }
    }

    pub(super) fn get(&mut self) -> u32 {
        self.wide() as u32
    }

    pub(super) fn take(&mut self, n: usize) -> &'a [u8] {
        let (head, rest) = self.bytes.split_at(n);
        self.bytes = rest;
        head
    }

    /// `(chrom, pos, flags)` as written by [`ItemBuffer::put_place`].
    pub(super) fn place(&mut self, bits: u32) -> (u32, u32, u32) {
        let head = self.wide();
        let flags = (head >> 1) as u32 & ((1 << bits) - 1);
        self.place = if head & 1 == 1 {
            (self.get(), self.get())
        } else {
            (self.place.0, self.place.1 + (head >> (bits + 1)) as u32)
        };
        (self.place.0, self.place.1, flags)
    }
}

/// Equal uniquely mapped reads. `cell` is the provisional id, `chain` the provisional chain word.
#[derive(Clone, Copy)]
pub(super) struct UniqueRead {
    pub(super) cell: u32,
    pub(super) umi: u32,
    pub(super) chrom: u32,
    pub(super) pos: u32,
    pub(super) reverse: bool,
    pub(super) chain: u32,
    pub(super) len: u32,
    pub(super) tail: Option<(u32, RawTailSignal)>,
    /// How many reads this stands for.
    pub(super) copies: u32,
}

/// A uniquely mapped read whose barcode has several candidates.
pub(super) struct WaitingRead {
    pub(super) barcode: Pending,
    pub(super) read: UniqueRead,
}

impl WaitingRead {
    fn put(&self, out: &mut ItemBuffer) {
        self.read.put(out, 0);
        out.bytes.extend_from_slice(&self.barcode.raw);
        out.bytes.extend_from_slice(&self.barcode.qual);
    }

    pub(super) fn read(items: &mut ItemReader<'_>) -> Self {
        let read = UniqueRead::read(items, 0, 0);
        let raw = items.take(16).try_into().unwrap();
        let qual = items.take(16).try_into().unwrap();
        Self {
            barcode: Pending { raw, qual },
            read,
        }
    }
}

impl UniqueRead {
    const FLAG_BITS: u32 = 2;

    /// Same molecule and same alignment.
    fn equals(&self, other: &Self) -> bool {
        (self.pos, self.umi, self.cell, self.len) == (other.pos, other.umi, other.cell, other.len)
            && (self.chrom, self.chain, self.reverse) == (other.chrom, other.chain, other.reverse)
            && self.tail == other.tail
    }

    pub(super) fn put(&self, out: &mut ItemBuffer, partition_bits: u32) {
        let flags = self.reverse as u32 | (self.tail.is_some() as u32) << 1;
        out.put_place(self.chrom, self.pos, flags, Self::FLAG_BITS);
        out.put(self.cell >> partition_bits);
        out.put(self.umi);
        put_varint(
            &mut out.bytes,
            (self.chain as u64) << 1 | (self.copies > 1) as u64,
        );
        if self.copies > 1 {
            out.put(self.copies);
        }
        out.put(self.len);
        if let Some((anchor, signal)) = self.tail {
            for value in [
                anchor,
                signal.clip_len,
                signal.tail_bases,
                signal.terminal_run,
            ] {
                out.put(value);
            }
        }
    }

    pub(super) fn read(items: &mut ItemReader<'_>, partition: u32, partition_bits: u32) -> Self {
        let (chrom, pos, flags) = items.place(Self::FLAG_BITS);
        let cell = items.get() << partition_bits | partition;
        let (umi, chain) = (items.get(), items.wide());
        let copies = if chain & 1 != 0 { items.get() } else { 1 };
        let (chain, len) = ((chain >> 1) as u32, items.get());
        let tail = (flags & 2 != 0).then(|| {
            let anchor = items.get();
            let signal = RawTailSignal {
                clip_len: items.get(),
                tail_bases: items.get(),
                terminal_run: items.get(),
            };
            (anchor, signal)
        });
        Self {
            cell,
            umi,
            chrom,
            pos,
            reverse: flags & 1 != 0,
            chain,
            len,
            tail,
            copies,
        }
    }
}

/// Barcode and UMI of a multimapped read, carried by its primary alignment.
#[derive(Clone, Copy)]
pub(super) enum Owner {
    None,
    Cell(u32, u32),
    Waiting(Pending, u32),
}

/// One alignment of a multimapped read.
#[derive(Clone, Copy)]
pub(super) struct Alignment {
    pub(super) name: u64,
    pub(super) chrom: u32,
    pub(super) pos: u32,
    pub(super) reverse: bool,
    pub(super) chain: u32,
    pub(super) len: u32,
    /// `None` for secondary alignments.
    pub(super) owner: Option<Owner>,
}

impl Alignment {
    const FLAG_BITS: u32 = 2;

    fn put(&self, out: &mut ItemBuffer) {
        let flags = self.reverse as u32 | (self.owner.is_some() as u32) << 1;
        out.put_place(self.chrom, self.pos, flags, Self::FLAG_BITS);
        out.bytes.extend_from_slice(&self.name.to_le_bytes()[..7]);
        out.put(self.chain);
        out.put(self.len);
        match self.owner {
            None => {}
            Some(Owner::None) => out.put(0),
            Some(Owner::Waiting(barcode, umi)) => {
                out.put(1);
                out.bytes.extend_from_slice(&barcode.raw);
                out.bytes.extend_from_slice(&barcode.qual);
                out.put(umi);
            }
            Some(Owner::Cell(cell, umi)) => {
                put_varint(&mut out.bytes, cell as u64 + 2);
                out.put(umi);
            }
        }
    }

    /// `name` holds the 56 hash bits below the partition selector.
    pub(super) fn read(items: &mut ItemReader<'_>) -> Self {
        let (chrom, pos, flags) = items.place(Self::FLAG_BITS);
        let mut name = [0u8; 8];
        name[..7].copy_from_slice(items.take(7));
        let (chain, len) = (items.get(), items.get());
        let owner = (flags & 2 != 0).then(|| match items.wide() {
            0 => Owner::None,
            1 => {
                let raw = items.take(16).try_into().unwrap();
                let qual = items.take(16).try_into().unwrap();
                Owner::Waiting(Pending { raw, qual }, items.get())
            }
            cell => Owner::Cell((cell - 2) as u32, items.get()),
        });
        Self {
            name: u64::from_le_bytes(name),
            chrom,
            pos,
            reverse: flags & 1 != 0,
            chain,
            len,
            owner,
        }
    }
}

/// Everything one slice contributes.
pub(super) struct SliceEvidence {
    exact: Vec<u32>,
    umi_len: u8,
    unique: Vec<Option<Piece>>,
    multi: Vec<Option<Piece>>,
    waiting: Vec<u8>,
}

impl Shared {
    /// Accept one proven slice.
    pub(super) fn accept(&self, key: u64, slice: SliceEvidence) {
        self.cells.count_exact(&slice.exact);
        self.umi_len.fetch_max(slice.umi_len, Ordering::Relaxed);
        for (to, from) in [(&self.unique, slice.unique), (&self.multi, slice.multi)] {
            for (group, piece) in to.iter().zip(from) {
                if let Some(piece) = piece {
                    group.lock().unwrap().push((key, piece));
                }
            }
        }
        if !slice.waiting.is_empty() {
            self.waiting.lock().unwrap().push(slice.waiting);
        }
    }

    /// Once the whole file has been read, turn the reads that waited for barcode frequencies into
    /// ordinary ones.
    pub(super) fn settle_waiting(&mut self) -> Result<()> {
        let waiting = std::mem::take(self.waiting.get_mut().unwrap());
        let batch = waiting
            .len()
            .div_ceil(4 * rayon::current_num_threads())
            .max(1);
        let batches: Vec<Vec<Vec<u8>>> = {
            let mut slices = waiting.into_iter();
            std::iter::from_fn(|| Some(slices.by_ref().take(batch).collect::<Vec<_>>()))
                .take_while(|b| !b.is_empty())
                .collect()
        };
        let partitions = 1usize << self.partition_bits;
        batches
            .into_par_iter()
            .enumerate()
            .try_for_each(|(index, slices)| {
                let mut out: Vec<ItemBuffer> =
                    (0..partitions).map(|_| ItemBuffer::default()).collect();
                for bytes in slices {
                    let mut items = ItemReader::new(&bytes);
                    while !items.is_empty() {
                        let WaitingRead { barcode, read } = WaitingRead::read(&mut items);
                        if let Some(cell) = self.cells.resolve_pending(&barcode) {
                            UniqueRead { cell, ..read }.put(
                                &mut out[cell as usize & (partitions - 1)],
                                self.partition_bits,
                            );
                        }
                    }
                }
                for (group, piece) in self.unique.iter().zip(Piece::pack(&mut out)?) {
                    if let Some(piece) = piece {
                        // Slices are keyed by file offset, which never comes near these keys.
                        group.lock().unwrap().push((u64::MAX - index as u64, piece));
                    }
                }
                Ok(())
            })
    }
}

pub(super) struct ReadVisitor<'a> {
    shared: &'a Shared,
    unique: Vec<ItemBuffer>,
    /// Last unique read of each partition, not written yet. Equal reads are mostly amplification
    /// duplicates; in sorted input they follow each other and become one item.
    held: Vec<Option<UniqueRead>>,
    multi: Vec<ItemBuffer>,
    waiting: ItemBuffer,
    exact: Vec<u32>,
    umi_len: u8,
    blocks: Vec<(u32, u32)>,
    words: Vec<u32>,
}

impl<'a> ReadVisitor<'a> {
    pub(super) fn new(shared: &'a Shared) -> Self {
        let buffers = || {
            (0..1usize << shared.partition_bits)
                .map(|_| ItemBuffer::default())
                .collect()
        };
        Self {
            shared,
            unique: buffers(),
            held: vec![None; 1 << shared.partition_bits],
            multi: buffers(),
            waiting: ItemBuffer::default(),
            exact: Vec::new(),
            umi_len: 0,
            blocks: Vec::new(),
            words: Vec::new(),
        }
    }

    fn unique_read(&mut self, read: UniqueRead) {
        let partition = read.cell as usize & (self.unique.len() - 1);
        match &mut self.held[partition] {
            Some(held) if held.equals(&read) => held.copies += read.copies,
            held => {
                if let Some(done) = held.replace(read) {
                    done.put(&mut self.unique[partition], self.shared.partition_bits);
                }
            }
        }
    }

    /// Provisional chain word of the current blocks.
    fn chain(&mut self, chrom: u32) -> u32 {
        if self.blocks.len() == 1 {
            return NO_CHAIN;
        }
        self.words.clear();
        self.words.push(chrom);
        for pair in self.blocks.windows(2) {
            self.words.extend([pair[0].1, pair[1].0]);
        }
        self.shared.chains.intern(&self.words) + 1
    }
}

impl RecordVisitor for ReadVisitor<'_> {
    type Output = SliceEvidence;

    fn record(&mut self, record: &RawRecord<'_>) -> Result<()> {
        let flags = record.flags();
        if flags & FLAG_SUPPLEMENTARY != 0 {
            return Ok(());
        }
        let secondary = flags & FLAG_SECONDARY != 0;
        let names = self.shared.tags;
        let (mut cell, mut qual, mut umi_text) = (None, None, None);
        let (mut hits, mut explicit_unique) = (1u16, false);
        for tag in record.tags() {
            match tag? {
                (name, TagValue::Text(text)) => {
                    if name == names.cell {
                        cell = Some(text);
                    } else if name == names.umi {
                        umi_text = Some(text);
                    } else if Some(name) == names.qual {
                        qual = Some(text);
                    }
                }
                ([b'N', b'H'], TagValue::Int(n)) => {
                    hits = n as u16;
                    explicit_unique = n == 1;
                }
                _ => {}
            }
        }
        // Barcode frequencies describe the whole library, so unmapped reads count too.
        if !secondary {
            if let Some(index) = cell.and_then(|cell| self.shared.cells.exact(cell)) {
                self.exact.push(index);
            }
        }
        if flags & FLAG_UNMAPPED != 0 {
            return Ok(());
        }
        let umi = umi_text.and_then(|text| {
            let packed = umi::pack(text)?;
            self.umi_len = self.umi_len.max(text.len() as u8);
            Some(packed)
        });
        if hits <= 1 && (secondary || cell.is_none() || umi.is_none()) {
            return Ok(());
        }
        let (Some(chrom), Some(start)) = (record.reference_id(), record.position()) else {
            return Ok(());
        };
        aligned_blocks(start, record.cigar()?, &mut self.blocks)?;
        let (Some(&(pos, _)), Some(&(_, end))) = (self.blocks.first(), self.blocks.last()) else {
            return Ok(());
        };
        let len = self.blocks.iter().map(|b| b.1 - b.0).sum();
        let reverse = record.is_reverse();

        if hits > 1 {
            let owner = (!secondary).then(|| match (cell, umi) {
                (Some(cell), Some(umi)) => match self.shared.cells.resolve(cell, qual) {
                    Resolution::Cell(cell) => Owner::Cell(cell, umi),
                    Resolution::Wait(barcode) => Owner::Waiting(barcode, umi),
                    Resolution::Reject => Owner::None,
                },
                _ => Owner::None,
            });
            let mut hasher = rustc_hash::FxHasher::default();
            hasher.write(record.name());
            let name = hasher.finish();
            let partition = (name >> 56) as usize & (self.multi.len() - 1)
                | (name as usize & (self.multi.len() - 1)) >> 8 << 8;
            let chain = self.chain(chrom);
            Alignment {
                name,
                chrom,
                pos,
                reverse,
                chain,
                len,
                owner,
            }
            .put(&mut self.multi[partition]);
            return Ok(());
        }

        let (Some(cell), Some(umi)) = (cell, umi) else {
            return Ok(());
        };
        let resolution = self.shared.cells.resolve(cell, qual);
        if matches!(resolution, Resolution::Reject) {
            return Ok(());
        }
        // The stored tail coordinate has no link to one alternative of a multimapper, so only an
        // explicit NH:i:1 qualifies.
        let tail = (self.shared.terminal_tails && explicit_unique)
            .then(|| tail::signal(record))
            .transpose()?
            .flatten()
            .map(|signal| (if reverse { pos } else { end }, signal));
        let chain = self.chain(chrom);
        let read = UniqueRead {
            cell: 0,
            umi,
            chrom,
            pos,
            reverse,
            chain,
            len,
            tail,
            copies: 1,
        };
        match resolution {
            Resolution::Cell(cell) => self.unique_read(UniqueRead { cell, ..read }),
            Resolution::Wait(barcode) => WaitingRead { barcode, read }.put(&mut self.waiting),
            Resolution::Reject => unreachable!(),
        }
        Ok(())
    }

    fn finish(&mut self) -> Result<SliceEvidence> {
        for (held, buffer) in self.held.iter_mut().zip(&mut self.unique) {
            if let Some(read) = held.take() {
                read.put(buffer, self.shared.partition_bits);
            }
        }
        Ok(SliceEvidence {
            exact: std::mem::take(&mut self.exact),
            umi_len: std::mem::take(&mut self.umi_len),
            unique: Piece::pack(&mut self.unique)?,
            multi: Piece::pack(&mut self.multi)?,
            waiting: std::mem::take(&mut self.waiting).bytes,
        })
    }
}
