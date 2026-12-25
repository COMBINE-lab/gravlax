//! Borrowed view of one serialized BAM alignment record.
//!
//! Ingest needs a handful of fields from each of hundreds of millions of records, so the view
//! validates the record's internal lengths once and then reads fields in place without allocating.

use anyhow::{bail, Context, Result};

pub const FLAG_UNMAPPED: u16 = 0x4;
pub const FLAG_REVERSE: u16 = 0x10;
pub const FLAG_SECONDARY: u16 = 0x100;
pub const FLAG_SUPPLEMENTARY: u16 = 0x800;

const FIXED: usize = 32;

fn u16_at(b: &[u8], at: usize) -> u16 {
    u16::from_le_bytes([b[at], b[at + 1]])
}

fn i32_at(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes([b[at], b[at + 1], b[at + 2], b[at + 3]])
}

#[derive(Clone, Copy)]
pub struct RawRecord<'a> {
    body: &'a [u8],
    cigar: usize,
    seq: usize,
    aux: usize,
}

impl<'a> RawRecord<'a> {
    /// `body` is a record without its leading `block_size` field.
    pub fn parse(body: &'a [u8]) -> Result<Self> {
        if body.len() < FIXED {
            bail!("BAM record is shorter than its fixed fields");
        }
        let cigar = FIXED + body[8] as usize;
        let seq = cigar + 4 * u16_at(body, 12) as usize;
        let bases = usize::try_from(i32_at(body, 16)).context("negative BAM sequence length")?;
        let aux = seq
            .checked_add(bases.div_ceil(2))
            .and_then(|n| n.checked_add(bases))
            .context("BAM record length overflow")?;
        if aux > body.len() || cigar == FIXED {
            bail!("BAM record fields exceed the record");
        }
        Ok(Self {
            body,
            cigar,
            seq,
            aux,
        })
    }

    /// Whether `rest` (the bytes after a `block_size` of `size`) could start a record. Only the
    /// fixed fields and, when present, the read name are inspected.
    pub(crate) fn plausible(size: usize, rest: &[u8], reference_lengths: &[u32]) -> bool {
        if !(FIXED + 1..=1 << 29).contains(&size) || rest.len() < FIXED {
            return false;
        }
        let place = |id: i32, pos: i32| match usize::try_from(id) {
            Ok(id) => reference_lengths
                .get(id)
                .is_some_and(|&len| pos >= -1 && pos < len.min(i32::MAX as u32) as i32),
            Err(_) => id == -1 && pos >= -1,
        };
        if !place(i32_at(rest, 0), i32_at(rest, 4)) || !place(i32_at(rest, 20), i32_at(rest, 24)) {
            return false;
        }
        let name = rest[8] as usize;
        let Ok(bases) = usize::try_from(i32_at(rest, 16)) else {
            return false;
        };
        if name == 0
            || u16_at(rest, 14) & 0xf000 != 0
            || FIXED + name + 4 * u16_at(rest, 12) as usize + bases.div_ceil(2) + bases > size
        {
            return false;
        }
        match rest.get(FIXED..FIXED + name) {
            Some(bytes) => {
                bytes[name - 1] == 0 && bytes[..name - 1].iter().all(|b| (b'!'..=b'~').contains(b))
            }
            None => true,
        }
    }

    pub fn reference_id(&self) -> Option<u32> {
        u32::try_from(i32_at(self.body, 0)).ok()
    }

    /// 0-based leftmost reference position.
    pub fn position(&self) -> Option<u32> {
        u32::try_from(i32_at(self.body, 4)).ok()
    }

    pub fn flags(&self) -> u16 {
        u16_at(self.body, 14)
    }

    pub fn is_reverse(&self) -> bool {
        self.flags() & FLAG_REVERSE != 0
    }

    /// Read name without its terminating NUL.
    pub fn name(&self) -> &'a [u8] {
        &self.body[FIXED..self.cigar - 1]
    }

    pub fn sequence_len(&self) -> usize {
        i32_at(self.body, 16) as usize
    }

    /// Base `i` as an upper-case IUPAC character.
    pub fn base(&self, i: usize) -> u8 {
        assert!(i < self.sequence_len());
        let byte = self.body[self.seq + i / 2];
        b"=ACMGRSVTWYHKDBN"[(if i % 2 == 0 { byte >> 4 } else { byte & 15 }) as usize]
    }

    pub fn tags(&self) -> Tags<'a> {
        Tags {
            rest: &self.body[self.aux..],
        }
    }

    /// CIGAR operations. An alignment with more than 65,535 operations stores a two-operation
    /// placeholder in the record and the real operations in its `CG` tag.
    pub fn cigar(&self) -> Result<CigarOps<'a>> {
        let raw = &self.body[self.cigar..self.seq];
        if raw.len() == 8 {
            let (a, b) = (i32_at(raw, 0) as u32, i32_at(raw, 4) as u32);
            if a & 15 == 4 && (a >> 4) as usize == self.sequence_len() && b & 15 == 3 {
                for tag in self.tags() {
                    if let ([b'C', b'G'], TagValue::U32Array(raw)) = tag? {
                        return Ok(CigarOps { raw });
                    }
                }
            }
        }
        Ok(CigarOps { raw })
    }
}

/// Serialized CIGAR operations, yielding `(length, operation code)`.
#[derive(Clone, Copy)]
pub struct CigarOps<'a> {
    raw: &'a [u8],
}

impl Iterator for CigarOps<'_> {
    type Item = (u32, u8);

    fn next(&mut self) -> Option<Self::Item> {
        let (op, rest) = self.raw.split_first_chunk::<4>()?;
        self.raw = rest;
        let op = u32::from_le_bytes(*op);
        Some((op >> 4, (op & 15) as u8))
    }
}

/// Aligned blocks `(start, end)`, split at `N` only.
///
/// This is [`crate::cigar::blocks_and_junctions`] without the intermediate operations: a deletion
/// extends the current block, while insertions, clips and padding leave genomic structure alone.
pub fn aligned_blocks(pos: u32, cigar: CigarOps<'_>, out: &mut Vec<(u32, u32)>) -> Result<()> {
    out.clear();
    let mut at = pos;
    let mut open = false;
    for (len, op) in cigar {
        let step = match op {
            0 | 2 | 3 | 7 | 8 => len,
            1 | 4 | 5 | 6 => continue,
            _ => bail!("unknown CIGAR operation code {op}"),
        };
        let end = at.checked_add(step).context("alignment end exceeds u32")?;
        match op {
            3 => open = false,
            2 if !open => {}
            _ if open => out.last_mut().expect("an open block exists").1 = end,
            _ => {
                out.push((at, end));
                open = true;
            }
        }
        at = end;
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TagValue<'a> {
    /// Any of the integer types.
    Int(i64),
    /// `Z` or `H`, without its NUL.
    Text(&'a [u8]),
    /// `B:I`, as raw little-endian words.
    U32Array(&'a [u8]),
    /// Present, but of a type ingest never consults.
    Other,
}

pub struct Tags<'a> {
    rest: &'a [u8],
}

impl<'a> Tags<'a> {
    fn read(&mut self) -> Result<([u8; 2], TagValue<'a>)> {
        let rest = self.rest;
        let &[a, b, kind, ..] = rest else {
            bail!("truncated BAM tag");
        };
        let value = &rest[3..];
        let take = |n: usize| value.get(..n).context("truncated BAM tag value");
        let (used, parsed) = match kind {
            b'A' => (1, TagValue::Other),
            b'c' => (1, TagValue::Int(take(1)?[0] as i8 as i64)),
            b'C' => (1, TagValue::Int(take(1)?[0] as i64)),
            b's' => (2, TagValue::Int(u16_at(take(2)?, 0) as i16 as i64)),
            b'S' => (2, TagValue::Int(u16_at(take(2)?, 0) as i64)),
            b'i' => (4, TagValue::Int(i32_at(take(4)?, 0) as i64)),
            b'I' => (4, TagValue::Int(i32_at(take(4)?, 0) as u32 as i64)),
            b'f' => (4, TagValue::Other),
            b'Z' | b'H' => {
                let len = value
                    .iter()
                    .position(|&b| b == 0)
                    .context("unterminated BAM text tag")?;
                (len + 1, TagValue::Text(&value[..len]))
            }
            b'B' => {
                let head = take(5)?;
                let width = match head[0] {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    other => bail!("unknown BAM array type {other}"),
                };
                let n = i32_at(head, 1) as u32 as usize;
                let len = n.checked_mul(width).context("BAM array length overflow")?;
                let data = value
                    .get(
                        5..5usize
                            .checked_add(len)
                            .context("BAM array length overflow")?,
                    )
                    .context("truncated BAM array")?;
                let parsed = if head[0] == b'I' {
                    TagValue::U32Array(data)
                } else {
                    TagValue::Other
                };
                (5 + len, parsed)
            }
            other => bail!("unknown BAM tag type {other}"),
        };
        self.rest = value.get(used..).context("truncated BAM tag value")?;
        Ok(([a, b], parsed))
    }
}

impl<'a> Iterator for Tags<'a> {
    type Item = Result<([u8; 2], TagValue<'a>)>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.rest.is_empty() {
            return None;
        }
        let item = self.read();
        if item.is_err() {
            self.rest = &[];
        }
        Some(item)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cigar::{blocks_and_junctions, Op};

    fn encode(ops: &[(u32, u8)]) -> Vec<u8> {
        ops.iter()
            .flat_map(|&(n, op)| ((n << 4) | op as u32).to_le_bytes())
            .collect()
    }

    #[test]
    fn direct_block_walk_matches_the_reference_decomposition() {
        let cases: &[&[(u32, u8)]] = &[
            &[(91, 0)],
            &[(5, 4), (30, 0), (1000, 3), (40, 0), (2, 5)],
            &[
                (20, 0),
                (3, 2),
                (20, 0),
                (2, 1),
                (10, 7),
                (1, 8),
                (500, 3),
                (9, 0),
            ],
            &[(4, 2), (20, 0), (100, 3), (2, 2), (20, 0), (3, 2)],
            &[(10, 0), (100, 3), (100, 3), (10, 0)],
            &[(10, 4)],
        ];
        for case in cases {
            let ops: Vec<Op> = case
                .iter()
                .map(|&(n, op)| match op {
                    0 | 7 | 8 => Op::Match(n),
                    1 => Op::Ins(n),
                    2 => Op::Del(n),
                    3 => Op::Skip(n),
                    4 => Op::SoftClip(n),
                    5 => Op::HardClip(n),
                    _ => Op::Pad(n),
                })
                .collect();
            let expected: Vec<(u32, u32)> = blocks_and_junctions(1000, &ops)
                .0
                .iter()
                .map(|b| (b.start, b.end))
                .collect();
            let raw = encode(case);
            let mut blocks = Vec::new();
            aligned_blocks(1000, CigarOps { raw: &raw }, &mut blocks).unwrap();
            assert_eq!(blocks, expected, "{case:?}");
        }
    }

    fn body(cigar: &[(u32, u8)], bases: usize, aux: &[u8]) -> Vec<u8> {
        let mut b = Vec::new();
        b.extend_from_slice(&3i32.to_le_bytes());
        b.extend_from_slice(&77i32.to_le_bytes());
        b.extend_from_slice(&[4, 255, 0, 0]);
        b.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        b.extend_from_slice(&FLAG_REVERSE.to_le_bytes());
        b.extend_from_slice(&(bases as i32).to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&0i32.to_le_bytes());
        b.extend_from_slice(b"abc\0");
        b.extend_from_slice(&encode(cigar));
        b.extend(std::iter::repeat_n(0x18, bases.div_ceil(2)));
        b.extend(std::iter::repeat_n(30, bases));
        b.extend_from_slice(aux);
        b
    }

    #[test]
    fn fields_and_every_tag_type_are_read_in_place() {
        let mut aux = b"AAAxNHCw".to_vec();
        aux.extend_from_slice(b"I1i");
        aux.extend_from_slice(&(-5i32).to_le_bytes());
        aux.extend_from_slice(b"F0f\0\0\0\0CRZACGT\0ARBS");
        aux.extend_from_slice(&2u32.to_le_bytes());
        aux.extend_from_slice(&[1, 0, 2, 0]);
        aux.extend_from_slice(b"XXs\xff\xff");
        let b = body(&[(4, 0)], 4, &aux);
        let r = RawRecord::parse(&b).unwrap();
        assert_eq!((r.reference_id(), r.position()), (Some(3), Some(77)));
        assert_eq!((r.name(), r.is_reverse()), (&b"abc"[..], true));
        assert_eq!((r.base(0), r.base(1)), (b'A', b'T'));
        let tags: Vec<_> = r.tags().collect::<Result<_>>().unwrap();
        assert_eq!(
            tags,
            vec![
                (*b"AA", TagValue::Other),
                (*b"NH", TagValue::Int(b'w' as i64)),
                (*b"I1", TagValue::Int(-5)),
                (*b"F0", TagValue::Other),
                (*b"CR", TagValue::Text(b"ACGT")),
                (*b"AR", TagValue::Other),
                (*b"XX", TagValue::Int(-1)),
            ]
        );
        assert!(RawRecord::parse(&b[..30]).is_err());
        assert!(RawRecord::parse(&b[..45]).is_err());
        for cut in 1..aux.len() {
            let part = &b[..b.len() - cut];
            let parsed: Result<Vec<_>> = RawRecord::parse(part).unwrap().tags().collect();
            if let Ok(tags) = parsed {
                assert!(tags.len() < 7);
            }
        }
    }

    #[test]
    fn long_cigars_come_from_the_cg_tag() {
        let real = [(2u32, 0u8), (50, 3), (2, 0)];
        let mut aux = b"CGBI".to_vec();
        aux.extend_from_slice(&3u32.to_le_bytes());
        aux.extend_from_slice(&encode(&real));
        let b = body(&[(4, 4), (54, 3)], 4, &aux);
        let ops: Vec<_> = RawRecord::parse(&b).unwrap().cigar().unwrap().collect();
        assert_eq!(ops, real);
        let b = body(&[(4, 4), (54, 3)], 4, b"");
        let ops: Vec<_> = RawRecord::parse(&b).unwrap().cigar().unwrap().collect();
        assert_eq!(ops, [(4, 4), (54, 3)]);
    }
}
