//! The dictionary of cell barcodes.
//!
//! Barcodes are strings over whatever alphabet each of their positions uses, which covers plain
//! nucleotide barcodes as well as combinatorial ones with separators, well numbers and suffixes.
//! Reading a barcode as a number whose digits are its characters makes numeric order equal string
//! order. Archives list cells by size and equally large cells by barcode, so the long tail of tiny
//! cells consists of a few sorted runs, whose gaps need far fewer bits than the barcodes.

use crate::archive::put_varint;
use crate::format::{compress, decompress, Cursor};
use anyhow::{bail, Context, Result};

/// Barcodes stored as numbers with one digit per character.
const NUMBERS: u8 = 0;
/// Barcodes stored as compressed text, for the rare set that needs more than 64 bits each.
const TEXT: u8 = 1;
const MAX_LEN: usize = 256;
const BASES: &[u8] = b"ACGT";
/// Quotients of this size and more are written as plain numbers.
const ESCAPE: u32 = 24;

#[derive(Default)]
struct BitWriter {
    out: Vec<u8>,
    hold: u128,
    held: u32,
}

impl BitWriter {
    fn put(&mut self, value: u64, bits: u32) {
        self.hold |= (value as u128) << self.held;
        self.held += bits;
        while self.held >= 8 {
            self.out.push(self.hold as u8);
            self.hold >>= 8;
            self.held -= 8;
        }
    }

    fn finish(mut self) -> Vec<u8> {
        if self.held > 0 {
            self.out.push(self.hold as u8);
        }
        self.out
    }
}

struct BitReader<'a> {
    raw: &'a [u8],
    at: usize,
    hold: u128,
    held: u32,
}

impl BitReader<'_> {
    /// Hold up to eight more bytes; fewer than 64 bits must be held.
    fn load(&mut self) {
        let rest = &self.raw[self.at..];
        let mut word = [0u8; 8];
        let n = rest.len().min(8);
        word[..n].copy_from_slice(&rest[..n]);
        self.hold |= (u64::from_le_bytes(word) as u128) << self.held;
        self.at += n;
        self.held += 8 * n as u32;
    }

    /// The next `bits` bits, at most 64.
    fn take(&mut self, bits: u32) -> Result<u64> {
        if self.held < bits {
            self.load();
        }
        if self.held < bits {
            bail!("barcode dictionary ends early");
        }
        let value = (self.hold & ((1u128 << bits) - 1)) as u64;
        self.hold >>= bits;
        self.held -= bits;
        Ok(value)
    }

    /// Length of a run of zeros. The one that ends it is consumed too, unless `limit` is reached.
    fn zeros(&mut self, limit: u32) -> Result<u32> {
        if self.hold == 0 && self.held < limit {
            self.load();
        }
        let zeros = self.hold.trailing_zeros().min(limit);
        self.take(zeros + (zeros < limit) as u32)?;
        Ok(zeros)
    }

    /// Bytes read, including one that is only used in part.
    fn position(&self) -> usize {
        self.at - self.held as usize / 8
    }
}

/// Characters used at each position; position lists end where the longest barcode ends, and
/// shorter barcodes are padded with NUL.
struct Digits(Vec<Vec<u8>>);

impl Digits {
    fn observe<'a>(names: impl Iterator<Item = &'a str>) -> Option<Self> {
        let mut seen: Vec<[bool; 256]> = Vec::new();
        for (index, name) in names.enumerate() {
            if name.len() > MAX_LEN {
                return None;
            }
            while seen.len() < name.len() {
                let mut position = [false; 256];
                position[0] = index > 0;
                seen.push(position);
            }
            for (position, &byte) in seen.iter_mut().zip(name.as_bytes()) {
                position[byte as usize] = true;
            }
            for position in &mut seen[name.len()..] {
                position[0] = true;
            }
        }
        let mut digits = Self(
            seen.iter()
                .map(|p| (0..=255u8).filter(|&b| p[b as usize]).collect())
                .collect(),
        );
        // Sorted barcodes often agree in their first bases. Allowing all bases there costs next to
        // nothing and keeps the numbers of 16-base barcodes equal to the packed barcodes.
        let bases = |position: &Vec<u8>| position.iter().all(|base| BASES.contains(base));
        if digits.0.len() == 16 && digits.0.iter().all(bases) {
            digits.0.fill(BASES.to_vec());
        }
        digits.universe().map(|_| digits)
    }

    /// Whether numbers are the barcodes as [`crate::umi::pack`] packs them.
    fn is_packed(&self) -> bool {
        self.0.len() == 16 && self.0.iter().all(|position| position == BASES)
    }

    /// Largest number, if all numbers fit 64 bits.
    fn universe(&self) -> Option<u64> {
        let size = self.0.iter().try_fold(1u128, |size, position| {
            size.checked_mul(position.len() as u128)
                .filter(|&s| s <= 1 << 64)
        })?;
        Some(size.wrapping_sub(1) as u64)
    }

    fn number(&self, name: &str) -> u64 {
        let bytes = name.as_bytes().iter().copied().chain(std::iter::repeat(0));
        self.0
            .iter()
            .zip(bytes)
            .fold(0u64, |number, (position, byte)| {
                let digit = position
                    .binary_search(&byte)
                    .expect("character was observed");
                number
                    .wrapping_mul(position.len() as u64)
                    .wrapping_add(digit as u64)
            })
    }

    fn name(&self, mut number: u64) -> Result<String> {
        let mut bytes = vec![0u8; self.0.len()];
        for (position, byte) in self.0.iter().zip(&mut bytes).rev() {
            *byte = position[(number % position.len() as u64) as usize];
            number /= position.len() as u64;
        }
        let len = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
        if number != 0 || bytes[len..].iter().any(|&b| b != 0) {
            bail!("barcode dictionary holds an impossible barcode");
        }
        bytes.truncate(len);
        String::from_utf8(bytes).context("barcode is not UTF-8")
    }
}

/// Bits of a Rice code with `k` low-order bits.
fn rice_bits(value: u64, k: u32, plain: u32) -> u64 {
    match value >> k {
        q if q < ESCAPE as u64 => q + 1 + k as u64,
        _ => (ESCAPE + plain) as u64,
    }
}

/// Encode barcodes in the given order; ascending stretches cost least.
pub fn encode<'a, I>(names: I, level: i32) -> Result<Vec<u8>>
where
    I: Iterator<Item = &'a str> + Clone,
{
    if names
        .clone()
        .any(|n| n.is_empty() || n.bytes().any(|b| b < b' ' || b == 0x7f))
    {
        bail!("cell barcodes must be non-empty and free of control characters");
    }
    let mut out = Vec::new();
    let Some(digits) = Digits::observe(names.clone()) else {
        let text = names.collect::<Vec<_>>().join("\n");
        out.push(TEXT);
        put_varint(&mut out, text.len() as u64);
        out.extend_from_slice(&compress(text.as_bytes(), level)?);
        return Ok(out);
    };
    let numbers: Vec<u64> = names.map(|n| digits.number(n)).collect();
    out.push(NUMBERS);
    put_varint(&mut out, numbers.len() as u64);
    put_varint(&mut out, digits.0.len() as u64);
    for position in &digits.0 {
        put_varint(&mut out, position.len() as u64);
        out.extend_from_slice(position);
    }
    let plain = u64::BITS
        - digits
            .universe()
            .expect("checked by observe")
            .leading_zeros();
    let runs: Vec<&[u64]> = numbers.chunk_by(|a, b| a < b).collect();
    // Runs shorter than four barcodes save nothing; they are pooled into plain stretches.
    let mut stretches: Vec<(usize, bool)> = Vec::new();
    for run in &runs {
        let sorted = run.len() >= 4;
        match stretches.last_mut() {
            Some((n, false)) if !sorted => *n += run.len(),
            _ => stretches.push((run.len(), sorted)),
        }
    }
    put_varint(&mut out, stretches.len() as u64);
    let (mut bits, mut at) = (BitWriter::default(), 0usize);
    for (n, sorted) in stretches {
        put_varint(&mut out, (n as u64) << 1 | sorted as u64);
        let stretch = &numbers[at..at + n];
        at += n;
        if !sorted {
            stretch.iter().for_each(|&v| bits.put(v, plain));
            continue;
        }
        let gaps =
            || std::iter::once(stretch[0]).chain(stretch.windows(2).map(|w| w[1] - w[0] - 1));
        let k = (0..=plain.min(63))
            .min_by_key(|&k| gaps().map(|g| rice_bits(g, k, plain)).sum::<u64>())
            .expect("the range is not empty");
        out.push(k as u8);
        for gap in gaps() {
            let quotient = gap >> k;
            if quotient < ESCAPE as u64 {
                // `quotient` zeros, a one, then the low-order bits.
                bits.put(1 << quotient, quotient as u32 + 1);
                bits.put(gap & ((1 << k) - 1), k);
            } else {
                bits.put(0, ESCAPE);
                bits.put(gap, plain);
            }
        }
    }
    out.extend_from_slice(&bits.finish());
    Ok(out)
}

enum Entries {
    Text(Vec<String>),
    Numbers(Digits, Vec<u64>),
}

/// Decode a dictionary that must hold `n` barcodes.
pub fn decode(raw: &[u8], n: usize) -> Result<Vec<String>> {
    match read(raw, n)? {
        Entries::Text(names) => Ok(names),
        Entries::Numbers(digits, numbers) => numbers
            .into_iter()
            .map(|number| digits.name(number))
            .collect(),
    }
}

/// Decode a dictionary of 16-base barcodes as [`crate::umi::pack`] would pack them.
pub fn decode_packed(raw: &[u8], n: usize) -> Result<Vec<u32>> {
    let pack = |name: String| {
        crate::umi::pack(name.as_bytes())
            .filter(|_| name.len() == 16)
            .context("cell barcode is not made of 16 bases")
    };
    match read(raw, n)? {
        Entries::Text(names) => names.into_iter().map(pack).collect(),
        Entries::Numbers(digits, numbers) if digits.is_packed() => {
            Ok(numbers.into_iter().map(|number| number as u32).collect())
        }
        Entries::Numbers(digits, numbers) => numbers
            .into_iter()
            .map(|number| pack(digits.name(number)?))
            .collect(),
    }
}

fn read(raw: &[u8], n: usize) -> Result<Entries> {
    let mut c = Cursor::new(raw);
    match c.byte()? {
        TEXT => {
            let len = usize::try_from(c.varint()?)?;
            let text = String::from_utf8(decompress(&raw[c.position()..], len)?)
                .context("barcode dictionary is not UTF-8")?;
            let names: Vec<String> = text.split('\n').map(str::to_owned).collect();
            if names.len() != n || names.iter().any(String::is_empty) {
                bail!("barcode dictionary does not hold {n} barcodes");
            }
            return Ok(Entries::Text(names));
        }
        NUMBERS => {}
        other => bail!("unknown barcode dictionary encoding {other}"),
    }
    if c.varint()? != n as u64 {
        bail!("barcode dictionary does not hold {n} barcodes");
    }
    let len = usize::try_from(c.varint()?)?;
    if len > MAX_LEN {
        bail!("barcode dictionary declares barcodes of {len} characters");
    }
    let mut digits = Digits(Vec::with_capacity(len));
    for _ in 0..len {
        let size = usize::try_from(c.varint()?)?;
        let position = c.take(size)?.to_vec();
        if position.is_empty() || position.windows(2).any(|w| w[0] >= w[1]) {
            bail!("barcode dictionary has a malformed alphabet");
        }
        digits.0.push(position);
    }
    let universe = digits
        .universe()
        .context("barcode dictionary exceeds 64-bit numbers")?;
    let plain = u64::BITS - universe.leading_zeros();
    let count = usize::try_from(c.varint()?)?;
    let mut stretches = Vec::new();
    let mut total = 0u64;
    for _ in 0..count {
        let head = c.varint()?;
        total = total.saturating_add(head >> 1);
        let k = if head & 1 != 0 {
            Some(c.byte()? as u32)
        } else {
            None
        };
        if head >> 1 == 0 || k.is_some_and(|k| k > plain.min(63)) {
            bail!("barcode dictionary has a malformed stretch");
        }
        stretches.push((head >> 1, k));
    }
    if total != n as u64 {
        bail!("barcode dictionary does not hold {n} barcodes");
    }
    let mut bits = BitReader {
        raw,
        at: c.position(),
        hold: 0,
        held: 0,
    };
    let mut numbers = Vec::new();
    for (size, k) in stretches {
        let mut previous: Option<u64> = None;
        for _ in 0..size {
            let number = match k {
                None => bits.take(plain)?,
                Some(k) => {
                    let quotient = bits.zeros(ESCAPE)?;
                    let gap = if quotient < ESCAPE {
                        (quotient as u64) << k | bits.take(k)?
                    } else {
                        bits.take(plain)?
                    };
                    match previous {
                        None => gap,
                        Some(p) => p
                            .checked_add(gap)
                            .and_then(|v| v.checked_add(1))
                            .context("barcode dictionary holds an impossible barcode")?,
                    }
                }
            };
            if number > universe {
                bail!("barcode dictionary holds an impossible barcode");
            }
            previous = Some(number);
            numbers.push(number);
        }
    }
    if bits.position() != raw.len() {
        bail!("barcode dictionary has trailing bytes");
    }
    Ok(Entries::Numbers(digits, numbers))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn round_trip(names: &[String]) -> usize {
        let raw = encode(names.iter().map(String::as_str), 3).unwrap();
        assert_eq!(decode(&raw, names.len()).unwrap(), names);
        assert!(decode(&raw, names.len() + 1).is_err());
        for end in (0..raw.len()).step_by(1 + raw.len() / 500) {
            assert!(decode(&raw[..end], names.len()).is_err());
        }
        raw.len()
    }

    fn random(seed: &mut u64) -> u64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        *seed
    }

    #[test]
    fn all_kinds_of_barcodes_round_trip() {
        let mut seed = 11;
        let mut dna = |len: usize| -> String {
            (0..len)
                .map(|_| b"ACGT"[random(&mut seed) as usize & 3] as char)
                .collect()
        };
        round_trip(&[]);
        round_trip(&["A".into()]);
        round_trip(&["ACGT".into(), "ACGT".into()]);
        round_trip(&[
            "1_2_3".into(),
            "10_2_96".into(),
            "9_44_1".into(),
            "well é".into(),
        ]);
        // 24 bases with separators need 48 bits; 40 bases do not fit 64 bits.
        round_trip(
            &(0..60)
                .map(|_| format!("{}_{}_{}", dna(8), dna(8), dna(8)))
                .collect::<Vec<_>>(),
        );
        round_trip(&(0..60).map(|_| dna(40)).collect::<Vec<_>>());
        round_trip(&(0..60).map(|_| dna(32)).collect::<Vec<_>>());
        assert!(encode(["A", ""].into_iter(), 3).is_err());
        assert!(encode(["A\nB"].into_iter(), 3).is_err());
    }

    #[test]
    fn packed_barcodes_match_their_text() {
        let mut seed = 5;
        for n in [0usize, 1, 3, 700] {
            let packed: Vec<u32> = (0..n).map(|_| random(&mut seed) as u32).collect();
            let names: Vec<String> = packed
                .iter()
                .map(|&v| String::from_utf8(crate::umi::unpack(v, 16)).unwrap())
                .collect();
            let raw = encode(names.iter().map(String::as_str), 3).unwrap();
            assert_eq!(decode(&raw, n).unwrap(), names);
            assert_eq!(decode_packed(&raw, n).unwrap(), packed);
        }
        let raw = encode(["ACGT", "ACGA"].into_iter(), 3).unwrap();
        assert!(decode_packed(&raw, 2).is_err());
        // Barcodes with a common beginning still have their packed values as numbers.
        let names = ["AACAAAAAAAAAAAAA", "AACAAAAAAAAAACGT"];
        let raw = encode(names.into_iter(), 3).unwrap();
        assert!(matches!(read(&raw, 2).unwrap(), Entries::Numbers(digits, _) if digits.is_packed()));
        assert_eq!(decode(&raw, 2).unwrap(), names);
    }

    #[test]
    fn sorted_barcodes_cost_their_gaps() {
        let mut seed = 3;
        let mut names: Vec<String> = (0..4_000)
            .map(|_| {
                let v = random(&mut seed);
                (0..12)
                    .map(|i| b"ACGT"[(v >> (2 * i)) as usize & 3] as char)
                    .collect()
            })
            .collect();
        names.sort_unstable();
        names.dedup();
        // log2(4^12 / 4000) + 1.5 bits per barcode, plus alphabets.
        assert!(round_trip(&names) < 4_000 * 14 / 8 + 100);
    }
}
