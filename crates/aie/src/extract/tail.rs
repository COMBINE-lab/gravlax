//! Terminal-tail evidence: an untemplated A run (T on reverse alignments) at the 3′ end of a read.

use anyhow::Result;
use evidence_io::terminal_tail::{
    TerminalTailSignal, MIN_CLIP, MIN_TAIL_DENOMINATOR, MIN_TAIL_NUMERATOR, MIN_TERMINAL_RUN,
};
use ingest::record::RawRecord;

/// Exact read-level signal. Qualification and duplicate ranking use the unsaturated counts; only
/// the selected archive observable is saturated for its packed five-bit fields.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RawTailSignal {
    pub(crate) clip_len: u32,
    pub(crate) tail_bases: u32,
    pub(crate) terminal_run: u32,
}

impl RawTailSignal {
    fn positive(self) -> bool {
        self.clip_len >= u32::from(MIN_CLIP)
            && u64::from(self.tail_bases) * u64::from(MIN_TAIL_DENOMINATOR)
                >= u64::from(self.clip_len) * u64::from(MIN_TAIL_NUMERATOR)
            && self.terminal_run >= u32::from(MIN_TERMINAL_RUN)
    }

    pub(crate) fn stronger_than(self, other: Self) -> bool {
        let left = u64::from(self.tail_bases) * u64::from(other.clip_len.max(1));
        let right = u64::from(other.tail_bases) * u64::from(self.clip_len.max(1));
        (left, self.terminal_run, self.clip_len) > (right, other.terminal_run, other.clip_len)
    }

    pub(crate) fn stored(self) -> TerminalTailSignal {
        TerminalTailSignal::saturated(
            self.clip_len as usize,
            self.tail_bases as usize,
            self.terminal_run as usize,
        )
    }
}

/// Soft clip at the read's 3′ end, looking past hard clips and padding.
fn soft_clip(record: &RawRecord<'_>) -> Result<u32> {
    let end = |mut ops: Box<dyn Iterator<Item = (u32, u8)> + '_>| {
        ops.find(|&(_, op)| op != 5 && op != 6)
            .map_or(0, |(len, op)| if op == 4 { len } else { 0 })
    };
    let ops = record.cigar()?;
    Ok(if record.is_reverse() {
        end(Box::new(ops))
    } else {
        let ops: Vec<_> = ops.collect();
        end(Box::new(ops.into_iter().rev()))
    })
}

/// The qualifying tail signal of a read, if it has one.
pub(crate) fn signal(record: &RawRecord<'_>) -> Result<Option<RawTailSignal>> {
    let clip = soft_clip(record)?;
    let bases = record.sequence_len();
    if clip == 0 || clip as usize > bases {
        return Ok(None);
    }
    // Walk inwards from the read end.
    let reverse = record.is_reverse();
    let target = if reverse { b'T' } else { b'A' };
    let hit = |i: usize| record.base(if reverse { i } else { bases - 1 - i }) == target;
    let signal = RawTailSignal {
        clip_len: clip,
        tail_bases: (0..clip as usize).filter(|&i| hit(i)).count() as u32,
        terminal_run: (0..clip as usize).take_while(|&i| hit(i)).count() as u32,
    };
    Ok(signal.positive().then_some(signal))
}

#[cfg(test)]
mod tests {
    use super::RawTailSignal;

    #[test]
    fn duplicate_ranking_uses_exact_signal_before_five_bit_storage() {
        let longer = RawTailSignal {
            clip_len: 40,
            tail_bases: 36,
            terminal_run: 10,
        };
        let purer = RawTailSignal {
            clip_len: 31,
            tail_bases: 29,
            terminal_run: 20,
        };
        assert!(purer.stronger_than(longer));
        assert!(!purer.stored().stronger_than(longer.stored()));
        assert_eq!(purer.stored().clip_len, 31);
        assert_eq!(purer.stored().tail_bases, 29);
    }

    #[test]
    fn qualification_uses_exact_long_clip_fraction_before_bounded_storage() {
        let weak = RawTailSignal {
            clip_len: 300,
            tail_bases: 204,
            terminal_run: 4,
        };
        assert!(!weak.positive());
        let strong = RawTailSignal {
            clip_len: 300,
            tail_bases: 240,
            terminal_run: 4,
        };
        assert!(strong.positive());
    }
}
