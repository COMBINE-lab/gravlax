//! Division of chromosomes at the exon boundaries of an annotation.

use crate::Annotation;
use rayon::prelude::*;

/// The stretches between neighbouring exon boundaries. Which exons cover a base depends only on its
/// segment.
pub struct Segments {
    chroms: Vec<Chrom>,
    len: u32,
}

#[derive(Default)]
struct Chrom {
    /// Where segments begin, except the first one.
    cuts: Vec<u32>,
    /// Number of cuts before each multiple of `1 << WINDOW_BITS`.
    windows: Vec<u32>,
    /// Number of this chromosome's first segment.
    first: u32,
}

const WINDOW_BITS: u32 = 10;

impl Segments {
    /// Divide chromosomes where an exon starts or ends and, unless `margin` is 0, also this many
    /// bases before and after.
    pub fn new(anno: &Annotation, margin: u32) -> Self {
        let n = anno
            .transcripts
            .iter()
            .map(|t| t.chrom + 1)
            .max()
            .unwrap_or(0);
        let mut transcripts = vec![Vec::new(); n as usize];
        for t in &anno.transcripts {
            transcripts[t.chrom as usize].push(t);
        }
        let mut chroms: Vec<Chrom> = transcripts
            .into_par_iter()
            .map(|transcripts| {
                let boundaries = transcripts
                    .iter()
                    .flat_map(|t| &t.exons)
                    .flat_map(|e| [e.start, e.end]);
                Chrom::new(boundaries.collect(), margin)
            })
            .collect();
        let mut len = 0;
        for chrom in &mut chroms {
            chrom.first = len;
            len += chrom.cuts.len() as u32 + 1;
        }
        Self { chroms, len }
    }

    /// Number of segments of all chromosomes.
    #[allow(clippy::len_without_is_empty)]
    pub fn len(&self) -> usize {
        self.len as usize
    }

    /// Number of the segment that holds a base, counted through all chromosomes. `None` if the
    /// chromosome has no transcripts and lies after all that do.
    #[inline]
    pub fn at(&self, chrom: u32, pos: u32) -> Option<u32> {
        let chrom = self.chroms.get(chrom as usize)?;
        Some(chrom.first + chrom.cuts_until(pos))
    }
}

impl Chrom {
    fn new(mut cuts: Vec<u32>, margin: u32) -> Self {
        cuts.par_sort_unstable();
        cuts.dedup();
        if margin > 0 {
            cuts = cuts
                .iter()
                .flat_map(|&at| [at.saturating_sub(margin), at, at.saturating_add(margin)])
                .collect();
            cuts.par_sort_unstable();
            cuts.dedup();
        }
        let n_windows = cuts
            .last()
            .map_or(0, |&last| (last >> WINDOW_BITS) as usize + 1);
        let mut windows = vec![0; n_windows + 1];
        for &cut in &cuts {
            windows[(cut >> WINDOW_BITS) as usize + 1] += 1;
        }
        for i in 1..windows.len() {
            windows[i] += windows[i - 1];
        }
        Self {
            cuts,
            windows,
            first: 0,
        }
    }

    /// Number of cuts at or before a position.
    #[inline]
    fn cuts_until(&self, pos: u32) -> u32 {
        let window = (pos >> WINDOW_BITS) as usize;
        let Some(&[from, to]) = self.windows.get(window..window + 2) else {
            return self.cuts.len() as u32;
        };
        let cuts = &self.cuts[from as usize..to as usize];
        from + cuts.partition_point(|&cut| cut <= pos) as u32
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cuts_are_found_through_windows() {
        let cuts = vec![0, 5, 1023, 1024, 5000, 5000, 90_000, u32::MAX - 1];
        let chrom = Chrom::new(cuts.clone(), 0);
        assert_eq!(chrom.cuts.len(), cuts.len() - 1);
        for pos in cuts
            .iter()
            .flat_map(|&cut| [cut.saturating_sub(1), cut, cut + 1])
        {
            let expected = chrom.cuts.iter().filter(|&&cut| cut <= pos).count() as u32;
            assert_eq!(chrom.cuts_until(pos), expected, "{pos}");
        }
        assert_eq!(Chrom::new(Vec::new(), 6).cuts_until(7), 0);
        assert_eq!(Chrom::new(vec![4, 20], 6).cuts, [0, 4, 10, 14, 20, 26]);
    }
}
