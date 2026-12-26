//! Optional root-bound routes over retained evidence. Routes only prune chunks;
//! ordinary source records still determine every predicate and count.
use crate::extract::MoleculeStore;
use crate::rows::SAME_SHAPE;
use crate::shapes::ChunkRecords;
use anyhow::{bail, Context, Result};
use evidence_io::chain::Geometry;
use evidence_io::pattern::Scratch;
use evidence_io::{archive::put_varint, format::Cursor};
use std::collections::{BTreeMap, BTreeSet};

pub const SECTION: &str = "index.access";
pub const SCHEMA: &str = "gravlax.access-index.v1";
const MAGIC: &[u8] = b"ACCESS01";
const TILE: u32 = 65536;
const MAX_POSTS: usize = 10_000_000;
// key: kind (0 repeated class, 1 interval tile, 2 junction), placement mode,
// chromosome/class, start/tile, end. mode: unique=0, direct=1, all=2.
type Key = [u32; 5];

pub struct Index {
    bases: Vec<u32>,
    chroms: u32,
    posts: BTreeMap<Key, Vec<u32>>,
}

impl Index {
    pub(crate) fn build(store: &MoleculeStore) -> Result<Self> {
        let mut index = Self {
            bases: Vec::new(),
            chroms: store.chrom_names.len() as u32,
            posts: BTreeMap::new(),
        };
        let mut total = 0usize;
        let (mut scratch, mut blocks) = (Scratch::default(), Vec::new());
        for (id, chunk) in store.chunks.iter().enumerate() {
            let id = u32::try_from(id)?;
            let (base, chrom) = (chunk.head.class_base, chunk.head.chrom);
            index.bases.push(base);
            store.visit(chunk, |m| {
                if m.class < base {
                    index.add([0, 0, m.class, 0, 0], id, &mut total)?;
                }
                for e in &m.chains {
                    for (pos, len) in std::iter::once((e.pos, e.len)).chain(e.second) {
                        store.chains.blocks(Geometry { pos, chain: e.chain, len }, &mut blocks)?;
                        for mode in 0..3 {
                            index.placement(mode, chrom, &blocks, id, &mut total)?;
                        }
                    }
                }
                for s in &m.signatures {
                    store.chains.blocks(s.at, &mut blocks)?;
                    for mode in 1..3 {
                        index.placement(mode, chrom, &blocks, id, &mut total)?;
                    }
                    for other in store.patterns.get(s.pattern)? {
                        other.place(m.reverse, s.at, &store.chains, &mut scratch, &mut blocks)?;
                        index.placement(2, other.chrom, &blocks, id, &mut total)?;
                    }
                }
                Ok(())
            })?;
        }
        index.bases.push(store.n_classes);
        Ok(index)
    }

    fn add(&mut self, key: Key, chunk: u32, total: &mut usize) -> Result<()> {
        if self.posts.get(&key).and_then(|p| p.last()) == Some(&chunk) {
            return Ok(());
        }
        if *total == MAX_POSTS {
            bail!("access index exceeds {MAX_POSTS} distinct postings; omit --access-index");
        }
        self.posts.entry(key).or_default().push(chunk);
        *total += 1;
        Ok(())
    }

    /// Routes of one placement, given as absolute aligned blocks.
    fn placement(
        &mut self,
        mode: u32,
        chrom: u32,
        blocks: &[(u32, u32)],
        chunk: u32,
        total: &mut usize,
    ) -> Result<()> {
        let mut previous = None;
        for &(start, end) in blocks {
            if end <= start || previous.is_some_and(|p| p > start) {
                bail!("access-index malformed aligned blocks");
            }
            for tile in start / TILE..=(end - 1) / TILE {
                self.add([1, mode, chrom, tile, 0], chunk, total)?;
            }
            if let Some(donor) = previous.filter(|&p| p < start) {
                self.add([2, mode, chrom, donor, start], chunk, total)?;
            }
            previous = Some(end);
        }
        Ok(())
    }

    /// Reconstruct one chunk's routes during full semantic inspection. Only this
    /// chunk's routes are materialized; the caller compares the total at the end.
    pub fn verify_chunk(&self, chunk: u32, base: u32, records: &ChunkRecords) -> Result<usize> {
        if self.bases.get(chunk as usize) != Some(&base) {
            bail!("access-index class base differs from source chunk");
        }
        let mut expected = Self {
            bases: vec![],
            chroms: self.chroms,
            posts: BTreeMap::new(),
        };
        let mut blocks = Vec::new();
        let mut place = |pos: u32, shape: u32| -> Result<Vec<(u32, u32)>> {
            let shape = records.shapes.get(shape as usize).context("access-index missing shape")?;
            blocks.clear();
            for &(offset, len) in &shape.blocks {
                let start = pos.checked_add(offset).context("access-index coordinate overflow")?;
                let end = start.checked_add(len).context("access-index coordinate overflow")?;
                blocks.push((start, end));
            }
            Ok(blocks.clone())
        };
        let mut total = 0;
        for m in &records.mols {
            if m.umi_class < base {
                expected.add([0, 0, m.umi_class, 0, 0], chunk, &mut total)?;
            }
            for chain in &m.chains {
                for &(pos, shape) in &chain.reps {
                    for mode in 0..3 {
                        expected.placement(mode, m.chrom, &place(pos, shape)?, chunk, &mut total)?;
                    }
                }
            }
            for &(pos, shape, pattern, _) in &m.mms {
                expected.placement(1, m.chrom, &place(pos, shape)?, chunk, &mut total)?;
                let pattern = records.patterns.get(pattern as usize);
                for alt in pattern.context("missing access-index pattern")? {
                    let start = i64::from(pos)
                        .checked_add(alt.offset)
                        .and_then(|p| u32::try_from(p).ok())
                        .context("alternative coordinate overflow")?;
                    let shape = if alt.shape == SAME_SHAPE { shape } else { alt.shape };
                    let blocks = place(start, shape)?;
                    expected.placement(2, alt.chrom, &blocks, chunk, &mut total)?;
                }
            }
        }
        for key in expected.posts.keys() {
            if self
                .posts
                .get(key)
                .is_none_or(|p| p.binary_search(&chunk).is_err())
            {
                bail!("access index omits a source-derived route");
            }
        }
        Ok(total)
    }

    pub fn posting_count(&self) -> usize {
        self.posts.values().map(Vec::len).sum()
    }

    /// Supplemental routes only; must be unioned with the root-bound base index.
    pub fn supplement_to(&self, base:&Self) -> Result<Option<Vec<u8>>> {
        if self.bases!=base.bases || self.chroms!=base.chroms {bail!("supplement index identities differ");}
        for (key,posts) in &base.posts {
            let full=self.posts.get(key).context("fidelity removes a base route")?;
            if posts.iter().any(|p|full.binary_search(p).is_err()){bail!("fidelity removes a base posting");}
        }
        let mut extra=BTreeMap::new();
        for (&key,posts) in &self.posts {
            let row:Vec<_>=posts.iter().copied().filter(|p|base.posts.get(&key).is_none_or(|b|b.binary_search(p).is_err())).collect();
            if !row.is_empty(){extra.insert(key,row);}
        }
        if extra.is_empty(){return Ok(None);}
        Ok(Some(Self{bases:self.bases.clone(),chroms:self.chroms,posts:extra}.encode()))
    }

    pub fn validate_bases(&self, bases: impl Iterator<Item = u32>) -> Result<()> {
        if !self.bases[..self.bases.len()-1].iter().copied().eq(bases) {
            bail!("access-index class bases differ from the chunk directory");
        }
        Ok(())
    }

    pub fn encode(&self) -> Vec<u8> {
        let mut out = MAGIC.to_vec();
        put_varint(&mut out, self.chroms.into());
        put_varint(&mut out, self.bases.len() as u64);
        for &base in &self.bases {
            put_varint(&mut out, base.into());
        }
        put_varint(&mut out, self.posts.len() as u64);
        for (key, posts) in &self.posts {
            for &v in key {
                put_varint(&mut out, v.into());
            }
            put_varint(&mut out, posts.len() as u64);
            let mut last = 0;
            for &p in posts {
                put_varint(&mut out, (p - last).into());
                last = p;
            }
        }
        out
    }

    pub fn decode(raw: &[u8], chunks: usize, classes: u32, chroms: usize) -> Result<Self> {
        let mut c = Cursor::new(raw);
        if c.take(MAGIC.len())? != MAGIC {
            bail!("unsupported access index");
        }
        let read = |c: &mut Cursor<'_>| -> Result<u32> { Ok(u32::try_from(c.varint()?)?) };
        if read(&mut c)? as usize != chroms {
            bail!("access-index chromosome count mismatch");
        }
        let n = read(&mut c)? as usize;
        if n != chunks + 1 || n > raw.len() {
            bail!("access-index chunk count mismatch");
        }
        let mut bases = Vec::with_capacity(n);
        for _ in 0..n {
            bases.push(read(&mut c)?);
        }
        if bases.first() != Some(&0)
            || bases.last() != Some(&classes)
            || bases.windows(2).any(|w| w[0] > w[1])
        {
            bail!("invalid access-index class bases");
        }
        let rows = read(&mut c)? as usize;
        if rows > MAX_POSTS || rows > raw.len() / 7 {
            bail!("access-index rows exceed bounds");
        }
        let (mut posts, mut previous, mut total) = (BTreeMap::new(), None, 0usize);
        for _ in 0..rows {
            let mut key = [0; 5];
            for v in &mut key {
                *v = read(&mut c)?;
            }
            if previous.is_some_and(|p| p >= key) || key[0] > 2 || key[1] > 2 {
                bail!("invalid access-index key order");
            }
            if key[0] == 0 {
                if key[1] != 0 || key[2] >= classes || key[3] != 0 || key[4] != 0 {
                    bail!("invalid class route");
                }
            } else if key[2] as usize >= chroms
                || (key[0] == 1 && (key[3] > u32::MAX / TILE || key[4] != 0))
                || (key[0] == 2 && key[3] >= key[4])
            {
                bail!("invalid geometry route");
            }
            previous = Some(key);
            let count = read(&mut c)? as usize;
            total = total
                .checked_add(count)
                .context("access-index posting overflow")?;
            if count == 0 || count > chunks || count > raw.len() || total > MAX_POSTS {
                bail!("access-index postings exceed bounds");
            }
            let mut row = Vec::with_capacity(count);
            let mut last = 0u32;
            for i in 0..count {
                let delta = read(&mut c)?;
                last = last
                    .checked_add(delta)
                    .context("access-index chunk overflow")?;
                if last as usize >= chunks || (i > 0 && delta == 0) {
                    bail!("invalid access-index chunk route");
                }
                row.push(last);
            }
            posts.insert(key, row);
        }
        if !c.is_empty() {
            bail!("trailing access-index bytes");
        }
        Ok(Self {
            bases,
            chroms: chroms as u32,
            posts,
        })
    }

    pub fn class_chunks(&self, classes: impl Iterator<Item = u32>) -> Result<Vec<usize>> {
        let mut out = BTreeSet::new();
        for class in classes {
            if class >= *self.bases.last().unwrap() {
                bail!("access-index class out of range");
            }
            out.insert(self.bases.partition_point(|&b| b <= class) - 1);
            if let Some(posts) = self.posts.get(&[0, 0, class, 0, 0]) {
                out.extend(posts.iter().map(|&p| p as usize));
            }
        }
        Ok(out.into_iter().collect())
    }

    pub fn geometry_chunks(
        &self,
        junction: bool,
        mode: u32,
        chrom: u32,
        start: u32,
        end: u32,
    ) -> Vec<usize> {
        if start >= end {
            return Vec::new();
        }
        let mut out = BTreeSet::new();
        if junction {
            if let Some(p) = self.posts.get(&[2, mode, chrom, start, end]) {
                out.extend(p.iter().map(|&v| v as usize));
            }
        } else {
            for (_, p) in self
                .posts
                .range([1, mode, chrom, start / TILE, 0]..=[1, mode, chrom, (end - 1) / TILE, 0])
            {
                out.extend(p.iter().map(|&v| v as usize));
            }
        }
        out.into_iter().collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rows::{Extracted, MolChain, MolRec, PatAlt};
    use evidence_io::archive::Shape;
    use smallvec::smallvec;
    use std::sync::Arc;

    /// Four records, one per chunk.
    fn fixture() -> Extracted {
        let mol = |class, pos| MolRec {
            cell: 0,
            umi_class: class,
            chrom: 0,
            strand_rev: false,
            chains: smallvec![MolChain {
                weight: 1,
                reps: smallvec![(pos, 0)]
            }],
            mms: smallvec![],
        };
        let mut mm = mol(2, 210_000);
        mm.chains.clear();
        mm.mms.push((210_000, 0, 0, 1));
        Extracted {
            mols: vec![mol(0, 100), mol(0, 70_000), mol(1, 140_000), mm],
            cells: vec![0],
            cell_names: None,
            edges: vec![],
            umi_hybrid: None,
            n_classes: 3,
            chrom_names: vec!["chr1".into(), "chr2".into()],
            shapes: vec![Shape {
                blocks: vec![(0, 10), (100, 10)],
            }],
            patterns: vec![vec![PatAlt {
                chrom: 1,
                offset: 1_000_000,
                strand_flip: false,
                shape: SAME_SHAPE,
            }]],
        }
    }

    fn index() -> Index {
        let store = MoleculeStore::from_extracted(&fixture(), None, 50_000, 0).unwrap();
        assert_eq!(store.chunks.len(), 4);
        Index::build(&store).unwrap()
    }

    #[test]
    fn sparse_repeats_and_births_route_exact_classes() {
        let raw = index().encode();
        let index = Index::decode(&raw, 4, 3, 2).unwrap();
        assert_eq!(index.class_chunks([0].into_iter()).unwrap(), vec![0, 1]);
        assert_eq!(index.class_chunks([1, 2].into_iter()).unwrap(), vec![2, 3]);
        assert!(index.class_chunks([3].into_iter()).is_err());
        assert_eq!(index.encode(), raw);
    }

    #[test]
    fn interval_and_alternative_junction_routes_preserve_scope() {
        let index = index();
        assert_eq!(index.geometry_chunks(false, 0, 0, 70001, 70002), vec![1]);
        assert_eq!(index.geometry_chunks(true, 2, 1, 1_210_010, 1_210_100), vec![3]);
        assert!(index
            .geometry_chunks(true, 0, 1, 1_210_010, 1_210_100)
            .is_empty());
        assert_eq!(index.geometry_chunks(true, 1, 0, 210_010, 210_100), vec![3]);
        assert_eq!(index.geometry_chunks(true, 2, 0, 210_010, 210_100), vec![3]);
        assert!(index.geometry_chunks(true, 0, 0, 210_010, 210_100).is_empty());
    }

    #[test]
    fn malformed_and_truncated_indexes_fail_closed() {
        let raw = index().encode();
        for end in 0..raw.len() {
            assert!(Index::decode(&raw[..end], 4, 3, 2).is_err());
        }
        assert!(Index::decode(&raw, 5, 3, 2).is_err());
        assert!(Index::decode(&raw, 4, 4, 2).is_err());
        let mut extra = raw;
        extra.push(0);
        assert!(Index::decode(&extra, 4, 3, 2).is_err());
    }

    #[test]
    fn semantic_verification_detects_omissions_and_extras() {
        let mut x = fixture();
        // Archives list the anchor among the alternatives.
        x.patterns[0].push(PatAlt { chrom: 0, offset: 0, strand_flip: false, shape: SAME_SHAPE });
        let (shapes, patterns) = (Arc::new(x.shapes), Arc::new(x.patterns));
        let chunks: Vec<ChunkRecords> = x
            .mols
            .iter()
            .map(|m| ChunkRecords {
                mols: vec![m.clone()],
                shapes: shapes.clone(),
                patterns: patterns.clone(),
            })
            .collect();
        let mut index = index();
        index.validate_bases([0, 1, 1, 2].into_iter()).unwrap();
        assert!(index.validate_bases([0, 0, 1, 2].into_iter()).is_err());
        let verify = |index: &Index| -> Result<usize> {
            let bases = [0, 1, 1, 2].into_iter().zip(&chunks).enumerate();
            bases.map(|(i, (base, chunk))| index.verify_chunk(i as u32, base, chunk)).sum()
        };
        assert_eq!(verify(&index).unwrap(), index.posting_count());
        let key = *index.posts.keys().next().unwrap();
        let saved = index.posts.remove(&key).unwrap();
        assert!(verify(&index).is_err());
        index.posts.insert(key, saved);
        index.posts.insert([1, 0, 0, 60000, 0], vec![0]);
        assert_ne!(verify(&index).unwrap(), index.posting_count());
    }

    #[test]
    fn supplemental_routes_reconstruct_full_index_union() {
        let full = index();
        let mut base = index();
        assert!(full.supplement_to(&base).unwrap().is_none());
        let key = *base.posts.keys().find(|k| k[0] == 1).unwrap();
        base.posts.remove(&key);
        let raw = full.supplement_to(&base).unwrap().unwrap();
        let extra = Index::decode(&raw, 4, 3, 2).unwrap();
        for (key, posts) in extra.posts {
            let row = base.posts.entry(key).or_default();
            row.extend(posts);
            row.sort_unstable();
            row.dedup();
        }
        assert_eq!(base.encode(), full.encode());
        base.posts.insert([1, 0, 0, 60000, 0], vec![0]);
        assert!(full.supplement_to(&base).is_err());
    }
}
