//! Cell barcodes of an archive.
//!
//! Droplet assays with 16-base barcodes keep them as two bits per base. Barcodes of any other kind
//! (shorter, combined from several rounds, or with uncalled bases) are kept as text. Code outside
//! this module does not need to know which of the two an archive has.
//!
//! Archives store barcodes in blocks of consecutive cells, so that a query can load only those of
//! the cells it reports.

use anyhow::{bail, Result};
use evidence_io::umi;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fmt;
use std::ops::Range;
use std::sync::Arc;

/// Barcodes by dense cell id. Clones share their contents.
///
/// Blocks can be missing. The barcode of a cell is only available if its block is loaded, and
/// everything that goes through all cells needs all blocks.
#[derive(Clone, Debug)]
pub(crate) struct Barcodes {
    len: usize,
    /// Cells per block; the last block has what remains.
    block: usize,
    blocks: Vec<Option<Arc<BarcodeBlock>>>,
}

/// The barcodes of consecutive cells.
#[derive(Debug)]
pub(crate) enum BarcodeBlock {
    Packed(Vec<u32>),
    Text(Vec<String>),
}

/// One barcode, cheap to compare. Those of one archive sort like their text.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Barcode<'a> {
    Packed(u32),
    Text(&'a str),
}

/// The text of a barcode, without an allocation.
pub(crate) enum BarcodeText<'a> {
    Packed([u8; 16]),
    Text(&'a str),
}

/// A barcode to look up, independent of how an archive stores it.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum CellKey {
    Packed(u32),
    Text(Box<str>),
}

/// Finds cells by barcode.
pub(crate) struct CellLookup {
    ids: FxHashMap<CellKey, u32>,
    /// All barcodes have 16 bases, so anything else in a user's file is a mistake.
    packed: bool,
}

impl Barcodes {
    pub(crate) fn new(packed: Vec<u32>, names: Option<Vec<String>>) -> Self {
        let block = match names {
            Some(names) => BarcodeBlock::Text(names),
            None => BarcodeBlock::Packed(packed),
        };
        let len = block.len();
        let mut barcodes = Self::unloaded(len, len.max(1));
        if len > 0 {
            barcodes.insert(0, block);
        }
        barcodes
    }

    /// Barcodes of `len` cells in blocks of `block` cells, none of which is loaded.
    pub(crate) fn unloaded(len: usize, block: usize) -> Self {
        Self {
            len,
            block,
            blocks: vec![None; len.div_ceil(block)],
        }
    }

    pub(crate) fn insert(&mut self, index: usize, block: BarcodeBlock) {
        debug_assert_eq!(block.len(), self.cells_in(index).len());
        self.blocks[index] = Some(Arc::new(block));
    }

    /// Cells of a block.
    pub(crate) fn cells_in(&self, block: usize) -> Range<usize> {
        block * self.block..((block + 1) * self.block).min(self.len)
    }

    /// Packed barcodes, or sequential numbers and the text of the barcodes.
    pub(crate) fn into_parts(self, text: bool) -> (Vec<u32>, Option<Vec<String>>) {
        let (mut packed, mut names) = (Vec::new(), Vec::new());
        for block in self.blocks {
            match Arc::try_unwrap(block.expect("all blocks are loaded")) {
                Ok(BarcodeBlock::Packed(cells)) => packed.extend(cells),
                Ok(BarcodeBlock::Text(cells)) => names.extend(cells),
                Err(_) => unreachable!("blocks are not shared yet"),
            }
        }
        match text {
            true => ((0..self.len as u32).collect(), Some(names)),
            false => (packed, None),
        }
    }

    /// Blocks that are not loaded.
    pub(crate) fn missing(&self) -> Vec<usize> {
        let missing = |&block: &usize| self.blocks[block].is_none();
        (0..self.blocks.len()).filter(missing).collect()
    }

    /// Blocks of the given cells that are not loaded, ascending.
    pub(crate) fn missing_of(&self, cells: impl IntoIterator<Item = u32>) -> Result<Vec<usize>> {
        let mut wanted = vec![false; self.blocks.len()];
        for cell in cells {
            if cell as usize >= self.len {
                bail!("cell id {cell} is outside the barcode dictionary");
            }
            wanted[cell as usize / self.block] = true;
        }
        let mut missing = self.missing();
        missing.retain(|&block| wanted[block]);
        Ok(missing)
    }

    pub(crate) fn len(&self) -> usize {
        self.len
    }

    /// The barcode of a cell, which must exist and be loaded.
    pub(crate) fn get(&self, cell: u32) -> Barcode<'_> {
        let (block, index) = (cell as usize / self.block, cell as usize % self.block);
        match self.blocks[block].as_deref() {
            Some(BarcodeBlock::Packed(cells)) => Barcode::Packed(cells[index]),
            Some(BarcodeBlock::Text(cells)) => Barcode::Text(&cells[index]),
            None => panic!("the barcode of cell {cell} was not loaded"),
        }
    }

    pub(crate) fn text(&self, cell: u32) -> BarcodeText<'_> {
        match self.get(cell) {
            Barcode::Packed(barcode) => BarcodeText::Packed(std::array::from_fn(|i| {
                b"ACGT"[(barcode >> (30 - 2 * i)) as usize & 3]
            })),
            Barcode::Text(barcode) => BarcodeText::Text(barcode),
        }
    }

    pub(crate) fn name(&self, cell: u32) -> String {
        self.text(cell).to_string()
    }

    pub(crate) fn names(&self) -> impl Iterator<Item = String> + '_ {
        (0..self.len() as u32).map(|cell| self.name(cell))
    }

    /// The keys of all cells, by cell id.
    pub(crate) fn keys(&self) -> impl Iterator<Item = CellKey> + '_ {
        (0..self.len() as u32).map(|cell| match self.get(cell) {
            Barcode::Packed(barcode) => CellKey::Packed(barcode),
            Barcode::Text(barcode) => CellKey::new(barcode),
        })
    }

    pub(crate) fn lookup(&self) -> Result<CellLookup> {
        CellLookup::new(self.keys().zip(0..))
    }

    /// Position of each cell in a list of barcodes, such as the columns of a matrix. The last one
    /// counts if the list repeats a barcode.
    pub(crate) fn columns(&self, listed: &[&str]) -> Result<Vec<Option<u32>>> {
        let cells = self.lookup()?;
        let cell_of = |(column, barcode): (usize, &&str)| {
            Some((*cells.ids.get(&CellKey::new(barcode))?, column as u32))
        };
        let found: Vec<(u32, u32)> = listed.par_iter().enumerate().filter_map(cell_of).collect();
        let mut columns = vec![None; self.len()];
        for (cell, column) in found {
            columns[cell as usize] = Some(column);
        }
        Ok(columns)
    }
}

impl BarcodeBlock {
    pub(crate) fn len(&self) -> usize {
        match self {
            Self::Packed(cells) => cells.len(),
            Self::Text(cells) => cells.len(),
        }
    }
}

impl std::ops::Deref for BarcodeText<'_> {
    type Target = str;

    fn deref(&self) -> &str {
        match self {
            Self::Packed(bases) => std::str::from_utf8(bases).expect("bases are ASCII"),
            Self::Text(text) => text,
        }
    }
}

impl fmt::Display for BarcodeText<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self)
    }
}

impl CellKey {
    pub(crate) fn new(barcode: &str) -> Self {
        match umi::pack(barcode.as_bytes()) {
            // Shorter ones would be confused with others that begin with `A`.
            Some(packed) if barcode.len() == 16 => Self::Packed(packed),
            _ => Self::Text(barcode.into()),
        }
    }
}

impl fmt::Display for CellKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Packed(barcode) => {
                f.write_str(&String::from_utf8_lossy(&umi::unpack(*barcode, 16)))
            }
            Self::Text(barcode) => f.write_str(barcode),
        }
    }
}

impl CellLookup {
    pub(crate) fn new(cells: impl IntoIterator<Item = (CellKey, u32)>) -> Result<Self> {
        let (mut ids, mut packed) = (FxHashMap::default(), true);
        for (key, id) in cells {
            packed &= matches!(key, CellKey::Packed(_));
            if ids.contains_key(&key) {
                bail!("archive cell dictionary contains duplicate barcode {key}");
            }
            ids.insert(key, id);
        }
        Ok(Self { ids, packed })
    }

    /// The cell with a barcode, if there is one. Barcodes that no cell could have are an error.
    pub(crate) fn find(&self, barcode: &str) -> Result<Option<u32>> {
        let key = CellKey::new(barcode);
        if self.packed && !matches!(key, CellKey::Packed(_)) {
            bail!("barcode must contain exactly 16 A/C/G/T bases");
        }
        Ok(self.ids.get(&key).copied())
    }

    pub(crate) fn contains(&self, key: &CellKey) -> bool {
        self.ids.contains_key(key)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn packed(names: &[&str]) -> Barcodes {
        Barcodes::new(
            names
                .iter()
                .map(|n| umi::pack(n.as_bytes()).unwrap())
                .collect(),
            None,
        )
    }

    fn text(names: &[&str]) -> Barcodes {
        Barcodes::new(
            Vec::new(),
            Some(names.iter().map(|n| n.to_string()).collect()),
        )
    }

    const BASES: [&str; 3] = ["TTTTTTTTTTTTTTTT", "AAAAAAAAAAAAAAAA", "ACGTACGTACGTACGA"];
    const MIXED: [&str; 4] = ["ACGTACGTACGN", "AAAAAAAAAAAAAAAA", "AAAA", "01_23_45"];

    #[test]
    fn both_kinds_name_sort_and_find_cells() {
        for (cells, names) in [
            (packed(&BASES), &BASES[..]),
            (text(&BASES), &BASES),
            (text(&MIXED), &MIXED),
        ] {
            assert_eq!(cells.names().collect::<Vec<_>>(), names);
            let lookup = cells.lookup().unwrap();
            let mut order: Vec<u32> = (0..cells.len() as u32).collect();
            order.sort_by_key(|&cell| cells.get(cell));
            let mut sorted = names.to_vec();
            sorted.sort_unstable();
            for (&cell, name) in order.iter().zip(sorted) {
                assert_eq!(&*cells.text(cell), name);
                assert_eq!(lookup.find(name).unwrap(), Some(cell));
                assert!(lookup.contains(&CellKey::new(name)));
                assert_eq!(CellKey::new(name).to_string(), name);
            }
        }
    }

    #[test]
    fn blocks_load_separately() {
        let block = |names: &[&str]| {
            let names = names.iter().map(|n| n.to_string());
            BarcodeBlock::Text(names.collect())
        };
        let mut cells = Barcodes::unloaded(MIXED.len(), 3);
        assert_eq!((cells.len(), cells.missing()), (4, vec![0, 1]));
        assert_eq!(cells.cells_in(1), 3..4);
        assert_eq!(cells.missing_of([3, 3]).unwrap(), [1]);
        assert_eq!(cells.missing_of([3, 0]).unwrap(), [0, 1]);
        assert!(cells.missing_of([4]).is_err());
        cells.insert(1, block(&MIXED[3..]));
        assert_eq!(cells.name(3), MIXED[3]);
        assert!(cells.missing_of([3]).unwrap().is_empty());
        let partial = cells.clone();
        assert!(std::panic::catch_unwind(move || partial.name(0)).is_err());
        cells.insert(0, block(&MIXED[..3]));
        assert!(cells.missing().is_empty());
        assert_eq!(cells.names().collect::<Vec<_>>(), MIXED);
        assert_eq!(Barcodes::new(Vec::new(), None).names().count(), 0);
    }

    #[test]
    fn barcodes_must_match_exactly() {
        // Packing alone maps every run of `A` to zero.
        let bases = packed(&BASES).lookup().unwrap();
        for impossible in [
            "",
            "A",
            "AAAAAAAAAAAAAAA",
            "AAAAAAAAAAAAAAAN",
            "AAAAAAAAAAAAAAAAA",
        ] {
            let error = bases.find(impossible).unwrap_err().to_string();
            assert!(error.contains("exactly 16 A/C/G/T bases"));
        }
        assert_eq!(bases.find("CCCCCCCCCCCCCCCC").unwrap(), None);
        // Scope files may be in lower case.
        assert_eq!(bases.find("acgtacgtacgtacga").unwrap(), Some(2));
        let mixed = text(&MIXED).lookup().unwrap();
        assert_eq!(mixed.find("AAAA").unwrap(), Some(2));
        assert_eq!(mixed.find("AAA").unwrap(), None);
        let error = text(&["AAAA", "C", "AAAA"])
            .lookup()
            .err()
            .unwrap()
            .to_string();
        assert!(error.contains("duplicate barcode AAAA"));
    }

    #[test]
    fn columns_follow_the_list() {
        let listed = [
            "AAAA",
            "AAAAAAAAAAAAAAAA",
            "x",
            "01_23_45",
            "AAAAAAAAAAAAAAAA",
        ];
        assert_eq!(
            text(&MIXED).columns(&listed).unwrap(),
            [None, Some(4), Some(0), Some(3)]
        );
        assert_eq!(
            packed(&BASES).columns(&listed).unwrap(),
            [None, Some(4), None]
        );
    }
}
