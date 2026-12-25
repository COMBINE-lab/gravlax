//! Cell barcodes of an archive.
//!
//! Droplet assays with 16-base barcodes keep them as two bits per base. Barcodes of any other kind
//! (shorter, combined from several rounds, or with uncalled bases) are kept as text. Code outside
//! this module does not need to know which of the two an archive has.

use anyhow::{bail, Result};
use evidence_io::umi;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fmt;
use std::sync::Arc;

/// Barcodes by dense cell id. Clones share their contents.
#[derive(Clone, Debug)]
pub(crate) enum Barcodes {
    Packed(Arc<Vec<u32>>),
    Text(Arc<Vec<String>>),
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
        match names {
            Some(names) => Self::Text(Arc::new(names)),
            None => Self::Packed(Arc::new(packed)),
        }
    }

    pub(crate) fn len(&self) -> usize {
        match self {
            Self::Packed(cells) => cells.len(),
            Self::Text(cells) => cells.len(),
        }
    }

    /// The barcode of a cell, which must exist.
    pub(crate) fn get(&self, cell: u32) -> Barcode<'_> {
        match self {
            Self::Packed(cells) => Barcode::Packed(cells[cell as usize]),
            Self::Text(cells) => Barcode::Text(&cells[cell as usize]),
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
