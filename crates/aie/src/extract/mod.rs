//! BAM to molecular evidence in one parallel pass.
//!
//! 1. **Scan** ([`reads`]): every worker inflates, checks and parses a slice of the file and keeps
//!    about ten bytes per read. Whole-run barcode frequencies are collected on the way, so the
//!    file is read once.
//! 2. **Join** ([`reduce::join`]): the alignments of each multimapped read are brought together and
//!    described relative to the primary one.
//! 3. **Reduce** ([`reduce::reduce`]): each cell partition clusters its reads into loci, keeps two
//!    span extremes per splice chain, and decides which record introduces each UMI class.
//! 4. **Arrange** ([`store`]): records are sorted into archive order tile by tile.
//!
//! The result is a function of the input alone: it does not depend on the number of threads, on
//! scheduling, or on hash-table iteration.

mod barcode;
mod intern;
mod legacy;
mod reads;
mod reduce;
mod schedule;
mod store;
mod tail;

pub(crate) use legacy::UmiEvidence;
pub(crate) use store::{Dictionaries, MoleculeStore};

use crate::rows::{BarcodeMode, ConsumedFileIdentity};
use anyhow::{bail, Context, Result};
use barcode::{CellNames, CellResolver};
use evidence_io::alignment_provenance::BamProgram;
use evidence_io::chain::ChainDict;
use evidence_io::pattern::{Alternative, PatternDict};
use ingest::scan::{scan, ScanInput, ScanOptions, DEFAULT_SLICE_BYTES};
use intern::Interner;
use noodles_bam as bam;
use rayon::prelude::*;
use reads::{Piece, ReadVisitor, Shared, TagNames, GROUPS};
use reduce::{Pieces, ReduceContext, Reduced};
use schedule::{in_order, Shelf};
use std::fs::File;
use std::io::BufReader;
use std::path::Path;
use std::sync::atomic::{AtomicU8, Ordering};
use std::sync::Mutex;

#[derive(Clone, Copy, Debug)]
pub(crate) struct ExtractOptions {
    /// Reads of one cell and strand further apart than this start a new molecule record.
    pub(crate) locus_gap: u32,
    /// Bind the result to the exact bytes consumed.
    pub(crate) identity: bool,
    pub(crate) terminal_tails: bool,
    /// Keep every distinct unique-read geometry instead of two extremes per splice chain.
    pub(crate) all_geometries: bool,
    /// Collect the chromosomes each UMI class touches.
    pub(crate) class_chroms: bool,
    /// Genomic tile width in bases.
    pub(crate) tile_bp: u32,
    /// Split a tile once it holds this many records (0 never splits).
    pub(crate) max_chunk_records: usize,
    /// Also keep the molecules whose barcode cannot be corrected to the whitelist, on their own.
    pub(crate) keep_uncorrected: bool,
}

impl Default for ExtractOptions {
    fn default() -> Self {
        Self {
            locus_gap: 2_000,
            identity: false,
            terminal_tails: false,
            all_geometries: false,
            class_chroms: false,
            tile_bp: 4_000_000,
            max_chunk_records: 1 << 20,
            keep_uncorrected: false,
        }
    }
}

pub(crate) struct Extraction {
    pub(crate) evidence: MoleculeStore,
    /// Molecules with uncorrected barcodes, if they were asked for.
    pub(crate) uncorrected: Option<MoleculeStore>,
    pub(crate) identity: Option<ConsumedFileIdentity>,
    pub(crate) programs: Vec<BamProgram>,
}

/// Parts of the genome whose records are released together.
const REGIONS: usize = 32;

/// Fixed-width genomic tiles, numbered across all chromosomes.
struct Tiles {
    width: u32,
    /// First tile of each chromosome, plus the total.
    bases: Vec<u32>,
}

impl Tiles {
    fn new(width: u32, lengths: &[u32]) -> Result<Self> {
        if width == 0 {
            bail!("archive chunk size must be positive");
        }
        let mut bases = vec![0u32];
        for &length in lengths {
            let next = bases[bases.len() - 1]
                .checked_add(length.div_ceil(width).max(1))
                .context("too many genomic tiles")?;
            bases.push(next);
        }
        Ok(Self { width, bases })
    }

    fn len(&self) -> usize {
        self.bases[self.bases.len() - 1] as usize
    }

    fn of(&self, chrom: u32, pos: u32) -> Result<u32> {
        let tile = self.bases[chrom as usize] + pos / self.width;
        if tile >= self.bases[chrom as usize + 1] {
            bail!("an alignment starts beyond the end of its reference sequence");
        }
        Ok(tile)
    }

    /// Part of the genome that a tile belongs to.
    fn region(&self, tile: u32) -> usize {
        tile as usize * REGIONS / self.len()
    }

    fn chrom(&self, tile: u32) -> u32 {
        self.bases.partition_point(|&b| b <= tile) as u32 - 1
    }

    fn start(&self, tile: u32) -> u32 {
        (tile - self.bases[self.chrom(tile) as usize]) * self.width
    }
}

/// Slices of the scan by partition group.
struct Groups {
    pieces: Shelf<Vec<(u64, Piece)>>,
    per_group: usize,
}

impl Groups {
    fn new(groups: Vec<Mutex<Vec<(u64, Piece)>>>, partitions: usize) -> Self {
        let per_group = partitions.div_ceil(GROUPS);
        let pieces = Shelf::new(groups.into_iter().map(|g| {
            let mut pieces = g.into_inner().unwrap();
            pieces.sort_unstable_by_key(|p| p.0);
            (pieces, per_group)
        }));
        Self { pieces, per_group }
    }

    /// Use the slices of one partition, which every partition does once.
    fn with<T>(&self, partition: usize, run: impl FnOnce(&Pieces<'_>) -> T) -> T {
        let (group, index) = (partition / self.per_group, partition % self.per_group);
        self.pieces.with(group, |pieces| {
            run(&pieces
                .iter()
                .map(|p| p.1.part(index))
                .filter(|b| !b.is_empty())
                .collect())
        })
    }
}

/// Partition count: enough that a partition is a cache-friendly unit, few enough that a slice's
/// items are not scattered over tiny pieces.
fn partition_bits(file_len: u64) -> u32 {
    (file_len >> 24)
        .max(1)
        .next_power_of_two()
        .ilog2()
        .clamp(GROUPS.ilog2(), 10)
}

/// Extract annotation-independent molecular evidence from an alignment file.
pub(crate) fn extract(
    path: &Path,
    barcodes: BarcodeMode,
    options: &ExtractOptions,
) -> Result<Extraction> {
    let clock = Clock::new();
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let before = file.metadata()?;
    if !before.is_file() {
        bail!(
            "raw alignment input is not a regular file: {}",
            path.display()
        );
    }
    let mut reader = bam::io::Reader::new(BufReader::new(&file));
    let header = reader
        .read_header()
        .with_context(|| format!("reading {}", path.display()))?;
    let first = reader.get_ref().virtual_position();
    let programs = crate::rows::bam_programs(&header)?;
    let chrom_names: Vec<String> = header
        .reference_sequences()
        .keys()
        .map(|name| String::from_utf8_lossy(name.as_ref()).into_owned())
        .collect();
    let chrom_lengths: Vec<u32> = header
        .reference_sequences()
        .values()
        .map(|map| u32::try_from(usize::from(map.length())).context("reference is too long"))
        .collect::<Result<_>>()?;
    let tiles = Tiles::new(options.tile_bp, &chrom_lengths)?;

    let (cells, tags) = match barcodes {
        BarcodeMode::Whitelist(whitelist) => (
            CellResolver::whitelist(&whitelist, options.keep_uncorrected),
            TagNames {
                cell: *b"CR",
                umi: *b"UR",
                qual: Some(*b"CY"),
            },
        ),
        BarcodeMode::BamTags { .. } if options.keep_uncorrected => {
            bail!("uncorrected barcodes can only be kept when correcting to a whitelist")
        }
        BarcodeMode::BamTags {
            cb_tag,
            ub_tag,
            reject_n_cb,
        } => (
            CellResolver::names(reject_n_cb),
            TagNames {
                cell: cb_tag,
                umi: ub_tag,
                qual: None,
            },
        ),
    };
    let partition_bits = partition_bits(before.len());
    let partitions = 1usize << partition_bits;
    let empty = || (0..GROUPS).map(|_| Mutex::new(Vec::new())).collect();
    let mut shared = Shared {
        cells,
        tags,
        chains: Interner::new(),
        umi_len: AtomicU8::new(0),
        partition_bits,
        terminal_tails: options.terminal_tails,
        unique: empty(),
        multi: empty(),
        waiting: Mutex::new(Vec::new()),
    };
    let report = scan(
        ScanInput {
            file: &file,
            len: before.len(),
            first_block: first.compressed(),
            first_offset: first.uncompressed() as usize,
            reference_lengths: &chrom_lengths,
        },
        ScanOptions {
            threads: rayon::current_num_threads(),
            hash: options.identity,
            slice_bytes: DEFAULT_SLICE_BYTES,
        },
        || ReadVisitor::new(&shared),
        |key, slice| {
            shared.accept(key, slice);
            Ok(())
        },
    )
    .with_context(|| format!("reading {}", path.display()))?;
    let after = file.metadata()?;
    if !crate::rows::stable_file_metadata(&before, &after)?
        || !crate::rows::stable_file_metadata(&after, &std::fs::metadata(path)?)?
    {
        bail!(
            "{} changed or was replaced while it was consumed",
            path.display()
        );
    }
    let identity = report.blake3.map(|hash| ConsumedFileIdentity {
        blake3: hash.to_hex().to_string(),
        bytes: report.bytes,
    });
    clock.stage("scan");

    let (sorted, rank) = std::mem::replace(&mut shared.chains, Interner::new()).into_sorted();
    let mut chains = ChainDict::default();
    let mut introns = Vec::new();
    for index in 0..sorted.len() {
        let words = sorted.get(index);
        introns.clear();
        introns.extend(words[1..].chunks_exact(2).map(|w| (w[0], w[1])));
        chains.push(words[0], &introns)?;
    }
    drop(sorted);

    shared.settle_waiting()?;
    let unique = Groups::new(std::mem::take(&mut shared.unique), partitions);
    let multi = Groups::new(std::mem::take(&mut shared.multi), partitions);
    let interner = Interner::new();
    let joined = in_order(partitions, |p| {
        multi.with(p, |pieces| {
            reduce::join(pieces, &shared, &chains, &rank, &interner)
        })
    })?;
    drop(multi);
    let by_cell: Vec<Mutex<Vec<(u64, Piece)>>> =
        (0..GROUPS).map(|_| Mutex::new(Vec::new())).collect();
    for (source, pieces) in joined.into_iter().enumerate() {
        for (group, piece) in pieces.into_iter().enumerate() {
            if let Some(piece) = piece {
                by_cell[group].lock().unwrap().push((source as u64, piece));
            }
        }
    }
    let joined = Groups::new(by_cell, partitions);
    let (sorted, pattern_rank) = interner.into_sorted();
    let mut patterns = PatternDict::default();
    for index in 0..sorted.len() {
        patterns.push(Alternative::from_words(sorted.get(index)))?;
    }
    drop(sorted);
    clock.stage("join");

    let context = ReduceContext {
        rank: &rank,
        pattern_rank: &pattern_rank,
        patterns: &patterns,
        tiles: &tiles,
        partition_bits,
        locus_gap: options.locus_gap,
        all_geometries: options.all_geometries,
        class_chroms: options.class_chroms,
        first_uncorrected: shared.cells.first_uncorrected(),
    };
    let parts: Vec<(Reduced, Option<Reduced>)> = in_order(partitions, |p| {
        unique.with(p, |unique| {
            joined.with(p, |multi| reduce::reduce(p as u32, unique, multi, &context))
        })
    })?;
    drop((unique, joined, rank, pattern_rank));
    clock.stage("reduce");

    let mut dictionaries = store::Dictionaries {
        chrom_names,
        chains,
        patterns,
        packed_cells: Vec::new(),
        cell_names: None,
        umi_len: shared.umi_len.load(Ordering::Relaxed),
    };
    let (names, uncorrected_names) = shared.cells.finish();
    let (parts, uncorrected): (Vec<_>, Vec<_>) = parts.into_iter().unzip();
    let uncorrected = uncorrected_names
        .map(|names| {
            let mut dictionaries = dictionaries.clone();
            let parts: Vec<Reduced> = uncorrected.into_iter().flatten().collect();
            let cell_ids = number_cells(&parts, names, &mut dictionaries);
            let max = options.max_chunk_records;
            MoleculeStore::arrange(parts, cell_ids, dictionaries, &tiles, max)
        })
        .transpose()?;
    let cell_ids = number_cells(&parts, names, &mut dictionaries);
    let max = options.max_chunk_records;
    let evidence = MoleculeStore::arrange(parts, cell_ids, dictionaries, &tiles, max)?;
    clock.stage("arrange");
    Ok(Extraction {
        evidence,
        uncorrected,
        identity,
        programs,
    })
}

/// Choose the archive ids of each partition's cells and list their barcodes. Common cells get
/// small ids; equally common cells are ordered by barcode.
fn number_cells(
    parts: &[Reduced],
    names: CellNames,
    dictionaries: &mut store::Dictionaries,
) -> Vec<Vec<u32>> {
    let mut order: Vec<(std::cmp::Reverse<u32>, u32, u32, u32)> = parts
        .iter()
        .enumerate()
        .flat_map(|(p, part)| {
            let names = &names;
            part.cells
                .iter()
                .enumerate()
                .map(move |(i, &(cell, records))| {
                    (
                        std::cmp::Reverse(records),
                        names.order(cell),
                        p as u32,
                        i as u32,
                    )
                })
        })
        .collect();
    order.par_sort_unstable();
    let mut cell_ids: Vec<Vec<u32>> = parts.iter().map(|p| vec![0; p.cells.len()]).collect();
    let (mut packed_cells, mut cell_names) = (Vec::new(), Vec::new());
    for (id, &(_, _, p, i)) in order.iter().enumerate() {
        cell_ids[p as usize][i as usize] = id as u32;
        let cell = parts[p as usize].cells[i as usize].0;
        match (names.packed(cell), names.text(cell)) {
            (Some(packed), _) => packed_cells.push(packed),
            (None, text) => cell_names.extend(text),
        }
    }
    dictionaries.packed_cells = packed_cells;
    dictionaries.cell_names = matches!(names, CellNames::Text { .. }).then_some(cell_names);
    cell_ids
}

/// Prints stage times when `AIE_TIMING` is set.
pub(crate) struct Clock {
    last: std::cell::Cell<std::time::Instant>,
    enabled: bool,
}

impl Clock {
    pub(crate) fn new() -> Self {
        Self {
            last: std::cell::Cell::new(std::time::Instant::now()),
            enabled: std::env::var_os("AIE_TIMING").is_some(),
        }
    }

    pub(crate) fn stage(&self, name: &str) {
        let now = std::time::Instant::now();
        crate::allocator::release_free_memory();
        if self.enabled {
            let elapsed = now.duration_since(self.last.replace(now)).as_secs_f64();
            eprintln!("timing: {name} {elapsed:.2} s");
        }
    }
}
