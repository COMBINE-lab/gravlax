//! `aie ingest-archive` — BAM → `.aie`, and `aie replay-rows` — quantify any GTF from either a
//! BAM (via row extraction) or an `.aie` archive. Both paths share `rows::{extract_rows,
//! replay_rows}` and must produce byte-identical matrices from equivalent evidence.

pub(crate) mod annotationcompare;
pub(crate) mod transcriptec;
mod read;
mod rewrite;
pub(crate) mod v2;
mod write;

use crate::barcodes::{Barcodes, CellLookup};
use crate::extract::{self, ExtractOptions, UmiEvidence};
use crate::rows::{
    identity_of_consumed_file, parse_whitelist_text_strict, AssignmentStats, BarcodeMode,
    ConsumedFileIdentity, Extracted, UmiExtractConfig, UmiFilter,
};
use anyhow::{bail, Context, Result};
use clap::{Parser, ValueEnum};
use evidence_io::alignment_provenance::{
    AlignmentDeclaration, AlignmentInputs, AlignmentProvenanceManifest, DeclaredAlignmentFile,
    GenomeBindingAction, GenomeReferenceBinding, IngestProvenance, JunctionCatalogue,
    JunctionCatalogueRole, JunctionDiscoveryMode, ProvenanceStatus, VerifiedFileIdentity,
    ALIGNMENT_PROVENANCE_SCHEMA, ALIGNMENT_PROVENANCE_SECTION, JUNCTION_CATALOGUE_SECTION,
    MOLECULAR_EVIDENCE_SCHEMA,
};
use crate::velocity::VelocityCounts;
use evidence_io::chunk::{ColumnBits, COLUMNS};
use evidence_io::format::{SectionReader, SectionWriter, UNCORRECTED_PREFIX};
#[allow(unused_imports)]
pub use read::{
    read_archive, read_chunk_index, read_dicts, ChunkInfo, Dicts, JunctionPosting, LazyArchive,
    MoleculeIdentity, TerminalTailRecord,
};
pub(crate) use read::{is_chain_block, open_part, read_archive_with_identity, read_edges};
use read::{read_archive_from_reader, StreamingReplayArchive};
#[cfg(test)]
pub(crate) use write::write_archive;
use write::{write_archive_sections, WriteOptions};
use evidence_io::terminal_tail::{self, TerminalTailMetadata};
use gravlax_output::{
    canonical_destination_key, install_open_file_no_clobber, publish_file_no_clobber,
    reported_output_path, DataType, Durability, Field, MexManifest, OutputError, OutputFormat,
    Provenance, ResultContext, ResultEnvelope, RowSemantics, StreamingBundleWriter, TableSchema,
    TableSemantics,
};
use hashbrown::HashMap as HbMap;
use rayon::prelude::*;
use serde::Serialize;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum UniformArchiveFormat {
    Text,
    Tsv,
    Json,
}

impl From<UniformArchiveFormat> for OutputFormat {
    fn from(value: UniformArchiveFormat) -> Self {
        match value {
            UniformArchiveFormat::Text => Self::Text,
            UniformArchiveFormat::Tsv => Self::Tsv,
            UniformArchiveFormat::Json => Self::Json,
        }
    }
}

/// Opt-in operation report for commands whose primary result is an archive or MEX artifact.
/// Omitting these flags preserves the established stdout and artifact behavior byte-for-byte.
#[derive(Parser, Clone, Debug, Default)]
pub struct UniformArchiveReportArgs {
    /// Emit a versioned uniform operation report instead of the legacy stdout summary.
    #[arg(long, value_enum)]
    pub report_format: Option<UniformArchiveFormat>,
    /// Atomically publish the operation report here without replacing an existing file.
    #[arg(long, requires = "report_format")]
    pub report_output: Option<PathBuf>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum UmiCodecArg {
    /// For each cell whichever is smaller: its pairs of neighbouring UMIs, or the UMIs themselves
    /// (section `umi.hybrid`).
    CellHybrid,
    /// One list of all pairs of neighbouring UMIs (section `edges`). Older archives have it, and it
    /// takes far more space for cells with many UMIs or for short UMIs.
    GlobalEdges,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum UmiEdgesArg {
    /// Keep every pair of neighbouring UMIs of a cell.
    All,
    /// Keep a pair only if both UMIs have an alignment on the same chromosome, counting all
    /// alternatives of multimapped reads. UMIs are only ever merged within a gene, so counts are
    /// the same as with `all` unless a gene of the annotation lies on several chromosomes.
    SameChrom,
}

fn resolve_umi_extract_config(
    codec: UmiCodecArg,
    edges: Option<UmiEdgesArg>,
    hamming: u8,
) -> Result<UmiExtractConfig> {
    if hamming != 1 && hamming != 2 {
        bail!("--umi-hamming must be 1 or 2, got {hamming}");
    }
    match codec {
        UmiCodecArg::GlobalEdges => {
            if hamming != 1 {
                bail!("--umi-hamming {hamming} requires --umi-codec cell-hybrid");
            }
            if matches!(edges, Some(UmiEdgesArg::SameChrom)) {
                bail!("--umi-edges same-chrom requires --umi-codec cell-hybrid");
            }
            Ok(UmiExtractConfig::GlobalEdges)
        }
        UmiCodecArg::CellHybrid => {
            let scope = match edges.unwrap_or(UmiEdgesArg::SameChrom) {
                UmiEdgesArg::All => crate::umicodec::UmiEdgeScope::All,
                UmiEdgesArg::SameChrom => crate::umicodec::UmiEdgeScope::SameChrom,
            };
            Ok(UmiExtractConfig::CellHybrid {
                hamming_d: hamming,
                edge_scope: scope,
            })
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum BarcodeSourceArg {
    /// Perform 10x-style 16-bp whitelist matching and 1MM quality-weighted correction on CR/CY/UR.
    Whitelist,
    /// Read pre-resolved cell barcodes and raw/corrected UMIs directly from BAM tags (`--cb-tag`,
    /// `--ub-tag`), supporting arbitrary-length or combinatorial cell barcodes without a 16-bp
    /// whitelist.
    BamTags,
}

fn barcode_source_name(value: BarcodeSourceArg) -> &'static str {
    match value {
        BarcodeSourceArg::Whitelist => "whitelist",
        BarcodeSourceArg::BamTags => "bam-tags",
    }
}

fn parse_sam_tag(value: &str, flag: &str) -> Result<[u8; 2]> {
    let bytes = value.as_bytes();
    if bytes.len() != 2 || !bytes[0].is_ascii_alphabetic() || !bytes[1].is_ascii_alphanumeric() {
        bail!("{flag} must be a 2-character SAM tag name (e.g. CB, CR, UB, UR), got {value:?}");
    }
    Ok([bytes[0], bytes[1]])
}

#[derive(Parser)]
pub struct IngestArgs {
    /// Tagged, coordinate-sorted ingest BAM (CR/UR/CY for whitelist mode, or `--cb-tag`/`--ub-tag`
    /// for `--barcode-source bam-tags`; secondaries included).
    pub bam: PathBuf,
    /// 16-bp cell-barcode whitelist (required unless `--barcode-source bam-tags`).
    #[arg(long)]
    pub whitelist: Option<PathBuf>,
    /// How cell barcodes and UMIs are extracted from the ingest BAM.
    #[arg(long, value_enum, default_value_t = BarcodeSourceArg::Whitelist)]
    pub barcode_source: BarcodeSourceArg,
    /// Cell-barcode SAM tag to read when `--barcode-source bam-tags` is set.
    #[arg(long, default_value = "CB")]
    pub cb_tag: String,
    /// UMI SAM tag to read when `--barcode-source bam-tags` is set.
    #[arg(long, default_value = "UR")]
    pub ub_tag: String,
    /// With `--barcode-source bam-tags`, skip records whose cell barcode contains `N`/`n`
    /// (matches STARsolo `--soloCBwhitelist None` behavior for Drop-seq).
    #[arg(long)]
    pub reject_n_cb: bool,
    /// Also keep the molecules whose cell barcode cannot be corrected to the whitelist, under the
    /// barcode as it was read. They go into a region of their own behind the other molecules, with
    /// checksums of its own, and are only used on request: `replay-rows --uncorrected`,
    /// `query --uncorrected`, `split-archive`.
    #[arg(long)]
    pub keep_uncorrected: bool,
    /// How the archive keeps which UMIs of a cell are neighbours, that is, close enough to be
    /// sequencing errors of each other.
    #[arg(long, value_enum, default_value_t = UmiCodecArg::CellHybrid)]
    pub umi_codec: UmiCodecArg,
    /// Which neighbouring UMIs to keep (defaults to `same-chrom` for `cell-hybrid`, `all` for
    /// `global-edges`).
    #[arg(long, value_enum)]
    pub umi_edges: Option<UmiEdgesArg>,
    /// Maximum Hamming distance for UMI deduplication (`1` or `2`; `2` requires `--umi-codec cell-hybrid`).
    #[arg(long, default_value_t = 1)]
    pub umi_hamming: u8,
    #[arg(long)]
    pub out: PathBuf,
    #[arg(long, default_value_t = 2_000)]
    pub locus_gap: u32,
    #[arg(long, default_value_t = DEFAULT_ZSTD_LEVEL)]
    pub zstd_level: i32,
    /// Genomic chunk size in megabases. Smaller chunks trade archive overhead for more selective
    /// regional reads; the ingest report prints the resulting archive size.
    #[arg(long, default_value_t = 4)]
    pub chunk_mb: u32,
    /// Add optional class, aligned-block and all-alternative junction chunk routes.
    #[arg(long)]
    pub access_index: bool,
    /// Split a genomic chunk once it holds this many records (0 never splits). Records with equal
    /// anchors stay together, so a single pileup can exceed the target.
    #[arg(long, default_value_t = 1 << 18)]
    pub chunk_records: usize,
    /// Preserve every distinct accepted unique-read geometry and its exact multiplicity.
    /// This does not restore sequences, qualities or missing multimapper alignments.
    #[arg(long)]
    pub geometry_fidelity: bool,
    /// Accepted for compatibility and ignored: every archive now uses the tuned encodings.
    #[arg(long, hide = true)]
    pub compression_tuning: bool,
    /// Reference FASTA (plain or gzipped) to bind for sequence-consulting queries. Gravlax hashes
    /// its exact bytes and normalized contigs; its relationship to the alignment is explicitly
    /// caller-declared rather than inferred. Hashing runs concurrently with extraction.
    #[arg(long)]
    pub genome: Option<PathBuf>,
    /// Retain the frozen, sequence-free terminal-tail observable from records with an explicit
    /// integer `NH=1` tag in forward-stranded 10x 3′ cDNA: trailing A on forward alignments and
    /// leading T on reverse alignments. This is not a chemistry-generic tail detector. Inspected
    /// clipped sequence is never stored.
    #[arg(long)]
    pub terminal_tails: bool,
    /// Declare how splice junctions were supplied or learned for this alignment. Gravlax records
    /// this declaration verbatim and does not infer it from an aligner command line.
    #[arg(long, value_enum, default_value_t = JunctionDiscoveryArg::Unspecified)]
    pub junction_discovery: JunctionDiscoveryArg,
    /// Exact STAR-style junction table supplied to pass 2. For per-library two-pass, this is the
    /// pass-1 output (for STAR Basic, `_STARpass1/SJ.out.tab`), not pass 2's final `SJ.out.tab`.
    /// Required for per-library-two-pass and frozen-catalogue declarations; the file's role is
    /// caller-declared, while its exact bytes and parsed data-row count are archived.
    #[arg(long)]
    pub junction_catalogue: Option<PathBuf>,
    /// Annotation supplied while building the alignment index or injecting splice junctions.
    /// Its exact-byte identity and locator are recorded; omission means no such file was declared.
    #[arg(long)]
    pub alignment_annotation: Option<PathBuf>,
    /// Caller-declared content identity or reproducible locator for the aligner index.
    #[arg(long)]
    pub alignment_index_identity: Option<String>,
    /// Ordered source-read or other files supplied to the aligner. Repeat in original argument
    /// order. Gravlax verifies each file's current bytes; their aligner role is caller-declared.
    #[arg(long = "alignment-input")]
    pub alignment_inputs: Vec<PathBuf>,
    /// Aligner log containing resolved defaults, if available.
    #[arg(long)]
    pub alignment_log: Option<PathBuf>,
    /// Caller-declared library chemistry used for alignment and strand interpretation.
    #[arg(long)]
    pub alignment_chemistry: Option<String>,
    #[command(flatten)]
    pub report: UniformArchiveReportArgs,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum JunctionDiscoveryArg {
    Unspecified,
    OnePass,
    PerLibraryTwoPass,
    FrozenCatalogue,
}

impl From<JunctionDiscoveryArg> for JunctionDiscoveryMode {
    fn from(value: JunctionDiscoveryArg) -> Self {
        match value {
            JunctionDiscoveryArg::Unspecified => Self::Unspecified,
            JunctionDiscoveryArg::OnePass => Self::OnePass,
            JunctionDiscoveryArg::PerLibraryTwoPass => Self::PerLibraryTwoPass,
            JunctionDiscoveryArg::FrozenCatalogue => Self::FrozenCatalogue,
        }
    }
}

fn junction_discovery_name(value: JunctionDiscoveryArg) -> &'static str {
    match value {
        JunctionDiscoveryArg::Unspecified => "unspecified",
        JunctionDiscoveryArg::OnePass => "one-pass",
        JunctionDiscoveryArg::PerLibraryTwoPass => "per-library-two-pass",
        JunctionDiscoveryArg::FrozenCatalogue => "frozen-catalogue",
    }
}

#[derive(Parser)]
pub struct ReplayRowsArgs {
    /// `.aie` archive, raw ingest BAM with --from-bam, or post-correction BAM with
    /// --from-molecule-bam.
    pub input: PathBuf,
    #[arg(long)]
    pub gtf: PathBuf,
    /// Interpret `input` as a BAM and extract rows on the fly (the regression reference path).
    #[arg(long, conflicts_with = "from_molecule_bam")]
    pub from_bam: bool,
    /// Retain distinct unique geometries in the direct-BAM regression reference.
    #[arg(long, requires = "from_bam")]
    pub geometry_fidelity: bool,
    /// Interpret input as `export-molecule-bam` output. This path consumes opaque UMI-class ids
    /// and explicit 1MM edges; no whitelist or unavailable nucleotide UMI value is invented.
    #[arg(long, conflicts_with = "from_bam")]
    pub from_molecule_bam: bool,
    /// Whitelist; required with `--from-bam` when `--barcode-source whitelist` (the default).
    #[arg(long)]
    pub whitelist: Option<PathBuf>,
    /// How cell barcodes and UMIs are extracted when `--from-bam` is set.
    #[arg(long, value_enum, default_value_t = BarcodeSourceArg::Whitelist)]
    pub barcode_source: BarcodeSourceArg,
    /// Cell-barcode SAM tag to read with `--from-bam --barcode-source bam-tags`.
    #[arg(long, default_value = "CB")]
    pub cb_tag: String,
    /// UMI SAM tag to read with `--from-bam --barcode-source bam-tags`.
    #[arg(long, default_value = "UR")]
    pub ub_tag: String,
    /// With `--from-bam --barcode-source bam-tags`, skip records whose cell barcode contains `N`/`n`.
    #[arg(long)]
    pub reject_n_cb: bool,
    /// How to keep neighbouring UMIs with `--from-bam`.
    #[arg(long, value_enum, default_value_t = UmiCodecArg::CellHybrid)]
    pub umi_codec: UmiCodecArg,
    /// Which neighbouring UMIs to keep with `--from-bam --umi-codec cell-hybrid`.
    #[arg(long, value_enum)]
    pub umi_edges: Option<UmiEdgesArg>,
    /// Maximum Hamming distance to use with `--from-bam --umi-codec cell-hybrid` (`1` or `2`).
    #[arg(long, default_value_t = 1)]
    pub umi_hamming: u8,
    /// Barcode list defining output column order (for example, STARsolo raw barcodes.tsv).
    /// Without it, `--uncorrected` gives every barcode a column, in alphabetical order.
    #[arg(long, required_unless_present = "uncorrected")]
    pub barcodes: Option<PathBuf>,
    /// Count the molecules with uncorrected barcodes instead of the others, from an archive that was
    /// made with `ingest-archive --keep-uncorrected`.
    #[arg(long, conflicts_with_all = ["from_bam", "from_molecule_bam"])]
    pub uncorrected: bool,
    /// Skip archive/BAM cells absent from `--barcodes` instead of failing (useful for unwhitelisted
    /// protocols such as Drop-seq or filtered barcode lists).
    #[arg(long)]
    pub ignore_unlisted_barcodes: bool,
    #[arg(long)]
    pub out_dir: PathBuf,
    #[arg(long, default_value_t = 2_000)]
    pub locus_gap: u32,
    /// Emit STARsolo Velocyto semantics (spliced/unspliced/ambiguous matrices) instead of Gene.
    #[arg(long)]
    pub velocity: bool,
    /// Count aligned-block overlaps with full gene spans (exons and introns), matching
    /// STARsolo GeneFull. Gene remains the default.
    #[arg(long, conflicts_with_all = ["velocity", "audit_multigene"])]
    pub gene_full: bool,
    /// STARsolo cDNA-alignment/transcript strand relationship. 10x 3' uses forward; R2-only 10x
    /// 5' uses reverse.
    #[arg(long, value_enum, default_value_t = SoloStrandArg::Forward)]
    pub solo_strand: SoloStrandArg,
    /// How to count UMIs that a cell has in several genes.
    #[arg(long, value_enum, default_value_t, conflicts_with = "audit_multigene")]
    pub umi_filter: UmiFilter,
    /// Print the multi-gene ambiguity audit (the EM upside bound) instead of emitting a matrix.
    #[arg(long)]
    pub audit_multigene: bool,
    /// Diagnostic reference path: decode the entire archive before Gene replay. Normal archive
    /// replay streams bounded chunk batches and produces byte-identical output at lower peak RSS.
    #[arg(long)]
    pub eager: bool,
    #[command(flatten)]
    pub report: UniformArchiveReportArgs,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum SoloStrandArg {
    Forward,
    Reverse,
    Unstranded,
}

impl From<SoloStrandArg> for anno::assign::SoloStrand {
    fn from(value: SoloStrandArg) -> Self {
        match value {
            SoloStrandArg::Forward => Self::Forward,
            SoloStrandArg::Reverse => Self::Reverse,
            SoloStrandArg::Unstranded => Self::Unstranded,
        }
    }
}

/// Classes per cell-of-class section ("coc.<i>").
pub const COC_BLOCK: u32 = 1 << 16;

/// Cells per section of barcodes ("barcodes.<i>").
const BARCODE_BLOCK: usize = 1 << 13;

/// Molecule layout this version writes: native geometry coded with archive-wide context models.
const CODEC: &str = "context-rans-v3";
/// Independently decodable parts of a chunk: which molecules, and their reads.
const CODEC_STREAMS: u32 = 2;

/// Layout guard: decoding the wrong per-chunk stream count or cell-of-class layout produces
/// garbage rather than an error, so reject every unexpected value.
fn check_layout(meta: &serde_json::Value) -> Result<()> {
    let codec = meta["codec"].as_str().unwrap_or("varint");
    let streams = meta["chunk_streams"].as_u64().unwrap_or(11);
    let expected = match codec {
        CODEC => CODEC_STREAMS as u64,
        v2::CODEC => v2::CODEC_STREAMS,
        _ => bail!("archive stream codec is {codec}; this reader expects {CODEC} or {} — re-ingest with the current binary", v2::CODEC),
    };
    if streams != expected {
        bail!("archive chunk layout has {streams} streams; {codec} archives have {expected} — re-ingest with the current binary");
    }
    let coc = meta["coc_block"].as_u64().unwrap_or(0);
    if coc != COC_BLOCK as u64 {
        bail!("archive coc_block is {coc}; this reader expects {COC_BLOCK} — re-ingest with the current binary");
    }
    Ok(())
}

/// Fields repeated in `meta` and the root-bound ingest manifest describe the same physical
/// layout. Validate both copies so a re-rooted archive cannot retain decodable payloads while
/// making a false construction claim in its provenance manifest.
fn check_provenance_layout(meta: &serde_json::Value, ingest: &IngestProvenance) -> Result<()> {
    let chunk_bp = required_meta_u32(meta, "chunk_bp")?;
    if chunk_bp != ingest.chunk_bp {
        bail!(
            "alignment provenance ingest layout disagrees with archive metadata: ingest.chunk_bp={} but meta.chunk_bp={chunk_bp}",
            ingest.chunk_bp
        );
    }
    let chunk_streams = required_meta_u32(meta, "chunk_streams")?;
    if chunk_streams != ingest.molecule_chunk_streams {
        bail!(
            "alignment provenance ingest layout disagrees with archive metadata: ingest.molecule_chunk_streams={} but meta.chunk_streams={chunk_streams}",
            ingest.molecule_chunk_streams
        );
    }
    let codec = meta
        .get("codec")
        .and_then(serde_json::Value::as_str)
        .context("archive meta.codec is missing or is not a string")?;
    if codec != ingest.molecule_codec {
        bail!(
            "alignment provenance ingest layout disagrees with archive metadata: ingest.molecule_codec={} but meta.codec={codec}",
            ingest.molecule_codec
        );
    }
    Ok(())
}

fn required_meta_u32(meta: &serde_json::Value, key: &str) -> Result<u32> {
    let value = meta
        .get(key)
        .and_then(serde_json::Value::as_u64)
        .with_context(|| format!("archive meta.{key} is missing or is not an unsigned integer"))?;
    u32::try_from(value).with_context(|| format!("archive meta.{key} exceeds u32"))
}

fn required_meta_usize(meta: &serde_json::Value, key: &str) -> Result<usize> {
    let value = meta
        .get(key)
        .and_then(serde_json::Value::as_u64)
        .with_context(|| format!("archive meta.{key} is missing or is not an unsigned integer"))?;
    usize::try_from(value).with_context(|| format!("archive meta.{key} exceeds usize"))
}

fn archive_capabilities(
    reader: &mut SectionReader,
    meta: &serde_json::Value,
    verify_declared_payloads: bool,
) -> Result<(
    Option<AlignmentProvenanceManifest>,
    Option<TerminalTailMetadata>,
    Option<GenomeReferenceBinding>,
)> {
    let has_provenance_section = reader.has(ALIGNMENT_PROVENANCE_SECTION);
    let has_access = reader.has(crate::accessindex::SECTION);
    if meta.get("access_index").is_some() != has_access
        || meta
            .get("access_index")
            .is_some_and(|v| v.as_str() != Some(crate::accessindex::SCHEMA))
        || (has_access && reader.content_commitment().is_none())
    {
        bail!("partial or unsupported access-index capability");
    }
    if has_access && verify_declared_payloads {
        let chunks = read_chunk_index(reader)?;
        let chroms = std::str::from_utf8(&reader.read("chroms")?)?
            .lines()
            .count();
        crate::accessindex::Index::decode(
            &reader.read(crate::accessindex::SECTION)?,
            chunks.len(),
            required_meta_u32(meta, "classes")?,
            chroms,
        )?;
    }
    let has_catalogue_section = reader.has(JUNCTION_CATALOGUE_SECTION);
    let has_tail_index = reader.has(terminal_tail::TERMINAL_TAIL_INDEX_SECTION);
    let tail_section_count = reader
        .names()
        .filter(|name| name.starts_with("tail.c"))
        .count();
    let evidence_schema = meta.get("evidence_schema");
    let provenance_schema = meta.get("alignment_provenance");
    let tail_value = meta.get("terminal_tail");

    let alignment_provenance = match evidence_schema {
        None => {
            if provenance_schema.is_some()
                || has_provenance_section
                || has_catalogue_section
                || tail_value.is_some()
                || meta.get("genome_reference_binding").is_some()
                || has_tail_index
                || tail_section_count != 0
            {
                bail!("archive has partial logical-v2 capability sections without an evidence_schema declaration");
            }
            None
        }
        Some(value) if value.as_str() == Some(MOLECULAR_EVIDENCE_SCHEMA) => {
            if reader.content_commitment().is_none() {
                bail!("logical molecular-evidence v2 requires a root-committed archive container");
            }
            check_layout(meta)?;
            if provenance_schema.and_then(serde_json::Value::as_str)
                != Some(ALIGNMENT_PROVENANCE_SCHEMA)
                || !has_provenance_section
            {
                bail!("logical molecular-evidence v2 lacks its declared alignment provenance");
            }
            let raw = reader.read(ALIGNMENT_PROVENANCE_SECTION)?;
            let manifest = AlignmentProvenanceManifest::from_json(&raw)?;
            check_provenance_layout(meta, &manifest.ingest)?;
            match manifest.alignment.junction_catalogue.as_ref() {
                Some(catalogue) => {
                    if !has_catalogue_section {
                        bail!("alignment provenance declares a junction catalogue whose exact-byte section is absent");
                    }
                    let raw_len = reader
                        .section_metadata()
                        .find(|section| section.name == JUNCTION_CATALOGUE_SECTION)
                        .map(|section| section.raw_len)
                        .expect("catalogue section presence was checked");
                    if raw_len != catalogue.identity.bytes {
                        bail!("junction catalogue section length disagrees with its provenance identity");
                    }
                    if verify_declared_payloads {
                        let catalogue_bytes = reader.read(JUNCTION_CATALOGUE_SECTION)?;
                        if blake3::hash(&catalogue_bytes).to_hex().as_str()
                            != catalogue.identity.blake3
                        {
                            bail!("junction catalogue section digest disagrees with its provenance identity");
                        }
                        let rows = junction_catalogue_data_rows(
                            &catalogue_bytes,
                            JUNCTION_CATALOGUE_SECTION,
                        )?;
                        if rows != catalogue.data_rows {
                            bail!("junction catalogue parsed row count disagrees with its provenance manifest");
                        }
                    }
                }
                None if has_catalogue_section => {
                    bail!("archive contains an undeclared alignment junction catalogue section")
                }
                None => {}
            }
            Some(manifest)
        }
        Some(value) => bail!(
            "unsupported molecular-evidence schema {}",
            value.as_str().unwrap_or("<non-string>")
        ),
    };

    let terminal_tail = match tail_value {
        Some(value) => {
            if alignment_provenance.is_none() || !has_tail_index {
                bail!("terminal-tail capability lacks its logical-v2 manifest or sparse index");
            }
            let metadata: TerminalTailMetadata = serde_json::from_value(value.clone())?;
            metadata.validate()?;
            if tail_section_count != metadata.chunks as usize {
                bail!(
                    "terminal-tail metadata declares {} routed chunks but archive contains {tail_section_count}",
                    metadata.chunks
                );
            }
            Some(metadata)
        }
        None => {
            if has_tail_index || tail_section_count != 0 {
                bail!("archive has terminal-tail sections without a capability declaration");
            }
            None
        }
    };
    if let Some(manifest) = &alignment_provenance {
        let rule_declared = manifest.ingest.terminal_tail_rule.as_deref()
            == Some(terminal_tail::TERMINAL_TAIL_RULE);
        if rule_declared != terminal_tail.is_some() {
            bail!("terminal-tail capability and provenance extraction rule disagree");
        }
    }
    if verify_declared_payloads {
        if let Some(metadata) = &terminal_tail {
            let chunks = read_chunk_index(reader)?;
            let routes = terminal_tail::decode_index(
                &reader.read(terminal_tail::TERMINAL_TAIL_INDEX_SECTION)?,
                chunks.len(),
            )?;
            let selected_molecules = routes.iter().try_fold(0u64, |sum, route| {
                sum.checked_add(u64::from(route.selected_molecules))
                    .context("terminal-tail selected-molecule total overflow")
            })?;
            let events = routes.iter().try_fold(0u64, |sum, route| {
                sum.checked_add(u64::from(route.events))
                    .context("terminal-tail event total overflow")
            })?;
            if routes.len() != metadata.chunks as usize
                || selected_molecules != metadata.selected_molecules
                || events != metadata.events
            {
                bail!("terminal-tail index cardinalities disagree with capability metadata");
            }
            let routed_sections: BTreeSet<String> = routes
                .iter()
                .map(|route| format!("tail.c{}", route.chunk))
                .collect();
            let actual_sections: BTreeSet<String> = reader
                .names()
                .filter(|name| name.starts_with("tail.c"))
                .map(str::to_owned)
                .collect();
            if routed_sections != actual_sections {
                bail!("terminal-tail sparse index and routed sections disagree");
            }
            for route in routes {
                let info = chunks
                    .get(route.chunk as usize)
                    .context("terminal-tail route references an absent molecule chunk")?;
                if route.chrom != info.chrom {
                    bail!("terminal-tail route chromosome disagrees with its molecule chunk");
                }
                let decoded = terminal_tail::decode_chunk(
                    &reader.read(&format!("tail.c{}", route.chunk))?,
                    info.n_mols,
                )?;
                let decoded_events = decoded.iter().try_fold(0u32, |sum, molecule| {
                    sum.checked_add(u32::try_from(molecule.events.len()).map_err(|_| {
                        anyhow::anyhow!("terminal-tail per-molecule event count exceeds u32")
                    })?)
                    .context("terminal-tail routed event count overflow")
                })?;
                if decoded.len() != route.selected_molecules as usize
                    || decoded_events != route.events
                {
                    bail!("terminal-tail routed section cardinalities disagree with its index");
                }
            }
        }
    }
    let meta_genome_signature = meta
        .get("genome_sig")
        .map(|value| serde_json::from_value::<evidence_io::genome::GenomeSig>(value.clone()))
        .transpose()?;
    let genome_reference_binding = match meta.get("genome_reference_binding") {
        Some(value) => {
            let binding: GenomeReferenceBinding = serde_json::from_value(value.clone())?;
            binding.validate()?;
            if alignment_provenance.is_none()
                || meta_genome_signature.as_ref() != Some(&binding.signature)
            {
                bail!("genome reference binding lacks matching logical-v2 metadata");
            }
            if binding.bound_by == GenomeBindingAction::IngestArchive {
                let manifest = alignment_provenance
                    .as_ref()
                    .expect("logical-v2 binding checked above");
                if manifest.inputs.genome_fasta.as_ref() != Some(&binding.identity)
                    || manifest.inputs.genome_signature.as_ref() != Some(&binding.signature)
                {
                    bail!("ingest-time genome binding disagrees with alignment provenance");
                }
            }
            Some(binding)
        }
        None => {
            if alignment_provenance.is_some() && meta_genome_signature.is_some() {
                bail!("logical-v2 genome signature lacks its reference-binding declaration");
            }
            if alignment_provenance
                .as_ref()
                .is_some_and(|manifest| manifest.inputs.genome_signature.is_some())
            {
                bail!("alignment provenance contains an ingest genome but no current reference binding");
            }
            None
        }
    };
    Ok((
        alignment_provenance,
        terminal_tail,
        genome_reference_binding,
    ))
}

#[derive(Parser)]
pub struct EmArgs {
    pub archive: PathBuf,
    #[arg(long)]
    pub gtf: PathBuf,
    /// Use intron-inclusive GeneFull candidates. Default: Gene. Also applies to --star.
    #[arg(long)]
    pub gene_full: bool,
    /// cDNA-alignment/gene strand relationship, for both recovery and STAR-style EM.
    #[arg(long, value_enum, default_value_t = SoloStrandArg::Forward)]
    pub solo_strand: SoloStrandArg,
    /// Fraction of mixed classes to mask for the labeled evaluation.
    #[arg(long, default_value_t = 0.2)]
    pub mask: f64,
    #[arg(long, default_value_t = 7)]
    pub seed: u64,
    /// Global-prior weight for blend mode.
    #[arg(long, default_value_t = 20.0)]
    pub alpha: f64,
    /// Two-column BARCODE/GROUP map enabling group-only and hierarchical evaluation modes.  Cells
    /// absent from the map retain the global fallback and are excluded from all mode scores.
    #[arg(long)]
    pub groups: Option<PathBuf>,
    /// Score only these barcodes without changing the fitted priors or enabling group modes.
    /// With --groups, overrides its scoring population while retaining the group assignments.
    #[arg(long, conflicts_with_all = ["star", "eager"])]
    pub eval_barcodes: Option<PathBuf>,
    /// Comma-separated EM modes to run. Defaults to four base modes, or all nine with --groups.
    /// Group-derived modes require --groups; emission requires pooled among the selected modes.
    #[arg(long, value_delimiter = ',', value_parser = ["uniform", "cell", "pooled", "blend", "group", "hierarchical", "convex", "dirichlet-proxy", "depth-hybrid"],
        conflicts_with_all = ["star", "eager", "convex_only", "dirichlet_only", "hybrid_only"])]
    pub modes: Vec<String>,
    /// Retained packed support budget in MiB; 0 forces disk spill. Does not cap total process RSS.
    #[arg(long, default_value_t = 512, conflicts_with_all = ["star", "eager"])]
    pub support_memory_mib: usize,
    /// Hierarchical pseudo-count mass borrowed from the supplied group distribution.
    #[arg(long, default_value_t = 20.0)]
    pub group_alpha: f64,
    /// Hierarchical pseudo-count mass borrowed from the whole-sample distribution.
    #[arg(long, default_value_t = 5.0)]
    pub global_alpha: f64,
    /// Candidate-normalized convex weight on the target cell distribution.
    #[arg(long, default_value_t = 0.10)]
    pub convex_cell_weight: f64,
    /// Candidate-normalized convex weight on the leave-one-cell-out group distribution. The
    /// whole-sample weight is the simplex remainder after cell and group weights.
    #[arg(long, default_value_t = 0.45)]
    pub convex_group_weight: f64,
    /// Candidate-level sample pseudo-count mass used to shrink the leave-one-cell-out group
    /// distribution. Unlike --group-alpha, this mass is applied after candidate normalization.
    #[arg(long, default_value_t = 20.0)]
    pub convex_group_prior: f64,
    /// Evaluate only the candidate-normalized convex mode. This avoids recomputing the eight
    /// reference modes during weight/prior grids and cannot be used for production emission.
    #[arg(long, requires = "groups", conflicts_with = "emit")]
    pub convex_only: bool,
    /// Candidate-level group-posterior mass borrowed by each cell in the posterior-mean
    /// hierarchical Dirichlet screening approximation.
    #[arg(long, default_value_t = 16.0)]
    pub dirichlet_cell_prior: f64,
    /// Candidate-level sample-posterior mass borrowed by each leave-one-cell-out group in the
    /// posterior-mean hierarchical Dirichlet screening approximation.
    #[arg(long, default_value_t = 20.0)]
    pub dirichlet_group_prior: f64,
    /// Evaluate only the posterior-mean Dirichlet proxy. This screens evidence-adaptive pooling
    /// before any full variational model is implemented and cannot emit production counts.
    #[arg(long, requires = "groups", conflicts_with_all = ["emit", "convex_only"])]
    pub dirichlet_only: bool,
    /// Half-transition evidence depth for hybrid weighting. The weight is
    /// depth^power / (depth^power + scale^power), using fitted unique candidate mass.
    #[arg(long, default_value_t = 8.0)]
    pub hybrid_depth_scale: f64,
    /// Positive Hill power controlling the sharpness of the monotone hybrid transition.
    #[arg(long, default_value_t = 8.0)]
    pub hybrid_depth_power: f64,
    /// Evaluate only the preferred monotone evidence-depth hybrid. This masked-recovery mode
    /// cannot emit production counts.
    #[arg(
        long,
        requires = "groups",
        conflicts_with_all = ["emit", "convex_only", "dirichlet_only"]
    )]
    pub hybrid_only: bool,
    /// Assign every archive cell to one group, but retain the --groups barcodes as the evaluation
    /// population. This is the registered collapse-to-pooled control.
    #[arg(long, requires = "groups")]
    pub collapse_groups: bool,
    /// Write proper-score and calibration metrics as JSON.
    #[arg(long)]
    pub metrics_json: Option<PathBuf>,
    /// Write the sorted union of genes occurring in masked evaluation candidate sets.
    #[arg(long)]
    pub candidate_genes_out: Option<PathBuf>,
    /// Stop after writing --candidate-genes-out, without running EM iterations.
    #[arg(long, requires = "candidate_genes_out")]
    pub candidate_genes_only: bool,
    /// With --mask 0: write the additive fractional recovered-counts layer (em.mtx, real-valued)
    /// into this directory. Requires --barcodes for column order.
    #[arg(long)]
    pub emit: Option<PathBuf>,
    /// Barcode list defining emitted column order (for example, STARsolo raw barcodes.tsv).
    #[arg(long)]
    pub barcodes: Option<PathBuf>,
    /// EM-0: use STARsolo --soloMultiMappers EM rules (per-cell, intersection candidate
    /// sets, STAR's init/zeroing/convergence) and emit UniqueAndMult-EM.mtx into --emit.
    #[arg(long)]
    pub star: bool,
    /// Use the v1 eager row/vector/hash-table implementation as a semantic and performance
    /// reference.  The default recovery EM streams archive batches into packed cell shards.
    #[arg(long)]
    pub eager: bool,
    /// Write a reliability diagram (per-mode empirical accuracy by responsibility decile) from
    /// the masked run's calibration counts.
    #[arg(long)]
    pub plot: Option<PathBuf>,
}

/// Cell of a barcode in a user's list, which may carry the `-1` that some pipelines append.
fn listed_cell(cells: &CellLookup, barcode: &str) -> Result<Option<u32>> {
    let plain = barcode.strip_suffix("-1").unwrap_or(barcode);
    match cells.find(barcode) {
        Ok(Some(cell)) => Ok(Some(cell)),
        _ => cells.find(plain),
    }
}

fn read_em_evaluation_barcodes(path: &PathBuf, cells: &Barcodes) -> Result<Vec<bool>> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("read evaluation barcodes {}", path.display()))?;
    let lookup = cells.lookup()?;
    let mut selected = vec![false; cells.len()];
    for (line, text) in text.lines().enumerate() {
        let barcode = text.trim();
        if barcode.is_empty() {
            continue;
        }
        let at = format!("{}:{}", path.display(), line + 1);
        let cell = listed_cell(&lookup, barcode)
            .map_err(|error| anyhow::anyhow!("{at}: {error} (optional -1 suffix)"))?
            .with_context(|| format!("{at}: barcode {barcode} is not in the archive"))?;
        if std::mem::replace(&mut selected[cell as usize], true) {
            bail!("{at}: duplicate evaluation barcode {barcode}");
        }
    }
    if !selected.iter().any(|v| *v) {
        bail!("evaluation barcode list is empty");
    }
    Ok(selected)
}

fn read_em_groups(
    path: &PathBuf,
    cells: &Barcodes,
    collapse: bool,
) -> Result<crate::rows::EmGroups> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("read EM group map {}", path.display()))?;
    let lookup = cells.lookup()?;
    let mut rows: Vec<(u32, String)> = Vec::new();
    let mut seen: HbMap<u32, usize> = HbMap::new();
    for (line_no, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split_whitespace().collect();
        if fields.len() != 2 {
            bail!(
                "{}:{}: expected exactly two columns: BARCODE GROUP",
                path.display(),
                line_no + 1
            );
        }
        let found = listed_cell(&lookup, fields[0])
            .map_err(|error| anyhow::anyhow!("{}:{}: {error}", path.display(), line_no + 1))?;
        let Some(id) = found else {
            bail!(
                "{}:{}: barcode {} is not in the archive cell dictionary",
                path.display(),
                line_no + 1,
                fields[0]
            );
        };
        if let Some(first_line) = seen.insert(id, line_no + 1) {
            bail!(
                "{}:{}: duplicate barcode {} (first seen on line {})",
                path.display(),
                line_no + 1,
                fields[0],
                first_line
            );
        }
        rows.push((id, fields[1].to_string()));
    }
    if rows.is_empty() {
        bail!("EM group map {} contains no data rows", path.display());
    }

    let mut eval_cell = vec![false; cells.len()];
    for (cell, _) in &rows {
        eval_cell[*cell as usize] = true;
    }
    if collapse {
        return Ok(crate::rows::EmGroups {
            cell_group: vec![0; cells.len()],
            eval_cell,
            names: vec!["all-archive-cells".to_string()],
        });
    }

    let names: Vec<String> = rows
        .iter()
        .map(|(_, name)| name.clone())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let name_to_id: HbMap<&str, u32> = names
        .iter()
        .enumerate()
        .map(|(id, name)| (name.as_str(), id as u32))
        .collect();
    let mut cell_group = vec![crate::rows::EM_NO_GROUP; cells.len()];
    for (cell, name) in rows {
        cell_group[cell as usize] = name_to_id[&name.as_str()];
    }
    drop(name_to_id);
    Ok(crate::rows::EmGroups {
        cell_group,
        eval_cell,
        names,
    })
}

/// Exit the process now, skipping destructors: the command is finished, and serially freeing a
/// 100-million-record molecule table plus row and assignment vectors costs several seconds.
/// Both stdio streams are flushed first. Callers MUST have flushed (or dropped) every BufWriter
/// they hold before calling this — destructors do not run past this point.
fn exit_without_teardown() -> ! {
    let _ = std::io::stdout().flush();
    let _ = std::io::stderr().flush();
    std::process::exit(0);
}

/// The packed EM allocates from many Rayon workers while building bounded decode windows. glibc's
/// default arena count retains hundreds of MiB of otherwise free pages on large archives. Apply
/// the same command-local bound as `MALLOC_ARENA_MAX=2` before EM performs its first large
/// allocation; other subcommands and non-glibc targets are unaffected.
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn configure_em_allocator() {
    const M_ARENA_MAX: libc::c_int = -8;
    unsafe extern "C" {
        fn mallopt(param: libc::c_int, value: libc::c_int) -> libc::c_int;
    }
    unsafe {
        mallopt(M_ARENA_MAX, 2);
    }
}

#[cfg(not(all(target_os = "linux", target_env = "gnu")))]
fn configure_em_allocator() {}

pub fn run_em(args: EmArgs) -> Result<()> {
    configure_em_allocator();
    let support_memory_budget = args
        .support_memory_mib
        .checked_mul(1 << 20)
        .context("--support-memory-mib is too large")?;
    let mut selected = std::collections::HashSet::new();
    for mode in &args.modes {
        if !selected.insert(mode) {
            bail!("duplicate EM mode {mode}");
        }
        if args.groups.is_none() && !["uniform", "cell", "pooled", "blend"].contains(&mode.as_str())
        {
            bail!("EM mode {mode} requires --groups");
        }
    }
    if args.emit.is_some() && !args.modes.is_empty() && !args.modes.iter().any(|m| m == "pooled") {
        bail!("--emit requires pooled among --modes");
    }
    if !args.mask.is_finite() || !(0.0..=1.0).contains(&args.mask) {
        bail!("--mask must be finite and between 0 and 1");
    }
    if !args.alpha.is_finite() || args.alpha < 0.0 {
        bail!("--alpha must be finite and non-negative");
    }
    if !args.group_alpha.is_finite() || args.group_alpha < 0.0 {
        bail!("--group-alpha must be finite and non-negative");
    }
    if !args.global_alpha.is_finite() || args.global_alpha < 0.0 {
        bail!("--global-alpha must be finite and non-negative");
    }
    if !args.convex_cell_weight.is_finite() || !(0.0..=1.0).contains(&args.convex_cell_weight) {
        bail!("--convex-cell-weight must be finite and between 0 and 1");
    }
    if !args.convex_group_weight.is_finite() || !(0.0..=1.0).contains(&args.convex_group_weight) {
        bail!("--convex-group-weight must be finite and between 0 and 1");
    }
    if args.convex_cell_weight + args.convex_group_weight > 1.0 {
        bail!("--convex-cell-weight plus --convex-group-weight must not exceed 1");
    }
    if !args.convex_group_prior.is_finite() || args.convex_group_prior < 0.0 {
        bail!("--convex-group-prior must be finite and non-negative");
    }
    if !args.dirichlet_cell_prior.is_finite() || args.dirichlet_cell_prior < 0.0 {
        bail!("--dirichlet-cell-prior must be finite and non-negative");
    }
    if !args.dirichlet_group_prior.is_finite() || args.dirichlet_group_prior < 0.0 {
        bail!("--dirichlet-group-prior must be finite and non-negative");
    }
    if !args.hybrid_depth_scale.is_finite() || args.hybrid_depth_scale <= 0.0 {
        bail!("--hybrid-depth-scale must be finite and greater than zero");
    }
    if !args.hybrid_depth_power.is_finite() || args.hybrid_depth_power <= 0.0 {
        bail!("--hybrid-depth-power must be finite and greater than zero");
    }
    if args.eager
        && (args.groups.is_some()
            || args.metrics_json.is_some()
            || args.candidate_genes_out.is_some())
    {
        bail!("--eager does not support hierarchical groups or machine-readable EM outputs");
    }
    if args.star
        && (args.groups.is_some()
            || args.metrics_json.is_some()
            || args.candidate_genes_out.is_some())
    {
        bail!("--star does not support hierarchical groups or machine-readable EM outputs");
    }
    let anno = anno::Annotation::from_path(&args.gtf)?;
    if args.star {
        let x = read_archive(&args.archive)?;
        if let Some(note) = umi_filter_note(UmiFilter::Starsolo, &x) {
            eprintln!("note: {note}");
        }
        let m = crate::rows::em_star_matrix(&x, &anno, args.gene_full, args.solo_strand.into())?;
        let out_dir = args.emit.as_ref().context("--star requires --emit")?;
        let barcodes = args
            .barcodes
            .as_ref()
            .context("--star requires --barcodes")?;
        let bc_text = std::fs::read_to_string(barcodes)?;
        let out_barcodes: Vec<&str> = bc_text
            .lines()
            .map(|l| l.trim())
            .filter(|l| !l.is_empty())
            .collect();
        std::fs::create_dir_all(out_dir)?;
        let mut feat =
            std::io::BufWriter::new(std::fs::File::create(out_dir.join("features.tsv"))?);
        for (id, name) in anno.gene_ids.iter().zip(&anno.gene_names) {
            writeln!(feat, "{id}\t{name}\tGene Expression")?;
        }
        std::fs::write(out_dir.join("barcodes.tsv"), out_barcodes.join("\n") + "\n")?;
        let mut triplets: Vec<(u32, u32, f64)> = Vec::with_capacity(m.len());
        let cells = x.barcodes();
        let columns = cells.columns(&out_barcodes)?;
        for ((cell, gene), v) in m {
            let Some(column) = columns[cell as usize] else {
                bail!("barcode {} not in output list", cells.text(cell))
            };
            triplets.push((gene, column, v));
        }
        triplets.par_sort_unstable_by(|a, b| (a.0, a.1).cmp(&(b.0, b.1)));
        let mut mtx =
            std::io::BufWriter::new(std::fs::File::create(out_dir.join("UniqueAndMult-EM.mtx"))?);
        writeln!(mtx, "%%MatrixMarket matrix coordinate real general")?;
        writeln!(mtx, "%")?;
        writeln!(
            mtx,
            "{} {} {}",
            anno.gene_ids.len(),
            out_barcodes.len(),
            triplets.len()
        )?;
        // Parallel line formatting; the float keeps std's {:.6} formatter for identical bytes.
        let blocks: Vec<String> = triplets
            .par_chunks(1 << 20)
            .map(|ch| {
                let mut s = String::with_capacity(ch.len() * 24);
                for (g, c, v) in ch {
                    push_u32(&mut s, g + 1);
                    s.push(' ');
                    push_u32(&mut s, c + 1);
                    s.push_str(&format!(" {v:.6}\n"));
                }
                s
            })
            .collect();
        for b in &blocks {
            mtx.write_all(b.as_bytes())?;
        }
        mtx.flush()?;
        feat.flush()?;
        std::fs::write(
            out_dir.join("metadata.json"),
            serde_json::to_vec_pretty(&serde_json::json!({
                "counting_model": if args.gene_full { "GeneFull" } else { "Gene" },
                "strand_policy": replay_strand_name(args.solo_strand),
                "algorithm": "STAR-style per-cell EM",
                "layer": "unique plus fractional multi-only counts",
                "umi_filter": UmiFilter::Starsolo.name(),
                "counting_unit": "unique replay UMIs after one-mismatch collapse plus fractional multi-only raw UMI classes",
                "archive": args.archive,
                "annotation": args.gtf,
            }))?,
        )?;
        eprintln!(
            "wrote UniqueAndMult-EM ({} entries) to {}",
            triplets.len(),
            out_dir.display()
        );
        exit_without_teardown();
    }
    let mut cals: Vec<(String, [[u64; 2]; 10], f64, u64)> = Vec::new();
    let mut metrics: Vec<crate::rows::PackedModeMetrics> = Vec::new();
    let mut paired_metrics: Vec<crate::rows::PackedPairedMetrics> = Vec::new();
    let mut group_names: Vec<String> = Vec::new();
    let mut group_eval_cells = 0usize;
    let mut evaluation_counts = serde_json::Value::Null;
    let mut support_storage = serde_json::Value::Null;
    let (recovered, cells) = if args.eager {
        let x = read_archive(&args.archive)?;
        let recovered = crate::rows::em_experiment(
            &x,
            &anno,
            args.mask,
            args.seed,
            args.alpha,
            args.plot.is_some().then_some(&mut cals),
            args.gene_full,
            args.solo_strand.into(),
        );
        (recovered, x.barcodes())
    } else {
        let mut archive = StreamingReplayArchive::open(&args.archive)?;
        let em = archive.packed_em_accumulator(
            &anno,
            args.gene_full,
            args.solo_strand.into(),
            support_memory_budget,
        )?;
        support_storage = em.support_storage();
        let packed = std::mem::take(&mut archive.x.cells);
        let cells = Barcodes::new(packed, archive.x.cell_names.take());
        let cell_of_class = archive.into_cell_of_class();
        let packed = em.finish(&cell_of_class, args.mask, args.seed)?;
        drop(cell_of_class);
        if let Some(path) = &args.candidate_genes_out {
            let genes = packed.candidate_gene_ids(&anno);
            let text = if genes.is_empty() {
                String::new()
            } else {
                genes.join("\n") + "\n"
            };
            std::fs::write(path, text)
                .with_context(|| format!("write candidate genes {}", path.display()))?;
            if args.candidate_genes_only {
                exit_without_teardown();
            }
        }
        let groups = args
            .groups
            .as_ref()
            .map(|path| read_em_groups(path, &cells, args.collapse_groups))
            .transpose()?;
        let evaluation_cells = args
            .eval_barcodes
            .as_ref()
            .map(|path| read_em_evaluation_barcodes(path, &cells))
            .transpose()?;
        let evaluation_cells = evaluation_cells
            .as_deref()
            .or_else(|| groups.as_ref().map(|g| g.eval_cell.as_slice()));
        group_eval_cells =
            evaluation_cells.map_or(cells.len(), |v| v.iter().filter(|b| **b).count());
        if let Some(groups) = &groups {
            group_names = groups.names.clone();
            eprintln!(
                "hierarchical EM: {} groups, {} scored cells{}",
                groups.names.len(),
                group_eval_cells,
                if args.collapse_groups {
                    " (collapse control)"
                } else {
                    ""
                }
            );
        }
        evaluation_counts = packed.evaluation_counts(evaluation_cells);
        let recovered = packed.run(
            &anno,
            args.alpha,
            groups.as_ref(),
            args.group_alpha,
            args.global_alpha,
            crate::rows::ConvexEmParams {
                cell_weight: args.convex_cell_weight,
                group_weight: args.convex_group_weight,
                group_prior: args.convex_group_prior,
            },
            args.convex_only,
            crate::rows::DirichletProxyParams {
                cell_prior: args.dirichlet_cell_prior,
                group_prior: args.dirichlet_group_prior,
            },
            args.dirichlet_only,
            crate::rows::DepthHybridParams {
                depth_scale: args.hybrid_depth_scale,
                depth_power: args.hybrid_depth_power,
            },
            args.hybrid_only,
            args.plot.is_some().then_some(&mut cals),
            args.metrics_json.is_some().then_some(&mut metrics),
            args.metrics_json.is_some().then_some(&mut paired_metrics),
            evaluation_cells,
            &args.modes,
        );
        (recovered, cells)
    };
    if let Some(path) = &args.metrics_json {
        let modes: Vec<serde_json::Value> = metrics
            .iter()
            .map(|m| {
                let denom = m.n.max(1) as f64;
                let evidence_depth_strata: Vec<serde_json::Value> = m
                    .evidence_depth
                    .iter()
                    .map(|depth| {
                        let depth_denom = depth.n.max(1) as f64;
                        serde_json::json!({
                            "name": depth.name,
                            "n": depth.n,
                            "top1_percent": 100.0 * depth.top1 as f64 / depth_denom,
                            "expected_accuracy_percent": 100.0 * depth.expected / depth_denom,
                            "negative_log_loss": depth.negative_log_loss / depth_denom,
                            "multiclass_brier": depth.brier / depth_denom,
                        })
                    })
                    .collect();
                serde_json::json!({
                    "name": m.name,
                    "n": m.n,
                    "top1_percent": 100.0 * m.top1 as f64 / denom,
                    "expected_accuracy_percent": 100.0 * m.expected / denom,
                    "negative_log_loss": m.negative_log_loss / denom,
                    "multiclass_brier": m.brier / denom,
                    "calibration_max_probability_deciles": m.calibration,
                    "evidence_depth_strata": evidence_depth_strata,
                })
            })
            .collect();
        let paired_comparisons: Vec<serde_json::Value> = paired_metrics
            .iter()
            .map(|pair| {
                serde_json::json!({
                    "candidate": pair.candidate,
                    "reference": pair.reference,
                    "n": pair.n,
                    "cells": pair.cells,
                    "mean_negative_log_loss_difference": pair.mean_negative_log_loss_difference,
                    "negative_log_loss_clustered_se": pair.negative_log_loss_clustered_se,
                    "negative_log_loss_ci95": pair.negative_log_loss_ci95,
                    "negative_log_loss_wins": pair.negative_log_loss_wins,
                    "mean_brier_difference": pair.mean_brier_difference,
                    "brier_clustered_se": pair.brier_clustered_se,
                    "brier_ci95": pair.brier_ci95,
                    "brier_wins": pair.brier_wins,
                    "top1_percentage_point_difference": pair.top1_percentage_point_difference,
                })
            })
            .collect();
        let mut document = serde_json::json!({
            "schema_version": 2,
            "archive": args.archive,
            "gtf": args.gtf,
            "mask_fraction": args.mask,
            "seed": args.seed,
            "blend_alpha": args.alpha,
            "group_alpha": args.group_alpha,
            "global_alpha": args.global_alpha,
            "convex_cell_weight": args.convex_cell_weight,
            "convex_group_weight": args.convex_group_weight,
            "convex_global_weight": 1.0 - args.convex_cell_weight - args.convex_group_weight,
            "convex_group_prior": args.convex_group_prior,
            "convex_only": args.convex_only,
            "convex_candidate_normalized": true,
            "convex_leave_one_cell_out_group": true,
            "dirichlet_proxy_cell_prior": args.dirichlet_cell_prior,
            "dirichlet_proxy_group_prior": args.dirichlet_group_prior,
            "dirichlet_proxy_only": args.dirichlet_only,
            "dirichlet_proxy_candidate_normalized": true,
            "dirichlet_proxy_leave_one_cell_out_group": true,
            "dirichlet_proxy_inference": "posterior_mean_screen_not_full_variational",
            "depth_hybrid_scale": args.hybrid_depth_scale,
            "depth_hybrid_power": args.hybrid_depth_power,
            "depth_hybrid_only": args.hybrid_only,
            "depth_hybrid_gate": "d^power/(d^power+scale^power) using mode-independent fitted unique candidate mass",
            "depth_hybrid_fixed_component": "candidate-normalized convex",
            "depth_hybrid_fixed_cell_weight": 0.2,
            "depth_hybrid_fixed_group_weight": 0.6,
            "depth_hybrid_fixed_sample_weight": 0.2,
            "depth_hybrid_fixed_group_prior": 80.0,
            "depth_hybrid_adaptive_component": "posterior-mean Dirichlet proxy",
            "depth_hybrid_adaptive_cell_prior": 64.0,
            "depth_hybrid_adaptive_group_prior": 80.0,
            "evidence_depth_definition": "sum of mode-independent fitted unique counts over the target candidate genes: 0-1, (1,4], (4,16], 16+",
            "groups_file": args.groups,
            "collapse_groups": args.collapse_groups,
            "group_names": group_names,
            "scored_cells": group_eval_cells,
            "modes": modes,
            "paired_comparisons": paired_comparisons,
        });
        document["counting_model"] =
            serde_json::json!(if args.gene_full { "GeneFull" } else { "Gene" });
        document["strand_policy"] = serde_json::json!(replay_strand_name(args.solo_strand));
        document["evaluation_counts"] = evaluation_counts;
        document["support_storage"] = support_storage;
        document["evaluation_barcodes_file"] = serde_json::json!(args.eval_barcodes);
        document["requested_modes"] = serde_json::json!(args.modes);
        std::fs::write(path, serde_json::to_vec_pretty(&document)?)
            .with_context(|| format!("write EM metrics {}", path.display()))?;
    }
    if let Some(plot_path) = &args.plot {
        if cals.is_empty() {
            bail!("--plot needs a masked run (--mask > 0) to have calibration counts");
        }
        crate::plots::em_plot(plot_path, &cals, "EM masked recovery: reliability")?;
        eprintln!("wrote {}", plot_path.display());
    }
    if let Some(out_dir) = &args.emit {
        let Some(rec) = recovered else {
            bail!("--emit requires --mask 0 (the impact run produces the layer)");
        };
        let barcodes = args
            .barcodes
            .as_ref()
            .context("--emit requires --barcodes")?;
        let bc_text = std::fs::read_to_string(barcodes)?;
        let out_barcodes: Vec<&str> = bc_text
            .lines()
            .map(|l| l.trim())
            .filter(|l| !l.is_empty())
            .collect();
        let columns = cells.columns(&out_barcodes)?;
        std::fs::create_dir_all(out_dir)?;
        let mut feat =
            std::io::BufWriter::new(std::fs::File::create(out_dir.join("features.tsv"))?);
        for (id, name) in anno.gene_ids.iter().zip(&anno.gene_names) {
            writeln!(feat, "{id}\t{name}\tGene Expression")?;
        }
        std::fs::write(out_dir.join("barcodes.tsv"), out_barcodes.join("\n") + "\n")?;
        let mut triplets: Vec<(u32, u32, f64)> = Vec::with_capacity(rec.len());
        for ((cell, gene), v) in rec {
            let Some(column) = columns[cell as usize] else {
                bail!("barcode {} not in output list", cells.text(cell))
            };
            triplets.push((gene, column, v));
        }
        triplets.par_sort_unstable_by(|a, b| (a.0, a.1).cmp(&(b.0, b.1)));
        let mut mtx = std::io::BufWriter::new(std::fs::File::create(out_dir.join("em.mtx"))?);
        writeln!(mtx, "%%MatrixMarket matrix coordinate real general")?;
        writeln!(
            mtx,
            "% additive EM-recovered multimapper layer; exact-replay matrices unchanged"
        )?;
        writeln!(
            mtx,
            "{} {} {}",
            anno.gene_ids.len(),
            out_barcodes.len(),
            triplets.len()
        )?;
        // Parallel line formatting; the float keeps std's {:.4} formatter for identical bytes.
        let blocks: Vec<String> = triplets
            .par_chunks(1 << 20)
            .map(|ch| {
                let mut s = String::with_capacity(ch.len() * 20);
                for (g, c, v) in ch {
                    push_u32(&mut s, g + 1);
                    s.push(' ');
                    push_u32(&mut s, c + 1);
                    s.push_str(&format!(" {v:.4}\n"));
                }
                s
            })
            .collect();
        for b in &blocks {
            mtx.write_all(b.as_bytes())?;
        }
        mtx.flush()?;
        feat.flush()?;
        std::fs::write(
            out_dir.join("metadata.json"),
            serde_json::to_vec_pretty(&serde_json::json!({
                "counting_model": if args.gene_full { "GeneFull" } else { "Gene" },
                "strand_policy": replay_strand_name(args.solo_strand),
                "counting_unit": "fractional responsibility per UMI class before one-mismatch collapse",
                "layer": "additive multi-only classes",
                "archive": args.archive,
                "annotation": args.gtf,
            }))?,
        )?;
        eprintln!(
            "wrote {} recovered entries to {}",
            triplets.len(),
            out_dir.display()
        );
    }
    exit_without_teardown();
}

struct DigestingWriter<W> {
    inner: W,
    hasher: blake3::Hasher,
    bytes: u64,
}

impl<W> DigestingWriter<W> {
    fn new(inner: W) -> Self {
        Self {
            inner,
            hasher: blake3::Hasher::new(),
            bytes: 0,
        }
    }
}

impl<W: Write> Write for DigestingWriter<W> {
    fn write(&mut self, buffer: &[u8]) -> std::io::Result<usize> {
        let written = self.inner.write(buffer)?;
        self.hasher.update(&buffer[..written]);
        self.bytes = self.bytes.saturating_add(written as u64);
        Ok(written)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

/// Write one output file. Its identity is worked out on the way if a report needs it.
fn write_output(
    out_dir: &Path,
    name: &str,
    identify: bool,
    write: impl FnOnce(&mut dyn Write) -> Result<()>,
) -> Result<Option<ArtifactFileIdentity>> {
    let path = out_dir.join(name);
    let file = std::fs::File::create(&path)
        .with_context(|| format!("creating replay artifact {}", path.display()))?;
    let mut file = std::io::BufWriter::new(file);
    if !identify {
        write(&mut file)?;
        file.flush()?;
        return Ok(None);
    }
    let mut writer = DigestingWriter::new(file);
    write(&mut writer)?;
    writer.flush()?;
    Ok(Some(ArtifactFileIdentity {
        name: name.to_owned(),
        bytes: writer.bytes,
        blake3: writer.hasher.finalize().to_hex().to_string(),
    }))
}

fn write_features(writer: &mut dyn Write, anno: &anno::Annotation) -> Result<()> {
    for (id, name) in anno.gene_ids.iter().zip(&anno.gene_names) {
        writeln!(writer, "{id}\t{name}\tGene Expression")?;
    }
    Ok(())
}

/// The columns of a matrix.
struct Columns<'a> {
    barcodes: Vec<&'a str>,
    /// Column of every cell whose barcode is listed.
    of_cells: Vec<Option<u32>>,
}

impl<'a> Columns<'a> {
    /// `text` lists one barcode per line.
    fn new(text: &'a str, x: &Extracted) -> Result<Self> {
        let lines = text.par_lines().map(str::trim);
        let barcodes: Vec<_> = lines.filter(|line| !line.is_empty()).collect();
        let of_cells = x.barcodes().columns(&barcodes)?;
        Ok(Self { barcodes, of_cells })
    }
}

/// The barcodes of all cells, one per line in alphabetical order.
fn all_barcodes(x: &Extracted) -> String {
    let mut names: Vec<String> = x.barcodes().names().collect();
    names.par_sort_unstable();
    names.join("\n")
}

/// Write the lists of genes and barcodes that a matrix refers to.
fn write_axes(
    anno: &anno::Annotation,
    barcodes: &[&str],
    out_dir: &Path,
    identify: bool,
) -> Result<Vec<ArtifactFileIdentity>> {
    let features = |writer: &mut dyn Write| write_features(writer, anno);
    let columns = |writer: &mut dyn Write| {
        writer.write_all((barcodes.join("\n") + "\n").as_bytes())?;
        Ok(())
    };
    let files = [
        write_output(out_dir, "features.tsv", identify, features)?,
        write_output(out_dir, "barcodes.tsv", identify, columns)?,
    ];
    Ok(files.into_iter().flatten().collect())
}

/// Counts by gene and column, in this order, for the cells whose barcode is listed.
fn matrix_entries<T: Copy + Ord + Send + Sync>(
    counts: &[((u32, u32), T)],
    x: &Extracted,
    columns: &Columns<'_>,
    ignore_unlisted: bool,
) -> Result<Vec<(u32, u32, T)>> {
    let entries: Vec<_> = counts
        .par_iter()
        .map(|&((cell, gene), count)| Some((gene, columns.of_cells[cell as usize]?, count)))
        .collect();
    let unlisted = entries.iter().position(Option::is_none);
    if let Some(i) = unlisted.filter(|_| !ignore_unlisted) {
        bail!("barcode {} not in output list", x.barcodes().text(counts[i].0 .0));
    }
    let mut entries: Vec<_> = entries.into_iter().flatten().collect();
    entries.par_sort_unstable();
    Ok(entries)
}

/// Write `(row, column, value)` entries, given as text blocks, as a Matrix Market file.
fn write_matrix(
    writer: &mut dyn Write,
    anno: &anno::Annotation,
    barcode_count: usize,
    entry_count: usize,
    blocks: &[String],
) -> Result<()> {
    writeln!(writer, "%%MatrixMarket matrix coordinate integer general")?;
    writeln!(writer, "%")?;
    writeln!(writer, "{} {barcode_count} {entry_count}", anno.gene_ids.len())?;
    write_blocks(writer, blocks)
}

fn write_blocks(writer: &mut dyn Write, blocks: &[String]) -> Result<()> {
    for block in blocks {
        writer.write_all(block.as_bytes())?;
    }
    Ok(())
}

/// One line per entry: gene and barcode numbers, counted from 1, and a value.
fn entry_lines<T: Sync>(
    entries: &[T],
    entry: impl Fn(&T) -> (u32, u32, u32) + Sync,
) -> Vec<String> {
    entries
        .par_chunks(1 << 20)
        .map(|chunk| {
            let mut text = String::with_capacity(chunk.len() * 16);
            for (gene, cell, value) in chunk.iter().map(&entry) {
                push_u32(&mut text, gene + 1);
                text.push(' ');
                push_u32(&mut text, cell + 1);
                text.push(' ');
                push_u32(&mut text, value);
                text.push('\n');
            }
            text
        })
        .collect()
}

/// STARsolo Velocyto layout: features/barcodes plus spliced/unspliced/ambiguous.mtx sharing one
/// (gene, cell) entry set. Uniform reporting hashes bytes during the existing write pass.
fn emit_velocity(
    counts: &VelocityCounts,
    x: &Extracted,
    anno: &anno::Annotation,
    columns: &Columns<'_>,
    out_dir: &Path,
    report: bool,
    ignore_unlisted: bool,
) -> Result<Option<ReplayArtifactManifest>> {
    let barcodes = &columns.barcodes;
    std::fs::create_dir_all(out_dir)?;
    let matrix_names = ["spliced.mtx", "unspliced.mtx", "ambiguous.mtx"];
    let write_counts = || -> Result<_> {
        let entries = matrix_entries(counts, x, columns, ignore_unlisted)?;
        let write = |component: usize| match matrix_names.get(component) {
            Some(name) => {
                let blocks =
                    entry_lines(&entries, |(gene, cell, (n, _))| (*gene, *cell, n[component]));
                write_output(out_dir, name, report, |writer| {
                    write_matrix(writer, anno, barcodes.len(), entries.len(), &blocks)
                })
            }
            None => {
                let blocks = entry_lines(&entries, |(gene, cell, (_, complete))| {
                    (*gene, *cell, u32::from(*complete))
                });
                let name = "entries.complete.tsv";
                write_output(out_dir, name, report, |writer| write_blocks(writer, &blocks))
            }
        };
        let files: Vec<_> =
            (0..=matrix_names.len()).into_par_iter().map(write).collect::<Result<_>>()?;
        Ok((files, entries.len()))
    };
    let (axes, written) =
        rayon::join(|| write_axes(anno, barcodes, out_dir, report), write_counts);
    let (mut files, (matrices, n_entries)) = (axes?, written?);
    files.extend(matrices.into_iter().flatten());
    Ok(report.then(|| {
        let matrices: Vec<MexManifest> = matrix_names
            .iter()
            .map(|name| MexManifest {
                format: "matrix_market_coordinate".into(),
                matrix: (*name).to_owned(),
                features: "features.tsv".into(),
                barcodes: "barcodes.tsv".into(),
                feature_count: anno.gene_ids.len(),
                barcode_count: barcodes.len(),
                nonzero_count: n_entries,
                index_base: 1,
                value_type: "integer".into(),
            })
            .collect();
        ReplayArtifactManifest {
            // Keep the ordinary MEX manifest at metadata.data's top level so existing
            // readers can open the spliced component directly. The complete component list is
            // additive metadata for velocity-aware clients.
            primary: matrices[0].clone(),
            transactional_publication: false,
            completion_marker: "metadata.json",
            matrices,
            files,
        }
    }))
}

fn emit_matrix(
    counts: &[((u32, u32), u32)],
    x: &Extracted,
    anno: &anno::Annotation,
    columns: &Columns<'_>,
    out_dir: &Path,
    report: bool,
    ignore_unlisted: bool,
) -> Result<Option<ReplayArtifactManifest>> {
    let barcodes = &columns.barcodes;
    std::fs::create_dir_all(out_dir)?;
    let write_counts = || -> Result<_> {
        let entries = matrix_entries(counts, x, columns, ignore_unlisted)?;
        let blocks = entry_lines(&entries, |t| *t);
        let file = write_output(out_dir, "matrix.mtx", report, |writer| {
            write_matrix(writer, anno, barcodes.len(), entries.len(), &blocks)
        })?;
        Ok((file, entries.len()))
    };
    let (axes, written) =
        rayon::join(|| write_axes(anno, barcodes, out_dir, report), write_counts);
    let (mut files, (matrix, n_entries)) = (axes?, written?);
    files.extend(matrix);
    Ok(report.then(|| {
        let primary = MexManifest {
            format: "matrix_market_coordinate".into(),
            matrix: "matrix.mtx".into(),
            features: "features.tsv".into(),
            barcodes: "barcodes.tsv".into(),
            feature_count: anno.gene_ids.len(),
            barcode_count: barcodes.len(),
            nonzero_count: n_entries,
            index_base: 1,
            value_type: "integer".into(),
        };
        ReplayArtifactManifest {
            // This flattened manifest is the established gravlax-output MEX metadata shape.
            primary: primary.clone(),
            transactional_publication: false,
            completion_marker: "metadata.json",
            matrices: vec![primary],
            files,
        }
    }))
}

/// Append a u32's decimal digits — byte-identical to `format!("{v}")`, without the formatter.
#[inline]
fn push_u32(s: &mut String, mut v: u32) {
    let mut buf = [0u8; 10];
    let mut i = buf.len();
    loop {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    s.push_str(std::str::from_utf8(&buf[i..]).unwrap());
}

/// Print the bytes that each column of the molecule chunks takes.
pub(crate) fn print_columns(columns: &ColumnBits) {
    println!("{:<20} {:>12}", "molecule column", "bytes");
    for ((_, name, _), bits) in COLUMNS.iter().zip(columns) {
        if *bits > 0.0 {
            println!("{name:<20} {:>12.0}", bits / 8.0);
        }
    }
}

pub fn run_ingest(args: IngestArgs) -> Result<()> {
    validate_alignment_args(&args)?;
    let umi_cfg = resolve_umi_extract_config(args.umi_codec, args.umi_edges, args.umi_hamming)?;
    let chunk_bp = args
        .chunk_mb
        .checked_mul(1_000_000)
        .context("--chunk-mb exceeds the supported coordinate range")?;
    let bam_tag_spec = match args.barcode_source {
        BarcodeSourceArg::Whitelist => {
            if args.whitelist.is_none() {
                bail!("--whitelist is required unless --barcode-source bam-tags");
            }
            None
        }
        BarcodeSourceArg::BamTags => {
            if args.whitelist.is_some() {
                bail!("--whitelist cannot be used with --barcode-source bam-tags");
            }
            let cb_tag = parse_sam_tag(&args.cb_tag, "--cb-tag")?;
            let ub_tag = parse_sam_tag(&args.ub_tag, "--ub-tag")?;
            Some((cb_tag, ub_tag))
        }
    };
    if args.keep_uncorrected && args.barcode_source != BarcodeSourceArg::Whitelist {
        bail!("--keep-uncorrected requires --whitelist: barcodes from BAM tags are not corrected");
    }
    let reporting = preflight_artifact_report(&args.report, &[&args.out])?;
    if reporting {
        path_parameter(&args.bam)?;
        if let Some(whitelist) = &args.whitelist {
            path_parameter(whitelist)?;
        }
        if let Some(genome) = &args.genome {
            path_parameter(genome)?;
        }
    }
    let t0 = std::time::Instant::now();
    // Every newly ingested archive is logical molecular-evidence v2. Snapshot the whitelist (when
    // using whitelist mode) and derive the BAM identity from the same held file that supplies
    // extraction so the root-bound manifest never describes a path reopened after evidence creation.
    let mut whitelist_snapshot = args
        .whitelist
        .as_deref()
        .map(stable_utf8_file)
        .transpose()?;
    let genome_input_thread = args.genome.as_deref().map(start_genome_input).transpose()?;
    // Genome hashing overlaps BAM extraction; joined (and validated) before the meta is written.
    let barcodes = match bam_tag_spec {
        None => {
            let snapshot = whitelist_snapshot.as_mut().expect("whitelist presence validated");
            BarcodeMode::Whitelist(parse_whitelist_text_strict(&std::mem::take(&mut snapshot.0))?)
        }
        Some((cb_tag, ub_tag)) => BarcodeMode::BamTags {
            cb_tag,
            ub_tag,
            reject_n_cb: args.reject_n_cb,
        },
    };
    let mut extraction = extract::extract(
        &args.bam,
        barcodes,
        &ExtractOptions {
            locus_gap: args.locus_gap,
            identity: true,
            terminal_tails: args.terminal_tails,
            all_geometries: args.geometry_fidelity,
            class_chroms: umi_cfg.needs_class_chroms(),
            tile_bp: chunk_bp,
            max_chunk_records: args.chunk_records,
            keep_uncorrected: args.keep_uncorrected,
        },
    )?;
    let extracted_identity = extraction.required_identity()?;
    let bam_programs = std::mem::take(&mut extraction.programs);
    let mut store = extraction.evidence;
    let umis = store.umi_evidence(umi_cfg)?;
    store.drop_umis();
    let uncorrected = extraction
        .uncorrected
        .map(|mut store| -> Result<_> {
            let umis = store.umi_evidence(umi_cfg)?;
            store.drop_umis();
            Ok((store, umis))
        })
        .transpose()?;
    crate::allocator::release_free_memory();
    let bam_identity = FileContentIdentity {
        scheme: "full-file-blake3-v1",
        blake3: extracted_identity.blake3,
        bytes: extracted_identity.bytes,
    };
    let n_edges = match &umis {
        UmiEvidence::Edges(edges) => edges.len() as u64,
        UmiEvidence::Hybrid(_) => 0,
    };
    eprintln!(
        "extracted: {} molecules, {} edges, {} cells, {} splice chains, {} multimapper patterns, {} classes ({:.1}s)",
        store.n_records,
        n_edges,
        store.n_cells(),
        store.chains.len(),
        store.patterns.len(),
        store.n_classes,
        t0.elapsed().as_secs_f32()
    );
    if let Some((store, _)) = &uncorrected {
        eprintln!(
            "uncorrected barcodes: {} molecules of {} barcodes, {} classes",
            store.n_records,
            store.n_cells(),
            store.n_classes
        );
    }
    if let UmiEvidence::Hybrid(section) = &umis {
        let s = &section.stats;
        eprintln!(
            "umi hybrid (L={}, d={}, scope={}): empty={} cells, local_edges={} cells ({} edges), concrete_raw={} cells, concrete_delta={} cells ({} classes), short_circuited={}",
            s.umi_len,
            s.hamming_d,
            s.edge_scope,
            s.cells_empty,
            s.cells_local_edges,
            s.stored_local_edges,
            s.cells_concrete_raw,
            s.cells_concrete_delta,
            s.classes_concrete_umis,
            s.short_circuited_cells
        );
    }
    let mut genome_file_identity = None;
    let genome_sig = match genome_input_thread {
        Some(thread) => {
            let (sig, identity) = thread
                .join()
                .map_err(|_| anyhow::anyhow!("genome input thread panicked"))??;
            genome_file_identity = Some(identity);
            Some(sig)
        }
        None => None,
    };
    let genome_sig = match genome_sig {
        Some(sig) => {
            let missing: Vec<&String> = store
                .chrom_names
                .iter()
                .filter(|n| sig.contig(n).is_none())
                .collect();
            if !missing.is_empty() {
                bail!(
                    "--genome does not look like the alignment reference: {} BAM contig(s) absent \
                     from the FASTA (first: {})",
                    missing.len(),
                    missing[0]
                );
            }
            eprintln!(
                "genome signature: {} contigs, digest {}",
                sig.contigs.len(),
                &sig.digest[..16]
            );
            Some(sig)
        }
        None => None,
    };

    let catalogue_role = match args.junction_discovery {
        JunctionDiscoveryArg::PerLibraryTwoPass => Some(JunctionCatalogueRole::PerLibraryPass1),
        JunctionDiscoveryArg::FrozenCatalogue => Some(JunctionCatalogueRole::FrozenExternal),
        JunctionDiscoveryArg::OnePass | JunctionDiscoveryArg::Unspecified => None,
    };
    let (catalogue, junction_catalogue_bytes) = match (&args.junction_catalogue, catalogue_role) {
        (Some(path), Some(role)) => {
            let (catalogue, bytes) = junction_catalogue(path, role)?;
            (Some(catalogue), Some(bytes))
        }
        (None, None) => (None, None),
        _ => unreachable!("alignment argument validation enforces catalogue mode"),
    };
    let alignment_annotation = args
        .alignment_annotation
        .as_deref()
        .map(declared_alignment_file)
        .transpose()?;
    let ordered_inputs = args
        .alignment_inputs
        .iter()
        .map(|path| declared_alignment_file(path))
        .collect::<Result<Vec<_>>>()?;
    let alignment_log = args
        .alignment_log
        .as_deref()
        .map(declared_alignment_file)
        .transpose()?;
    let junction_discovery = args.junction_discovery.into();
    let genome_reference_binding = match (&genome_file_identity, &genome_sig) {
        (Some(identity), Some(signature)) => Some(GenomeReferenceBinding::new(
            GenomeBindingAction::IngestArchive,
            verified_identity(identity),
            signature.clone(),
        )),
        (None, None) => None,
        _ => unreachable!("genome signature and exact identity are produced together"),
    };
    let manifest = AlignmentProvenanceManifest {
        schema: ALIGNMENT_PROVENANCE_SCHEMA.into(),
        molecular_evidence_schema: MOLECULAR_EVIDENCE_SCHEMA.into(),
        alignment: AlignmentDeclaration {
            status: if junction_discovery == JunctionDiscoveryMode::Unspecified {
                ProvenanceStatus::Unspecified
            } else {
                ProvenanceStatus::DeclaredByCaller
            },
            junction_discovery,
            programs: bam_programs,
            junction_catalogue: catalogue,
            alignment_annotation,
            ordered_inputs,
            alignment_log,
            chemistry: args.alignment_chemistry.clone(),
            chemistry_status: if args.alignment_chemistry.is_some() {
                ProvenanceStatus::DeclaredByCaller
            } else {
                ProvenanceStatus::Unspecified
            },
            index_identity: args.alignment_index_identity.clone(),
            index_identity_status: if args.alignment_index_identity.is_some() {
                ProvenanceStatus::DeclaredByCaller
            } else {
                ProvenanceStatus::Unspecified
            },
        },
        inputs: AlignmentInputs {
            bam: verified_identity(&bam_identity),
            whitelist: whitelist_snapshot
                .as_ref()
                .map(|(_, id)| verified_identity(id)),
            genome_fasta: genome_file_identity.as_ref().map(verified_identity),
            genome_signature: genome_sig.clone(),
            genome_relationship_status: if genome_sig.is_some() {
                ProvenanceStatus::DeclaredByCaller
            } else {
                ProvenanceStatus::Unspecified
            },
        },
        ingest: IngestProvenance {
            program: "aie".into(),
            version: env!("CARGO_PKG_VERSION").into(),
            locus_gap: args.locus_gap,
            chunk_bp,
            zstd_level: args.zstd_level,
            molecule_chunk_streams: CODEC_STREAMS,
            molecule_codec: CODEC.into(),
            barcode_correction: match args.barcode_source {
                BarcodeSourceArg::Whitelist => "unique-hamming1-quality-pseudocount-v1".into(),
                BarcodeSourceArg::BamTags => format!(
                    "bam-tags-v1:{}/{}{}",
                    args.cb_tag,
                    args.ub_tag,
                    if args.reject_n_cb { ":reject-n-cb" } else { "" }
                ),
            },
            umi_classes: match umi_cfg {
                UmiExtractConfig::GlobalEdges => {
                    "global-cell-umi-equivalence-with-1mm-edges-v1".into()
                }
                UmiExtractConfig::CellHybrid {
                    hamming_d,
                    edge_scope,
                } => format!(
                    "{}:d{}:{}",
                    crate::umicodec::ENCODING_IDS[1],
                    hamming_d,
                    edge_scope.as_str()
                ),
            },
            unique_chain_reduction: if args.geometry_fidelity {
                "distinct-unique-geometries-v1"
            } else {
                "junction-chain-span-extremes-v1"
            }
            .into(),
            multimapper_reduction: "primary-relative-placement-pattern-v1".into(),
            terminal_tail_rule: args
                .terminal_tails
                .then(|| terminal_tail::TERMINAL_TAIL_RULE.into()),
        },
    };
    manifest.validate()?;
    let options = WriteOptions {
        level: args.zstd_level,
        chunk_bp,
        chunk_records: args.chunk_records,
        access_index: args.access_index,
        terminal_tails: args.terminal_tails,
        genome_sig: genome_sig.as_ref(),
        alignment_provenance: Some(&manifest),
        junction_catalogue_bytes: junction_catalogue_bytes.as_deref(),
        genome_reference_binding: genome_reference_binding.as_ref(),
        uncorrected: false,
    };
    let write = |writer| -> Result<_> {
        let (mut writer, written) = write_archive_sections(&store, &umis, writer, &options)?;
        if let Some((store, umis)) = &uncorrected {
            let options = WriteOptions {
                uncorrected: true,
                ..options
            };
            writer.begin_uncorrected()?;
            writer = write_archive_sections(store, umis, writer, &options)?.0;
        }
        Ok((writer, written))
    };
    let (acct, written, output_identity) = if reporting {
        let (temporary, writer) = temporary_ingest_writer(&args.out, args.zstd_level)?;
        let staging_guard = writer.try_clone_file()?;
        let result = (|| -> Result<_> {
            let (writer, written) = write(writer)?;
            let (accounting, output_file, commitment) = writer.finish_with_file()?;
            let output_reader = SectionReader::from_file(output_file.try_clone()?)?;
            if output_reader.content_commitment() != Some(commitment) {
                bail!("finished ingest archive differs from its computed root commitment");
            }
            let identity = archive_identity(&output_reader)?;
            let uncorrected = UncorrectedSummary::of(&output_reader)?;
            let outcome = install_open_file_no_clobber(
                &output_file,
                &temporary,
                &args.out,
                Durability::FileAndDirectory,
            )?;
            for warning in outcome.warnings {
                eprintln!("warning: {warning}");
            }
            Ok((accounting, written, Some((identity, uncorrected))))
        })();
        if result.is_err() {
            warn_on_failed_staging_cleanup(&temporary, &staging_guard);
        }
        result?
    } else {
        let writer = SectionWriter::create(&args.out, args.zstd_level)?;
        let (writer, written) = write(writer)?;
        (writer.finish()?, written, None)
    };
    let main = acct
        .iter()
        .position(|section| section.0.starts_with(UNCORRECTED_PREFIX))
        .unwrap_or(acct.len());
    let (main_acct, uncorrected_acct) = acct.split_at(main);
    let bytes = |acct: &[(String, u64, u64)]| acct.iter().map(|(_, _, c)| *c).sum::<u64>();
    let total = bytes(main_acct);
    if !reporting {
        println!("{:<14} {:>12} {:>12}", "section", "raw", "zstd");
        for (n, r, c) in main_acct {
            println!("{n:<14} {r:>12} {c:>12}");
        }
        print_columns(&written.columns);
        println!(
            "{:<14} {:>12} {:>12}  ({:.2} bits/molecule over {} molecules)",
            "TOTAL",
            "",
            total,
            8.0 * total as f64 / store.n_records.max(1) as f64,
            store.n_records
        );
        if let Some((store, _)) = &uncorrected {
            println!(
                "{:<14} {:>12} {:>12}  (uncorrected barcodes: {} molecules in {} more sections)",
                "REGION",
                "",
                bytes(uncorrected_acct),
                store.n_records,
                uncorrected_acct.len()
            );
        }
        println!(
            "wrote {} ({} bytes)",
            args.out.display(),
            std::fs::metadata(&args.out)?.len()
        );
        return Ok(());
    }

    let (output_identity, uncorrected_summary) =
        output_identity.expect("reporting ingest captured held output identity");
    let mut inputs = BTreeMap::new();
    inputs.insert("bam", bam_identity);
    if let Some((_, identity)) = whitelist_snapshot {
        inputs.insert("whitelist", identity);
    }
    if let Some(identity) = genome_file_identity {
        inputs.insert("genome", identity);
    }
    let raw_section_bytes = main_acct.iter().try_fold(0u64, |sum, (_, raw, _)| {
        sum.checked_add(*raw)
            .context("raw section byte count overflow")
    })?;
    #[derive(Serialize)]
    struct IngestSummary<'a> {
        inputs: &'a BTreeMap<&'static str, FileContentIdentity>,
        output_archive: &'a ArchiveContentIdentity,
        molecules: u64,
        edges: u64,
        cells: u64,
        splice_chains: u64,
        patterns: u64,
        umi_classes: u64,
        sections: u64,
        raw_section_bytes: u64,
        compressed_payload_bytes: u64,
        bits_per_molecule: f64,
        genome_signature: Option<&'a evidence_io::genome::GenomeSig>,
        molecular_evidence_schema: &'static str,
        alignment_provenance: &'a AlignmentProvenanceManifest,
        terminal_tail_status: &'static str,
        terminal_tail: Option<&'a TerminalTailMetadata>,
        genome_reference_binding: Option<&'a GenomeReferenceBinding>,
        #[serde(skip_serializing_if = "Option::is_none")]
        uncorrected_barcodes: Option<&'a UncorrectedSummary>,
    }
    let summary = IngestSummary {
        inputs: &inputs,
        output_archive: &output_identity,
        molecules: store.n_records,
        edges: n_edges,
        cells: store.n_cells() as u64,
        splice_chains: store.chains.len() as u64,
        patterns: store.patterns.len() as u64,
        umi_classes: store.n_classes as u64,
        sections: main_acct.len() as u64,
        raw_section_bytes,
        compressed_payload_bytes: total,
        bits_per_molecule: 8.0 * total as f64 / store.n_records.max(1) as f64,
        genome_signature: genome_sig.as_ref(),
        molecular_evidence_schema: MOLECULAR_EVIDENCE_SCHEMA,
        alignment_provenance: &manifest,
        terminal_tail_status: if written.terminal_tails.is_some() {
            "available"
        } else {
            "unavailable"
        },
        terminal_tail: written.terminal_tails.as_ref(),
        genome_reference_binding: genome_reference_binding.as_ref(),
        uncorrected_barcodes: uncorrected_summary.as_ref(),
    };
    let mut parameters = BTreeMap::new();
    parameters.insert("bam".into(), path_parameter(&args.bam)?);
    if let Some(whitelist) = &args.whitelist {
        parameters.insert("whitelist".into(), path_parameter(whitelist)?);
    }
    if args.barcode_source == BarcodeSourceArg::BamTags {
        parameters.insert(
            "barcode_source".into(),
            serde_json::json!(barcode_source_name(args.barcode_source)),
        );
        parameters.insert("cb_tag".into(), serde_json::json!(args.cb_tag));
        parameters.insert("ub_tag".into(), serde_json::json!(args.ub_tag));
        parameters.insert("reject_n_cb".into(), serde_json::json!(args.reject_n_cb));
    }
    if args.keep_uncorrected {
        parameters.insert("keep_uncorrected".into(), serde_json::json!(true));
    }
    parameters.insert("output".into(), output_path_parameter(&args.out)?);
    parameters.insert("locus_gap".into(), serde_json::json!(args.locus_gap));
    parameters.insert("zstd_level".into(), serde_json::json!(args.zstd_level));
    parameters.insert("chunk_mb".into(), serde_json::json!(args.chunk_mb));
    parameters.insert(
        "terminal_tails".into(),
        serde_json::json!(args.terminal_tails),
    );
    parameters.insert(
        "junction_discovery".into(),
        serde_json::json!(junction_discovery_name(args.junction_discovery)),
    );
    if let Some(genome) = &args.genome {
        parameters.insert("genome".into(), path_parameter(genome)?);
    }
    if let Some(catalogue) = &args.junction_catalogue {
        parameters.insert("junction_catalogue".into(), path_parameter(catalogue)?);
    }
    if let Some(annotation) = &args.alignment_annotation {
        parameters.insert("alignment_annotation".into(), path_parameter(annotation)?);
    }
    if let Some(identity) = &args.alignment_index_identity {
        parameters.insert(
            "alignment_index_identity".into(),
            serde_json::json!(identity),
        );
    }
    if !args.alignment_inputs.is_empty() {
        let inputs = args
            .alignment_inputs
            .iter()
            .map(|path| path_parameter(path))
            .collect::<Result<Vec<_>>>()?;
        parameters.insert("alignment_inputs".into(), serde_json::Value::Array(inputs));
    }
    if let Some(log) = &args.alignment_log {
        parameters.insert("alignment_log".into(), path_parameter(log)?);
    }
    if let Some(chemistry) = &args.alignment_chemistry {
        parameters.insert("alignment_chemistry".into(), serde_json::json!(chemistry));
    }
    let context = report_context(
        vec![output_identity.provenance_identity()],
        parameters,
        Vec::new(),
    );
    let schema = section_table_schema()?;
    let format = args
        .report
        .report_format
        .expect("report format preflighted");
    write_artifact_report(&args.report, |writer| {
        let mut bundle = StreamingBundleWriter::new_with_summary(
            writer,
            INGEST_REPORT_SCHEMA,
            format.into(),
            &context,
            &summary,
        )?;
        bundle.write_table("sections", &schema, None, |table| {
            for (name, raw, compressed) in &acct {
                table.write_row_with(|row| {
                    row.string(name)?;
                    row.uint64(*raw)?;
                    row.uint64(*compressed)
                })?;
            }
            Ok(())
        })?;
        bundle.finish()?;
        Ok(())
    })?;
    Ok(())
}

/// Velocyto counts and where they come from.
struct VelocityRun<'a> {
    counts: (VelocityCounts, u64),
    x: &'a Extracted,
    molecules: usize,
    anno: &'a anno::Annotation,
    columns: &'a Columns<'a>,
    annotation_identity: Option<&'a DigestIdentity>,
    /// Of an archive, or of a BAM.
    archive_identity: Option<&'a ArchiveContentIdentity>,
    raw_identity: Option<&'a FileContentIdentity>,
    /// Seconds until the input was open.
    t_load: f32,
}

pub fn run_replay_rows(args: ReplayRowsArgs) -> Result<()> {
    let reporting = preflight_artifact_report(&args.report, &[&args.out_dir])?;
    if reporting {
        path_parameter(&args.input)?;
        path_parameter(&args.gtf)?;
        if let Some(barcodes) = &args.barcodes {
            path_parameter(barcodes)?;
        }
        if let Some(whitelist) = &args.whitelist {
            path_parameter(whitelist)?;
        }
    }
    let metadata_path = if reporting && !args.audit_multigene {
        Some(preflight_replay_metadata(
            &args.out_dir,
            args.report.report_output.as_deref(),
            args.velocity,
        )?)
    } else {
        None
    };
    let barcode_snapshot = match &args.barcodes {
        Some(barcodes) if reporting && !args.audit_multigene => Some(stable_utf8_file(barcodes)?),
        _ => None,
    };
    let umi_cfg = if args.from_bam {
        resolve_umi_extract_config(args.umi_codec, args.umi_edges, args.umi_hamming)?
    } else {
        UmiExtractConfig::GlobalEdges
    };
    let bam_tag_spec = if args.from_bam && args.barcode_source == BarcodeSourceArg::BamTags {
        if args.whitelist.is_some() {
            bail!("--whitelist cannot be used with --barcode-source bam-tags");
        }
        Some((
            parse_sam_tag(&args.cb_tag, "--cb-tag")?,
            parse_sam_tag(&args.ub_tag, "--ub-tag")?,
        ))
    } else {
        None
    };
    let whitelist_snapshot = if reporting && args.from_bam && bam_tag_spec.is_none() {
        let whitelist = args
            .whitelist
            .as_ref()
            .context("--whitelist required with --from-bam")?;
        Some(stable_utf8_file(whitelist)?)
    } else {
        None
    };
    let t0 = std::time::Instant::now();
    let solo_strand = args.solo_strand.into();
    let publish_velocity = |run: VelocityRun<'_>| -> Result<()> {
        let (counts, umis) = &run.counts;
        let artifact = emit_velocity(
            counts,
            run.x,
            run.anno,
            run.columns,
            &args.out_dir,
            reporting,
            args.ignore_unlisted_barcodes,
        )?;
        if reporting {
            let input_identity = if let Some(identity) = run.archive_identity {
                serde_json::to_value(identity)?
            } else {
                serde_json::to_value(
                    run.raw_identity
                        .context("uniform velocity replay lacks an input identity")?,
                )?
            };
            let annotation_identity = run
                .annotation_identity
                .expect("reporting replay bound annotation identity");
            let context = replay_report_context(
                &args,
                run.archive_identity,
                annotation_identity,
                replay_warnings(&args, run.x),
            )?;
            let summary = ReplayReportSummary {
                source_kind: if args.from_bam {
                    "bam"
                } else if args.from_molecule_bam {
                    "molecule_bam"
                } else {
                    "archive"
                },
                input_identity,
                annotation_identity: annotation_identity.clone(),
                barcode_identity: barcode_snapshot
                    .as_ref()
                    .map(|(_, identity)| identity.clone()),
                whitelist_identity: whitelist_snapshot
                    .as_ref()
                    .map(|(_, identity)| identity.clone()),
                strand_policy: replay_strand_name(args.solo_strand),
                velocity: true,
                multigene_audit: false,
                molecules: run.molecules as u64,
                assigned_molecules: None,
                assignment_statistics: None,
                counted_umis: Some(*umis),
                matrix_entries: Some(counts.len() as u64),
                audit: None,
                artifact,
            };
            emit_replay_report(&args, &summary, &context, metadata_path.as_deref())?;
        }
        eprintln!(
            "velocity: {} molecules -> {umis} UMIs in {} (cell,gene) entries | load {:.1}s, total {:.1}s",
            run.molecules, counts.len(), run.t_load, t0.elapsed().as_secs_f32()
        );
        Ok(())
    };
    // `None` stands for all barcodes of the input.
    let read_barcodes = || match (&barcode_snapshot, &args.barcodes) {
        (Some((text, _)), _) => Ok(Some(Cow::Borrowed(text.as_str()))),
        (None, Some(path)) => std::fs::read_to_string(path)
            .map(|text| Some(Cow::Owned(text)))
            .with_context(|| format!("reading barcode list {}", path.display())),
        (None, None) => Ok(None),
    };
    let open_input = || open_part(&args.input, args.uncorrected);
    let streaming =
        !args.from_bam && !args.from_molecule_bam && !args.eager && !args.audit_multigene;
    if streaming {
        let open = || {
            let archive = open_input().and_then(StreamingReplayArchive::from_reader);
            (archive, t0.elapsed().as_secs_f32())
        };
        let ((archive, t_open), (annotation, barcodes)) = rayon::join(open, || {
            rayon::join(|| load_replay_annotation(&args.gtf, reporting), read_barcodes)
        });
        let archive = archive?;
        if let Some(note) = umi_filter_note(args.umi_filter, &archive.x) {
            eprintln!("note: {note}");
        }
        let (anno, annotation_identity) = annotation?;
        let barcodes = barcodes?.unwrap_or_else(|| Cow::Owned(all_barcodes(&archive.x)));
        let columns = || Columns::new(&barcodes, &archive.x);
        let t_anno = t0.elapsed().as_secs_f32();
        if args.velocity {
            let identity = reporting.then(|| archive_identity(&archive.reader)).transpose()?;
            let (counts, columns) =
                rayon::join(|| archive.velocity(&anno, solo_strand, args.umi_filter), columns);
            publish_velocity(VelocityRun {
                counts: counts?,
                x: &archive.x,
                molecules: archive.n_mols,
                anno: &anno,
                columns: &columns?,
                annotation_identity: annotation_identity.as_ref(),
                archive_identity: identity.as_ref(),
                raw_identity: None,
                t_load: t_open,
            })?;
            exit_without_teardown();
        }
        let (replayed, columns) = rayon::join(
            || archive.replay(&anno, solo_strand, args.gene_full, args.umi_filter),
            columns,
        );
        let (counts, assignment_stats, total) = replayed?;
        let t_replay = t0.elapsed().as_secs_f32();
        let artifact = emit_matrix(
            &counts,
            &archive.x,
            &anno,
            &columns?,
            &args.out_dir,
            reporting,
            args.ignore_unlisted_barcodes,
        )?;
        if reporting {
            let source_identity = archive_identity(&archive.reader)?;
            let annotation_identity = annotation_identity
                .as_ref()
                .expect("reporting replay bound annotation identity");
            let context = replay_report_context(
                &args,
                Some(&source_identity),
                annotation_identity,
                replay_warnings(&args, &archive.x),
            )?;
            let summary = ReplayReportSummary {
                source_kind: "archive",
                input_identity: serde_json::to_value(&source_identity)?,
                annotation_identity: annotation_identity.clone(),
                barcode_identity: barcode_snapshot
                    .as_ref()
                    .map(|(_, identity)| identity.clone()),
                whitelist_identity: None,
                strand_policy: replay_strand_name(args.solo_strand),
                velocity: false,
                multigene_audit: false,
                molecules: archive.n_mols as u64,
                assigned_molecules: Some(assignment_stats.assigned_molecule_records),
                assignment_statistics: Some(assignment_stats),
                counted_umis: Some(total),
                matrix_entries: Some(counts.len() as u64),
                audit: None,
                artifact,
            };
            emit_replay_report(&args, &summary, &context, metadata_path.as_deref())?;
        }
        eprintln!(
            "molecule records {} -> records with assignment {}; representative rows {} assigned / {} total; UMI classes {} assigned / {} total -> {} collapsed UMIs in {} entries (all input; not restricted to called nuclei) | streaming | open+dict {t_open:.1}s, +anno {:.1}s, +decode/replay {:.1}s, total {:.1}s",
            archive.n_mols, assignment_stats.assigned_molecule_records, assignment_stats.assigned_representative_rows, assignment_stats.representative_rows, assignment_stats.assigned_umi_classes, assignment_stats.umi_classes, total, counts.len(), t_anno - t_open,
            t_replay - t_anno, t0.elapsed().as_secs_f32()
        );
        exit_without_teardown();
    }

    let mut decoded_archive_identity = None;
    let mut raw_input_identity = None;
    let x = if args.from_bam {
        let barcodes = match (bam_tag_spec, &whitelist_snapshot) {
            (Some((cb_tag, ub_tag)), _) => BarcodeMode::BamTags {
                cb_tag,
                ub_tag,
                reject_n_cb: args.reject_n_cb,
            },
            (None, Some((text, _))) => BarcodeMode::Whitelist(parse_whitelist_text_strict(text)?),
            (None, None) => {
                let whitelist = args
                    .whitelist
                    .as_ref()
                    .context("--whitelist required with --from-bam")?;
                BarcodeMode::Whitelist(crate::build::load_whitelist(whitelist)?)
            }
        };
        let (extracted, identity) = extract::extract(
            &args.input,
            barcodes,
            &ExtractOptions {
                locus_gap: args.locus_gap,
                identity: reporting,
                all_geometries: args.geometry_fidelity,
                class_chroms: umi_cfg.needs_class_chroms(),
                ..Default::default()
            },
        )?
        .into_extracted(umi_cfg)?;
        raw_input_identity = identity.map(report_file_identity);
        extracted
    } else if args.from_molecule_bam {
        if args.whitelist.is_some() {
            bail!("--whitelist is not used with --from-molecule-bam");
        }
        if reporting {
            let (extracted, identity) =
                crate::moleculebam::read_molecule_bam_with_identity(&args.input)?;
            raw_input_identity = Some(report_file_identity(identity));
            extracted
        } else {
            crate::moleculebam::read_molecule_bam(&args.input)?
        }
    } else {
        if args.whitelist.is_some() {
            bail!("--whitelist requires --from-bam");
        }
        if reporting {
            let (extracted, identity) = read_archive_with_identity(open_input()?)?;
            decoded_archive_identity = Some(identity);
            extracted
        } else {
            read_archive_from_reader(&mut open_input()?)?
        }
    };
    let t_load = t0.elapsed().as_secs_f32();
    let (anno, annotation_identity) = load_replay_annotation(&args.gtf, reporting)?;
    let t_anno = t0.elapsed().as_secs_f32();
    if args.audit_multigene {
        if !reporting {
            crate::rows::multigene_audit_stranded(&x, &anno, solo_strand);
            return Ok(());
        }
        let audit = crate::rows::multigene_audit_summary_stranded(&x, &anno, solo_strand);
        let source_archive_identity = decoded_archive_identity.as_ref();
        let input_identity = if let Some(identity) = source_archive_identity {
            serde_json::to_value(identity)?
        } else {
            serde_json::to_value(
                raw_input_identity
                    .as_ref()
                    .context("uniform replay audit lacks an input identity")?,
            )?
        };
        let annotation_identity = annotation_identity
            .as_ref()
            .expect("reporting replay bound annotation identity");
        let context = replay_report_context(
            &args,
            source_archive_identity,
            annotation_identity,
            Vec::new(),
        )?;
        let summary = ReplayReportSummary {
            source_kind: if args.from_bam {
                "bam"
            } else if args.from_molecule_bam {
                "molecule_bam"
            } else {
                "archive"
            },
            input_identity,
            annotation_identity: annotation_identity.clone(),
            barcode_identity: None,
            whitelist_identity: whitelist_snapshot
                .as_ref()
                .map(|(_, identity)| identity.clone()),
            strand_policy: replay_strand_name(args.solo_strand),
            velocity: false,
            multigene_audit: true,
            molecules: x.mols.len() as u64,
            assigned_molecules: None,
            assignment_statistics: None,
            counted_umis: None,
            matrix_entries: None,
            audit: Some(audit),
            artifact: None,
        };
        emit_replay_report(&args, &summary, &context, None)?;
        return Ok(());
    }
    if let Some(note) = umi_filter_note(args.umi_filter, &x) {
        eprintln!("note: {note}");
    }
    let barcodes = read_barcodes()?.unwrap_or_else(|| Cow::Owned(all_barcodes(&x)));
    let columns = Columns::new(&barcodes, &x)?;
    if args.velocity {
        return publish_velocity(VelocityRun {
            counts: crate::velocity::velocity_rows(&x, &anno, solo_strand, args.umi_filter)?,
            x: &x,
            molecules: x.mols.len(),
            anno: &anno,
            columns: &columns,
            annotation_identity: annotation_identity.as_ref(),
            archive_identity: decoded_archive_identity.as_ref(),
            raw_identity: raw_input_identity.as_ref(),
            t_load,
        });
    }
    let (counts, assignment_stats, total) =
        crate::rows::replay_rows_model(&x, &anno, solo_strand, args.gene_full, args.umi_filter)?;
    let t_replay = t0.elapsed().as_secs_f32();
    let artifact = emit_matrix(
        &counts,
        &x,
        &anno,
        &columns,
        &args.out_dir,
        reporting,
        args.ignore_unlisted_barcodes,
    )?;
    if reporting {
        let source_archive_identity = decoded_archive_identity.as_ref();
        let input_identity = if let Some(identity) = source_archive_identity {
            serde_json::to_value(identity)?
        } else {
            serde_json::to_value(
                raw_input_identity
                    .as_ref()
                    .context("uniform gene replay lacks an input identity")?,
            )?
        };
        let annotation_identity = annotation_identity
            .as_ref()
            .expect("reporting replay bound annotation identity");
        let context = replay_report_context(
            &args,
            source_archive_identity,
            annotation_identity,
            replay_warnings(&args, &x),
        )?;
        let summary = ReplayReportSummary {
            source_kind: if args.from_bam {
                "bam"
            } else if args.from_molecule_bam {
                "molecule_bam"
            } else {
                "archive"
            },
            input_identity,
            annotation_identity: annotation_identity.clone(),
            barcode_identity: barcode_snapshot
                .as_ref()
                .map(|(_, identity)| identity.clone()),
            whitelist_identity: whitelist_snapshot
                .as_ref()
                .map(|(_, identity)| identity.clone()),
            strand_policy: replay_strand_name(args.solo_strand),
            velocity: false,
            multigene_audit: false,
            molecules: x.mols.len() as u64,
            assigned_molecules: Some(assignment_stats.assigned_molecule_records),
            assignment_statistics: Some(assignment_stats),
            counted_umis: Some(total),
            matrix_entries: Some(counts.len() as u64),
            audit: None,
            artifact,
        };
        emit_replay_report(&args, &summary, &context, metadata_path.as_deref())?;
    }
    eprintln!(
        "molecule records {} -> records with assignment {}; representative rows {} assigned / {} total; UMI classes {} assigned / {} total -> {} collapsed UMIs in {} entries (all input; not restricted to called nuclei) | eager | load {t_load:.1}s, +anno {:.1}s, +replay {:.1}s, total {:.1}s",
        x.mols.len(), assignment_stats.assigned_molecule_records, assignment_stats.assigned_representative_rows, assignment_stats.representative_rows, assignment_stats.assigned_umi_classes, assignment_stats.umi_classes, total, counts.len(),
        t_anno - t_load, t_replay - t_anno, t0.elapsed().as_secs_f32()
    );
    exit_without_teardown();
}

#[derive(Parser)]
pub struct StampGenomeArgs {
    /// Archive to stamp.
    pub archive: PathBuf,
    /// Reference genome FASTA (plain or gzipped) the archive's reads were aligned to.
    #[arg(long)]
    pub genome: PathBuf,
    /// Write the stamped archive here instead of replacing the input in place.
    #[arg(long)]
    pub out: Option<PathBuf>,
    #[command(flatten)]
    pub report: UniformArchiveReportArgs,
}

#[derive(Parser)]
pub struct SealArchiveArgs {
    /// Legacy seekable v1 archive whose compressed sections will be copied exactly.
    pub archive: PathBuf,
    /// New root-committed v2 archive. Existing files are never overwritten.
    #[arg(long)]
    pub out: PathBuf,
    /// Emit one versioned JSON record instead of a human-readable summary.
    #[arg(long, conflicts_with = "report_format")]
    pub json: bool,
    #[command(flatten)]
    pub report: UniformArchiveReportArgs,
}

#[derive(Parser)]
#[command(group = clap::ArgGroup::new("parts").required(true).multiple(true))]
pub struct SplitArchiveArgs {
    /// Archive that was made with `ingest-archive --keep-uncorrected`.
    pub archive: PathBuf,
    /// New archive of the molecules whose barcode is in the whitelist or was corrected to it. It is
    /// the archive that ingest makes without `--keep-uncorrected`.
    #[arg(long, group = "parts")]
    pub corrected: Option<PathBuf>,
    /// New archive of the molecules with uncorrected barcodes. All commands accept it.
    #[arg(long, group = "parts")]
    pub uncorrected: Option<PathBuf>,
    /// Emit one versioned JSON record instead of a human-readable summary.
    #[arg(long)]
    pub json: bool,
}

#[derive(Parser)]
pub struct InspectArchiveArgs {
    pub archive: PathBuf,
    /// Read and verify every compressed payload. Normal inspection authenticates only the v2
    /// directory/root; ordinary archive operations verify each selected payload lazily.
    #[arg(long)]
    pub verify_content: bool,
    #[arg(long, conflicts_with = "format")]
    pub json: bool,
    /// Use the versioned uniform result contract instead of the legacy presentation.
    #[arg(long, value_enum)]
    pub format: Option<UniformArchiveFormat>,
    /// Atomically publish uniform output here without replacing an existing file.
    #[arg(long, requires = "format")]
    pub output: Option<PathBuf>,
}

#[derive(Parser)]
pub struct RewriteArchiveArgs {
    /// Archive of Gravlax 0.3 or later.
    pub archive: PathBuf,
    /// New archive. Existing files are never overwritten.
    #[arg(long)]
    pub out: PathBuf,
    /// Emit one versioned JSON record instead of a human-readable summary.
    #[arg(long)]
    pub json: bool,
}

const DEFAULT_ZSTD_LEVEL: i32 = 19;

const INGEST_REPORT_SCHEMA: &str = "gravlax.archive.ingest-report.v1";
const REPLAY_REPORT_SCHEMA: &str = "gravlax.archive.replay-report.v1";
const SEAL_REPORT_SCHEMA: &str = "gravlax.archive.seal-report.v1";
const INSPECT_REPORT_SCHEMA: &str = "gravlax.archive.inspect-report.v1";
const STAMP_REPORT_SCHEMA: &str = "gravlax.archive.stamp-genome-report.v1";
const SECTION_TABLE_SCHEMA: &str = "gravlax.archive.section-accounting.v1";
const ALIGNMENT_PROVENANCE_TABLE_SCHEMA: &str = "gravlax.archive.alignment-provenance-summary.v1";
const REPLAY_FILE_TABLE_SCHEMA: &str = "gravlax.archive.replay-artifact-files.v1";
const REPLAY_MEX_SCHEMA: &str = "gravlax.replay.mex-artifact.v1";

#[derive(Clone, Debug, Serialize)]
pub(crate) struct DigestIdentity {
    pub(crate) scheme: &'static str,
    pub(crate) blake3: String,
}

#[derive(Clone, Debug, Serialize)]
struct FileContentIdentity {
    scheme: &'static str,
    blake3: String,
    bytes: u64,
}

#[derive(Clone, Debug, Serialize)]
pub(crate) struct ArchiveContentIdentity {
    pub(crate) format_version: u32,
    pub(crate) file_bytes: u64,
    pub(crate) native_identity: DigestIdentity,
    pub(crate) encoded_sections_identity: DigestIdentity,
}

/// The molecules with uncorrected barcodes that a file has besides the others.
#[derive(Clone, Debug, Serialize)]
struct UncorrectedSummary {
    archive: ArchiveContentIdentity,
    molecules: u64,
    barcodes: u64,
    sections: u64,
    compressed_payload_bytes: u64,
    whole_file: WholeFile,
}

/// Both parts of a file together.
#[derive(Clone, Debug, Serialize)]
struct WholeFile {
    file_bytes: u64,
    native_identity: DigestIdentity,
}

impl UncorrectedSummary {
    fn of(file: &SectionReader) -> Result<Option<Self>> {
        let (Some(mut reader), Some(root)) = (file.uncorrected()?, file.file_commitment()) else {
            return Ok(None);
        };
        let meta: serde_json::Value = serde_json::from_slice(&reader.read("meta")?)?;
        if !has_uncorrected_barcodes(&meta) {
            bail!("the region of uncorrected barcodes does not declare them");
        }
        Ok(Some(Self {
            archive: archive_identity(&reader)?,
            molecules: required_meta_u64(&meta, "mols")?,
            barcodes: required_meta_u64(&meta, "cells")?,
            sections: reader.entries().len() as u64,
            compressed_payload_bytes: reader.entries().iter().map(|entry| entry.3).sum(),
            whole_file: WholeFile {
                file_bytes: file.file_metadata()?.len(),
                native_identity: DigestIdentity {
                    scheme: "aie-directory-root-v2",
                    blake3: root.to_hex(),
                },
            },
        }))
    }
}

/// Whether the cell barcodes of an archive are those that could not be corrected.
pub(crate) fn has_uncorrected_barcodes(meta: &serde_json::Value) -> bool {
    meta["cell_barcodes"] == "uncorrected"
}

fn required_meta_u64(meta: &serde_json::Value, field: &str) -> Result<u64> {
    let value = meta.get(field).and_then(serde_json::Value::as_u64);
    value.with_context(|| format!("archive metadata lacks {field}"))
}

/// Name, raw and compressed length of all sections of a file.
fn file_sections(reader: &SectionReader) -> Result<Vec<(String, u64, u64)>> {
    let list = |reader: &SectionReader, prefix: &str| -> Vec<_> {
        let entries = reader.entries().iter();
        entries.map(|(name, _, raw, comp)| (format!("{prefix}{name}"), *raw, *comp)).collect()
    };
    let mut sections = list(reader, "");
    if let Some(region) = reader.uncorrected()? {
        sections.extend(list(&region, UNCORRECTED_PREFIX));
    }
    Ok(sections)
}

impl ArchiveContentIdentity {
    pub(crate) fn provenance_identity(&self) -> String {
        format!(
            "{}:{}",
            self.native_identity.scheme, self.native_identity.blake3
        )
    }
}

#[derive(Clone, Debug, Serialize)]
struct ArtifactFileIdentity {
    name: String,
    bytes: u64,
    blake3: String,
}

#[derive(Clone, Debug, Serialize)]
struct ReplayArtifactManifest {
    /// The canonical single-matrix view consumed by the shared MEX reader. For velocity this is
    /// the spliced component; `matrices` retains the complete three-component manifest.
    #[serde(flatten)]
    primary: MexManifest,
    transactional_publication: bool,
    completion_marker: &'static str,
    matrices: Vec<MexManifest>,
    files: Vec<ArtifactFileIdentity>,
}

#[derive(Clone, Debug, Serialize)]
struct ReplayReportSummary {
    source_kind: &'static str,
    input_identity: serde_json::Value,
    annotation_identity: DigestIdentity,
    barcode_identity: Option<FileContentIdentity>,
    whitelist_identity: Option<FileContentIdentity>,
    strand_policy: &'static str,
    velocity: bool,
    multigene_audit: bool,
    molecules: u64,
    /// Records with at least one uniquely assigned representative (not rows).
    assigned_molecules: Option<u64>,
    assignment_statistics: Option<AssignmentStats>,
    counted_umis: Option<u64>,
    matrix_entries: Option<u64>,
    audit: Option<crate::rows::MultigeneAuditSummary>,
    artifact: Option<ReplayArtifactManifest>,
}

fn path_parameter(path: &Path) -> Result<serde_json::Value> {
    let value = path.to_str().with_context(|| {
        format!(
            "uniform reports require UTF-8 paths; {} is not representable",
            path.display()
        )
    })?;
    Ok(serde_json::Value::String(value.to_owned()))
}

fn output_path_parameter(path: &Path) -> Result<serde_json::Value> {
    Ok(serde_json::json!(reported_output_path(path)?))
}

fn preflight_new_report_path(path: &Path) -> Result<()> {
    if path.file_name().is_none() {
        bail!("uniform report output must name a file: {}", path.display());
    }
    match std::fs::symlink_metadata(path) {
        Ok(_) => bail!(
            "refusing to replace existing report output {}",
            path.display()
        ),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
        Err(error) => {
            return Err(error).with_context(|| format!("checking report output {}", path.display()))
        }
    }
    let parent = path
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let metadata = std::fs::metadata(parent)
        .with_context(|| format!("checking report output directory {}", parent.display()))?;
    if !metadata.is_dir() {
        bail!(
            "report output parent is not a directory: {}",
            parent.display()
        );
    }
    Ok(())
}

fn preflight_artifact_report(
    report: &UniformArchiveReportArgs,
    primary_outputs: &[&Path],
) -> Result<bool> {
    match (report.report_format, report.report_output.as_deref()) {
        (None, None) => Ok(false),
        (None, Some(_)) => bail!("--report-output requires --report-format"),
        (Some(_), output) => {
            for path in primary_outputs {
                path_parameter(path)?;
            }
            if let Some(output) = output {
                let output_key = canonical_destination_key(output)?;
                if primary_outputs
                    .iter()
                    .try_fold(false, |collision, primary| {
                        Ok::<_, OutputError>(
                            collision || canonical_destination_key(primary)? == output_key,
                        )
                    })?
                {
                    bail!(
                        "operation report path must differ from the primary artifact path {}",
                        output.display()
                    );
                }
                path_parameter(output)?;
                preflight_new_report_path(output)?;
            }
            Ok(true)
        }
    }
}

fn preflight_inspect_output(args: &InspectArchiveArgs) -> Result<bool> {
    match (args.format, args.output.as_deref()) {
        (None, None) => Ok(false),
        (None, Some(_)) => bail!("--output requires --format"),
        (Some(_), output) => {
            path_parameter(&args.archive)?;
            if let Some(output) = output {
                path_parameter(output)?;
                preflight_new_report_path(output)?;
            }
            Ok(true)
        }
    }
}

fn write_uniform_output<F>(
    format: UniformArchiveFormat,
    output: Option<&Path>,
    render: F,
) -> Result<()>
where
    F: FnOnce(&mut dyn Write) -> std::result::Result<(), OutputError>,
{
    if let Some(path) = output {
        let mut render = Some(render);
        let outcome = publish_file_no_clobber(path, Durability::Flush, |writer| {
            render.take().expect("uniform report renderer called once")(&mut *writer)
        })?;
        for warning in outcome.warnings {
            eprintln!("warning: {warning}");
        }
    } else {
        let stdout = std::io::stdout();
        let mut lock = stdout.lock();
        render(&mut lock)?;
    }
    let _ = format;
    Ok(())
}

fn write_artifact_report<F>(report: &UniformArchiveReportArgs, render: F) -> Result<()>
where
    F: FnOnce(&mut dyn Write) -> std::result::Result<(), OutputError>,
{
    let format = report
        .report_format
        .context("uniform operation report requires --report-format")?;
    write_uniform_output(format, report.report_output.as_deref(), render)
}

fn report_file_identity(identity: ConsumedFileIdentity) -> FileContentIdentity {
    FileContentIdentity {
        scheme: "full-file-blake3-v1",
        blake3: identity.blake3,
        bytes: identity.bytes,
    }
}

type GenomeInputHandle =
    std::thread::JoinHandle<Result<(evidence_io::genome::GenomeSig, FileContentIdentity)>>;

fn start_genome_input(path: &Path) -> Result<GenomeInputHandle> {
    // Open both streams before the consuming work starts and prove they name the same immutable
    // regular file. The FASTA signature and exact encoded-byte identity can then run concurrently
    // without either reopening a replaceable pathname.
    let signature_file = std::fs::File::open(path)
        .with_context(|| format!("opening {} for genome signature", path.display()))?;
    let signature_before = signature_file.metadata()?;
    if !signature_before.is_file() {
        bail!("genome input is not a regular file: {}", path.display());
    }
    let signature_guard = signature_file.try_clone()?;
    let identity_file = std::fs::File::open(path)
        .with_context(|| format!("opening {} for genome identity", path.display()))?;
    let identity_before = identity_file.metadata()?;
    if !archive_metadata_matches(&signature_before, &identity_before)? {
        bail!(
            "{} changed while its input snapshot was opened",
            path.display()
        );
    }
    let path_before = std::fs::metadata(path)
        .with_context(|| format!("checking genome input {}", path.display()))?;
    if !archive_metadata_matches(&signature_before, &path_before)? {
        bail!(
            "{} was replaced while its input snapshot was opened",
            path.display()
        );
    }
    let path = path.to_owned();
    Ok(std::thread::spawn(move || {
        let identity_path = path.clone();
        let identity_thread = std::thread::spawn(move || {
            identity_of_consumed_file(identity_file, identity_before, &identity_path)
        });
        let signature = evidence_io::genome::sig_from_fasta_file(signature_file);
        let signature_after = signature_guard.metadata();
        let path_after = std::fs::metadata(&path)
            .with_context(|| format!("rechecking genome input {}", path.display()));
        let identity = identity_thread
            .join()
            .map_err(|_| anyhow::anyhow!("genome identity thread panicked"))?;
        let signature = signature?;
        let signature_after = signature_after?;
        if !archive_metadata_matches(&signature_before, &signature_after)? {
            bail!(
                "{} changed while its genome signature was computed",
                path.display()
            );
        }
        if !archive_metadata_matches(&signature_after, &path_after?)? {
            bail!(
                "{} was replaced while its genome signature was computed",
                path.display()
            );
        }
        Ok((signature, report_file_identity(identity?)))
    }))
}

fn stable_utf8_file(path: &Path) -> Result<(String, FileContentIdentity)> {
    let mut file = std::fs::File::open(path)
        .with_context(|| format!("opening {} for a stable text snapshot", path.display()))?;
    let before = file.metadata()?;
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes)?;
    let after = file.metadata()?;
    if !archive_metadata_matches(&before, &after)? || bytes.len() as u64 != after.len() {
        bail!(
            "{} changed while its text snapshot was loaded",
            path.display()
        );
    }
    let path_metadata = std::fs::metadata(path)
        .with_context(|| format!("rechecking text input {}", path.display()))?;
    if !archive_inode_matches(&after, &path_metadata) {
        bail!(
            "{} was replaced while its text snapshot was loaded",
            path.display()
        );
    }
    let identity = FileContentIdentity {
        scheme: "full-file-blake3-v1",
        blake3: blake3::hash(&bytes).to_hex().to_string(),
        bytes: bytes.len() as u64,
    };
    let text = String::from_utf8(bytes)
        .with_context(|| format!("{} is not valid UTF-8", path.display()))?;
    Ok((text, identity))
}

fn verified_identity(identity: &FileContentIdentity) -> VerifiedFileIdentity {
    VerifiedFileIdentity::full_file_blake3(identity.blake3.clone(), identity.bytes)
}

fn stable_verified_file(path: &Path) -> Result<VerifiedFileIdentity> {
    let file = std::fs::File::open(path)
        .with_context(|| format!("opening {} for content identity", path.display()))?;
    let before = file.metadata()?;
    if !before.is_file() {
        bail!(
            "alignment provenance input is not a regular file: {}",
            path.display()
        );
    }
    let identity = identity_of_consumed_file(file, before, path)?;
    Ok(VerifiedFileIdentity::full_file_blake3(
        identity.blake3,
        identity.bytes,
    ))
}

fn declared_alignment_file(path: &Path) -> Result<DeclaredAlignmentFile> {
    let locator = path
        .to_str()
        .with_context(|| format!("alignment provenance path is not UTF-8: {}", path.display()))?
        .to_owned();
    Ok(DeclaredAlignmentFile {
        relationship_status: ProvenanceStatus::DeclaredByCaller,
        locator,
        identity: stable_verified_file(path)?,
    })
}

fn junction_catalogue_data_rows(bytes: &[u8], label: &str) -> Result<u64> {
    let text = std::str::from_utf8(bytes)
        .with_context(|| format!("junction catalogue {label} is not valid UTF-8"))?;
    let mut data_rows = 0u64;
    for line in text.lines() {
        let row = line.trim_end_matches('\r');
        if row.trim().is_empty() || row.trim_start().starts_with('#') {
            continue;
        }
        if row.split('\t').count() < 4 {
            bail!("junction catalogue {label} contains a non-tabular data row");
        }
        data_rows = data_rows
            .checked_add(1)
            .context("junction catalogue row count overflow")?;
    }
    Ok(data_rows)
}

fn junction_catalogue(
    path: &Path,
    role: JunctionCatalogueRole,
) -> Result<(JunctionCatalogue, Vec<u8>)> {
    let mut file = std::fs::File::open(path)
        .with_context(|| format!("opening junction catalogue {}", path.display()))?;
    let before = file.metadata()?;
    if !before.is_file() {
        bail!(
            "junction catalogue is not a regular file: {}",
            path.display()
        );
    }
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes)?;
    let data_rows = junction_catalogue_data_rows(&bytes, &path.display().to_string())?;
    let identity = identity_of_consumed_file(file, before, path)?;
    Ok((
        JunctionCatalogue {
            relationship_status: ProvenanceStatus::DeclaredByCaller,
            role,
            section: JUNCTION_CATALOGUE_SECTION.into(),
            identity: VerifiedFileIdentity::full_file_blake3(identity.blake3, identity.bytes),
            data_rows,
        },
        bytes,
    ))
}

fn validate_alignment_args(args: &IngestArgs) -> Result<()> {
    match (args.junction_discovery, args.junction_catalogue.as_ref()) {
        (JunctionDiscoveryArg::PerLibraryTwoPass | JunctionDiscoveryArg::FrozenCatalogue, None) => {
            bail!(
                "--junction-discovery {} requires --junction-catalogue",
                match args.junction_discovery {
                    JunctionDiscoveryArg::PerLibraryTwoPass => "per-library-two-pass",
                    JunctionDiscoveryArg::FrozenCatalogue => "frozen-catalogue",
                    _ => unreachable!(),
                }
            )
        }
        (JunctionDiscoveryArg::OnePass | JunctionDiscoveryArg::Unspecified, Some(_)) => {
            bail!(
                "--junction-catalogue requires per-library-two-pass or frozen-catalogue discovery"
            )
        }
        _ => {}
    }
    if args
        .alignment_index_identity
        .as_deref()
        .is_some_and(|value| value.trim().is_empty())
    {
        bail!("--alignment-index-identity must not be empty");
    }
    if args
        .alignment_chemistry
        .as_deref()
        .is_some_and(|value| value.trim().is_empty())
    {
        bail!("--alignment-chemistry must not be empty");
    }
    Ok(())
}

fn preflight_replay_metadata(
    out_dir: &Path,
    report_output: Option<&Path>,
    velocity: bool,
) -> Result<PathBuf> {
    let metadata = out_dir.join("metadata.json");
    if let Some(output) = report_output {
        let mut component_names = vec!["metadata.json", "features.tsv", "barcodes.tsv"];
        if velocity {
            component_names.extend([
                "spliced.mtx",
                "unspliced.mtx",
                "ambiguous.mtx",
                "entries.complete.tsv",
            ]);
        } else {
            component_names.push("matrix.mtx");
        }
        let exact_collision = component_names
            .iter()
            .map(|name| out_dir.join(name))
            .any(|component| output == component);
        let physical_collision = if out_dir.exists() {
            let root = std::fs::canonicalize(out_dir)?;
            let output_name = output.file_name();
            let output_parent = output
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            let output_key = output_name
                .map(|name| std::fs::canonicalize(output_parent).map(|parent| parent.join(name)))
                .transpose()?;
            output_key.is_some_and(|key| component_names.iter().any(|name| key == root.join(name)))
        } else {
            false
        };
        if exact_collision || physical_collision {
            bail!(
                "--report-output must differ from every replay artifact component under {}",
                out_dir.display()
            );
        }
    }
    match std::fs::symlink_metadata(&metadata) {
        Ok(_) => bail!(
            "refusing to replace existing replay metadata {}",
            metadata.display()
        ),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
        Err(error) => {
            return Err(error)
                .with_context(|| format!("checking replay metadata {}", metadata.display()))
        }
    }
    if let Ok(existing) = std::fs::metadata(out_dir) {
        if !existing.is_dir() {
            bail!("replay output is not a directory: {}", out_dir.display());
        }
    }
    Ok(metadata)
}

fn publish_replay_metadata(
    path: &Path,
    context: ResultContext,
    manifest: &ReplayArtifactManifest,
) -> Result<()> {
    let envelope = ResultEnvelope::new(REPLAY_MEX_SCHEMA, context, manifest)?;
    let outcome = publish_file_no_clobber(path, Durability::Flush, |writer| {
        serde_json::to_writer_pretty(&mut *writer, &envelope)?;
        writer.write_all(b"\n")?;
        Ok(())
    })?;
    for warning in outcome.warnings {
        eprintln!("warning: {warning}");
    }
    Ok(())
}

fn archive_identity(reader: &SectionReader) -> Result<ArchiveContentIdentity> {
    let before = reader.file_metadata()?;
    let version = reader.archive_version();
    let (native_scheme, native_digest, encoded_digest) =
        if let Some(root) = reader.content_commitment() {
            let encoded = reader
                .encoded_content_identity()?
                .context("rooted archive lacks encoded-section identity")?;
            ("aie-directory-root-v2", root.digest, encoded)
        } else {
            let scan = reader.scan_legacy_identities()?;
            (
                "full-file-blake3-v1",
                scan.full_file_blake3,
                scan.encoded_sections_blake3,
            )
        };
    let after = reader.file_metadata()?;
    if !archive_metadata_matches(&before, &after)? {
        bail!("archive changed while its exact identity was computed");
    }
    Ok(ArchiveContentIdentity {
        format_version: version,
        file_bytes: reader.archive_bytes()?,
        native_identity: DigestIdentity {
            scheme: native_scheme,
            blake3: digest_hex(native_digest),
        },
        encoded_sections_identity: DigestIdentity {
            scheme: "aie-encoded-sections-v1",
            blake3: digest_hex(encoded_digest),
        },
    })
}

fn validate_archive_input(
    reader: &SectionReader,
    before: &std::fs::Metadata,
    path: &Path,
) -> Result<()> {
    let after = reader.file_metadata()?;
    if !archive_metadata_matches(before, &after)? {
        bail!(
            "{} changed while its archive content was consumed",
            path.display()
        );
    }
    let path_after = std::fs::metadata(path)
        .with_context(|| format!("rechecking consumed archive {}", path.display()))?;
    if !archive_metadata_matches(&after, &path_after)? {
        bail!(
            "{} was replaced while its archive content was consumed",
            path.display()
        );
    }
    Ok(())
}

fn report_context(
    archives: Vec<String>,
    parameters: BTreeMap<String, serde_json::Value>,
    warnings: Vec<String>,
) -> ResultContext {
    ResultContext {
        provenance: Provenance {
            archives,
            parameters,
            ..Provenance::default()
        },
        warnings,
        ..ResultContext::default()
    }
}

fn provenance_status_label(status: ProvenanceStatus) -> &'static str {
    match status {
        ProvenanceStatus::VerifiedFromConsumedBytes => "verified-from-consumed-bytes",
        ProvenanceStatus::VerifiedBamHeader => "verified-bam-header",
        ProvenanceStatus::DeclaredByCaller => "declared-by-caller",
        ProvenanceStatus::Unspecified => "unspecified",
    }
}

fn junction_discovery_label(mode: JunctionDiscoveryMode) -> &'static str {
    match mode {
        JunctionDiscoveryMode::Unspecified => "unspecified",
        JunctionDiscoveryMode::OnePass => "one-pass",
        JunctionDiscoveryMode::PerLibraryTwoPass => "per-library-two-pass",
        JunctionDiscoveryMode::FrozenCatalogue => "frozen-catalogue",
    }
}

fn junction_catalogue_role_label(role: JunctionCatalogueRole) -> &'static str {
    match role {
        JunctionCatalogueRole::PerLibraryPass1 => "per-library-pass1",
        JunctionCatalogueRole::FrozenExternal => "frozen-external",
    }
}

/// Single clear line used wherever an archive records no alignment provenance at all.
const NO_ALIGNMENT_PROVENANCE: &str =
    "none recorded; junction discovery, catalogue, annotation and aligner identity are unknown";

/// Flatten the alignment-provenance manifest into ordered field/value pairs so that the legacy
/// text summary and the uniform text/tsv reports describe provenance identically. An archive
/// without a manifest yields exactly one row stating that none is recorded.
fn alignment_provenance_rows(
    provenance: Option<&AlignmentProvenanceManifest>,
) -> Vec<(&'static str, String)> {
    let Some(provenance) = provenance else {
        return vec![("status", NO_ALIGNMENT_PROVENANCE.to_string())];
    };
    let alignment = &provenance.alignment;
    let mut rows = vec![
        (
            "status",
            format!(
                "{} ({})",
                provenance_status_label(alignment.status),
                provenance.schema
            ),
        ),
        (
            "junction_discovery",
            junction_discovery_label(alignment.junction_discovery).to_string(),
        ),
    ];
    match &alignment.junction_catalogue {
        Some(catalogue) => {
            rows.push((
                "junction_catalogue_role",
                format!(
                    "{} (section {})",
                    junction_catalogue_role_label(catalogue.role),
                    catalogue.section
                ),
            ));
            rows.push((
                "junction_catalogue_blake3",
                format!(
                    "{}:{}",
                    catalogue.identity.scheme, catalogue.identity.blake3
                ),
            ));
            rows.push((
                "junction_catalogue_data_rows",
                catalogue.data_rows.to_string(),
            ));
        }
        None => rows.push(("junction_catalogue", "none recorded".to_string())),
    }
    match &alignment.alignment_annotation {
        Some(annotation) => {
            rows.push((
                "alignment_annotation_blake3",
                format!(
                    "{}:{}",
                    annotation.identity.scheme, annotation.identity.blake3
                ),
            ));
            rows.push(("alignment_annotation_locator", annotation.locator.clone()));
        }
        None => rows.push(("alignment_annotation", "none declared".to_string())),
    }
    rows.push((
        "alignment_chemistry",
        match &alignment.chemistry {
            Some(chemistry) => format!(
                "{chemistry} ({})",
                provenance_status_label(alignment.chemistry_status)
            ),
            None => "unspecified".to_string(),
        },
    ));
    rows.push((
        "index_identity",
        match &alignment.index_identity {
            Some(identity) => format!(
                "{identity} ({})",
                provenance_status_label(alignment.index_identity_status)
            ),
            None => "unspecified".to_string(),
        },
    ));
    let programs = alignment
        .programs
        .iter()
        .map(|program| {
            format!(
                "{} {}",
                program.name.as_deref().unwrap_or(program.id.as_str()),
                program.version.as_deref().unwrap_or("version-unspecified")
            )
        })
        .collect::<Vec<_>>();
    rows.push((
        "aligner_programs",
        if programs.is_empty() {
            "none recorded in the BAM header".to_string()
        } else {
            programs.join("; ")
        },
    ));
    rows
}

fn alignment_provenance_table_schema() -> std::result::Result<TableSchema, OutputError> {
    TableSchema::new(
        ALIGNMENT_PROVENANCE_TABLE_SCHEMA,
        vec![
            Field::new("field", DataType::String),
            Field::new("value", DataType::String),
        ],
    )?
    .with_semantics(TableSemantics::new(RowSemantics::Set).with_key(["field"]))
}

fn section_table_schema() -> std::result::Result<TableSchema, OutputError> {
    TableSchema::new(
        SECTION_TABLE_SCHEMA,
        vec![
            Field::new("section", DataType::String),
            Field::new("raw_bytes", DataType::UInt64),
            Field::new("compressed_bytes", DataType::UInt64),
        ],
    )?
    .with_semantics(TableSemantics::new(RowSemantics::Set).with_key(["section"]))
}

fn replay_file_table_schema() -> std::result::Result<TableSchema, OutputError> {
    TableSchema::new(
        REPLAY_FILE_TABLE_SCHEMA,
        vec![
            Field::new("file", DataType::String),
            Field::new("bytes", DataType::UInt64),
            Field::new("blake3", DataType::String),
        ],
    )?
    .with_semantics(TableSemantics::new(RowSemantics::Set).with_key(["file"]))
}

fn replay_strand_name(strand: SoloStrandArg) -> &'static str {
    match strand {
        SoloStrandArg::Forward => "forward",
        SoloStrandArg::Reverse => "reverse",
        SoloStrandArg::Unstranded => "unstranded",
    }
}

fn load_replay_annotation(
    path: &Path,
    reporting: bool,
) -> Result<(anno::Annotation, Option<DigestIdentity>)> {
    if !reporting {
        return Ok((anno::Annotation::from_path_for_counting(path)?, None));
    }
    let label = path
        .to_str()
        .context("uniform replay reports require a UTF-8 annotation path")?;
    let identity = anno::intent::AnnotationIdentity::new("unspecified", label)?;
    let bound = anno::intent::BoundAnnotation::from_path(path, identity)?;
    let (annotation, identity) = bound.into_parts();
    let digest = identity
        .digest
        .context("bound replay annotation did not report a content digest")?;
    let digest = digest
        .strip_prefix("blake3:")
        .context("bound replay annotation returned a non-BLAKE3 digest")?;
    Ok((
        annotation,
        Some(DigestIdentity {
            scheme: "full-file-blake3-v1",
            blake3: digest.to_owned(),
        }),
    ))
}

/// Counting like STARsolo takes knowledge that older archives do not have.
fn umi_filter_note(umi_filter: UmiFilter, x: &Extracted) -> Option<&'static str> {
    let known = x.umi_hybrid.as_ref().is_some_and(|umis| umis.sequences.is_some());
    (umi_filter == UmiFilter::Starsolo && !known).then_some(
        "This input does not tell which of two neighbouring UMIs has the greater sequence and which UMIs repeat a single base, so a few counts differ from those of STARsolo. An archive ingested again with this version has both.",
    )
}

fn replay_warnings(args: &ReplayRowsArgs, x: &Extracted) -> Vec<String> {
    let mex = "MEX component files retain the legacy in-place directory behavior; metadata.json is written last as a completion marker, but the directory is not atomically published.";
    [Some(mex), umi_filter_note(args.umi_filter, x)].into_iter().flatten().map(Into::into).collect()
}

fn replay_report_context(
    args: &ReplayRowsArgs,
    archive_identity: Option<&ArchiveContentIdentity>,
    annotation_identity: &DigestIdentity,
    warnings: Vec<String>,
) -> Result<ResultContext> {
    let mut parameters = BTreeMap::new();
    parameters.insert("input".into(), path_parameter(&args.input)?);
    parameters.insert("annotation".into(), path_parameter(&args.gtf)?);
    if let Some(barcodes) = &args.barcodes {
        parameters.insert("barcodes".into(), path_parameter(barcodes)?);
    }
    if args.uncorrected {
        parameters.insert("uncorrected".into(), serde_json::json!(true));
    }
    parameters.insert(
        "output_directory".into(),
        output_path_parameter(&args.out_dir)?,
    );
    parameters.insert("from_bam".into(), serde_json::json!(args.from_bam));
    parameters.insert(
        "from_molecule_bam".into(),
        serde_json::json!(args.from_molecule_bam),
    );
    parameters.insert("velocity".into(), serde_json::json!(args.velocity));
    parameters.insert("gene_full".into(), serde_json::json!(args.gene_full));
    if !args.audit_multigene {
        parameters.insert("umi_filter".into(), serde_json::json!(args.umi_filter.name()));
    }
    parameters.insert(
        "assignment_statistics_scope".into(),
        serde_json::json!("all input records; not restricted to called nuclei"),
    );
    parameters.insert(
        "counting_model".into(),
        serde_json::json!(if args.velocity {
            "Velocyto"
        } else if args.gene_full {
            "GeneFull"
        } else {
            "Gene"
        }),
    );
    parameters.insert(
        "audit_multigene".into(),
        serde_json::json!(args.audit_multigene),
    );
    parameters.insert("eager".into(), serde_json::json!(args.eager));
    parameters.insert("locus_gap".into(), serde_json::json!(args.locus_gap));
    parameters.insert(
        "solo_strand".into(),
        serde_json::json!(replay_strand_name(args.solo_strand)),
    );
    if let Some(whitelist) = &args.whitelist {
        parameters.insert("whitelist".into(), path_parameter(whitelist)?);
    }
    let archives = archive_identity
        .map(|identity| vec![identity.provenance_identity()])
        .unwrap_or_default();
    let mut context = report_context(archives, parameters, warnings);
    context.provenance.assembly = Some("unspecified".into());
    context.provenance.annotation = Some(
        args.gtf
            .to_str()
            .context("uniform replay reports require a UTF-8 annotation path")?
            .to_owned(),
    );
    context.provenance.annotation_digest = Some(format!("blake3:{}", annotation_identity.blake3));
    Ok(context)
}

fn emit_replay_report(
    args: &ReplayRowsArgs,
    summary: &ReplayReportSummary,
    context: &ResultContext,
    metadata_path: Option<&Path>,
) -> Result<()> {
    if let (Some(path), Some(artifact)) = (metadata_path, summary.artifact.as_ref()) {
        publish_replay_metadata(path, context.clone(), artifact)?;
    }
    let schema = replay_file_table_schema()?;
    let format = args
        .report
        .report_format
        .expect("report format preflighted");
    write_artifact_report(&args.report, |writer| {
        let mut bundle = StreamingBundleWriter::new_with_summary(
            writer,
            REPLAY_REPORT_SCHEMA,
            format.into(),
            context,
            summary,
        )?;
        if let Some(artifact) = &summary.artifact {
            bundle.write_table("artifact_files", &schema, None, |table| {
                for file in &artifact.files {
                    table.write_row_with(|row| {
                        row.string(&file.name)?;
                        row.uint64(file.bytes)?;
                        row.string(&file.blake3)
                    })?;
                }
                Ok(())
            })?;
        }
        bundle.finish()?;
        Ok(())
    })
}

fn emit_stamp_report(
    args: &StampGenomeArgs,
    changed: bool,
    source: &ArchiveContentIdentity,
    output: &ArchiveContentIdentity,
    genome_file: &FileContentIdentity,
    genome_signature: &evidence_io::genome::GenomeSig,
    sections: &[(String, u64, u64)],
) -> Result<()> {
    #[derive(Serialize)]
    struct StampSummary<'a> {
        changed: bool,
        source_archive: &'a ArchiveContentIdentity,
        output_archive: &'a ArchiveContentIdentity,
        genome_file: &'a FileContentIdentity,
        genome_signature: &'a evidence_io::genome::GenomeSig,
        sections: u64,
        compressed_sections_copied_without_reencoding: u64,
    }
    let summary = StampSummary {
        changed,
        source_archive: source,
        output_archive: output,
        genome_file,
        genome_signature,
        sections: sections.len() as u64,
        compressed_sections_copied_without_reencoding: if changed {
            sections
                .iter()
                .filter(|(name, _, _)| name.rsplit('/').next() != Some("meta"))
                .count() as u64
        } else {
            sections.len() as u64
        },
    };
    let out = args.out.as_deref().unwrap_or(&args.archive);
    let mut parameters = BTreeMap::new();
    parameters.insert("archive".into(), path_parameter(&args.archive)?);
    parameters.insert("genome".into(), path_parameter(&args.genome)?);
    parameters.insert("output".into(), output_path_parameter(out)?);
    parameters.insert("in_place".into(), serde_json::json!(args.out.is_none()));
    let mut archives = vec![source.provenance_identity()];
    let output_identity = output.provenance_identity();
    if !archives.contains(&output_identity) {
        archives.push(output_identity);
    }
    let context = report_context(archives, parameters, Vec::new());
    let schema = section_table_schema()?;
    let format = args
        .report
        .report_format
        .expect("report format preflighted");
    write_artifact_report(&args.report, |writer| {
        let mut bundle = StreamingBundleWriter::new_with_summary(
            writer,
            STAMP_REPORT_SCHEMA,
            format.into(),
            &context,
            &summary,
        )?;
        bundle.write_table("sections", &schema, None, |table| {
            for (name, raw, compressed) in sections {
                table.write_row_with(|row| {
                    row.string(name)?;
                    row.uint64(*raw)?;
                    row.uint64(*compressed)
                })?;
            }
            Ok(())
        })?;
        bundle.finish()?;
        Ok(())
    })
}

fn digest_hex(digest: [u8; 32]) -> String {
    digest.iter().map(|byte| format!("{byte:02x}")).collect()
}

fn temporary_section_writer(out: &Path, tag: &str, level: i32) -> Result<(PathBuf, SectionWriter)> {
    let file_name = out
        .file_name()
        .context("archive output has no file name")?
        .to_string_lossy();
    for attempt in 0u32..1_000 {
        let temporary = out.with_file_name(format!(
            ".{file_name}.{tag}-{}-{attempt}",
            std::process::id()
        ));
        match SectionWriter::create_new(&temporary, level) {
            Ok(writer) => return Ok((temporary, writer)),
            Err(error)
                if error
                    .downcast_ref::<std::io::Error>()
                    .is_some_and(|io| io.kind() == std::io::ErrorKind::AlreadyExists) => {}
            Err(error) => return Err(error),
        }
    }
    bail!(
        "could not allocate a unique temporary archive beside {}",
        out.display()
    )
}

fn temporary_ingest_writer(out: &Path, level: i32) -> Result<(PathBuf, SectionWriter)> {
    temporary_section_writer(out, "ingest-tmp", level)
}

fn temporary_archive_writer(out: &Path) -> Result<(PathBuf, SectionWriter)> {
    temporary_section_writer(out, "seal-tmp", 0)
}

fn temporary_stamp_writer(out: &Path) -> Result<(PathBuf, SectionWriter)> {
    temporary_section_writer(out, "stamp-tmp", 19)
}

fn temporary_stamp_commit_path(out: &Path) -> Result<PathBuf> {
    let file_name = out
        .file_name()
        .context("stamp output has no file name")?
        .to_string_lossy();
    for attempt in 0u32..1_000 {
        let path = out.with_file_name(format!(
            ".{file_name}.stamp-commit-{}-{attempt}",
            std::process::id()
        ));
        match std::fs::symlink_metadata(&path) {
            Ok(_) => continue,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(path),
            Err(error) => return Err(error.into()),
        }
    }
    bail!(
        "could not allocate a unique stamp commit path beside {}",
        out.display()
    )
}

fn preflight_stamp_output(args: &StampGenomeArgs) -> Result<()> {
    let Some(out) = args.out.as_deref() else {
        return Ok(());
    };
    if canonical_destination_key(out)? == canonical_destination_key(&args.archive)? {
        bail!("--out must differ from the source archive; omit it for in-place stamping");
    }
    match std::fs::symlink_metadata(out) {
        Ok(_) => bail!("refusing to overwrite stamp output {}", out.display()),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error)
            .with_context(|| format!("checking stamp output destination {}", out.display())),
    }
}

fn archive_metadata_matches(before: &std::fs::Metadata, after: &std::fs::Metadata) -> Result<bool> {
    if before.len() != after.len() || before.modified()? != after.modified()? {
        return Ok(false);
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        Ok(before.dev() == after.dev()
            && before.ino() == after.ino()
            && before.mtime() == after.mtime()
            && before.mtime_nsec() == after.mtime_nsec()
            && before.ctime() == after.ctime()
            && before.ctime_nsec() == after.ctime_nsec())
    }
    #[cfg(not(unix))]
    Ok(true)
}

/// Whether two metadata records name the same open regular file. Link creation updates ctime, so
/// this deliberately checks inode identity rather than the full immutability guard above.
fn archive_inode_matches(expected: &std::fs::Metadata, observed: &std::fs::Metadata) -> bool {
    if !expected.is_file() || !observed.is_file() || expected.len() != observed.len() {
        return false;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        expected.dev() == observed.dev() && expected.ino() == observed.ino()
    }
    #[cfg(not(unix))]
    {
        expected.modified().ok() == observed.modified().ok()
    }
}

/// Remove a staging name only when it still refers to the held produced file. A concurrent
/// replacement is foreign state and must be preserved, including on an error path.
pub(crate) fn remove_staging_if_owned(path: &Path, file: &std::fs::File) -> Result<bool> {
    let expected = file.metadata()?;
    let observed = match std::fs::symlink_metadata(path) {
        Ok(metadata) => metadata,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(true),
        Err(error) => return Err(error.into()),
    };
    if !archive_inode_matches(&expected, &observed) {
        return Ok(false);
    }
    std::fs::remove_file(path)?;
    Ok(true)
}

fn warn_on_failed_staging_cleanup(path: &Path, file: &std::fs::File) {
    match remove_staging_if_owned(path, file) {
        Ok(true) => {}
        Ok(false) => eprintln!(
            "warning: temporary path {} now names a different file and was preserved",
            path.display()
        ),
        Err(error) => eprintln!(
            "warning: could not remove owned temporary path {}: {error:#}",
            path.display()
        ),
    }
}

/// Byte-preserving v1 -> v2 migration. The one-time pass reads each compressed frame and writes
/// it unchanged; only the authenticated directory/footer are new.
pub fn run_seal_archive(args: SealArchiveArgs) -> Result<()> {
    let reporting = preflight_artifact_report(&args.report, &[&args.out])?;
    if reporting {
        path_parameter(&args.archive)?;
    }
    let started = std::time::Instant::now();
    if args.out.exists() {
        bail!("refusing to overwrite {}", args.out.display());
    }
    let source_file = std::fs::File::open(&args.archive)
        .with_context(|| format!("opening {}", args.archive.display()))?;
    let source_before = source_file.metadata()?;
    let mut reader = SectionReader::from_file(source_file)?;
    if reader.archive_version() != evidence_io::format::SEEKABLE_VERSION {
        bail!(
            "seal-archive requires a legacy v1 source; {} is archive version {}",
            args.archive.display(),
            reader.archive_version()
        );
    }
    let input_bytes = source_before.len();
    let entries = reader.entries().to_vec();
    for (name, _, raw_len, comp_len) in &entries {
        if *raw_len > evidence_io::format::MAX_V2_RAW_SECTION_BYTES {
            bail!("source section {name} raw length exceeds the v2 safety limit");
        }
        if *comp_len > evidence_io::format::MAX_V2_COMPRESSED_SECTION_BYTES {
            bail!("source section {name} compressed length exceeds the v2 safety limit");
        }
        let permitted_raw = comp_len
            .saturating_mul(4_096)
            .saturating_add(64 * 1024 * 1024);
        if *raw_len > permitted_raw {
            bail!("source section {name} declares an unsafe v2 compression ratio");
        }
    }
    let source_identity = reader.scan_legacy_identities()?;
    let (temporary, mut writer) = temporary_archive_writer(&args.out)?;
    let staging_guard = writer.try_clone_file()?;
    let result = (|| -> Result<_> {
        let mut compressed_bytes = 0u64;
        for (name, _, raw_len, expected_comp_len) in &entries {
            let (compressed, observed_raw_len) = reader.read_compressed(name)?;
            if observed_raw_len as u64 != *raw_len || compressed.len() as u64 != *expected_comp_len
            {
                bail!("source section {name} changed while sealing");
            }
            compressed_bytes = compressed_bytes
                .checked_add(compressed.len() as u64)
                .context("sealed payload byte count overflow")?;
            evidence_io::format::decompress(&compressed, observed_raw_len)
                .with_context(|| format!("validating legacy source section {name}"))?;
            writer.section_precompressed(name, *raw_len, &compressed)?;
        }
        let source_after = reader.file_metadata()?;
        if !archive_metadata_matches(&source_before, &source_after)? {
            bail!("source archive changed while it was being sealed");
        }
        let (finished_entries, output_file, root) = writer.finish_with_file()?;
        if finished_entries.len() != entries.len() {
            bail!("sealed archive section accounting differs from its v1 source");
        }
        let candidate = SectionReader::from_file(output_file.try_clone()?)?;
        let candidate_before = candidate.file_metadata()?;
        let parsed_root = candidate
            .content_commitment()
            .context("sealed archive lacks a v2 root")?;
        if parsed_root != root {
            bail!("sealed archive differs from its computed root commitment");
        }
        let content = candidate
            .encoded_content_identity()?
            .context("sealed archive lacks encoded-section identity")?;
        if content != source_identity.encoded_sections_blake3 {
            bail!("sealed archive encoded-section identity differs from its v1 source");
        }
        let verified_payload_bytes = candidate.verify_all_payloads()?;
        if verified_payload_bytes != compressed_bytes {
            bail!("sealed archive payload accounting differs after verification");
        }
        let candidate_after = candidate.file_metadata()?;
        if !archive_metadata_matches(&candidate_before, &candidate_after)? {
            bail!("temporary archive changed while it was being verified");
        }
        let output_bytes = candidate_after.len();
        let outcome = install_open_file_no_clobber(
            &output_file,
            &temporary,
            &args.out,
            Durability::FileAndDirectory,
        )?;
        for warning in outcome.warnings {
            eprintln!("warning: {warning}");
        }
        Ok((compressed_bytes, entries.len(), root, content, output_bytes))
    })();
    if result.is_err() {
        warn_on_failed_staging_cleanup(&temporary, &staging_guard);
    }
    let (compressed_bytes, sections, root, content, output_bytes) = result?;
    let value = serde_json::json!({
        "schema": "gravlax.archive.seal.v1",
        "input": args.archive,
        "output": args.out,
        "source_format_version": evidence_io::format::SEEKABLE_VERSION,
        "output_format_version": root.version,
        "sections": sections,
        "compressed_payload_bytes_copied": compressed_bytes,
        "input_bytes": input_bytes,
        "output_bytes": output_bytes,
        "source_full_file_blake3": digest_hex(source_identity.full_file_blake3),
        "source_identity_content_bytes_read": source_identity.bytes_read,
        "archive_root": {"scheme": "aie-directory-root-v2", "blake3": root.to_hex()},
        "encoded_sections_identity": {
            "scheme": "aie-encoded-sections-v1",
            "blake3": digest_hex(content),
        },
        "payload_verification_bytes_read": compressed_bytes,
        "elapsed_seconds": started.elapsed().as_secs_f64(),
    });
    if reporting {
        let source_archive = ArchiveContentIdentity {
            format_version: evidence_io::format::SEEKABLE_VERSION,
            file_bytes: input_bytes,
            native_identity: DigestIdentity {
                scheme: "full-file-blake3-v1",
                blake3: digest_hex(source_identity.full_file_blake3),
            },
            encoded_sections_identity: DigestIdentity {
                scheme: "aie-encoded-sections-v1",
                blake3: digest_hex(source_identity.encoded_sections_blake3),
            },
        };
        let output_archive = ArchiveContentIdentity {
            format_version: root.version,
            file_bytes: output_bytes,
            native_identity: DigestIdentity {
                scheme: "aie-directory-root-v2",
                blake3: root.to_hex(),
            },
            encoded_sections_identity: DigestIdentity {
                scheme: "aie-encoded-sections-v1",
                blake3: digest_hex(content),
            },
        };
        #[derive(Serialize)]
        struct SealSummary<'a> {
            source_archive: &'a ArchiveContentIdentity,
            output_archive: &'a ArchiveContentIdentity,
            sections: u64,
            compressed_payload_bytes_copied: u64,
            payload_verification_bytes_read: u64,
            source_identity_content_bytes_read: u64,
        }
        let summary = SealSummary {
            source_archive: &source_archive,
            output_archive: &output_archive,
            sections: sections as u64,
            compressed_payload_bytes_copied: compressed_bytes,
            payload_verification_bytes_read: compressed_bytes,
            source_identity_content_bytes_read: source_identity.bytes_read,
        };
        let mut parameters = BTreeMap::new();
        parameters.insert("source".into(), path_parameter(&args.archive)?);
        parameters.insert("output".into(), output_path_parameter(&args.out)?);
        let context = report_context(
            vec![
                source_archive.provenance_identity(),
                output_archive.provenance_identity(),
            ],
            parameters,
            Vec::new(),
        );
        let schema = section_table_schema()?;
        let format = args
            .report
            .report_format
            .expect("report format preflighted");
        write_artifact_report(&args.report, |writer| {
            let mut bundle = StreamingBundleWriter::new_with_summary(
                writer,
                SEAL_REPORT_SCHEMA,
                format.into(),
                &context,
                &summary,
            )?;
            bundle.write_table("sections", &schema, None, |table| {
                for (name, _, raw, compressed) in &entries {
                    table.write_row_with(|row| {
                        row.string(name)?;
                        row.uint64(*raw)?;
                        row.uint64(*compressed)
                    })?;
                }
                Ok(())
            })?;
            bundle.finish()?;
            Ok(())
        })?;
    } else if args.json {
        println!("{}", serde_json::to_string_pretty(&value)?);
    } else {
        println!(
            "sealed {} v1 sections into {} ({} -> {} bytes, root {}) in {:.2}s",
            sections,
            args.out.display(),
            input_bytes,
            output_bytes,
            root.to_hex(),
            started.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

pub fn run_inspect_archive(args: InspectArchiveArgs) -> Result<()> {
    let uniform = preflight_inspect_output(&args)?;
    let started = std::time::Instant::now();
    let file = std::fs::File::open(&args.archive)
        .with_context(|| format!("opening {}", args.archive.display()))?;
    // Capture this before parsing: legacy inspection always performs a complete identity scan,
    // even without --verify-content, while explicit verification scans all payloads for either
    // format. Both long reads must describe one stable open-file snapshot.
    let inspection_before = file.metadata()?;
    let mut reader = SectionReader::from_file(file)?;
    let version = reader.archive_version();
    let file_bytes = reader.archive_bytes()?;
    let section_count = reader.entries().len();
    let compressed_payload_bytes = reader.entries().iter().try_fold(0u64, |sum, entry| {
        sum.checked_add(entry.3)
            .context("compressed payload byte count overflow")
    })?;
    let (native_scheme, native_digest, encoded_digest, identity_content_bytes_read) =
        if let Some(root) = reader.content_commitment() {
            let encoded = reader
                .encoded_content_identity()?
                .context("rooted archive lacks encoded-section identity")?;
            let verified = if args.verify_content {
                reader.verify_all_payloads()?
            } else {
                0
            };
            ("aie-directory-root-v2", root.digest, encoded, verified)
        } else {
            let scan = reader.scan_legacy_identities()?;
            if args.verify_content {
                // Hash identity alone cannot validate the declared decompressed lengths. Explicit
                // full verification also exercises every legacy zstd frame.
                let names: Vec<String> = reader.names().map(str::to_owned).collect();
                for name in names {
                    reader.read(&name)?;
                }
            }
            (
                "full-file-blake3-v1",
                scan.full_file_blake3,
                scan.encoded_sections_blake3,
                scan.bytes_read,
            )
        };
    // `inspect-archive` also serves as the generic container inspector used for sealed legacy
    // section archives. Those archives need not carry Gravlax's application-level `meta`
    // section. Treat its absence as having no declared molecular-evidence capabilities; the
    // capability validator below still rejects any partial logical-v2 sections or declarations.
    let meta: serde_json::Value = if reader.has("meta") {
        serde_json::from_slice(&reader.read("meta")?)?
    } else {
        serde_json::json!({})
    };
    let (alignment_provenance, terminal_tail, genome_reference_binding) =
        archive_capabilities(&mut reader, &meta, true)?;
    let uncorrected = UncorrectedSummary::of(&reader)?;
    if let Some(mut region) = reader.uncorrected()? {
        if args.verify_content {
            region.verify_all_payloads()?;
        }
        let meta = serde_json::from_slice(&region.read("meta")?)?;
        archive_capabilities(&mut region, &meta, true)?;
    }
    let molecular_evidence_schema = meta
        .get("evidence_schema")
        .and_then(serde_json::Value::as_str);
    let alignment_provenance_status = if alignment_provenance.is_some() {
        "available"
    } else {
        "unavailable"
    };
    let terminal_tail_status = if terminal_tail.is_some() {
        "available"
    } else {
        "unavailable"
    };
    let genome_reference_binding_status = if genome_reference_binding.is_some() {
        "available"
    } else if molecular_evidence_schema.is_some() {
        "unavailable"
    } else {
        "legacy_unattributed"
    };
    if args.verify_content || version == evidence_io::format::SEEKABLE_VERSION {
        let after = reader.file_metadata()?;
        if !archive_metadata_matches(&inspection_before, &after)? {
            bail!("archive changed while its complete content was being inspected");
        }
    }
    let mut value = serde_json::json!({
        "schema": "gravlax.archive.identity.v1",
        "archive": args.archive,
        "format_version": version,
        "file_bytes": file_bytes,
        "sections": section_count,
        "native_identity": {"scheme": native_scheme, "blake3": digest_hex(native_digest)},
        "encoded_sections_identity": {
            "scheme": "aie-encoded-sections-v1",
            "blake3": digest_hex(encoded_digest),
        },
        "verification": {
            "directory_and_root": version == evidence_io::format::VERSION,
            "all_payloads": args.verify_content,
            "identity_content_bytes_read": identity_content_bytes_read,
            "ordinary_reads_verify_selected_payloads_only": version == evidence_io::format::VERSION,
        },
        "molecular_evidence": {
            "schema": molecular_evidence_schema,
            "alignment_provenance_status": alignment_provenance_status,
            "alignment_provenance": alignment_provenance,
            "terminal_tail_status": terminal_tail_status,
            "terminal_tail": terminal_tail,
            "genome_reference_binding_status": genome_reference_binding_status,
            "genome_reference_binding": genome_reference_binding,
        },
        "elapsed_seconds": started.elapsed().as_secs_f64(),
    });
    if let Some(uncorrected) = &uncorrected {
        value["uncorrected_barcodes"] = serde_json::to_value(uncorrected)?;
    }
    if has_uncorrected_barcodes(&meta) {
        value["molecular_evidence"]["cell_barcodes"] = "uncorrected".into();
    }
    if uniform {
        let archive_identity = ArchiveContentIdentity {
            format_version: version,
            file_bytes,
            native_identity: DigestIdentity {
                scheme: native_scheme,
                blake3: digest_hex(native_digest),
            },
            encoded_sections_identity: DigestIdentity {
                scheme: "aie-encoded-sections-v1",
                blake3: digest_hex(encoded_digest),
            },
        };
        #[derive(Serialize)]
        struct InspectSummary<'a> {
            archive: &'a ArchiveContentIdentity,
            sections: u64,
            compressed_payload_bytes: u64,
            directory_and_root_verified: bool,
            all_payloads_verified: bool,
            identity_content_bytes_read: u64,
            ordinary_reads_verify_selected_payloads_only: bool,
            molecular_evidence_schema: Option<&'a str>,
            alignment_provenance_status: &'static str,
            alignment_provenance: Option<&'a AlignmentProvenanceManifest>,
            terminal_tail_status: &'static str,
            terminal_tail: Option<&'a TerminalTailMetadata>,
            genome_reference_binding_status: &'static str,
            genome_reference_binding: Option<&'a GenomeReferenceBinding>,
            #[serde(skip_serializing_if = "Option::is_none")]
            cell_barcodes: Option<&'static str>,
            #[serde(skip_serializing_if = "Option::is_none")]
            uncorrected_barcodes: Option<&'a UncorrectedSummary>,
        }
        let summary = InspectSummary {
            archive: &archive_identity,
            sections: section_count as u64,
            compressed_payload_bytes,
            directory_and_root_verified: version == evidence_io::format::VERSION,
            all_payloads_verified: args.verify_content,
            identity_content_bytes_read,
            ordinary_reads_verify_selected_payloads_only: version == evidence_io::format::VERSION,
            molecular_evidence_schema,
            alignment_provenance_status,
            alignment_provenance: alignment_provenance.as_ref(),
            terminal_tail_status,
            terminal_tail: terminal_tail.as_ref(),
            genome_reference_binding_status,
            genome_reference_binding: genome_reference_binding.as_ref(),
            cell_barcodes: has_uncorrected_barcodes(&meta).then_some("uncorrected"),
            uncorrected_barcodes: uncorrected.as_ref(),
        };
        let sections = file_sections(&reader)?;
        let mut parameters = BTreeMap::new();
        parameters.insert("archive".into(), path_parameter(&args.archive)?);
        parameters.insert(
            "verify_content".into(),
            serde_json::json!(args.verify_content),
        );
        let context = report_context(
            vec![archive_identity.provenance_identity()],
            parameters,
            Vec::new(),
        );
        let schema = section_table_schema()?;
        let provenance_schema = alignment_provenance_table_schema()?;
        let provenance_rows = alignment_provenance_rows(alignment_provenance.as_ref());
        let format = args.format.expect("uniform inspect format preflighted");
        write_uniform_output(format, args.output.as_deref(), |writer| {
            let mut bundle = StreamingBundleWriter::new_with_summary(
                writer,
                INSPECT_REPORT_SCHEMA,
                format.into(),
                &context,
                &summary,
            )?;
            // Emitted before the section accounting so that the text and tsv renderings put the
            // readable provenance next to the summary rather than after a long section table.
            bundle.write_table("alignment_provenance", &provenance_schema, None, |table| {
                for (field, value) in &provenance_rows {
                    table.write_row_with(|row| {
                        row.string(field)?;
                        row.string(value)
                    })?;
                }
                Ok(())
            })?;
            bundle.write_table("sections", &schema, None, |table| {
                for (name, raw, compressed) in &sections {
                    table.write_row_with(|row| {
                        row.string(name)?;
                        row.uint64(*raw)?;
                        row.uint64(*compressed)
                    })?;
                }
                Ok(())
            })?;
            bundle.finish()?;
            Ok(())
        })?;
    } else if args.json {
        println!("{}", serde_json::to_string_pretty(&value)?);
    } else {
        println!(
            "{}: archive v{} with {} sections and {} bytes",
            args.archive.display(),
            version,
            section_count,
            file_bytes
        );
        println!(
            "native identity: {native_scheme}:{}",
            digest_hex(native_digest)
        );
        println!(
            "encoded sections: aie-encoded-sections-v1:{}",
            digest_hex(encoded_digest)
        );
        match (&alignment_provenance, molecular_evidence_schema) {
            (Some(provenance), Some(schema)) => {
                println!("molecular evidence schema: {schema}");
                println!("alignment provenance: {ALIGNMENT_PROVENANCE_SCHEMA}");
                for (field, value) in alignment_provenance_rows(Some(provenance)) {
                    println!("  {field}: {value}");
                }
            }
            _ => {
                println!("molecular evidence schema: unavailable (legacy archive)");
                println!("alignment provenance: {NO_ALIGNMENT_PROVENANCE}");
            }
        }
        if let Some(tails) = &terminal_tail {
            println!(
                "terminal tails: available ({} events on {} molecules in {} routed chunks; {})",
                tails.events, tails.selected_molecules, tails.chunks, tails.extraction_rule
            );
        } else {
            println!("terminal tails: unavailable (extraction rule was not recorded as evaluated)");
        }
        if let Some(binding) = &genome_reference_binding {
            println!(
                "genome reference binding: available ({:?}; caller-declared relationship)",
                binding.bound_by
            );
        } else if molecular_evidence_schema.is_some() {
            println!("genome reference binding: unavailable");
        } else {
            println!("genome reference binding: legacy/unattributed");
        }
        if has_uncorrected_barcodes(&meta) {
            println!("cell barcodes: uncorrected (not in the whitelist, as they were read)");
        }
        if let Some(region) = &uncorrected {
            println!(
                "uncorrected barcodes: {} molecules of {} barcodes in {} further sections and {} bytes",
                region.molecules, region.barcodes, region.sections, region.compressed_payload_bytes
            );
            println!("  native identity: {}", region.archive.provenance_identity());
            let encoded = &region.archive.encoded_sections_identity;
            println!("  encoded sections: {}:{}", encoded.scheme, encoded.blake3);
            let WholeFile {
                file_bytes,
                native_identity: root,
            } = &region.whole_file;
            println!("  file with both parts: {file_bytes} bytes, {}:{}", root.scheme, root.blake3);
        }
        if args.verify_content {
            if version == evidence_io::format::VERSION {
                println!(
                    "verified all committed compressed payloads ({identity_content_bytes_read} bytes)"
                );
                if let Some(region) = &uncorrected {
                    println!(
                        "verified all payloads of the uncorrected barcodes ({} bytes)",
                        region.compressed_payload_bytes
                    );
                }
            } else {
                println!(
                    "completed a {identity_content_bytes_read}-byte full-file identity scan and decoded all {compressed_payload_bytes} compressed payload bytes"
                );
            }
        } else if version == evidence_io::format::VERSION {
            println!("verified directory/root; payloads will be verified when selected");
        } else {
            println!("legacy identity required a complete {identity_content_bytes_read}-byte scan");
        }
    }
    Ok(())
}

/// Copy the sections that a reader shows as they are, except for `meta` if it is given.
fn copy_sections(
    from: &SectionReader,
    to: &mut SectionWriter,
    meta: Option<&serde_json::Map<String, serde_json::Value>>,
) -> Result<()> {
    for name in from.names() {
        match meta {
            Some(meta) if name == "meta" => to.section(name, &serde_json::to_vec(meta)?)?,
            _ => {
                let (compressed, raw_len) = from.read_compressed_at(name)?;
                to.section_precompressed(name, raw_len as u64, &compressed)?;
            }
        }
    }
    Ok(())
}

/// Write the parts of an archive to files of their own. Payloads are verified and copied; each file
/// has the identity that its part already has.
pub fn run_split_archive(args: SplitArchiveArgs) -> Result<()> {
    let outputs = [&args.corrected, &args.uncorrected];
    for out in outputs.into_iter().flatten() {
        if std::fs::symlink_metadata(out).is_ok() {
            bail!("refusing to overwrite {}", out.display());
        }
    }
    if args.corrected == args.uncorrected {
        bail!("--corrected and --uncorrected must name different files");
    }
    let source = open_part(&args.archive, false)?;
    let region = open_part(&args.archive, true)?;
    let before = source.file_metadata()?;
    let mut parts = BTreeMap::new();
    for (name, out, part) in [
        ("corrected", &args.corrected, &source),
        ("uncorrected", &args.uncorrected, &region),
    ] {
        let Some(out) = out else { continue };
        let (temporary, mut writer) = temporary_section_writer(out, "split-tmp", 0)?;
        let staging_guard = writer.try_clone_file()?;
        let result = (|| -> Result<_> {
            copy_sections(part, &mut writer, None)?;
            let (_, file, commitment) = writer.finish_with_file()?;
            let written = SectionReader::from_file(file.try_clone()?)?;
            if part.content_commitment() != Some(commitment)
                || written.content_commitment() != Some(commitment)
            {
                bail!("the {name} part differs from its commitment in the source archive");
            }
            validate_archive_input(&source, &before, &args.archive)?;
            let outcome = install_open_file_no_clobber(
                &file,
                &temporary,
                out,
                Durability::FileAndDirectory,
            )?;
            for warning in outcome.warnings {
                eprintln!("warning: {warning}");
            }
            archive_identity(&written)
        })();
        if result.is_err() {
            warn_on_failed_staging_cleanup(&temporary, &staging_guard);
        }
        parts.insert(name, (out, result?));
    }
    if args.json {
        let parts: BTreeMap<_, _> = parts
            .iter()
            .map(|(name, (out, identity))| {
                (name, serde_json::json!({"output": out, "archive": identity}))
            })
            .collect();
        let value = serde_json::json!({
            "schema": "gravlax.archive.split.v1",
            "input": args.archive,
            "parts": parts,
        });
        println!("{}", serde_json::to_string_pretty(&value)?);
        return Ok(());
    }
    for (name, (out, identity)) in parts {
        println!(
            "wrote the molecules with {name} barcodes to {} ({} bytes, {})",
            out.display(),
            identity.file_bytes,
            identity.provenance_identity()
        );
    }
    Ok(())
}

/// Decode an archive completely and write it in the layout of this version.
pub fn run_rewrite_archive(args: RewriteArchiveArgs) -> Result<()> {
    let rewrite::Rewritten { source, output } = rewrite::rewrite(&args)?;
    let identical = source.native_identity.blake3 == output.native_identity.blake3;
    if args.json {
        let value = serde_json::json!({
            "schema": "gravlax.archive.rewrite.v1",
            "input": args.archive,
            "source": source,
            "output": args.out,
            "archive": output,
            "same_identity": identical,
        });
        println!("{}", serde_json::to_string_pretty(&value)?);
        return Ok(());
    }
    println!(
        "wrote {} ({} bytes, {}) from {} bytes; it reads back the same as the source{}",
        args.out.display(),
        output.file_bytes,
        output.provenance_identity(),
        source.file_bytes,
        if identical { " and keeps its identity" } else { "" }
    );
    Ok(())
}

/// Retrofit a genome signature into an existing archive. Evidence sections are copied compressed
/// byte-for-byte. Logical-v2 archives record a separate current-reference binding in `meta`;
/// original alignment provenance is never rewritten by a later stamp.
pub fn run_stamp_genome(args: StampGenomeArgs) -> Result<()> {
    preflight_stamp_output(&args)?;
    let destination = args.out.as_deref().unwrap_or(&args.archive);
    let reporting = preflight_artifact_report(&args.report, &[destination])?;
    if reporting {
        path_parameter(&args.archive)?;
        path_parameter(&args.genome)?;
    }
    let t0 = std::time::Instant::now();
    let genome_thread = start_genome_input(&args.genome)?;
    let (sig, genome_identity) = genome_thread
        .join()
        .map_err(|_| anyhow::anyhow!("genome input thread panicked"))??;
    let mut r = SectionReader::open(&args.archive)?;
    let source_before = r.file_metadata()?;
    let source_identity = reporting.then(|| archive_identity(&r)).transpose()?;
    let mut meta: serde_json::Map<String, serde_json::Value> =
        serde_json::from_slice(&r.read("meta")?)?;
    let logical_v2 = meta
        .get("evidence_schema")
        .and_then(serde_json::Value::as_str)
        == Some(MOLECULAR_EVIDENCE_SCHEMA);
    let (_, _, previous_binding) =
        archive_capabilities(&mut r, &serde_json::Value::Object(meta.clone()), false)?;
    let target_binding = logical_v2.then(|| {
        GenomeReferenceBinding::new(
            GenomeBindingAction::StampGenome,
            verified_identity(&genome_identity),
            sig.clone(),
        )
    });
    let binding_changed = match (&previous_binding, &target_binding) {
        (Some(previous), Some(target)) => {
            previous.identity != target.identity || previous.signature != target.signature
        }
        (None, None) => false,
        _ => true,
    };
    let chroms: Vec<String> = String::from_utf8_lossy(&r.read("chroms")?)
        .lines()
        .map(|s| s.to_string())
        .collect();
    let missing: Vec<&String> = chroms.iter().filter(|n| sig.contig(n).is_none()).collect();
    if !missing.is_empty() {
        bail!(
            "--genome does not cover this archive: {} archive contig(s) absent from the FASTA \
             (first: {})",
            missing.len(),
            missing[0]
        );
    }
    if let Some(prev) = meta.get("genome_sig") {
        let prev: evidence_io::genome::GenomeSig = serde_json::from_value(prev.clone())?;
        if prev.digest == sig.digest && !binding_changed {
            let sections = file_sections(&r)?;
            if let Some(out) = args.out.as_deref() {
                let mut source = r.try_clone_file()?;
                source.seek(SeekFrom::Start(0))?;
                let outcome =
                    publish_file_no_clobber(out, Durability::FileAndDirectory, |writer| {
                        std::io::copy(&mut source, writer)?;
                        validate_archive_input(&r, &source_before, &args.archive).map_err(
                            |error| {
                                OutputError::Sink(format!(
                                    "source archive changed while it was copied: {error:#}"
                                ))
                            },
                        )?;
                        Ok(())
                    })?;
                for warning in outcome.warnings {
                    eprintln!("warning: {warning}");
                }
            } else {
                validate_archive_input(&r, &source_before, &args.archive)?;
            }
            if reporting {
                let source_identity = source_identity
                    .as_ref()
                    .expect("reporting stamp captured source identity");
                emit_stamp_report(
                    &args,
                    false,
                    source_identity,
                    source_identity,
                    &genome_identity,
                    &sig,
                    &sections,
                )?;
            } else if let Some(out) = args.out.as_deref() {
                println!(
                    "archive already stamped with this genome (digest {}); copied unchanged to {}",
                    &sig.digest[..16],
                    out.display()
                );
            } else {
                println!(
                    "archive already stamped with this genome (digest {}); nothing to do",
                    &sig.digest[..16]
                );
            }
            return Ok(());
        }
        eprintln!(
            "replacing existing genome signature (digest {} -> {})",
            &prev.digest[..16],
            &sig.digest[..16]
        );
    }
    meta.insert("genome_sig".into(), serde_json::to_value(&sig)?);
    if let Some(binding) = &target_binding {
        meta.insert(
            "genome_reference_binding".into(),
            serde_json::to_value(binding)?,
        );
    }
    let out = args.out.clone().unwrap_or_else(|| args.archive.clone());
    let (tmp, mut w) = temporary_stamp_writer(&out)?;
    let staging_guard = w.try_clone_file()?;
    let stamp_result = (|| -> Result<_> {
        copy_sections(&r, &mut w, Some(&meta))?;
        if let Some(mut region) = r.uncorrected()? {
            let mut region_meta: serde_json::Map<String, serde_json::Value> =
                serde_json::from_slice(&region.read("meta")?)?;
            for field in ["genome_sig", "genome_reference_binding"] {
                if let Some(value) = meta.get(field) {
                    region_meta.insert(field.into(), value.clone());
                }
            }
            w.begin_uncorrected()?;
            copy_sections(&region, &mut w, Some(&region_meta))?;
        }
        let (_accounting, output_file, commitment) = w.finish_with_file()?;
        validate_archive_input(&r, &source_before, &args.archive)?;
        let output_reader = SectionReader::from_file(output_file.try_clone()?)?;
        if output_reader.content_commitment() != Some(commitment) {
            bail!("stamped archive differs from its computed root commitment");
        }
        let output_identity = reporting
            .then(|| archive_identity(&output_reader))
            .transpose()?;
        let sections = reporting.then(|| file_sections(&output_reader)).transpose()?;
        if args.out.is_some() {
            let outcome = install_open_file_no_clobber(
                &output_file,
                &tmp,
                &out,
                Durability::FileAndDirectory,
            )?;
            for warning in outcome.warnings {
                eprintln!("warning: {warning}");
            }
        } else {
            // `rename` cannot name an open descriptor directly. First create a fresh link from
            // the held descriptor, so replacing the original predictable staging name can never
            // choose the inode installed over the source archive.
            let commit_path = temporary_stamp_commit_path(&out)?;
            let outcome = install_open_file_no_clobber(
                &output_file,
                &tmp,
                &commit_path,
                Durability::FileAndDirectory,
            )?;
            for warning in outcome.warnings {
                eprintln!("warning: {warning}");
            }
            let commit_metadata = std::fs::symlink_metadata(&commit_path).with_context(|| {
                format!("checking held stamp commit link {}", commit_path.display())
            })?;
            if !archive_inode_matches(&output_file.metadata()?, &commit_metadata) {
                bail!(
                    "stamp commit path {} was replaced before installation; preserving it",
                    commit_path.display()
                );
            }
            if let Err(error) = std::fs::rename(&commit_path, &out) {
                warn_on_failed_staging_cleanup(&commit_path, &output_file);
                return Err(error).with_context(|| {
                    format!("atomically replacing stamped archive {}", out.display())
                });
            }
            let installed = std::fs::symlink_metadata(&out)
                .with_context(|| format!("checking installed stamp output {}", out.display()))?;
            if !archive_inode_matches(&output_file.metadata()?, &installed) {
                bail!(
                    "installed stamp output is not the produced inode; preserving {} because a \
                     concurrent process may have replaced that path",
                    out.display()
                );
            }
        }
        Ok((output_identity, sections))
    })();
    if stamp_result.is_err() {
        warn_on_failed_staging_cleanup(&tmp, &staging_guard);
    }
    let (output_identity, sections) = stamp_result?;
    if reporting {
        emit_stamp_report(
            &args,
            true,
            source_identity
                .as_ref()
                .expect("reporting stamp captured source identity"),
            output_identity
                .as_ref()
                .expect("reporting stamp captured output identity"),
            &genome_identity,
            &sig,
            sections
                .as_ref()
                .expect("reporting stamp captured output sections"),
        )?;
    } else {
        println!(
            "stamped {} with genome signature ({} contigs, digest {}) in {:.1}s",
            out.display(),
            sig.contigs.len(),
            &sig.digest[..16],
            t0.elapsed().as_secs_f32()
        );
    }
    Ok(())
}

#[cfg(test)]
mod barcode_block_tests {
    use super::{write_archive, LazyArchive, SectionReader, BARCODE_BLOCK};
    use crate::rows::{Extracted, MolChain, MolRec};
    use smallvec::smallvec;

    #[test]
    fn queries_load_the_barcodes_of_their_cells_only() {
        let n = 2 * BARCODE_BLOCK as u32 + 100;
        // An odd multiplier visits all values, in no particular order.
        let packed: Vec<u32> = (0..n).map(|cell| cell.wrapping_mul(2_654_435_761)).collect();
        let text = |cell: u32| format!("{:08x}-{}", packed[cell as usize], cell % 3);
        let path = std::env::temp_dir().join(format!("gravlax-blocks-{}.aie", std::process::id()));
        for names in [None, Some((0..n).map(text).collect::<Vec<_>>())] {
            let molecule = |cell| MolRec {
                cell,
                umi_class: cell,
                chrom: 0,
                strand_rev: false,
                chains: smallvec![MolChain { weight: 1, reps: smallvec![(100 + cell, 0)] }],
                mms: smallvec![],
            };
            let extracted = Extracted {
                mols: (0..n).map(molecule).collect(),
                edges: Vec::new(),
                umi_hybrid: None,
                cells: if names.is_some() { (0..n).collect() } else { packed.clone() },
                cell_names: names,
                shapes: vec![evidence_io::archive::Shape { blocks: vec![(0, 50)] }],
                patterns: Vec::new(),
                n_classes: n,
                chrom_names: vec!["chr1".into()],
            };
            write_archive(&extracted, &path, 3, 4_000_000, None).unwrap();
            let mut all = LazyArchive::open(&path).unwrap();
            assert_eq!(all.barcode_sections().unwrap().len(), 3);
            let mut expected: Vec<String> = extracted.barcodes().names().collect();
            expected.sort_unstable();
            let mut listed: Vec<String> = all.cells().unwrap().names().collect();
            let last = listed[n as usize - 1].clone();
            listed.sort_unstable();
            assert_eq!(listed, expected);

            let mut some = LazyArchive::open(&path).unwrap();
            let opened = some.reader().bytes_read();
            assert_eq!(some.cells_of([n - 1]).unwrap().name(n - 1), last);
            let one = some.reader().bytes_read() - opened;
            let sections = SectionReader::open(&path).unwrap();
            // Each comes with its header.
            let size = |name: &str| {
                let entries = sections.entries();
                entries.iter().find(|entry| entry.0 == name).unwrap().3 + name.len() as u64 + 17
            };
            assert_eq!(one, size("barcodes.2"));
            assert!(some.cells_of([n]).is_err());
            assert_eq!(some.cells_of([n - 1, n - 2]).unwrap().len(), n as usize);
            assert_eq!(some.reader().bytes_read() - opened, one);
            some.cells().unwrap();
            let sizes: u64 = (0..3).map(|i| size(&format!("barcodes.{i}"))).sum();
            assert_eq!(some.reader().bytes_read() - opened, sizes);
        }
        std::fs::remove_file(path).unwrap();
    }
}

#[cfg(all(test, unix))]
mod archive_input_stability_tests {
    use super::{read_em_groups, validate_archive_input, SectionReader, SectionWriter};

    #[test]
    fn strict_em_group_barcodes_cannot_alias_a_short_packed_value() {
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir().join(format!(
            "gravlax-em-group-short-barcode-{}-{nonce}.tsv",
            std::process::id()
        ));
        std::fs::write(&path, "A\tgroup\n").unwrap();
        // `umi::pack("A")` and `umi::pack("AAAAAAAAAAAAAAAA")` have the same integer value;
        // external cell scopes must validate the barcode width before packing.
        let packed = evidence_io::umi::pack(b"AAAAAAAAAAAAAAAA").unwrap();
        let cells = super::Barcodes::new(vec![packed], None);
        let error = match read_em_groups(&path, &cells, false) {
            Ok(_) => panic!("short barcode unexpectedly entered the EM group scope"),
            Err(error) => error,
        };
        assert!(error
            .to_string()
            .contains("barcode must contain exactly 16 A/C/G/T bases"));
        std::fs::remove_file(path).ok();
    }

    #[test]
    fn held_archive_reader_rejects_path_replacement() {
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let directory = std::env::temp_dir().join(format!(
            "gravlax-archive-input-stability-{}-{nonce}",
            std::process::id()
        ));
        std::fs::create_dir(&directory).unwrap();
        let path = directory.join("source.aie");
        let held = directory.join("held.aie");
        let mut writer = SectionWriter::create(&path, 1).unwrap();
        writer.section("meta", b"{}").unwrap();
        writer.section("chroms", b"chr1\n").unwrap();
        writer.finish().unwrap();

        let reader = SectionReader::open(&path).unwrap();
        let before = reader.file_metadata().unwrap();
        std::fs::rename(&path, &held).unwrap();
        std::fs::copy(&held, &path).unwrap();
        assert!(validate_archive_input(&reader, &before, &path).is_err());

        std::fs::remove_dir_all(directory).ok();
    }

    #[test]
    fn cell_names_archive_roundtrips_and_replays_arbitrarily_formatted_barcodes() {
        use super::{emit_matrix, Columns, read_archive, write_archive, SectionReader, StreamingReplayArchive};
        use crate::rows::{MolChain, MolRec, PatAlt, SAME_SHAPE};
        use evidence_io::archive::Shape;
        use smallvec::smallvec;

        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "gravlax-cell-names-roundtrip-{}-{nonce}",
            std::process::id()
        ));
        std::fs::create_dir(&dir).unwrap();

        let names = vec![
            "ACGTACGTACGT".to_string(),
            "ACGTTGCA_TGCATGCA_GGCCAATT".to_string(),
        ];
        let x = crate::rows::Extracted {
            mols: vec![
                MolRec {
                    cell: 0,
                    umi_class: 0,
                    chrom: 0,
                    strand_rev: false,
                    chains: smallvec![MolChain {
                        weight: 2,
                        reps: smallvec![(100, 0), (105, 0)],
                    }],
                    mms: smallvec![(100, 0, 0, 1)],
                },
                MolRec {
                    cell: 1,
                    umi_class: 1,
                    chrom: 0,
                    strand_rev: false,
                    chains: smallvec![MolChain {
                        weight: 1,
                        reps: smallvec![(110, 0)],
                    }],
                    mms: smallvec![],
                },
            ],
            edges: vec![],
            umi_hybrid: None,
            cells: vec![0, 1],
            cell_names: Some(names.clone()),
            shapes: vec![Shape {
                blocks: vec![(0, 50)],
            }],
            patterns: vec![vec![PatAlt {
                chrom: 0,
                offset: 0,
                strand_flip: false,
                shape: SAME_SHAPE,
            }]],
            n_classes: 2,
            chrom_names: vec!["chr1".to_string()],
        };
        let archive_path = dir.join("multi.aie");
        write_archive(&x, &archive_path, 1, 1_000_000, None).unwrap();

        let declares_text = |path: &std::path::Path| {
            let mut reader = SectionReader::open(path).unwrap();
            assert!(!reader.has(crate::umicodec::SECTION));
            let meta: serde_json::Value =
                serde_json::from_slice(&reader.read("meta").unwrap()).unwrap();
            meta.get("cell_barcode_encoding").is_some_and(|v| v == "names")
        };
        assert!(declares_text(&archive_path));

        let decoded = read_archive(&archive_path).unwrap();
        assert_eq!(decoded.cell_names.as_deref(), Some(names.as_slice()));
        assert_eq!(decoded.barcodes().names().collect::<Vec<_>>(), names);
        let streaming = StreamingReplayArchive::open(&archive_path).unwrap();
        assert_eq!(streaming.x.cell_names.as_deref(), Some(names.as_slice()));

        let gtf = dir.join("tiny.gtf");
        std::fs::write(
            &gtf,
            "chr1\ttest\texon\t50\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"G1\";\n",
        )
        .unwrap();
        let anno = anno::Annotation::from_path(&gtf).unwrap();
        let (counts_s, _, total_s) = streaming
            .replay(&anno, anno::assign::SoloStrand::Forward, false, Default::default())
            .unwrap();
        let (counts_e, _, total_e) =
            crate::rows::replay_rows_model(&decoded, &anno, anno::assign::SoloStrand::Forward, false, Default::default())
                .unwrap();
        assert_eq!(counts_s, counts_e);
        assert_eq!(total_s, 2);
        assert_eq!(total_e, 2);

        // Full barcode list succeeds; subset fails unless ignore_unlisted is true.
        let emit = |barcodes: &str, out: &std::path::Path, ignore_unlisted| {
            let columns = Columns::new(barcodes, &streaming.x).unwrap();
            emit_matrix(&counts_s, &streaming.x, &anno, &columns, out, false, ignore_unlisted)
        };
        let out_all = dir.join("out_all");
        emit("ACGTTGCA_TGCATGCA_GGCCAATT\nACGTACGTACGT\n", &out_all, false).unwrap();
        let mtx = std::fs::read_to_string(out_all.join("matrix.mtx")).unwrap();
        assert!(mtx.contains("1 1 1\n"));
        assert!(mtx.contains("1 2 1\n"));

        let some = "ACGTTGCA_TGCATGCA_GGCCAATT\n";
        assert!(emit(some, &dir.join("out_fail"), false).is_err());
        let out_ok = dir.join("out_ok");
        emit(some, &out_ok, true).unwrap();
        let mtx_sub = std::fs::read_to_string(out_ok.join("matrix.mtx")).unwrap();
        assert!(mtx_sub.contains("1 1 1\n"));
        assert!(!mtx_sub.contains("1 2 1\n"));

        // Packed 16-bp barcodes must not be declared as text.
        let mut x_packed = x;
        x_packed.cell_names = None;
        let packed_path = dir.join("packed.aie");
        write_archive(&x_packed, &packed_path, 1, 1_000_000, None).unwrap();
        assert!(!declares_text(&packed_path));
        assert_eq!(read_archive(&packed_path).unwrap().cells, x_packed.cells);

        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn cell_hybrid_archive_roundtrips_and_replays_identically_to_global_edges() {
        use super::{read_archive, write_archive, SectionReader, StreamingReplayArchive};
        use crate::rows::{MolChain, MolRec, PatAlt, SAME_SHAPE};
        use crate::umicodec::{HybridEncoder, HybridUmiStore, UmiEdgeScope};
        use evidence_io::archive::Shape;
        use smallvec::smallvec;

        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "gravlax-cell-hybrid-roundtrip-{}-{nonce}",
            std::process::id()
        ));
        std::fs::create_dir(&dir).unwrap();

        // 3 classes in cell 0: AAAAAAAA (weight 4), AAAAAAAT (weight 2), AAAAAATT (weight 4)
        // Hamming-1 edges: (0,1) and (1,2) -> (4,2,4) collapses to 2 molecules!
        let u0 = evidence_io::umi::pack(b"AAAAAAAA").unwrap();
        let u1 = evidence_io::umi::pack(b"AAAAAAAT").unwrap();
        let u2 = evidence_io::umi::pack(b"AAAAAATT").unwrap();
        let mols = vec![
            MolRec {
                cell: 0,
                umi_class: 0,
                chrom: 0,
                strand_rev: false,
                chains: smallvec![MolChain {
                    weight: 4,
                    reps: smallvec![(100, 0), (105, 0)],
                }],
                mms: smallvec![(100, 0, 0, 1)],
            },
            MolRec {
                cell: 0,
                umi_class: 1,
                chrom: 0,
                strand_rev: false,
                chains: smallvec![MolChain {
                    weight: 2,
                    reps: smallvec![(110, 0)],
                }],
                mms: smallvec![],
            },
            MolRec {
                cell: 0,
                umi_class: 2,
                chrom: 0,
                strand_rev: false,
                chains: smallvec![MolChain {
                    weight: 4,
                    reps: smallvec![(120, 0)],
                }],
                mms: smallvec![],
            },
        ];
        let shapes = vec![Shape {
            blocks: vec![(0, 50)],
        }];
        let patterns = vec![vec![PatAlt {
            chrom: 0,
            offset: 0,
            strand_flip: false,
            shape: SAME_SHAPE,
        }]];

        let gtf = dir.join("tiny.gtf");
        std::fs::write(
            &gtf,
            "chr1\ttest\texon\t50\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"G1\";\n",
        )
        .unwrap();
        let anno = anno::Annotation::from_path(&gtf).unwrap();

        let x_global = crate::rows::Extracted {
            mols: mols.clone(),
            edges: vec![(0, 1), (1, 2)],
            umi_hybrid: None,
            cells: vec![0],
            cell_names: None,
            shapes: shapes.clone(),
            patterns: patterns.clone(),
            n_classes: 3,
            chrom_names: vec!["chr1".to_string()],
        };
        let encoder = HybridEncoder::new(8, 1, UmiEdgeScope::All).unwrap();
        let mut cells = crate::umicodec::CellBlocks::default();
        encoder.cell(&[u0, u1, u2], |_, _| true, &mut cells);
        let section = encoder.assemble(cells.iter(), Vec::new());
        let hyb = HybridUmiStore::decode(&section.bytes, 1, &[0, 0, 0]).unwrap();
        let x_hyb = crate::rows::Extracted {
            mols,
            edges: vec![],
            umi_hybrid: Some(hyb),
            cells: vec![0],
            cell_names: None,
            shapes,
            patterns,
            n_classes: 3,
            chrom_names: vec!["chr1".to_string()],
        };
        let p_global = dir.join("global.aie");
        let p_hyb = dir.join("hybrid.aie");
        write_archive(&x_global, &p_global, 1, 1_000_000, None).unwrap();
        write_archive(&x_hyb, &p_hyb, 1, 1_000_000, None).unwrap();

        let r_hyb = SectionReader::open(&p_hyb).unwrap();
        assert!(r_hyb.has(crate::umicodec::SECTION));
        drop(r_hyb);

        let s_global = StreamingReplayArchive::open(&p_global).unwrap();
        let s_hyb = StreamingReplayArchive::open(&p_hyb).unwrap();
        let (cg, _, tg) = s_global
            .replay(&anno, anno::assign::SoloStrand::Forward, false, Default::default())
            .unwrap();
        let (ch, _, th) = s_hyb
            .replay(&anno, anno::assign::SoloStrand::Forward, false, Default::default())
            .unwrap();
        let decoded_hyb = read_archive(&p_hyb).unwrap();
        let (ce, _, te) = crate::rows::replay_rows_model(
            &decoded_hyb,
            &anno,
            anno::assign::SoloStrand::Forward,
            false,
            Default::default(),
        )
        .unwrap();
        assert_eq!(tg, 2);
        assert_eq!(th, 2);
        assert_eq!(te, 2);
        assert_eq!(cg, ch);
        assert_eq!(ch, ce);

        // So do the UMI corrections, which Velocyto counts reuse.
        let corrections = |archive: &StreamingReplayArchive| {
            let forward = anno::assign::SoloStrand::Forward;
            let mut genes =
                crate::rows::ReplayRowsAccumulator::with_strand(&archive.x, &anno, forward);
            for chunk in archive.read(0, &archive.chunks).unwrap() {
                genes.add(&chunk.mols, chunk.dictionary());
            }
            genes.finish_corrections().unwrap().concat()
        };
        assert_eq!(corrections(&s_global), corrections(&s_hyb));
        assert_eq!(corrections(&s_hyb).len(), 1);

        std::fs::remove_dir_all(dir).ok();
    }
}
