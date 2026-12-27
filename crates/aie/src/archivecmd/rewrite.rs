//! Writing an archive again from everything that it holds.
//!
//! Records keep their order and all ids, so the only differences are those of the layout. Rewriting
//! an archive of the current layout gives the same file.

use super::read::{open_part, read_chunk_index, read_dicts, read_edges, ChunkInfo};
use super::write::{write_archive_sections, WriteOptions};
use super::{
    archive_capabilities, archive_identity, has_uncorrected_barcodes, temporary_section_writer,
    validate_archive_input, warn_on_failed_staging_cleanup, ArchiveContentIdentity,
    RewriteArchiveArgs, DEFAULT_ZSTD_LEVEL,
};
use crate::extract::{Dictionaries, MoleculeStore, UmiEvidence};
use anyhow::{bail, Context, Result};
use evidence_io::alignment_provenance::{
    AlignmentProvenanceManifest, GenomeReferenceBinding, JUNCTION_CATALOGUE_SECTION,
};
use evidence_io::format::{SectionReader, SectionWriter};
use evidence_io::genome::GenomeSig;
use evidence_io::terminal_tail;
use gravlax_output::{install_open_file_no_clobber, Durability};
use std::collections::BTreeSet;

/// One part of an archive, decoded completely.
struct Part {
    store: MoleculeStore,
    umis: UmiEvidence,
    meta: serde_json::Value,
    manifest: Option<AlignmentProvenanceManifest>,
    catalogue: Option<Vec<u8>>,
    genome_sig: Option<GenomeSig>,
    binding: Option<GenomeReferenceBinding>,
    terminal_tails: bool,
    access_index: bool,
}

impl Part {
    fn read(reader: &mut SectionReader) -> Result<Self> {
        let meta: serde_json::Value = serde_json::from_slice(&reader.read("meta")?)?;
        let (manifest, tails, binding) = archive_capabilities(reader, &meta, true)?;
        let catalogue = reader
            .has(JUNCTION_CATALOGUE_SECTION)
            .then(|| reader.read(JUNCTION_CATALOGUE_SECTION))
            .transpose()?;
        let genome_sig = meta.get("genome_sig").cloned();
        let genome_sig = genome_sig.map(serde_json::from_value).transpose()?;
        let mut dicts = read_dicts(reader)?;
        let chunks = read_chunk_index(reader)?;
        let umis = match dicts.umi_hybrid.take() {
            Some(hybrid) => UmiEvidence::Hybrid(hybrid.encode()?),
            None => UmiEvidence::Edges(read_edges(reader)?),
        };
        let (chains, patterns) = dicts.native()?;
        let dictionaries = Dictionaries {
            chrom_names: dicts.chrom_names.clone(),
            chains: chains.clone(),
            patterns: patterns.clone(),
            packed_cells: match dicts.cell_names {
                Some(_) => Vec::new(),
                None => dicts.cells.clone(),
            },
            cell_names: dicts.cell_names.clone(),
            // Only deriving UMI evidence from reads needs it.
            umi_len: 0,
        };
        let heads: Vec<_> = chunks.iter().map(ChunkInfo::head).collect();
        let (records, reader) = (dicts.chunks(reader), &*reader);
        let store = MoleculeStore::from_chunks(dictionaries, &heads, dicts.n_classes, |i, add| {
            let section = format!("tail.c{i}");
            let selected = if reader.has(&section) {
                let (compressed, raw_len) = reader.read_compressed_at(&section)?;
                let raw = evidence_io::format::decompress(&compressed, raw_len)?;
                terminal_tail::decode_chunk(&raw, chunks[i].n_mols)?
            } else {
                Vec::new()
            };
            let (mut selected, mut ordinal) = (selected.into_iter().peekable(), 0);
            records.molecules(i, &chunks[i], |m| {
                m.tails.clear();
                if let Some(mine) = selected.next_if(|s| s.local_ordinal == ordinal) {
                    for event in mine.events {
                        let anchor = i64::from(m.anchor).checked_add(event.anchor_delta);
                        let anchor = anchor.and_then(|a| u32::try_from(a).ok());
                        let anchor = anchor.context("terminal-tail anchor exceeds u32")?;
                        if event.reverse != m.reverse {
                            bail!("terminal-tail event disagrees with the strand of its molecule");
                        }
                        m.tails.push((anchor, event.signal));
                    }
                }
                ordinal += 1;
                add(m)
            })
        })?;
        if store.n_records != dicts.n_mols as u64 || store.class_cells != dicts.cell_of_class {
            bail!("the archive's records disagree with its metadata or UMI classes");
        }
        Ok(Self {
            store,
            umis,
            manifest,
            catalogue,
            genome_sig,
            binding,
            terminal_tails: tails.is_some(),
            access_index: reader.has(crate::accessindex::SECTION),
            meta,
        })
    }

    fn level(&self) -> i32 {
        let manifest = self.manifest.as_ref();
        manifest.map_or(DEFAULT_ZSTD_LEVEL, |m| m.ingest.zstd_level)
    }

    fn write(&self, writer: SectionWriter) -> Result<SectionWriter> {
        let number = |key: &str| self.meta.get(key).and_then(serde_json::Value::as_u64);
        let options = WriteOptions {
            level: self.level(),
            chunk_bp: u32::try_from(number("chunk_bp").context("meta lacks chunk_bp")?)?,
            chunk_records: usize::try_from(number("chunk_record_target").unwrap_or(0))?,
            access_index: self.access_index,
            terminal_tails: self.terminal_tails,
            genome_sig: self.genome_sig.as_ref(),
            alignment_provenance: self.manifest.as_ref(),
            junction_catalogue_bytes: self.catalogue.as_deref(),
            genome_reference_binding: self.binding.as_ref(),
            uncorrected: has_uncorrected_barcodes(&self.meta),
        };
        Ok(write_archive_sections(&self.store, &self.umis, writer, &options)?.0)
    }

    /// Whether another part holds the same evidence and declarations.
    fn agrees_with(&self, other: &Self) -> Result<bool> {
        let same_umis = match (&self.umis, &other.umis) {
            (UmiEvidence::Edges(a), UmiEvidence::Edges(b)) => a == b,
            (UmiEvidence::Hybrid(a), UmiEvidence::Hybrid(b)) => a.bytes == b.bytes,
            _ => false,
        };
        Ok(same_umis
            && self.manifest == other.manifest
            && self.catalogue == other.catalogue
            && self.genome_sig == other.genome_sig
            && self.binding == other.binding
            && self.terminal_tails == other.terminal_tails
            && self.access_index == other.access_index
            && self.store.holds_the_same_as(&other.store)?)
    }
}

/// Kinds of sections: their names without the numbers of blocks.
fn kinds(reader: &SectionReader) -> BTreeSet<&str> {
    reader
        .names()
        .map(|name| name.trim_end_matches(|c: char| c.is_ascii_digit() || c == '.'))
        .collect()
}

pub(super) struct Rewritten {
    pub(super) source: ArchiveContentIdentity,
    pub(super) output: ArchiveContentIdentity,
}

pub(super) fn rewrite(args: &RewriteArchiveArgs) -> Result<Rewritten> {
    if std::fs::symlink_metadata(&args.out).is_ok() {
        bail!("refusing to overwrite {}", args.out.display());
    }
    let mut source = open_part(&args.archive, false)?;
    let before = source.file_metadata()?;
    let mut region = source.uncorrected()?;
    let main = Part::read(&mut source)?;
    let other = region.as_mut().map(Part::read).transpose()?;
    let (temporary, writer) = temporary_section_writer(&args.out, "rewrite-tmp", main.level())?;
    let staging_guard = writer.try_clone_file()?;
    let result = (|| -> Result<_> {
        let mut writer = main.write(writer)?;
        if let Some(other) = &other {
            writer.begin_uncorrected()?;
            writer = other.write(writer)?;
        }
        let (_, file, _) = writer.finish_with_file()?;
        // The source may be deleted once the new archive exists, so compare them first.
        let mut written = SectionReader::from_file(file.try_clone()?)?;
        let mut written_region = written.uncorrected()?;
        let pairs = [
            (Some(&source), Some(&main), Some(&mut written)),
            (region.as_ref(), other.as_ref(), written_region.as_mut()),
        ];
        for (reader, part, written) in pairs {
            let (reader, part, written) = match (reader, part, written) {
                (Some(reader), Some(part), Some(written)) => (reader, part, written),
                (None, None, None) => continue,
                _ => bail!("the new archive has other parts than the source"),
            };
            if let Some(kind) = kinds(reader).difference(&kinds(written)).next() {
                bail!("cannot carry over the {kind} sections of this archive");
            }
            if !part.agrees_with(&Part::read(written)?)? {
                bail!("the new archive reads back differently from the source");
            }
        }
        let output = archive_identity(&written)?;
        validate_archive_input(&source, &before, &args.archive)?;
        let durability = Durability::FileAndDirectory;
        let outcome = install_open_file_no_clobber(&file, &temporary, &args.out, durability)?;
        for warning in outcome.warnings {
            eprintln!("warning: {warning}");
        }
        Ok(Rewritten {
            source: archive_identity(&source)?,
            output,
        })
    })();
    if result.is_err() {
        warn_on_failed_staging_cleanup(&temporary, &staging_guard);
    }
    result
}
