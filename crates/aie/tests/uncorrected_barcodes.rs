//! Molecules whose barcode cannot be corrected to the whitelist, kept in a region of their own.

use evidence_io::format::SectionReader;
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::io::{Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let path =
            std::env::temp_dir().join(format!("gravlax-uncorrected-{name}-{}", std::process::id()));
        std::fs::remove_dir_all(&path).ok();
        std::fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        std::fs::remove_dir_all(&self.0).ok();
    }
}

/// The program, running among the reads of the compatibility tests.
fn aie() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_aie"));
    command
        .current_dir(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/compat"))
        .env("RAYON_NUM_THREADS", "4");
    command
}

fn run(command: &mut Command) -> Output {
    let output = command.output().unwrap();
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{command:?}\n{error}");
    output
}

fn fails(command: &mut Command, reason: &str) {
    let output = command.output().unwrap();
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "{command:?} must fail");
    assert!(error.contains(reason), "{error}");
}

fn json(command: &mut Command) -> Value {
    serde_json::from_slice(&run(command).stdout).unwrap()
}

fn ingest(options: &[&str], out: &Path) {
    run(aie()
        .args(["ingest-archive", "reads.bam"])
        .args(options)
        .arg("--out")
        .arg(out));
}

/// Options that give every kind of section to both parts.
const WHITELIST: [&str; 6] = [
    "--whitelist",
    "whitelist.txt",
    "--terminal-tails",
    "--access-index",
    "--chunk-records",
    "100",
];

fn ingest_both(out: &Path) {
    ingest(&[&WHITELIST[..], &["--keep-uncorrected"]].concat(), out);
}

fn split(from: &Path, corrected: &Path, uncorrected: &Path) -> Value {
    json(
        aie()
            .arg("split-archive")
            .arg(from)
            .arg("--corrected")
            .arg(corrected)
            .arg("--uncorrected")
            .arg(uncorrected)
            .arg("--json"),
    )
}

/// UMIs by barcode and gene.
fn counts(
    archive: &Path,
    options: &[&str],
    scratch: &Scratch,
) -> BTreeMap<String, BTreeMap<String, u32>> {
    let out = scratch.path("counts");
    std::fs::remove_dir_all(&out).ok();
    run(aie()
        .arg("replay-rows")
        .arg(archive)
        .args(["--gtf", "genes.gtf", "--gene-full", "--out-dir"])
        .arg(&out)
        .args(options));
    let lines = |name: &str| -> Vec<String> {
        let text = std::fs::read_to_string(out.join(name)).unwrap();
        text.lines().map(str::to_owned).collect()
    };
    let (genes, barcodes) = (lines("features.tsv"), lines("barcodes.tsv"));
    let mut counts: BTreeMap<String, BTreeMap<String, u32>> = barcodes
        .iter()
        .map(|b| (b.clone(), BTreeMap::new()))
        .collect();
    for line in lines("matrix.mtx").iter().skip(3) {
        let v: Vec<usize> = line.split(' ').map(|v| v.parse().unwrap()).collect();
        let row = counts.get_mut(&barcodes[v[1] - 1]).unwrap();
        row.insert(genes[v[0] - 1].clone(), v[2] as u32);
    }
    counts
}

#[test]
fn both_parts_are_the_archives_that_separate_files_would_be() {
    let scratch = Scratch::new("parts");
    let [plain, both, corrected, uncorrected] =
        ["plain", "both", "corrected", "uncorrected"].map(|n| scratch.path(&format!("{n}.aie")));
    ingest(&WHITELIST, &plain);
    ingest_both(&both);
    let report = split(&both, &corrected, &uncorrected);

    // Keeping the other molecules changes nothing in the corrected ones, down to the last byte.
    assert_eq!(
        std::fs::read(&plain).unwrap(),
        std::fs::read(&corrected).unwrap()
    );
    let file = SectionReader::open(&both).unwrap();
    let region = file.uncorrected().unwrap().unwrap();
    for (name, part, alone) in [
        ("corrected", &file, &corrected),
        ("uncorrected", &region, &uncorrected),
    ] {
        let expected = SectionReader::open(alone).unwrap();
        let root = expected.content_commitment().unwrap();
        assert_eq!(part.content_commitment(), Some(root));
        let archive = &report["parts"][name]["archive"];
        assert_eq!(archive["native_identity"]["blake3"], root.to_hex());
        assert_eq!(
            archive["file_bytes"],
            std::fs::metadata(alone).unwrap().len()
        );
    }
    // Every kind of section occurs in both.
    for part in [&file, &region] {
        assert!(part.names().any(|name| name.starts_with("tail.c")));
        assert!(part.has("index.access"));
    }

    for (command, inputs) in [
        ("doctor", [&both, &uncorrected]),
        ("inspect-archive", [&both, &uncorrected]),
    ] {
        for input in inputs {
            run(aie().arg(command).arg(input).arg("--verify-content"));
        }
    }
    let inspected = json(aie().arg("inspect-archive").arg(&both).arg("--json"));
    let found = &inspected["uncorrected_barcodes"];
    assert!(found["molecules"].as_u64().unwrap() > 50);
    assert_eq!(
        found["archive"]["native_identity"],
        report["parts"]["uncorrected"]["archive"]["native_identity"]
    );
    assert_eq!(
        inspected["native_identity"],
        report["parts"]["corrected"]["archive"]["native_identity"]
    );
    assert_ne!(
        found["whole_file"]["native_identity"],
        inspected["native_identity"]
    );
    let bytes = |path: &Path| std::fs::metadata(path).unwrap().len();
    assert_eq!(inspected["file_bytes"], bytes(&corrected));
    assert_eq!(found["archive"]["file_bytes"], bytes(&uncorrected));
    assert_eq!(found["whole_file"]["file_bytes"], bytes(&both));
    let plain = json(aie().arg("inspect-archive").arg(&plain).arg("--json"));
    assert!(plain.get("uncorrected_barcodes").is_none());

    // A part is never written over something, and there must be one to write.
    fails(
        aie()
            .arg("split-archive")
            .arg(&both)
            .arg("--corrected")
            .arg(&corrected),
        "refusing",
    );
    fails(aie().arg("split-archive").arg(&both), "--corrected");
    let new = scratch.path("new.aie");
    fails(
        aie()
            .arg("split-archive")
            .arg(&corrected)
            .arg("--corrected")
            .arg(&new),
        "no molecules",
    );
    assert!(!new.exists());
}

/// Uncorrected barcodes keep their reads as they are: a tag-based archive, which corrects nothing,
/// has the same counts for all barcodes that are not close to a listed one.
#[test]
fn uncorrected_barcodes_have_the_counts_of_their_reads() {
    let scratch = Scratch::new("counts");
    let [both, raw] = ["both", "raw"].map(|n| scratch.path(&format!("{n}.aie")));
    ingest_both(&both);
    ingest(
        &[
            "--barcode-source",
            "bam-tags",
            "--cb-tag",
            "CR",
            "--ub-tag",
            "UR",
        ],
        &raw,
    );
    let found = counts(&both, &["--uncorrected"], &scratch);
    let list = scratch.path("barcodes.txt");
    let names: Vec<&str> = found.keys().map(String::as_str).collect();
    assert!(names.is_sorted() && names.len() > 20, "{}", names.len());
    std::fs::write(&list, names.join("\n")).unwrap();
    let list = list.to_str().unwrap();
    let expected = counts(
        &raw,
        &["--barcodes", list, "--ignore-unlisted-barcodes"],
        &scratch,
    );

    let whitelist = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/compat/whitelist.txt"),
    )
    .unwrap();
    let listed: BTreeSet<&str> = whitelist.lines().collect();
    let distance = |a: &str, b: &str| a.bytes().zip(b.bytes()).filter(|(a, b)| a != b).count();
    let (mut far, mut umis) = (0, 0);
    for (barcode, genes) in &found {
        assert!(!listed.contains(barcode.as_str()));
        if listed.iter().all(|b| distance(barcode, b) > 1) {
            assert_eq!(genes, &expected[barcode], "{barcode}");
            far += 1;
            umis += genes.values().sum::<u32>();
        }
    }
    assert!(far > 10 && umis > 20, "{far} {umis}");

    // A list selects columns as usual, and the report names the part that was counted.
    let report = scratch.path("report.json");
    let options = [
        "--uncorrected",
        "--barcodes",
        list,
        "--report-format",
        "json",
        "--report-output",
    ];
    let options = [&options[..], &[report.to_str().unwrap()]].concat();
    assert_eq!(counts(&both, &options, &scratch), found);
    let report: Value = serde_json::from_slice(&std::fs::read(&report).unwrap()).unwrap();
    let inspected = json(aie().arg("inspect-archive").arg(&both).arg("--json"));
    let region = &inspected["uncorrected_barcodes"]["archive"]["native_identity"]["blake3"];
    assert!(report.to_string().contains(region.as_str().unwrap()));
    assert!(!report
        .to_string()
        .contains(inspected["native_identity"]["blake3"].as_str().unwrap()));
}

/// Commands use the corrected molecules unless they are asked for the others.
#[test]
fn queries_see_one_part_at_a_time() {
    let scratch = Scratch::new("queries");
    let [plain, both, corrected, uncorrected] =
        ["plain", "both", "corrected", "uncorrected"].map(|n| scratch.path(&format!("{n}.aie")));
    ingest(&WHITELIST, &plain);
    ingest_both(&both);
    split(&both, &corrected, &uncorrected);
    let query = |archive: &Path, options: &[&str]| {
        let mut command = aie();
        command.arg("query").arg(archive).args(options);
        command.args(["region", "chr1:10000-20000", "--format", "json"]);
        let mut found = json(&mut command);
        // The path is all that may differ.
        let text = found
            .to_string()
            .replace(archive.to_str().unwrap(), "archive");
        found = serde_json::from_str(&text).unwrap();
        found["data"]["tables"].clone()
    };
    let whole = query(&plain, &[]);
    assert_eq!(query(&both, &[]), whole);
    let others = query(&both, &["--uncorrected"]);
    assert_eq!(others, query(&uncorrected, &[]));
    assert_ne!(others, whole);

    let barcodes = ["--barcodes", "barcodes.tsv"];
    assert_eq!(
        counts(&both, &barcodes, &scratch),
        counts(&plain, &barcodes, &scratch)
    );
    let options = ["--uncorrected", "--eager"];
    assert_eq!(
        counts(&both, &options, &scratch),
        counts(&both, &["--uncorrected"], &scratch)
    );

    let mut without = aie();
    without
        .arg("query")
        .arg(&plain)
        .args(["--uncorrected", "region", "chr1:1-1000"]);
    fails(&mut without, "no molecules with uncorrected barcodes");
    let out = scratch.path("none");
    let mut tags = aie();
    tags.args([
        "ingest-archive",
        "reads.bam",
        "--barcode-source",
        "bam-tags",
        "--cb-tag",
        "CR",
    ]);
    fails(
        tags.args(["--keep-uncorrected", "--out"]).arg(&out),
        "requires --whitelist",
    );
    let mut replay = aie();
    replay
        .arg("replay-rows")
        .arg(&plain)
        .args(["--gtf", "genes.gtf", "--out-dir"])
        .arg(&out);
    fails(&mut replay, "--barcodes");
    assert!(!out.exists());
}

/// A stamp reaches both parts, and an archive of a collection may gain or lose the region.
#[test]
fn stamps_cover_both_parts_and_collections_only_the_corrected_one() {
    let scratch = Scratch::new("stamp");
    let [plain, both, stamped, corrected, uncorrected] =
        ["plain", "both", "stamped", "corrected", "uncorrected"]
            .map(|n| scratch.path(&format!("{n}.aie")));
    let genome = scratch.path("genome.fa");
    let mut fasta = String::new();
    for (name, len) in [
        ("chr1", 200_000),
        ("chr2", 120_000),
        ("chrM", 16_000),
        ("scaffold_1", 9_000),
    ] {
        fasta += &format!(">{name}\n{}\n", "ACGT".repeat(len / 4));
    }
    std::fs::write(&genome, fasta).unwrap();
    ingest(&WHITELIST, &plain);
    ingest_both(&both);
    let stamp = |archive: &Path, out: &Path| {
        let mut command = aie();
        command
            .arg("stamp-genome")
            .arg(archive)
            .arg("--genome")
            .arg(&genome);
        run(command.arg("--out").arg(out));
    };
    stamp(&both, &stamped);
    split(&stamped, &corrected, &uncorrected);
    let expected = scratch.path("expected.aie");
    stamp(&plain, &expected);
    assert_eq!(
        std::fs::read(&expected).unwrap(),
        std::fs::read(&corrected).unwrap()
    );
    let binding = |archive: &Path| {
        let inspected = json(aie().arg("inspect-archive").arg(archive).arg("--json"));
        let binding = &inspected["molecular_evidence"]["genome_reference_binding"];
        assert!(binding.is_object());
        binding.clone()
    };
    assert_eq!(binding(&corrected), binding(&uncorrected));
    run(aie().args(["doctor", "--verify-content"]).arg(&stamped));

    let (sample, index) = (scratch.path("sample.aie"), scratch.path("one.aicollection"));
    std::fs::copy(&both, &sample).unwrap();
    let another = scratch.path("another.aie");
    ingest(
        &["--whitelist", "whitelist.txt", "--geometry-fidelity"],
        &another,
    );
    let mut build = aie();
    build.args(["collection", "build", "--allow-unstamped"]);
    for (name, path) in [("one", &sample), ("two", &another)] {
        build.args(["--sample", &format!("{name}={}", path.display())]);
    }
    run(build.arg("--out").arg(&index));
    let query = || {
        let mut command = aie();
        command
            .args(["collection", "region"])
            .arg(&index)
            .args(["chr1:10000-20000", "--verify-content"]);
        command
    };
    run(&mut query());
    std::fs::copy(&plain, &sample).unwrap();
    run(&mut query());
    std::fs::copy(&stamped, &sample).unwrap();
    fails(&mut query(), "archive root changed");
}

/// Damaged uncorrected molecules do not get in the way of the others.
#[test]
fn damage_to_the_region_stays_there() {
    let scratch = Scratch::new("damage");
    let both = scratch.path("both.aie");
    ingest_both(&both);
    let barcodes = ["--barcodes", "barcodes.tsv"];
    let expected = counts(&both, &barcodes, &scratch);
    let bytes = std::fs::read(&both).unwrap();
    let name = b"uncorrected/c0";
    let at = bytes.windows(name.len()).position(|w| w == name).unwrap();
    let mut file = std::fs::OpenOptions::new().write(true).open(&both).unwrap();
    let payload = at + name.len() + 16 + 20;
    file.seek(SeekFrom::Start(payload as u64)).unwrap();
    file.write_all(&[bytes[payload] ^ 1]).unwrap();
    drop(file);

    assert_eq!(counts(&both, &barcodes, &scratch), expected);
    let mut replay = aie();
    replay
        .arg("replay-rows")
        .arg(&both)
        .args(["--uncorrected", "--gtf", "genes.gtf"]);
    fails(
        replay.arg("--out-dir").arg(scratch.path("none")),
        "digest mismatch",
    );
    fails(
        aie()
            .args(["inspect-archive", "--verify-content"])
            .arg(&both),
        "digest mismatch",
    );
    let split = |part: &str| {
        let mut command = aie();
        command
            .arg("split-archive")
            .arg(&both)
            .arg(format!("--{part}"));
        command.arg(scratch.path(&format!("{part}.aie")));
        command
    };
    run(&mut split("corrected"));
    fails(&mut split("uncorrected"), "digest mismatch");
    assert!(!scratch.path("uncorrected.aie").exists());
}

#[test]
fn rewriting_keeps_both_parts() {
    let scratch = Scratch::new("rewrite");
    let [both, again] = ["both", "again"].map(|n| scratch.path(&format!("{n}.aie")));
    ingest_both(&both);
    run(aie().arg("rewrite-archive").arg(&both).arg("--out").arg(&again));
    assert_eq!(std::fs::read(&both).unwrap(), std::fs::read(&again).unwrap());
    fails(
        aie().arg("rewrite-archive").arg(&both).arg("--out").arg(&again),
        "refusing to overwrite",
    );

    // A damaged part is an error, and leaves nothing behind.
    let mut bytes = std::fs::read(&both).unwrap();
    let region = SectionReader::open(&both).unwrap().uncorrected().unwrap().unwrap();
    let at = region.entries().iter().find(|entry| entry.0 == "c0").unwrap().1 as usize;
    bytes[at + 40] ^= 1;
    std::fs::write(&both, bytes).unwrap();
    let out = scratch.path("none.aie");
    fails(aie().arg("rewrite-archive").arg(&both).arg("--out").arg(&out), "digest mismatch");
    assert!(!out.exists());
}
