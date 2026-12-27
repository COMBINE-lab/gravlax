//! Archives written by earlier versions must keep giving the results they gave then, and new
//! archives of the same reads must agree with them. See `data/compat/README.md`.

use evidence_io::format::{read_sections, SectionWriter};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const PROVENANCE: &str = evidence_io::alignment_provenance::ALIGNMENT_PROVENANCE_SECTION;

/// Fixture, the options it was ingested with, and the file with its expected matrices.
const ARCHIVES: [(&str, &[&str], &str); 4] = [
    (
        "global",
        &[
            "--whitelist",
            "whitelist.txt",
            "--umi-codec",
            "global-edges",
        ],
        "whitelist",
    ),
    (
        "hybrid",
        &[
            "--whitelist",
            "whitelist.txt",
            "--umi-codec",
            "cell-hybrid",
            "--umi-edges",
            "same-chrom",
            "--terminal-tails",
            "--access-index",
        ],
        "whitelist",
    ),
    (
        "text",
        &[
            "--barcode-source",
            "bam-tags",
            "--cb-tag",
            "XB",
            "--ub-tag",
            "UR",
            "--umi-codec",
            "cell-hybrid",
            "--umi-edges",
            "all",
            "--umi-hamming",
            "2",
        ],
        "text",
    ),
    (
        "fidelity",
        &[
            "--whitelist",
            "whitelist.txt",
            "--umi-codec",
            "global-edges",
            "--geometry-fidelity",
            "--chunk-mb",
            "1",
            "--chunk-records",
            "100",
        ],
        "fidelity",
    ),
];

/// Fixtures of version 0.3.0, which already wrote the current molecule layout, but all barcodes to
/// one section. They were ingested with the options of an entry of [`ARCHIVES`].
const WITH_ONE_BARCODE_SECTION: [(&str, usize); 2] = [("hybrid-0.3.0", 1), ("text-0.3.0", 2)];

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let path =
            std::env::temp_dir().join(format!("gravlax-compat-{name}-{}", std::process::id()));
        std::fs::remove_dir_all(&path).ok();
        std::fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        std::fs::remove_dir_all(&self.0).ok();
    }
}

/// How versions up to 0.2.3 counted UMIs.
const EARLIER_RULE: [&str; 2] = ["--umi-filter", "best-gene"];

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/compat")
        .join(name)
}

/// The program, running among the fixtures.
fn aie(threads: usize) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_aie"));
    command
        .current_dir(data(""))
        .env("RAYON_NUM_THREADS", threads.to_string());
    command
}

fn run(command: &mut Command) -> Output {
    let output = command.output().unwrap();
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{command:?}\n{error}");
    output
}

fn ingest(options: &[&str], threads: usize, out: &Path) {
    run(aie(threads)
        .args(["ingest-archive", "reads.bam"])
        .args(options)
        .arg("--out")
        .arg(out));
}

/// Every matrix of every counting mode and strand.
fn matrices(source: &[&str], input: &Path, scratch: &Scratch) -> String {
    let mut text = String::new();
    for strand in ["forward", "reverse"] {
        for (mode, files) in [
            ("", &["matrix.mtx"][..]),
            ("--gene-full", &["matrix.mtx"]),
            (
                "--velocity",
                &[
                    "spliced.mtx",
                    "unspliced.mtx",
                    "ambiguous.mtx",
                    "entries.complete.tsv",
                ],
            ),
        ] {
            let out = scratch.0.join("matrices");
            std::fs::remove_dir_all(&out).ok();
            let mut command = aie(4);
            command
                .arg("replay-rows")
                .arg(input)
                .args(source)
                .arg("--out-dir")
                .arg(&out);
            command.args(["--gtf", "genes.gtf", "--barcodes", "barcodes.tsv"]);
            command
                .args(["--solo-strand", strand])
                .args((!mode.is_empty()).then_some(mode));
            run(&mut command);
            for file in files {
                text += &format!("== {strand} {mode} {file}\n");
                text += &std::fs::read_to_string(out.join(file)).unwrap();
            }
        }
    }
    text
}

fn expected(name: &str) -> String {
    let text = std::fs::read_to_string(data(&format!("{name}.expected.txt"))).unwrap();
    text.replace('\r', "")
}

fn doctor(archive: &Path) -> bool {
    aie(2)
        .arg("doctor")
        .arg(archive)
        .arg("--verify-content")
        .output()
        .unwrap()
        .status
        .success()
}

#[test]
fn counts_do_not_depend_on_the_version_that_wrote_the_archive() {
    let scratch = Scratch::new("counts");
    for (name, options, results) in ARCHIVES {
        let (old, new) = (
            data(&format!("{name}.aie")),
            scratch.0.join(format!("{name}.aie")),
        );
        ingest(options, 4, &new);
        for archive in [&old, &new] {
            assert!(
                matrices(&EARLIER_RULE, archive, &scratch) == expected(results),
                "{archive:?}"
            );
            assert!(doctor(archive), "{archive:?}");
        }
    }
    for (name, like) in WITH_ONE_BARCODE_SECTION {
        let archive = data(&format!("{name}.aie"));
        let results = expected(ARCHIVES[like].2);
        assert!(matrices(&EARLIER_RULE, &archive, &scratch) == results, "{name}");
        assert!(doctor(&archive), "{name}");
    }
}

/// Barcodes are all that differs from the archives of version 0.3.0.
#[test]
fn barcodes_moved_to_sections_of_their_own() {
    let scratch = Scratch::new("barcodes");
    for (name, like) in WITH_ONE_BARCODE_SECTION {
        let new = scratch.0.join(format!("{name}.aie"));
        ingest(ARCHIVES[like].1, 4, &new);
        let [old, new] = [data(&format!("{name}.aie")), new].map(|path| {
            let sections = read_sections(&path).unwrap();
            sections.into_iter().collect::<BTreeMap<_, _>>()
        });
        let meta: serde_json::Value = serde_json::from_slice(&old["meta"]).unwrap();
        let barcodes = [&old["barcodes"], &new["barcodes.0"]].map(|raw| {
            let cells = meta["cells"].as_u64().unwrap() as usize;
            evidence_io::barcode::decode(raw, cells).unwrap()
        });
        assert_eq!(barcodes[0], barcodes[1], "{name}");
        assert_eq!(old.len(), new.len());
        let same = |name: &str| !name.starts_with("barcodes") && name != "meta" && name != PROVENANCE;
        for (section, raw) in old.iter().filter(|(section, _)| same(section)) {
            assert!(new[section] == *raw, "{name} {section}");
        }
    }
}

/// Nothing but the archive is needed to bring it to the layout of this version.
#[test]
fn rewriting_an_earlier_archive_gives_what_its_reads_give() {
    let scratch = Scratch::new("rewrite");
    let rewrite = |from: &Path, to: &Path| {
        let mut command = aie(4);
        command.arg("rewrite-archive").arg(from).arg("--out").arg(to);
        command.arg("--json").output().unwrap()
    };
    let contents = |path: &Path| -> BTreeMap<String, Vec<u8>> {
        let mut sections: BTreeMap<_, _> = read_sections(path).unwrap().into_iter().collect();
        // It still says which version read the alignments.
        sections.remove(PROVENANCE).unwrap();
        sections
    };
    for (name, like) in WITH_ONE_BARCODE_SECTION {
        let [new, rewritten, again] =
            ["new", "rewritten", "again"].map(|n| scratch.0.join(format!("{name}-{n}.aie")));
        ingest(ARCHIVES[like].1, 4, &new);
        let old = data(&format!("{name}.aie"));
        let out = rewrite(&old, &rewritten);
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        assert!(contents(&rewritten) == contents(&new), "{name}");
        assert_eq!(
            read_sections(&old).unwrap().into_iter().find(|s| s.0 == PROVENANCE),
            read_sections(&rewritten).unwrap().into_iter().find(|s| s.0 == PROVENANCE)
        );
        assert!(doctor(&rewritten));

        // There is nothing left to change.
        let out = rewrite(&rewritten, &again);
        let report: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(report["same_identity"], true);
        let bytes = |path| std::fs::read(path).unwrap();
        assert!(bytes(&rewritten) == bytes(&again));
        assert!(!rewrite(&old, &again).status.success());
        assert!(bytes(&rewritten) == bytes(&again));
    }
    // The layout before that has no splice chains to carry over.
    let out = rewrite(&data("hybrid.aie"), &scratch.0.join("none.aie"));
    assert!(!out.status.success());
    let message = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(message.contains("build it again from its alignments"), "{message}");
    let left = std::fs::read_dir(&scratch.0).unwrap().count();
    assert_eq!(left, 3 * WITH_ONE_BARCODE_SECTION.len());
}

#[test]
fn counting_from_the_reads_themselves_gives_the_same_matrices() {
    let scratch = Scratch::new("reads");
    for (_, options, results) in &ARCHIVES[..3] {
        // Options that only concern the archive file.
        let options: Vec<&str> = options
            .iter()
            .copied()
            .filter(|o| !["--terminal-tails", "--access-index"].contains(o))
            .chain(["--from-bam"])
            .chain(EARLIER_RULE)
            .collect();
        assert!(matrices(&options, &data("reads.bam"), &scratch) == expected(results));
    }
}

/// New archives know all that the rule of STARsolo needs, whichever way they are read. It is the
/// default.
#[test]
fn counts_like_starsolo_agree_between_archives_and_reads() {
    let scratch = Scratch::new("starsolo");
    let rule = ["--umi-filter", "starsolo"];
    for (name, options, results) in &ARCHIVES[1..3] {
        let new = scratch.0.join(format!("{name}.aie"));
        ingest(options, 4, &new);
        let counted = matrices(&rule, &new, &scratch);
        assert!(counted != expected(results), "{name}: the rules make no difference");
        assert!(matrices(&[], &new, &scratch) == counted, "{name}: not the default");
        let eager = [&rule[..], &["--eager"]].concat();
        assert!(matrices(&eager, &new, &scratch) == counted, "{name}");
        let from_reads: Vec<&str> = (options.iter().copied())
            .filter(|o| !["--terminal-tails", "--access-index"].contains(o))
            .chain(["--from-bam"])
            .chain(rule)
            .collect();
        assert!(matrices(&from_reads, &data("reads.bam"), &scratch) == counted, "{name}");
        // Archives without this knowledge are counted as well as possible, with a note.
        for (archive, note) in [(&new, false), (&data(&format!("{name}.aie")), true)] {
            let mut command = aie(2);
            command.arg("replay-rows").arg(archive);
            command.args(["--gtf", "genes.gtf", "--barcodes", "barcodes.tsv"]);
            let output = run(command.arg("--out-dir").arg(scratch.0.join("note")));
            let error = String::from_utf8(output.stderr).unwrap();
            assert_eq!(error.contains("differ from those of STARsolo"), note, "{archive:?}");
        }
    }
}

/// UMIs per barcode and gene.
fn counts(archive: &Path, gtf: &Path, rule: &str, scratch: &Scratch) -> BTreeMap<[String; 2], i64> {
    let out = scratch.0.join("counts");
    std::fs::remove_dir_all(&out).ok();
    run(aie(4)
        .arg("replay-rows")
        .arg(archive)
        .arg("--gtf")
        .arg(gtf)
        .args(["--barcodes", "barcodes.tsv", "--umi-filter", rule, "--out-dir"])
        .arg(&out));
    let names = |file: &str| -> Vec<String> {
        let text = std::fs::read_to_string(out.join(file)).unwrap();
        text.lines().map(|line| line.split('\t').next().unwrap().to_owned()).collect()
    };
    let (genes, barcodes) = (names("features.tsv"), names("barcodes.tsv"));
    let matrix = std::fs::read_to_string(out.join("matrix.mtx")).unwrap();
    let entries = matrix.lines().filter(|line| !line.starts_with('%')).skip(1);
    entries
        .map(|line| {
            let row: Vec<usize> = line.split(' ').map(|field| field.parse().unwrap()).collect();
            ([barcodes[row[1] - 1].clone(), genes[row[0] - 1].clone()], row[2] as i64)
        })
        .collect()
}

#[test]
fn annotation_changes_equal_the_difference_of_two_replays() {
    let scratch = Scratch::new("changes");
    let before = data("genes.gtf");
    // One gene is gone, one has a new name, and one is shorter.
    let genes = std::fs::read_to_string(&before).unwrap();
    let edited: String = genes
        .lines()
        .filter(|line| !line.contains("G4.1"))
        .map(|line| line.replace("P1.1", "Q1.1").replace("\t66900\t", "\t66400\t") + "\n")
        .collect();
    let after = scratch.0.join("after.gtf");
    std::fs::write(&after, edited).unwrap();

    let mut outcomes = BTreeSet::new();
    for (name, options, _) in ARCHIVES {
        let new = scratch.0.join(format!("{name}.aie"));
        ingest(options, 4, &new);
        for archive in [&new, &data(&format!("{name}.aie"))] {
            for rule in ["starsolo", "best-gene"] {
                let mut expected = counts(archive, &after, rule, &scratch);
                for (key, umis) in counts(archive, &before, rule, &scratch) {
                    *expected.entry(key).or_default() -= umis;
                }
                expected.retain(|_, delta| *delta != 0);
                let mut command = aie(4);
                command.arg("compare-annotations").arg(archive);
                command.arg("--annotation-a").arg(&before).arg("--annotation-b").arg(&after);
                command.args(["--assembly", "x", "--annotation-a-label", "a"]);
                command.args(["--annotation-b-label", "b", "--gene-key", "exact"]);
                command.args(["--umi-filter", rule, "--format", "json"]);
                let output = run(&mut command);
                assert!(output.stderr.is_empty());
                let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
                let rows = |table: &str| report["data"][table]["rows"].as_array().unwrap().clone();
                let text = |value: &serde_json::Value| value.as_str().unwrap().to_owned();
                let found: BTreeMap<[String; 2], i64> = rows("count_deltas")
                    .iter()
                    .map(|row| ([text(&row[1]), text(&row[2])], row[7].as_i64().unwrap()))
                    .collect();
                assert!(expected.len() > 20, "{name} {rule}: {expected:?}");
                assert_eq!(found, expected, "{archive:?} {rule}");
                // Archives that lack the order of UMIs say so.
                let ordered = archive == &new && !options.contains(&"global-edges");
                let noted = rule == "starsolo" && !ordered;
                assert_eq!(report["warnings"].as_array().unwrap().len(), usize::from(noted));
                for row in rows("class_transitions") {
                    for gene in [&row[9], &row[12]].into_iter().flat_map(|v| v.as_array().unwrap()) {
                        outcomes.insert(format!("{rule} {}", text(&gene["outcome"])));
                    }
                }
            }
        }
    }
    let outcomes: Vec<&str> = outcomes.iter().map(String::as_str).collect();
    let expected = ["counted", "fewer_reads", "merged", "tie"];
    let expected = ["best-gene", "starsolo"].map(|rule| expected.map(|o| format!("{rule} {o}")));
    assert_eq!(outcomes, expected.concat());
}

#[test]
fn queries_do_not_depend_on_the_version_that_wrote_the_archive() {
    let scratch = Scratch::new("queries");
    let queries: [&[&str]; 9] = [
        &["region", "chr1:9000-17000", "--top", "100", "--tsv"],
        &["region", "chr2:79000-102000", "--top", "100", "--tsv"],
        &["junctions", "chr1:0-200000", "--with-cells", "--tsv"],
        &["junction", "chr1:17000-18000", "--top", "0", "--tsv"],
        &["junction", "chr1:100700-101000", "--top", "0", "--tsv"],
        &[
            "jset",
            "--include",
            "chr1:12130-15000",
            "--exclude",
            "chr1:12150-15000",
            "--top",
            "0",
        ],
        &["events", "chr1:9000-17000", "--tsv"],
        &["apa", "chr1:9000-17000", "--tsv"],
        &["splice-graph", "chr1:9000-17000", "--json"],
    ];
    for (name, options, _) in ARCHIVES {
        let (old, new) = (
            data(&format!("{name}.aie")),
            scratch.0.join(format!("{name}.aie")),
        );
        ingest(options, 4, &new);
        for query in queries {
            // Cells are numbered differently, which shows in the order of the rows only.
            let [a, b] = [&old, &new].map(|archive| {
                let output = run(aie(4).arg("query").arg(archive).args(query)).stdout;
                let text = String::from_utf8(output).unwrap();
                // Some summaries end with how long the query took.
                let untimed = |line: &str| line.split("; open ").next().unwrap().to_owned();
                let mut lines: Vec<String> = text.lines().map(untimed).collect();
                lines.sort_unstable();
                lines
            });
            assert!(a.len() > 1, "{name} {query:?} found nothing");
            assert_eq!(a, b, "{name} {query:?}");
        }
        for (earlier, _) in WITH_ONE_BARCODE_SECTION.iter().filter(|(_, i)| ARCHIVES[*i].0 == name) {
            for query in queries {
                let [a, b] = [&data(&format!("{earlier}.aie")), &new].map(|archive| {
                    let output = run(aie(4).arg("query").arg(archive).args(query)).stdout;
                    let text = String::from_utf8(output).unwrap();
                    let untimed = |line: &str| line.split("; open ").next().unwrap().to_owned();
                    text.lines().map(untimed).collect::<Vec<_>>()
                });
                assert_eq!(a, b, "{earlier} {query:?}");
            }
        }
        let cells = run(aie(4).arg("query").arg(&new).args(queries[0])).stdout;
        let listed = std::fs::read_to_string(data("barcodes.tsv")).unwrap();
        let listed: Vec<&str> = listed.lines().collect();
        for row in String::from_utf8(cells).unwrap().lines().skip(1) {
            let barcode = row.split('\t').next().unwrap();
            assert!(listed.contains(&barcode), "{name} names a cell {barcode}");
            assert_eq!(barcode.contains(['_', '-']), name == "text");
        }
    }
}

#[test]
fn archive_bytes_do_not_depend_on_the_number_of_threads() {
    let scratch = Scratch::new("threads");
    for (name, options, _) in ARCHIVES {
        let bytes = [1, 3, 16].map(|threads| {
            let out = scratch.0.join(format!("{name}-{threads}.aie"));
            ingest(options, threads, &out);
            std::fs::read(out).unwrap()
        });
        assert!(bytes[0] == bytes[1] && bytes[1] == bytes[2], "{name}");
    }
}

#[test]
fn sizes_are_reported_for_every_archive() {
    let scratch = Scratch::new("sizes");
    for (name, options, _) in ARCHIVES {
        let new = scratch.0.join(format!("{name}.aie"));
        ingest(options, 4, &new);
        for (archive, column) in [(data(&format!("{name}.aie")), "rep.pos"), (new, "span")] {
            let dump = scratch.0.join("dump");
            let output = run(aie(2)
                .args(["dev", "debug"])
                .arg(&archive)
                .arg("--dump-dir")
                .arg(&dump));
            let text = String::from_utf8(output.stdout).unwrap();
            assert!(text.contains(column) && text.contains("umi.hybrid") | text.contains("edges"));
            assert!(dump.join("section.cellofclass.bin").exists());
        }
    }
}

#[test]
fn molecule_bam_carries_all_that_counting_needs() {
    let scratch = Scratch::new("molecules");
    let index = scratch.0.join("genome.fai");
    let lengths = [
        ("chr1", 200_000),
        ("chr2", 120_000),
        ("chrM", 16_000),
        ("scaffold_1", 9_000),
    ];
    let rows = lengths.map(|(name, length)| format!("{name}\t{length}\t0\t60\t61\n"));
    std::fs::write(&index, rows.concat()).unwrap();
    for (name, options, results) in ARCHIVES {
        let new = scratch.0.join(format!("{name}.aie"));
        ingest(options, 4, &new);
        for (i, archive) in [data(&format!("{name}.aie")), new].iter().enumerate() {
            let bam = scratch.0.join(format!("{name}{i}.bam"));
            run(aie(4)
                .arg("export-molecule-bam")
                .arg(archive)
                .arg("--fai")
                .arg(&index)
                .arg("--out")
                .arg(&bam));
            let earlier = [&["--from-molecule-bam"][..], &EARLIER_RULE].concat();
            let counted = matrices(&earlier, &bam, &scratch);
            assert!(counted == expected(results), "{archive:?}");
            let counted = matrices(&["--from-molecule-bam"], &bam, &scratch);
            assert!(counted == matrices(&[], archive, &scratch), "{archive:?}");
        }
    }
}

/// Checksums prove that an archive is what its writer wrote. The doctor also checks that this
/// makes sense, which is tested by changing the contents and signing the result properly.
#[test]
fn doctor_notices_contents_that_contradict_each_other() {
    let scratch = Scratch::new("doctor");
    let (_, options, _) = ARCHIVES[1];
    let archive = scratch.0.join("good.aie");
    ingest(options, 4, &archive);
    let sections = read_sections(&archive).unwrap();
    let rewritten = |change: &dyn Fn(&str, &mut Vec<u8>)| {
        let path = scratch.0.join("changed.aie");
        let mut writer = SectionWriter::create(&path, 3).unwrap();
        for (name, raw) in &sections {
            let mut raw = raw.clone();
            change(name, &mut raw);
            writer.section(name, &raw).unwrap();
        }
        writer.finish().unwrap();
        doctor(&path)
    };
    assert!(rewritten(&|_, _| ()), "an unchanged copy is fine");

    // Single wrong bits. Other sections hold values that nothing else in an archive repeats, such
    // as barcodes, so that a change there makes another archive and not a contradictory one.
    let bound = [
        "chains.0",
        "index.chains",
        "c0",
        "c1",
        "c2",
        "c3",
        "index.chunks",
        "index.access",
        "index.tail",
    ];
    for name in bound {
        let (_, raw) = sections.iter().find(|(n, _)| n == name).unwrap();
        for i in 0..8 {
            let at = raw.len() * i / 8;
            let accepted = rewritten(&|n, raw| {
                if n == name {
                    raw[at] ^= 1 << i;
                }
            });
            assert!(!accepted, "bit {i} of byte {at} in {name}");
        }
    }
}
