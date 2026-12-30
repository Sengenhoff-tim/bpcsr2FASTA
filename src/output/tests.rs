//! The run record, output batches and the output sink (ids, order, gzip members, number
//! formatting).

use std::{fs, io::Read};

use flate2::{bufread::GzDecoder, read::MultiGzDecoder};
use tempfile::tempdir;

use super::{
    ACCESSIONS_FILE, FileStream, FormattedBatch, LOCK_FILE, METADATA_FILE, OutputBatch, OutputDir,
    OutputSink, PEPTIDES_FILE, RunRecord, STAGING_DIR, output_path, push_decimal, push_fasta,
    write_accessions,
};
use crate::{
    graph::PathLimits,
    model::{ACC_BYTES, Interval, decode_accs, encode_acc, encode_residue, pack_codes_into},
};

fn record() -> RunRecord {
    RunRecord {
        limits: PathLimits {
            variants: 3,
            ptms: 1,
            missed_cleavages: 30,
        },
        intervals: vec![
            Interval {
                lower: 500_000_000_000,
                upper: 500_000_000_001,
            },
            Interval {
                lower: 600_123_456_789,
                upper: i64::MAX,
            },
        ],
    }
}

#[test]
fn run_record_roundtrips_exactly() {
    let dir = tempdir().unwrap();
    assert_eq!(
        RunRecord::read(dir.path()).unwrap(),
        None,
        "older runs have none"
    );
    record().write(dir.path()).unwrap();
    assert_eq!(RunRecord::read(dir.path()).unwrap(), Some(record()));
}

#[test]
fn malformed_run_records_are_refused() {
    let dir = tempdir().unwrap();
    let path = dir.path().join(super::RUN_RECORD_FILE);
    let full = "max_variants=3\nmax_ptms=1\nmax_missed_cleavages=30\ninterval=1,2\n";
    for bad in [
        "max_variants=3\nmax_ptms=1\ninterval=1,2\n", // missing key
        "max_variants=x\nmax_ptms=1\nmax_missed_cleavages=30\n", // not a number
        &format!("{full}interval=5,4\n"),             // empty interval
        &format!("{full}interval=0,1\n"),             // not sorted
        &format!("{full}speed=fast\n"),               // unknown key
        &format!("{full}interval\n"),                 // no '='
    ] {
        std::fs::write(&path, bad).unwrap();
        assert!(RunRecord::read(dir.path()).is_err(), "{bad:?}");
    }
    std::fs::write(&path, format!("# comment\n\n{full}")).unwrap();
    assert!(RunRecord::read(dir.path()).unwrap().is_some());
}

fn packed(seq: &[u8]) -> Vec<u8> {
    let mut buf = Vec::new();
    pack_codes_into(&mut buf, seq.iter().map(|&c| encode_residue(c).unwrap()));
    buf
}

fn ids(list: &[u32]) -> Vec<u8> {
    list.iter().flat_map(|&id| encode_acc(id)).collect()
}

#[test]
fn output_batch_roundtrip() {
    let mut out = OutputBatch::default();
    out.push(b"ab", &ids(&[1]));
    out.push(b"cde", &ids(&[2, 3]));
    let items: Vec<_> = out.iter().collect();
    assert_eq!(
        items,
        [
            (&b"ab"[..], &ids(&[1])[..]),
            (&b"cde"[..], &ids(&[2, 3])[..])
        ]
    );
    assert_eq!(out.len(), 2);
    assert_eq!(out.into_accs(), ids(&[1, 2, 3]));
}

/// Sends batches to a real output sink, in an order other than their id reservation,
/// and returns (peptides.fasta, metadata.bin).
fn write_out_of_order(batches: Vec<OutputBatch>, send_order: &[usize]) -> (String, Vec<u8>) {
    let (fasta, meta) = write_out_of_order_to(batches, send_order, false);
    (String::from_utf8(fasta).unwrap(), meta)
}

/// Like `write_out_of_order`; returns the raw file bytes (gzip with `zip`).
fn write_out_of_order_to(
    batches: Vec<OutputBatch>,
    send_order: &[usize],
    zip: bool,
) -> (Vec<u8>, Vec<u8>) {
    let dir = tempdir().unwrap();
    let sink = OutputSink::spawn(dir.path(), zip.then_some(3)).unwrap();
    let sender = sink.sender();
    // ids are reserved in batch order...
    let mut formatted: Vec<Option<FormattedBatch>> = batches
        .into_iter()
        .map(|b| Some(sender.format(b).unwrap()))
        .collect();
    // ...but sent in another
    for &i in send_order {
        sender.send_formatted(formatted[i].take().unwrap()).unwrap();
    }
    drop(sender);
    sink.finish().unwrap();
    let read = |name| fs::read(output_path(dir.path(), name, zip)).unwrap();
    (read(PEPTIDES_FILE), read(METADATA_FILE))
}

fn gunzip_all(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    MultiGzDecoder::new(bytes).read_to_end(&mut out).unwrap();
    out
}

/// Number of gzip members in `bytes`.
fn gzip_members(mut bytes: &[u8]) -> usize {
    let mut n = 0;
    while !bytes.is_empty() {
        let mut dec = GzDecoder::new(bytes);
        std::io::copy(&mut dec, &mut std::io::sink()).unwrap();
        bytes = dec.into_inner();
        n += 1;
    }
    n
}

fn batches_for_zip() -> Vec<OutputBatch> {
    (0..5u32)
        .map(|b| {
            let mut batch = OutputBatch::default();
            for p in 0..50u32 {
                let seq: Vec<u8> = b"ACDEFGHIKLMNPQRSTVWY"
                    .iter()
                    .cycle()
                    .skip((b * 7 + p) as usize)
                    .take(5 + p as usize * 3)
                    .copied()
                    .collect();
                batch.push(&packed(&seq), &ids(&[b * 100 + p, 7]));
            }
            batch
        })
        .collect()
}

#[test]
fn zip_output_is_the_plain_output_in_one_gzip_member_per_batch() {
    let order = [3, 0, 4, 2, 1];
    let (fasta, meta) = write_out_of_order_to(batches_for_zip(), &order, false);
    let (fasta_gz, meta_gz) = write_out_of_order_to(batches_for_zip(), &order, true);

    assert_eq!(gunzip_all(&fasta_gz), fasta);
    assert_eq!(gunzip_all(&meta_gz), meta);
    // compressed by the senders, one member each
    assert_eq!(gzip_members(&fasta_gz), 5);
    assert_eq!(gzip_members(&meta_gz), 5);
    assert!(fasta_gz.len() < fasta.len() / 2);
}

#[test]
fn empty_zip_output_is_valid_gzip() {
    let (fasta_gz, meta_gz) = write_out_of_order_to(Vec::new(), &[], true);
    assert!(!fasta_gz.is_empty());
    assert!(gunzip_all(&fasta_gz).is_empty());
    assert!(!meta_gz.is_empty());
    assert!(gunzip_all(&meta_gz).is_empty());
    // the system tool agrees, if there is one
    let dir = tempdir().unwrap();
    let file = dir.path().join("peptides.fasta.gz");
    fs::write(&file, &fasta_gz).unwrap();
    if let Ok(out) = std::process::Command::new("gzip")
        .arg("-t")
        .arg(&file)
        .output()
    {
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

#[test]
fn formatted_batches_keep_headers_and_metadata_in_step() {
    let long: Vec<u8> = b"ACDEFGHIKLMNPQRSTVWY".repeat(7); // 140 residues
    let mut first = OutputBatch::default();
    first.push(&packed(b"PEPTIDE"), &ids(&[10]));
    first.push(&packed(&long), &ids(&[11, 12]));
    let mut second = OutputBatch::default();
    second.push(&packed(&long[..60]), &ids(&[13]));
    let mut third = OutputBatch::default();
    third.push(&packed(b"KR"), &ids(&[14, 15, 16]));

    let (fasta, meta) = write_out_of_order(vec![first, second, third], &[2, 0, 1]);

    // metadata in id order whatever the arrival order
    assert_eq!(
        decode_accs(&meta).collect::<Vec<_>>(),
        [10, 11, 12, 13, 14, 15, 16]
    );
    // fasta records in id order as well, each header pointing at its own ids
    let long = String::from_utf8(long).unwrap();
    let expected = [
        ">pg|0:0\nPEPTIDE\n".to_string(),
        format!(
            ">pg|1:1\n{}\n{}\n{}\n",
            &long[..60],
            &long[60..120],
            &long[120..]
        ),
        format!(">pg|3:0\n{}\n", &long[..60]),
        ">pg|4:2\nKR\n".to_string(),
    ]
    .concat();
    assert_eq!(fasta, expected);
}

#[test]
fn decimal_matches_format() {
    let mut values = vec![
        0,
        1,
        9,
        10,
        11,
        99,
        100,
        101,
        999,
        1000,
        u64::MAX,
        u64::MAX - 1,
    ];
    values.extend((0..20).map(|e| 10u64.pow(e)));
    values.extend((1..20).map(|e| 10u64.pow(e) - 1));
    for v in values {
        let mut buf = b"x".to_vec();
        push_decimal(&mut buf, v);
        assert_eq!(buf, format!("x{v}").into_bytes(), "{v}");
    }
}

#[test]
fn fasta_lines_wrap_at_60_residues() {
    let residues = b"ACDEFGHIKLMNPQRSTVWY".repeat(7);
    for len in [1, 59, 60, 61, 120, 121] {
        let mut batch = OutputBatch::default();
        batch.push(&packed(&residues[..len]), &ids(&[1, 2]));
        let mut fasta = Vec::new();
        push_fasta(&mut fasta, &batch, 41).unwrap();
        let text = String::from_utf8(fasta).unwrap();
        let mut lines = text.lines();
        assert_eq!(
            lines.next(),
            Some(">pg|41:1"),
            "id of the first accession, count - 1"
        );
        let lines: Vec<_> = lines.collect();
        assert_eq!(lines.len(), len.div_ceil(60), "{len} residues");
        assert!(lines.iter().all(|l| l.len() <= 60));
        assert_eq!(lines.concat().as_bytes(), &residues[..len]);
        assert!(text.ends_with('\n'));
    }
}

#[test]
fn malformed_batches_are_refused() {
    let mut no_accessions = OutputBatch::default();
    no_accessions.push(&packed(b"PEPTIDE"), &[]);
    let mut fasta = Vec::new();
    let err = push_fasta(&mut fasta, &no_accessions, 0).unwrap_err();
    assert!(err.to_string().contains("without accessions"), "{err}");

    let dir = tempdir().unwrap();
    let sink = OutputSink::spawn(dir.path(), None).unwrap();
    let sender = sink.sender();
    let err = sender.format(OutputBatch::default()).err().unwrap();
    assert!(err.to_string().contains("empty output batch"), "{err}");
    let mut partial_id = OutputBatch::default();
    partial_id.push(&packed(b"KR"), &[1, 0, 0]);
    let err = sender.format(partial_id).err().unwrap();
    assert!(err.to_string().contains("multiple of"), "{err}");
    drop(sender);
    sink.finish().unwrap();
}

#[test]
fn the_sink_counts_peptides_and_accession_ids() {
    let dir = tempdir().unwrap();
    let sink = OutputSink::spawn(dir.path(), None).unwrap();
    let sender = sink.sender();
    for batch in batches_for_zip() {
        sender.send(batch).unwrap();
    }
    drop(sender);
    let stats = sink.finish().unwrap();
    // 5 batches of 50 peptides with 2 accession ids each
    assert_eq!((stats.peptides, stats.accessions), (250, 500));
    let meta = fs::read(output_path(dir.path(), METADATA_FILE, false)).unwrap();
    assert_eq!(meta.len(), 500 * ACC_BYTES);
}

#[test]
fn output_paths_get_gz_with_zip() {
    let dir = std::path::Path::new("out");
    assert_eq!(
        output_path(dir, PEPTIDES_FILE, false),
        dir.join("peptides.fasta")
    );
    assert_eq!(
        output_path(dir, PEPTIDES_FILE, true),
        dir.join("peptides.fasta.gz")
    );
}

#[test]
fn accessions_csv_lists_ids_in_order() {
    let dir = tempdir().unwrap();
    let names = ["P12345".to_string(), "Q9-2".to_string()];
    let expected = "id,accession\n0,P12345\n1,Q9-2\n";

    let plain = dir.path().join("plain");
    write_accessions(&plain, &names, None).unwrap();
    let csv = fs::read_to_string(output_path(&plain, ACCESSIONS_FILE, false)).unwrap();
    assert_eq!(csv, expected);

    let zipped = dir.path().join("zipped");
    write_accessions(&zipped, &names, Some(6)).unwrap();
    let gz = fs::read(output_path(&zipped, ACCESSIONS_FILE, true)).unwrap();
    assert_eq!(gunzip_all(&gz), expected.as_bytes());
}

#[test]
fn file_stream_writes_in_queue_order() {
    let dir = tempdir().unwrap();
    let path = dir.path().join("f");
    let stream = FileStream::open(fs::File::create(&path).unwrap(), &path).unwrap();
    let mut expected = Vec::new();
    // more buffers than the queue holds, one larger than the BufWriter's buffer
    for i in 0..64u8 {
        let chunk = vec![i; if i == 7 { 1 << 17 } else { i as usize + 1 }];
        expected.extend(&chunk);
        stream.write(chunk).unwrap();
    }
    stream.finish().unwrap();
    assert_eq!(fs::read(&path).unwrap(), expected);
}

/// The lock holds while the first `OutputDir` lives: a second open fails without touching
/// the first one's staging directory, and succeeds once the first is gone.
#[test]
fn an_open_output_directory_locks_out_a_second_run() {
    let dir = tempdir().unwrap();
    let outdir = dir.path().join("out");
    let first = OutputDir::open(&outdir).unwrap();
    let staged = first.staging().join("spill");
    fs::write(&staged, b"in use").unwrap();

    let err = OutputDir::open(&outdir).err().expect("the lock is held");
    assert!(err.to_string().contains("another run is using"), "{err:#}");
    assert_eq!(fs::read(&staged).unwrap(), b"in use");

    drop(first);
    assert!(
        !outdir.join(STAGING_DIR).exists(),
        "dropped without commit: removed"
    );
    let second = OutputDir::open(&outdir).unwrap();
    second.commit().unwrap();
    assert!(!outdir.join(STAGING_DIR).exists());
}

/// A kept staging directory stays (for inspection) until the next run into the directory.
#[test]
fn a_kept_staging_directory_stays_until_the_next_run() {
    let dir = tempdir().unwrap();
    let outdir = dir.path().join("out");
    let failed = OutputDir::open(&outdir).unwrap();
    fs::write(failed.staging().join("evidence"), b"corrupt").unwrap();
    failed.keep();
    assert_eq!(
        fs::read(outdir.join(STAGING_DIR).join("evidence")).unwrap(),
        b"corrupt"
    );

    let next = OutputDir::open(&outdir).unwrap();
    assert!(
        !next.staging().join("evidence").exists(),
        "the next run starts afresh"
    );
}

/// The cleanup a pass thread's exit applies: the staging directory is removed after an
/// ordinary failure and kept after a corrupt spill file, as `run()` does.
#[test]
fn the_exit_cleanup_removes_or_keeps_the_staging_directory() {
    let dir = tempdir().unwrap();
    let outdir = dir.path().join("out");
    let run = OutputDir::open(&outdir).unwrap();
    let staging = run.staging().to_path_buf();
    fs::create_dir(staging.join("tmp")).unwrap();
    fs::write(staging.join("tmp").join("spill"), b"records").unwrap();

    run.cleanup().after_failure(true);
    assert!(
        staging.join("tmp").join("spill").exists(),
        "kept for inspection"
    );
    run.cleanup().after_failure(false);
    assert!(!staging.exists(), "removed");
    // already gone: the run's own cleanup on drop finds nothing and does not fail
    drop(run);
    assert!(outdir.join(LOCK_FILE).exists() && !staging.exists());
}

/// A full disk (`/dev/full` under the name of `peptides.fasta`): the error names the file,
/// and the senders and `finish` get it as the cause, not as "stopped early".
#[cfg(target_os = "linux")]
#[test]
fn a_failing_output_file_is_reported_to_the_senders() {
    let dir = tempdir().unwrap();
    let peptides = output_path(dir.path(), PEPTIDES_FILE, false);
    std::os::unix::fs::symlink("/dev/full", &peptides).unwrap();
    let sink = OutputSink::spawn(dir.path(), None).unwrap();
    let sender = sink.sender();
    let err = (0..10_000)
        .find_map(|_| {
            batches_for_zip()
                .into_iter()
                .find_map(|batch| sender.send(batch).err())
        })
        .expect("the full disk stops the senders");
    let msg = format!("{err:#}");
    let cause = format!("writing {}: No space left on device", peptides.display());
    assert!(msg.contains(&cause), "{msg}");
    assert!(!msg.contains("stopped early"), "{msg}");

    drop(sender);
    let finished = format!("{:#}", sink.finish().unwrap_err());
    assert!(finished.contains(&cause), "{finished}");
}

/// A full disk while writing `run_params.txt` (`/dev/full` under its name): the error names
/// the file.
#[cfg(target_os = "linux")]
#[test]
fn a_failing_run_record_write_names_the_file() {
    let dir = tempdir().unwrap();
    let path = dir.path().join(super::RUN_RECORD_FILE);
    std::os::unix::fs::symlink("/dev/full", &path).unwrap();
    let err = format!("{:#}", record().write(dir.path()).unwrap_err());
    assert!(
        err.contains(&format!("writing {}", path.display())) && err.contains("No space left"),
        "{err}"
    );
}

/// Filesystems without file locks (NFS without a lock service) are recognised by their
/// error, so the run warns and goes on; other lock errors still fail it.
#[test]
fn missing_file_locks_are_told_from_other_lock_errors() {
    use std::io::{Error, ErrorKind};

    use super::staging::locks_unsupported;

    assert!(locks_unsupported(&Error::from(ErrorKind::Unsupported)));
    #[cfg(target_os = "linux")]
    assert!(locks_unsupported(&Error::from_raw_os_error(37)), "ENOLCK");
    assert!(!locks_unsupported(&Error::from(
        ErrorKind::PermissionDenied
    )));
    assert!(!locks_unsupported(&Error::from_raw_os_error(13)), "EACCES");
}
