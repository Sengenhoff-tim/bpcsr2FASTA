//! Reads selected peptides back from a run's output: the sequence from `peptides.fasta`,
//! the accession ids from `metadata.bin` (peptide `pg|s:c` owns the `c + 1` ids at byte
//! `1 + 4·s`), the names from `accessions.csv`. Plain and `--zip` output both work.

use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, BufReader, Read, Seek, SeekFrom},
    path::{Path, PathBuf},
};

use anyhow::{Context, Result, bail, ensure};
use flate2::read::MultiGzDecoder;

use crate::{
    input::skip_bytes,
    model::{ACC_BYTES, decode_accs},
    output::{ACCESSIONS_FILE, METADATA_FILE, PEPTIDES_FILE, output_path},
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Peptide {
    /// header id `s` of `>pg|s:c`
    pub id: u64,
    pub seq: Vec<u8>,
    pub acc_ids: Vec<u32>,
}

/// One record of `peptides.fasta`: header `>pg|s:c` and sequence.
struct FastaRecord {
    /// accession ids of the peptide, `c + 1`
    n_accs: u64,
    seq: Vec<u8>,
}

/// A run's output directory, plain or zipped.
pub struct RunOutput {
    dir: PathBuf,
    zip: bool,
}

impl RunOutput {
    pub fn open(dir: &Path) -> Result<Self> {
        for zip in [false, true] {
            if output_path(dir, PEPTIDES_FILE, zip).exists() {
                return Ok(Self {
                    dir: dir.to_path_buf(),
                    zip,
                });
            }
        }
        bail!(
            "no {PEPTIDES_FILE} or {PEPTIDES_FILE}.gz in {}",
            dir.display()
        )
    }

    fn open_file(&self, name: &str) -> Result<Box<dyn BufRead>> {
        let path = output_path(&self.dir, name, self.zip);
        let file = File::open(&path).with_context(|| format!("opening {}", path.display()))?;
        Ok(if self.zip {
            Box::new(BufReader::new(MultiGzDecoder::new(BufReader::new(file))))
        } else {
            Box::new(BufReader::new(file))
        })
    }

    /// Accession names by id.
    pub fn accessions(&self) -> Result<Vec<String>> {
        let mut names = Vec::new();
        for (i, line) in self.open_file(ACCESSIONS_FILE)?.lines().skip(1).enumerate() {
            let line = line?;
            let (id, name) = line
                .split_once(',')
                .with_context(|| format!("{ACCESSIONS_FILE}: line {line:?} is not id,accession"))?;
            ensure!(
                id.parse::<usize>()? == i,
                "{ACCESSIONS_FILE}: id {id} on line {} (ids must count up from 0)",
                i + 2
            );
            names.push(name.to_string());
        }
        Ok(names)
    }

    /// The peptides with header ids `ids`, in id order. Fails if an id is no header id.
    pub fn peptides(&self, ids: &BTreeSet<u64>) -> Result<Vec<Peptide>> {
        let found = self.records(ids)?;
        if let Some(missing) = ids.iter().find(|id| !found.contains_key(id)) {
            bail!("{missing} is not a peptide id in {PEPTIDES_FILE} (ids are the s of >pg|s:c)");
        }
        let accs = self.acc_ids(&found)?;
        Ok(found
            .into_iter()
            .zip(accs)
            .map(|((id, record), acc_ids)| Peptide {
                id,
                seq: record.seq,
                acc_ids,
            })
            .collect())
    }

    /// The fasta records of the wanted ids, from one pass over the fasta.
    fn records(&self, ids: &BTreeSet<u64>) -> Result<BTreeMap<u64, FastaRecord>> {
        let mut found = BTreeMap::new();
        // the wanted record being read, with its id
        let mut current: Option<(u64, FastaRecord)> = None;
        let finish = |cur: Option<(u64, FastaRecord)>, found: &mut BTreeMap<_, _>| {
            if let Some((id, record)) = cur {
                found.insert(id, record);
            }
        };
        for line in self.open_file(PEPTIDES_FILE)?.split(b'\n') {
            let line = line?;
            if let Some(header) = line.strip_prefix(b">pg|") {
                finish(current.take(), &mut found);
                if found.len() == ids.len() {
                    break;
                }
                let header = std::str::from_utf8(header)?;
                let (s, c) = header.split_once(':').with_context(|| {
                    format!("{PEPTIDES_FILE}: header >pg|{header} is not >pg|s:c")
                })?;
                let id: u64 = s.parse()?;
                if ids.contains(&id) {
                    let record = FastaRecord {
                        n_accs: c.parse::<u64>()? + 1,
                        seq: Vec::new(),
                    };
                    current = Some((id, record));
                }
            } else if let Some((_, record)) = &mut current {
                record.seq.extend_from_slice(&line);
            }
        }
        finish(current, &mut found);
        Ok(found)
    }

    /// Accession ids of each found peptide, in id order.
    fn acc_ids(&self, found: &BTreeMap<u64, FastaRecord>) -> Result<Vec<Vec<u32>>> {
        let path = output_path(&self.dir, METADATA_FILE, self.zip);
        let mut out = Vec::with_capacity(found.len());
        let mut buf = Vec::new();
        if self.zip {
            // one gzip member per output batch: not seekable, so skip forward in one pass
            let mut r = self.open_file(METADATA_FILE)?;
            check_width(&mut r)?;
            let mut pos = 0u64;
            for (&id, &FastaRecord { n_accs: n, .. }) in found {
                skip_bytes(&mut r, (id - pos) as usize * ACC_BYTES)
                    .with_context(|| format!("{METADATA_FILE} ends early"))?;
                read_ids(&mut r, n, &mut buf)?;
                out.push(decode_accs(&buf).collect());
                pos = id + n;
            }
        } else {
            let mut file =
                File::open(&path).with_context(|| format!("opening {}", path.display()))?;
            check_width(&mut file)?;
            for (&id, &FastaRecord { n_accs: n, .. }) in found {
                file.seek(SeekFrom::Start(1 + id * ACC_BYTES as u64))?;
                read_ids(&mut file, n, &mut buf)?;
                out.push(decode_accs(&buf).collect());
            }
        }
        Ok(out)
    }
}

fn check_width(r: &mut impl Read) -> Result<()> {
    let mut width = [0u8];
    r.read_exact(&mut width)
        .with_context(|| format!("reading the id width of {METADATA_FILE}"))?;
    ensure!(
        width[0] as usize == ACC_BYTES,
        "{METADATA_FILE}: ids of {} bytes, expected {ACC_BYTES}",
        width[0]
    );
    Ok(())
}

fn read_ids(r: &mut impl Read, n: u64, buf: &mut Vec<u8>) -> Result<()> {
    buf.resize(n as usize * ACC_BYTES, 0);
    r.read_exact(buf)
        .with_context(|| format!("{METADATA_FILE} ends before the peptide's ids"))
}
