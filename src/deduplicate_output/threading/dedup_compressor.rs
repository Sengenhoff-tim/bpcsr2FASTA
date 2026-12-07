use crate::deduplicate_output::{OUTPUT_GZIP_LEVEL, io::WriterWrapper};
use anyhow::Result;
use crossbeam_channel::Receiver;
use flate2::{Compression, write::GzEncoder};
use std::{
    fs::File,
    io::{BufWriter, Write},
    thread,
};

pub fn spawn_compressor(
    rx_chunk: Receiver<Vec<u8>>,
    file: File,
    zip: bool,
) -> thread::JoinHandle<Result<()>> {
    thread::spawn(move || -> Result<()> {
        let encoder = if zip {
            WriterWrapper::Compressed(GzEncoder::new(file, Compression::new(OUTPUT_GZIP_LEVEL)))
        } else {
            WriterWrapper::Uncompressed(file)
        };
        let mut writer = BufWriter::new(encoder);
        // chunks larger than the BufWriter's buffer are written straight through
        for chunk in rx_chunk {
            writer.write_all(&chunk)?;
        }
        writer.flush()?;
        let inner: WriterWrapper<File> = writer.into_inner().unwrap();
        match inner {
            WriterWrapper::Compressed(enc) => {
                enc.finish()?;
            }
            WriterWrapper::Uncompressed(_) => {}
        }
        Ok(())
    })
}
