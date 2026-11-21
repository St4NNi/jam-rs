//! The contig output: the contigs of an assembly that share enough with an entry, written to one
//! gzip FASTA per assembly.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::batch::visit_contigs;
use super::{ScreenConfig, ScreenError};
use crate::search::SearchControl;
use rustc_hash::FxHashSet;
use std::io::Write;
use std::path::Path;

/// One searched contig buffered in memory during pass 1 for `--contig-dir`.
pub(super) struct RetainedContig {
    pub id: u32,
    pub header: Vec<u8>,
    pub sequence: Vec<u8>,
}

/// Writes the contigs of the assembly at `path` whose ids are in `chosen` to a gzip FASTA in
/// `directory`, named like the assembly with `.gz`. Nothing is written when no contig is chosen.
/// These files form a much smaller set that still holds every close relative of the entries.
pub(super) fn write_contigs(
    path: &Path,
    name: &str,
    config: &ScreenConfig,
    directory: &Path,
    chosen: &FxHashSet<u32>,
    control: SearchControl<'_>,
) -> Result<(), ScreenError> {
    if chosen.is_empty() {
        return Ok(());
    }
    write_gzip_contigs(name, directory, |encoder| {
        let mut sink = |contig: u32, header: &[u8], sequence: &[u8]| -> Result<(), ScreenError> {
            if chosen.contains(&contig) {
                write_fasta_record(encoder, header, sequence)?;
            }
            Ok(())
        };
        visit_contigs(
            path,
            config.rule.min_fragment_columns as usize,
            control,
            &mut sink,
        )
    })
}

/// Writes chosen contigs directly from pass-1 retained memory without re-reading the input file.
pub(super) fn write_retained_contigs(
    name: &str,
    directory: &Path,
    chosen: &FxHashSet<u32>,
    retained: &[RetainedContig],
    control: SearchControl<'_>,
) -> Result<(), ScreenError> {
    if chosen.is_empty() {
        return Ok(());
    }
    write_gzip_contigs(name, directory, |encoder| {
        for contig in retained {
            control.check()?;
            if chosen.contains(&contig.id) {
                write_fasta_record(encoder, &contig.header, &contig.sequence)?;
            }
        }
        Ok(())
    })
}

fn write_gzip_contigs(
    name: &str,
    directory: &Path,
    write_all: impl FnOnce(
        &mut flate2::write::GzEncoder<std::io::BufWriter<&std::fs::File>>,
    ) -> Result<(), ScreenError>,
) -> Result<(), ScreenError> {
    std::fs::create_dir_all(directory)?;
    let output = directory.join(if name.ends_with(".gz") {
        name.to_string()
    } else {
        format!("{name}.gz")
    });
    let file = tempfile::NamedTempFile::new_in(directory)?;
    let mut encoder = flate2::write::GzEncoder::new(
        std::io::BufWriter::new(file.as_file()),
        flate2::Compression::fast(),
    );
    write_all(&mut encoder)?;
    encoder.finish()?.flush()?;
    file.persist(&output).map_err(|error| error.error)?;
    Ok(())
}

fn write_fasta_record(
    writer: &mut impl Write,
    header: &[u8],
    sequence: &[u8],
) -> Result<(), ScreenError> {
    writer.write_all(b">")?;
    writer.write_all(header)?;
    writer.write_all(b"\n")?;
    writer.write_all(sequence)?;
    writer.write_all(b"\n")?;
    Ok(())
}
