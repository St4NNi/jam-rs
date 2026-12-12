//! Warming a cache directory: download the pinned ranges of a shard with large ranged reads,
//! many at once, check their digests, and write the plan that later opens read.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::manifest::{EntryRecord, FileRecord, sha256_range};
use super::packed::{HEADER_PAGE, header_page_intact};
use super::plan::{PLAN_FILE, Pin, Plan, etag_file, header_starts};
use super::seed_file::{HEADER_BYTES, header_sections, verify_part};
use super::sources::{IndexHead, Location};
use super::{AtPath, IndexError};
use crate::RandomSet;
use crate::storage::{BlockCache, LocalFile, ReadAt};
use crc32fast::Hasher;
use futures_util::{StreamExt, TryStreamExt, stream};
use sha2::{Digest, Sha256};
use std::ops::Range;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};

/// Bytes of one ranged read while downloading.
const DOWNLOAD_CHUNK: usize = 8 << 20;
/// Ranged reads in flight while downloading.
const DOWNLOAD_LIMIT: usize = 512;

/// Downloads every pin of `plan` from the index at `location` (head `head`) into `cache`, checks
/// each, and writes the plan. The old plan and its pins that `plan` lacks go first, so the disk
/// budget holds while new pins arrive; pins already in place and intact are kept.
pub fn warm(
    location: &Location,
    head: &IndexHead,
    plan: &Plan,
    cache: &Path,
) -> Result<(), IndexError> {
    Pin::total(plan.pins.iter())?;
    location.keep_etags(cache)?;
    remove_obsolete(plan, cache)?;
    let memory = plan.cache_budget().0;
    let room = BlockCache::fetch_room(memory).min(memory).max(HEADER_PAGE);
    let seeds = FileRecord {
        path: head.file.clone(),
        bytes: head.bytes,
        sha256: head.digest.clone(),
    };
    let files = &head.manifest.sequence_files;
    plan.pins.iter().try_for_each(|pin| {
        let file = (files.iter().position(|file| file.path == pin.file))
            .map(|place| (&head.manifest.entries[..], place));
        let record = match file {
            Some((_, place)) => &files[place],
            None if pin.file == head.file => &seeds,
            None => return Err(IndexError::Input(format!("no file {}", pin.file))),
        };
        let pages =
            (file.zip(pin.pages)).map(|((_, place), _)| header_starts(&head.manifest, place));
        let pinned = Pinned {
            pin,
            record,
            file,
            pages,
            header: &head.header,
        };
        let path = plan.pin_path(cache, pin);
        if is_complete(location, &path, &pinned) {
            return Ok(());
        }
        download(location, &pinned, &path, room)
    })?;
    plan.write(cache)
}

/// A pin with the record of its file; for a sequence file also the entries and the place of the
/// file in the manifest, and for a pin of headers where its pages start.
struct Pinned<'a> {
    pin: &'a Pin,
    record: &'a FileRecord,
    file: Option<(&'a [EntryRecord], usize)>,
    pages: Option<Vec<u64>>,
    header: &'a [u8; HEADER_BYTES as usize],
}

/// Whether the pin file at `path` is there and intact, as `verify_pin` checks it, and its
/// object on S3 still has the ETag that the pin was downloaded under.
fn is_complete(location: &Location, path: &Path, pinned: &Pinned<'_>) -> bool {
    let intact = LocalFile::open(path).is_ok_and(|f| verify_pin(&f, pinned).is_ok());
    let etag = std::fs::read_to_string(etag_file(path)).ok();
    let (file, bytes) = (&pinned.pin.file, pinned.record.bytes);
    intact && (location.verify_etag(file, bytes, etag.as_deref())).is_ok()
}

/// Checks a pin file: its size; for a sequence file the digest of the whole file, else of each
/// packed sequence the range holds; for the seeds file the CRC-32 of every section that the
/// range holds, with the header from the pin when it starts the file, else from `location`.
fn verify_pin(file: &LocalFile, pinned: &Pinned<'_>) -> Result<(), IndexError> {
    let Pinned { pin, record, .. } = *pinned;
    if file.size() != pin.bytes() {
        return Err(IndexError::format(format!(
            "the pin of {} is cut",
            pin.file
        )));
    }
    let damaged = || IndexError::Checksum(format!("the pin of {} is damaged", pin.file));
    if let Some(starts) = &pinned.pages {
        let mut page = vec![0u8; HEADER_PAGE as usize];
        for index in 0..starts.len() as u64 {
            file.read_exact_at(index * HEADER_PAGE, &mut page)?;
            if !header_page_intact(&page) {
                return Err(damaged());
            }
        }
        return Ok(());
    }
    if let Some((entries, place)) = pinned.file {
        if pin.bytes() == record.bytes {
            let whole = sha256_range(file, 0..pin.bytes())? == record.sha256;
            return whole.then_some(()).ok_or_else(damaged);
        }
        let inside = (entries.iter().filter_map(|entry| entry.sequence.as_ref()))
            .filter(|s| s.file == place && pin.start <= s.offset && s.range().end <= pin.end);
        for sequence in inside {
            let range = sequence.offset - pin.start..sequence.range().end - pin.start;
            if sha256_range(file, range)? != sequence.sha256 {
                return Err(damaged());
            }
        }
        return Ok(());
    }
    let mut header = [0u8; HEADER_BYTES as usize];
    if pin.start == 0 {
        file.read_exact_at(0, &mut header)?;
        if &header != pinned.header {
            return Err(damaged());
        }
    }
    verify_part(pinned.header, file, pin.start..pin.end)
}

/// Downloads the range of `pin` into a partial file, checks it, and moves it to `path`.
fn download(
    location: &Location,
    pinned: &Pinned<'_>,
    path: &Path,
    room: u64,
) -> Result<(), IndexError> {
    let Pinned { pin, record, .. } = *pinned;
    let etag_path = etag_file(path);
    let _ = std::fs::remove_file(&etag_path);
    let etag = location.refresh_etag(&pin.file, record.bytes)?;
    let source = location.open(&pin.file, record.bytes)?;
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    std::fs::create_dir_all(parent).at(parent)?;
    let stage = tempfile::Builder::new()
        .prefix(".jam-warm-")
        .tempdir_in(parent)
        .at(parent)?;
    let partial = stage.path().join("pin");
    let file = std::fs::File::create_new(&partial).at(&partial)?;
    file.set_len(pin.bytes()).at(&partial)?;
    let damaged = || IndexError::Checksum(format!("the pin of {} is damaged", pin.file));
    let bytes = pin.bytes();
    let chunk = if let Some(starts) = &pinned.pages {
        if starts.len() as u64 * HEADER_PAGE != bytes {
            return Err(damaged());
        }
        HEADER_PAGE
    } else {
        (DOWNLOAD_CHUNK as u64).min((room / 2).max(HEADER_PAGE))
    };
    let count = bytes.div_ceil(chunk);
    let range = |index: u64| {
        let offset = index * chunk;
        let start = pinned
            .pages
            .as_ref()
            .map_or_else(|| pin.start + offset, |pages| pages[index as usize]);
        start..start + chunk.min(bytes - offset)
    };
    let mut sections = Vec::new();
    if pinned.file.is_none() {
        let (ranges, crcs) = header_sections(pinned.header)?;
        for (range, crc) in ranges.into_iter().zip(crcs) {
            if pin.start <= range.start && range.end <= pin.end {
                sections.push((range, crc, Hasher::new()));
            }
        }
    }
    let mut digests = Vec::new();
    let mut overlapping = false;
    if let Some((entries, place)) = pinned.file
        && pinned.pages.is_none()
    {
        if bytes == record.bytes {
            digests.push((0..bytes, &record.sha256));
        } else {
            for sequence in entries.iter().filter_map(|entry| entry.sequence.as_ref()) {
                if sequence.file == place
                    && pin.start <= sequence.offset
                    && sequence.range().end <= pin.end
                {
                    digests.push((sequence.range(), &sequence.sha256));
                }
            }
            digests.sort_unstable_by_key(|(range, _)| range.start);
            overlapping = digests
                .windows(2)
                .any(|pair| pair[0].0.end > pair[1].0.start);
            if overlapping {
                digests.clear();
            }
        }
    }
    let mut digests = digests.into_iter().peekable();
    let mut digest = Sha256::new();
    let mut write = |index: u64, data: &[u8]| {
        let offset = index * chunk;
        let start = pin.start + offset;
        let end = start + data.len() as u64;
        if pinned.pages.is_some() {
            if !header_page_intact(data) {
                return Err(damaged());
            }
        } else if pinned.file.is_none() {
            if start == 0 && !data.starts_with(pinned.header) {
                return Err(damaged());
            }
            for (section, _, total) in &mut sections {
                combine(total, section, start, data);
            }
        } else {
            while let Some((sequence, expected)) = digests.peek() {
                if sequence.start >= end {
                    break;
                }
                let from = sequence.start.saturating_sub(start) as usize;
                let to = (sequence.end.min(end) - start) as usize;
                digest.update(&data[from..to]);
                if sequence.end > end {
                    break;
                }
                if hex::encode(digest.finalize_reset()) != **expected {
                    return Err(damaged());
                }
                digests.next();
            }
        }
        file.write_all_at(data, offset).at(&partial)
    };
    if let Location::S3 { config, .. } = location {
        let limit = config
            .request_limit()
            .min(DOWNLOAD_LIMIT)
            .min((room / (2 * chunk)).max(1) as usize);
        let reads = stream::iter(0..count).map(|index| {
            let read = source.read_bytes(range(index));
            async move { Ok::<_, IndexError>((index, read.await?)) }
        });
        // Header pages are independent. Digests of contiguous ranges need file order.
        let mut reads = if pinned.pages.is_some() {
            reads.buffer_unordered(limit).boxed()
        } else {
            reads.buffered(limit).boxed()
        };
        config.runtime().block_on(async {
            while let Some((index, data)) = reads.try_next().await? {
                write(index, &data)?;
            }
            Ok::<_, IndexError>(())
        })?;
    } else {
        let mut buffer = vec![0; chunk as usize];
        for index in 0..count {
            let range = range(index);
            let data = &mut buffer[..(range.end - range.start) as usize];
            source.read_exact_at(range.start, data)?;
            write(index, data)?;
        }
    }
    file.sync_all().at(&partial)?;
    if digests.next().is_some()
        || sections
            .into_iter()
            .any(|(_, crc, total)| total.finalize() != crc)
    {
        return Err(damaged());
    }
    drop(file);
    // Overlapping sequence records cannot share one streaming SHA-256 state.
    if overlapping {
        verify_pin(&LocalFile::open(&partial)?, pinned)?;
    }
    std::fs::rename(&partial, path).at(path)?;
    match etag {
        Some(etag) => std::fs::write(&etag_path, etag).at(&etag_path),
        None => Ok(()),
    }
}

fn combine(total: &mut Hasher, section: &Range<u64>, offset: u64, bytes: &[u8]) {
    let start = section.start.saturating_sub(offset);
    let end = section.end.saturating_sub(offset).min(bytes.len() as u64);
    if start < end {
        let mut part = Hasher::new();
        part.update(&bytes[start as usize..end as usize]);
        total.combine(&part);
    }
}

/// Removes the plan of the shard in `cache`, then every pin of it that `plan` does not hold, by
/// its exact path. A plan that cannot be read names no pins to remove.
fn remove_obsolete(plan: &Plan, cache: &Path) -> Result<(), IndexError> {
    let Ok(Some(previous)) = Plan::read(cache, &plan.shard) else {
        return Ok(());
    };
    let path = cache.join(&plan.shard).join(PLAN_FILE);
    std::fs::remove_file(&path).at(&path)?;
    let planned: RandomSet<PathBuf> = (plan.pins.iter())
        .map(|pin| plan.pin_path(cache, pin))
        .collect();
    for pin in &previous.pins {
        let path = previous.pin_path(cache, pin);
        if planned.contains(&path) {
            continue;
        }
        let _ = std::fs::remove_file(etag_file(&path));
        match std::fs::remove_file(&path) {
            Err(error) if error.kind() != std::io::ErrorKind::NotFound => {
                return Err(error).at(&path);
            }
            _ => {}
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::{BuildOptions, Part, Place, Shard, ShardOptions, build_shard};
    use crate::storage::{S3Config, S3Limits};
    use crate::test_support::{
        build_options, random_bases, rng, runtime, serve_directory, test_shard, write_entries,
    };

    #[test]
    fn section_chunks_match() {
        let bytes: Vec<_> = (0..100_000).map(|i| (i % 251) as u8).collect();
        for range in [0..0, 0..100_000, 513..89_781, 4012..4096, 4096..8192] {
            let mut crc = Hasher::new();
            for (i, chunk) in bytes.chunks(4096).enumerate() {
                combine(&mut crc, &range, (i * 4096) as u64, chunk);
            }
            assert_eq!(
                crc.finalize(),
                crc32fast::hash(&bytes[range.start as usize..range.end as usize])
            );
        }
    }

    #[test]
    fn warm_then_read() {
        let directory = tempfile::tempdir().unwrap();
        let mut rng = rng(3);
        let entries: Vec<Vec<Vec<u8>>> = (0..3)
            .map(|_| vec![random_bases(&mut rng, 20_000)])
            .collect();
        let local = test_shard(directory.path(), &entries);
        let (server, asked) = serve_directory(directory.path());
        let endpoint = Some(server.address.as_str());
        let config = S3Config::new("local", endpoint, true, S3Limits::default(), runtime());
        let location = Location::s3("s3://bucket/shard.jam", &config.unwrap().unsigned()).unwrap();
        let head = location.head().unwrap();
        assert_eq!(head.digest, local.digest());
        let cache = directory.path().join("cache");
        let parts = [
            Part::Sketch,
            Part::Packed(Some(vec!["entry2".into()])),
            Part::Headers,
        ];
        let plan = Plan::choose(&head, 1 << 30, 1 << 30, &parts).unwrap();
        // The sketch and the headers fit in RAM; packed sequences always go on disk.
        assert_eq!(plan.pins[0].place, Place::Ram);
        assert_eq!(plan.pins[1].place, Place::Ssd);
        assert_eq!(plan.pins[2].place, Place::Ram);
        warm(&location, &head, &plan, &cache).unwrap();
        assert_eq!(
            Plan::read(&cache, &head.digest).unwrap(),
            Some(plan.clone())
        );
        // A second warm finds every pin in place and downloads nothing; each pin only costs its
        // check read.
        let before = asked.lock().unwrap().len();
        warm(&location, &head, &plan, &cache).unwrap();
        assert_eq!(asked.lock().unwrap().len(), before + plan.pins.len());
        // A damaged pin is downloaded again, also a pin of part of the seeds file and of headers.
        for pin in &plan.pins {
            let pinned = plan.pin_path(&cache, pin);
            let mut bytes = std::fs::read(&pinned).unwrap();
            let at = bytes.len() - 100;
            bytes[at] ^= 1;
            std::fs::write(&pinned, &bytes).unwrap();
            let before = asked.lock().unwrap().len();
            warm(&location, &head, &plan, &cache).unwrap();
            assert!(asked.lock().unwrap().len() > before, "{}", pin.file);
            assert_ne!(std::fs::read(&pinned).unwrap(), bytes);
        }
        let options = ShardOptions {
            pins: Some(cache),
            ..ShardOptions::default()
        };
        let shard = Shard::open_with(&location, &options).unwrap();
        shard.verify().unwrap();
        let mut bases = Vec::new();
        shard
            .packed(2)
            .unwrap()
            .read(0, 0..20_000, &mut bases)
            .unwrap();
        assert_eq!(bases, entries[2][0]);
    }

    /// Bytes of all files below `directory`, except the ETag files.
    fn disk_bytes(directory: &Path) -> u64 {
        let listing = std::fs::read_dir(directory).unwrap();
        (listing.map(|item| item.unwrap().path()))
            .filter(|path| {
                !path.to_string_lossy().contains(".etag") && !path.ends_with("etags.log")
            })
            .map(|path| {
                if path.is_dir() {
                    disk_bytes(&path)
                } else {
                    std::fs::metadata(&path).unwrap().len()
                }
            })
            .sum()
    }

    /// Rewarming with fewer parts removes the pins of the parts left out, so the cache holds
    /// only the pins of the new plan.
    #[test]
    fn rewarm_removes_pins() {
        let directory = tempfile::tempdir().unwrap();
        let mut rng = rng(5);
        let entries: Vec<Vec<Vec<u8>>> = (0..2)
            .map(|_| vec![random_bases(&mut rng, 20_000)])
            .collect();
        test_shard(directory.path(), &entries);
        let (server, asked) = serve_directory(directory.path());
        let endpoint = Some(server.address.as_str());
        let config = S3Config::new("local", endpoint, true, S3Limits::default(), runtime());
        let location = Location::s3("s3://bucket/shard.jam", &config.unwrap().unsigned()).unwrap();
        let head = location.head().unwrap();
        let cache = directory.path().join("cache");
        let all = [Part::Sketch, Part::Locators, Part::Packed(None)];
        let wide = Plan::choose(&head, 1 << 30, 1 << 30, &all).unwrap();
        asked.lock().unwrap().clear();
        warm(&location, &head, &wide, &cache).unwrap();
        // One ETag probe and one range per seed pin, including the locators.
        assert_eq!(
            asked
                .lock()
                .unwrap()
                .iter()
                .filter(|key| *key == "shard.jam")
                .count(),
            4
        );
        let narrow = Plan::choose(&head, 1 << 30, 1 << 30, &[Part::Sketch]).unwrap();
        warm(&location, &head, &narrow, &cache).unwrap();
        for pin in &wide.pins[1..] {
            assert!(!wide.pin_path(&cache, pin).exists(), "{}", pin.file);
        }
        assert!(narrow.pin_path(&cache, &narrow.pins[0]).exists());
        let plan_bytes = std::fs::metadata(cache.join(&head.digest).join(PLAN_FILE)).unwrap();
        let pinned: u64 = narrow.pins.iter().map(Pin::bytes).sum();
        assert_eq!(disk_bytes(&cache), pinned + plan_bytes.len());
    }

    #[test]
    fn sketch_only_warmed() {
        let directory = tempfile::tempdir().unwrap();
        let mut rng = rng(4);
        let entries: Vec<Vec<Vec<u8>>> = (0..2)
            .map(|_| vec![random_bases(&mut rng, 20_000)])
            .collect();
        let inputs = write_entries(directory.path(), &entries);
        let options = BuildOptions {
            sketch_only: true,
            ..build_options(directory.path(), 2)
        };
        build_shard(&inputs, &directory.path().join("shard.jam"), &options).unwrap();
        let (server, asked) = serve_directory(directory.path());
        let endpoint = Some(server.address.as_str());
        let config = S3Config::new("local", endpoint, true, S3Limits::default(), runtime());
        let location = Location::s3("s3://bucket/shard.jam", &config.unwrap().unsigned()).unwrap();
        let head = location.head().unwrap();
        let cache = directory.path().join("cache");
        // The default plan pins the sketch part alone; there are no locators or packed files.
        let plan = Plan::choose(&head, 1 << 30, 1 << 30, &[]).unwrap();
        let parts: Vec<&str> = plan.pins.iter().map(|pin| pin.part.as_str()).collect();
        assert_eq!(parts, ["sketch"]);
        let packed = Plan::choose(&head, 1 << 30, 1 << 30, &[Part::Packed(None)]);
        assert!(packed.unwrap().pins.is_empty());
        warm(&location, &head, &plan, &cache).unwrap();
        let options = ShardOptions {
            pins: Some(cache),
            ..ShardOptions::default()
        };
        let before = asked.lock().unwrap().len();
        let shard = Shard::open_with(&location, &options).unwrap();
        let ids = (0..head.manifest.color_sets as u32).map(crate::index::ColorSetId);
        assert!(shard.seed_file().read_color_sets(ids).is_ok());
        // Opening reads the header and the manifest, which also check the index file; the
        // seeds are read from the pin.
        let asked = asked.lock().unwrap();
        let seeds = asked[before..].iter().filter(|key| *key == "shard.jam");
        assert_eq!(seeds.count(), 2);
    }
}
