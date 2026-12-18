//! The plan of a warmed cache directory: which byte ranges of a shard's files are pinned (held
//! as local files, never evicted), and whether each is read into RAM or from the local disk.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::packed::BLOCK_BYTES;
use super::sources::IndexHead;
use super::{AtPath, IndexError};
use crate::storage::BlockCache;
use serde::{Deserialize, Serialize};
use std::ops::Range;
use std::path::{Path, PathBuf};

/// The file name of the plan in the directory of a shard in the cache directory.
pub(crate) const PLAN_FILE: &str = "plan.json";

/// A part of a shard that can be pinned.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Part {
    /// The seeds and color sets of stage 1.
    Sketch,
    /// The seed locations of stage 2.
    Locators,
    /// Packed sequences of stage 3: all entries, or the named ones.
    Packed(Option<Vec<String>>),
    /// The contiguous metadata prefix of every sequence file.
    Headers,
}

impl std::fmt::Display for Part {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(match self {
            Self::Sketch => "sketch",
            Self::Locators => "locators",
            Self::Packed(_) => "packed",
            Self::Headers => "headers",
        })
    }
}

/// Where a pinned range is read from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Place {
    /// Read into RAM at open.
    Ram,
    /// Read from the local disk.
    Ssd,
}

/// A byte range of one shard file, held locally.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Pin {
    /// The part it belongs to: `sketch`, `locators` or `packed`.
    pub part: String,
    /// The file, relative to the shard: `seeds` or a sequence file.
    pub file: String,
    /// The first byte of the range.
    pub start: u64,
    /// The end of the range (exclusive).
    pub end: u64,
    /// Digest of the sequence file, metadata prefix or seed manifest.
    pub sha256: String,
    /// Where the range is read from.
    pub place: Place,
    /// A partial packed pin prepends its entries' metadata to the base range.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub meta: Option<std::ops::Range<u64>>,
}

impl Pin {
    /// Bytes of the pin file, saturated for an invalid range.
    pub fn bytes(&self) -> u64 {
        self.checked_bytes().unwrap_or(u64::MAX)
    }

    fn checked_bytes(&self) -> Option<u64> {
        let span = self.end.checked_sub(self.start)?;
        match &self.meta {
            Some(meta) if meta.end <= self.start => {
                span.checked_add(meta.end.checked_sub(meta.start)?)
            }
            Some(_) => None,
            None => Some(span),
        }
    }

    /// Check individual pin ranges as well as their sum before reserving any space.
    pub(crate) fn total<'a>(mut pins: impl Iterator<Item = &'a Self>) -> Result<u64, IndexError> {
        pins.try_fold(0u64, |sum, pin| sum.checked_add(pin.checked_bytes()?))
            .ok_or_else(|| IndexError::format("invalid pin range or total size"))
    }
}

/// The plan of one shard in a cache directory. It lies in the directory named by the shard's
/// manifest digest, next to the pinned files.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Plan {
    /// The SHA-256 digest of the shard's manifest.
    pub shard: String,
    /// The RAM budget in bytes, for pins and the block cache.
    pub memory: u64,
    /// The disk budget in bytes, for pins and the block cache.
    pub disk: u64,
    /// The pinned ranges.
    pub pins: Vec<Pin>,
}

impl Plan {
    /// The plan of the shard with manifest digest `shard` in `cache`, or `None` before a warm.
    pub fn read(cache: &Path, shard: &str) -> Result<Option<Self>, IndexError> {
        let path = cache.join(shard).join(PLAN_FILE);
        let bytes = match std::fs::read(&path) {
            Ok(bytes) => bytes,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(error) => return Err(error).at(&path),
        };
        let plan: Self = serde_json::from_slice(&bytes)
            .map_err(|error| IndexError::format(format!("{}: {error}", path.display())))?;
        if plan.shard != shard {
            return Err(IndexError::format(format!(
                "{} belongs to another shard",
                path.display()
            )));
        }
        Pin::total(plan.pins.iter())?;
        Ok(Some(plan))
    }

    /// Writes the plan into `cache`, replacing an older one at once.
    pub fn write(&self, cache: &Path) -> Result<(), IndexError> {
        let directory = cache.join(&self.shard);
        std::fs::create_dir_all(&directory).at(&directory)?;
        let bytes = serde_json::to_vec_pretty(self)
            .map_err(|error| IndexError::format(format!("plan: {error}")))?;
        let path = directory.join(PLAN_FILE);
        let stage = tempfile::Builder::new()
            .prefix(".plan-")
            .tempdir_in(&directory)
            .at(&directory)?;
        let staged = stage.path().join(PLAN_FILE);
        let mut file = std::fs::File::create_new(&staged).at(&staged)?;
        std::io::Write::write_all(&mut file, &bytes).at(&staged)?;
        file.sync_all().at(&staged)?;
        drop(file);
        std::fs::rename(&staged, &path).at(&path)?;
        Ok(())
    }

    /// Pin the requested parts, or headers, sketch and locators in priority order.
    /// RAM pins also take disk space. Packed sequences always stay on disk.
    pub fn choose(
        head: &IndexHead,
        memory: u64,
        disk: u64,
        parts: &[Part],
    ) -> Result<Self, IndexError> {
        let mut plan = Self {
            shard: head.digest.clone(),
            memory,
            disk,
            pins: Vec::new(),
        };
        let chosen = if parts.is_empty() {
            &[Part::Headers, Part::Sketch, Part::Locators][..]
        } else {
            parts
        };
        let mut selected = Vec::new();
        let mut disk_left = disk;
        for part in chosen {
            let pins = part_pins(head, part, Place::Ssd)?;
            let bytes = Pin::total(pins.iter())?;
            if bytes > disk_left {
                if parts.is_empty() {
                    continue;
                }
                return Err(IndexError::Input(format!(
                    "pinning {part} needs {bytes} bytes of disk, {disk_left} are left"
                )));
            }
            disk_left -= bytes;
            selected.push((part, pins, bytes));
        }
        // Only the disk left after all pins determines the size of the write pool.
        let mut available = memory.saturating_sub(BlockCache::minimum_ram(disk_left));
        for (part, mut pins, bytes) in selected {
            if !matches!(part, Part::Packed(_)) && bytes <= available {
                available -= bytes;
                pins.iter_mut().for_each(|pin| pin.place = Place::Ram);
            }
            plan.pins.extend(pins);
        }
        Ok(plan)
    }

    /// The RAM and disk bytes that the pins leave of the budgets, for the block cache.
    pub fn cache_budget(&self) -> (u64, u64) {
        let (mut ram, mut disk) = (self.memory, self.disk);
        for pin in &self.pins {
            let bytes = pin.bytes();
            disk = disk.saturating_sub(bytes);
            if pin.place == Place::Ram {
                ram = ram.saturating_sub(bytes);
            }
        }
        (ram, disk)
    }

    /// Keeps the RAM pins of all `plans` in RAM while they fit in `room` bytes together, by the
    /// order of their parts in [`Plan::choose`], then by plan. The others are read from their
    /// files on disk instead, with the same checks. Returns the bytes kept in RAM.
    pub fn admit_ram(plans: &mut [Self], room: u64) -> u64 {
        let order = [Part::Headers, Part::Sketch, Part::Locators].map(|part| part.to_string());
        let rank = |part: &str| (order.iter().position(|name| name == part)).unwrap_or(order.len());
        let mut ram: Vec<_> = (plans.iter().enumerate())
            .flat_map(|(at, plan)| {
                (plan.pins.iter().enumerate())
                    .filter(|(_, pin)| pin.place == Place::Ram)
                    .map(move |(index, pin)| (rank(&pin.part), at, index))
            })
            .collect();
        ram.sort_unstable();
        let mut kept = 0u64;
        for (_, at, index) in ram {
            let pin = &mut plans[at].pins[index];
            match kept.checked_add(pin.bytes()).filter(|total| *total <= room) {
                Some(total) => kept = total,
                None => pin.place = Place::Ssd,
            }
        }
        kept
    }

    /// The local file of a pin in `cache`, by part and range, as one file may hold several.
    pub fn pin_path(&self, cache: &Path, pin: &Pin) -> PathBuf {
        let file = pin.file.replace('%', "%25").replace('/', "%2F");
        let name = match &pin.meta {
            Some(meta) => format!(
                "{file}.{}-{}.{}-{}",
                pin.start, pin.end, meta.start, meta.end
            ),
            None => format!("{file}.{}-{}", pin.start, pin.end),
        };
        cache.join(&self.shard).join(&pin.part).join(name)
    }

    /// The file next to a pin that holds the ETag its bytes were downloaded under.
    #[cfg(test)]
    pub fn etag_path(&self, cache: &Path, pin: &Pin) -> PathBuf {
        etag_file(&self.pin_path(cache, pin))
    }
}

/// The file next to the pin file `path` that holds the ETag of its bytes.
pub(crate) fn etag_file(path: &Path) -> PathBuf {
    PathBuf::from(format!("{}.etag", path.display()))
}

/// The byte ranges that hold `part`, as pins in `place`. This is the one place that maps part
/// names to files.
pub fn part_pins(head: &IndexHead, part: &Part, place: Place) -> Result<Vec<Pin>, IndexError> {
    let manifest = &head.manifest;
    let seeds = |range: &std::ops::Range<u64>| Pin {
        part: part.to_string(),
        file: head.file.clone(),
        start: range.start,
        end: range.end,
        sha256: head.digest.clone(),
        place,
        meta: None,
    };
    // The packed sequence, cluster or mixed region and slot packs of each entry, as their file,
    // metadata and bases; a cluster keeps its metadata with its bases. A shard built with the
    // sketch part only has none.
    let stored = |entry: &super::EntryRecord| {
        let own = (entry.stored().iter())
            .map(|sequence| (sequence.file, sequence.meta_range(), sequence.range()))
            .collect::<Vec<_>>();
        let named = (entry.cluster.iter().map(|at| at.cluster)).chain(
            entry
                .mixed
                .iter()
                .flat_map(|mixed| mixed.packs.iter().copied()),
        );
        let clusters = named.filter_map(|at| manifest.clusters.get(at as usize));
        let clusters = clusters.map(|c| (c.file, c.offset..c.offset, c.range()));
        own.into_iter().chain(clusters).collect::<Vec<_>>()
    };
    // The stored ranges of each sequence file, joined where they follow each other.
    let packed = |mut ranges: Vec<(usize, Range<u64>, Range<u64>)>| {
        ranges.sort_by_key(|(file, _, bases)| (*file, bases.start));
        ranges.dedup();
        let mut pins: Vec<Pin> = Vec::new();
        for (index, meta, bases) in ranges {
            let file = &manifest.sequence_files[index];
            match pins.last_mut() {
                Some(last)
                    if last.file == file.path
                        && last.meta.as_ref().is_some_and(|m| {
                            m.is_empty() || meta.is_empty() || m.end == meta.start
                        })
                        && last.end.checked_next_multiple_of(BLOCK_BYTES) == Some(bases.start) =>
                {
                    last.end = bases.end;
                    if let Some(kept) = last.meta.as_mut().filter(|_| !meta.is_empty()) {
                        *kept = if kept.is_empty() {
                            meta
                        } else {
                            kept.start..meta.end
                        };
                    }
                }
                _ => pins.push(Pin {
                    file: file.path.clone(),
                    sha256: file.sha256.clone(),
                    meta: Some(meta),
                    ..seeds(&bases)
                }),
            }
            if let Some(pin) = pins.last_mut()
                && pin.start == file.meta_bytes
                && pin.end == file.bytes
                && pin.meta.as_ref().is_some_and(|meta| meta.start == 0)
            {
                pin.start = 0;
                pin.meta = None;
            }
        }
        pins
    };
    Ok(match part {
        // The header and the bucket table of the seeds file belong to the sketch part.
        Part::Sketch => vec![seeds(&(0..manifest.sketch_part.end))],
        Part::Locators => manifest.locator_part.iter().map(seeds).collect(),
        Part::Packed(None) => packed(manifest.entries.iter().flat_map(stored).collect()),
        Part::Packed(Some(names)) => {
            let mut pins: Vec<Pin> = Vec::new();
            for name in names {
                let record = (manifest.entries.iter().find(|entry| &entry.name == name))
                    .ok_or_else(|| IndexError::Input(format!("no entry is named {name}")))?;
                // Members of one cluster share its pin.
                for pin in packed(stored(record)) {
                    if !pins.contains(&pin) {
                        pins.push(pin);
                    }
                }
            }
            pins
        }
        Part::Headers => manifest
            .sequence_files
            .iter()
            .filter(|file| file.meta_bytes > 0)
            .map(|file| Pin {
                file: file.path.clone(),
                sha256: file.meta_sha256.clone(),
                ..seeds(&(0..file.meta_bytes))
            })
            .collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::{Shard, build_shard};
    use crate::test_support::{build_options, test_shard, write_entries};

    #[test]
    fn budgets_place_parts() {
        let directory = tempfile::tempdir().unwrap();
        let entries = vec![vec![vec![b'A'; 2_000]], vec![vec![b'C'; 3_000]]];
        let shard = test_shard(directory.path(), &entries);
        let manifest = shard.manifest();
        let locator_part = manifest.locator_part.clone().unwrap();
        let (sketch, locators) = (
            manifest.sketch_part.end,
            locator_part.end - locator_part.start,
        );
        let places = |memory, disk, parts: &[Part]| {
            let plan = Plan::choose(shard.head(), memory, disk, parts).unwrap();
            let places: Vec<(String, Place)> = (plan.pins.iter())
                .map(|pin| (pin.part.clone(), pin.place))
                .collect();
            (places, plan.cache_budget())
        };
        let headers: u64 = (part_pins(shard.head(), &Part::Headers, Place::Ssd)
            .unwrap()
            .iter())
        .map(Pin::bytes)
        .sum();
        let (total, reserve) = (headers + sketch + locators, BlockCache::minimum_ram(0));
        let pin = |part: &str, place| (part.to_string(), place);
        // Room for all in RAM: headers, sketch and locators, in this order.
        let with_disk = BlockCache::minimum_ram(100);
        let (pinned, budget) = places(total + with_disk, total + 100, &[]);
        let all = [
            ("headers", Place::Ram),
            ("sketch", Place::Ram),
            ("locators", Place::Ram),
        ];
        assert_eq!(pinned, all.map(|(part, place)| pin(part, place)));
        assert_eq!(budget, (with_disk, 100));
        assert_eq!(
            places(total + with_disk - 1, total + 100, &[]).0[2].1,
            Place::Ssd
        );
        // The locators do not fit the RAM left, so they go on disk.
        let (pinned, budget) = places(headers + sketch + reserve, total, &[]);
        assert_eq!(pinned[1], pin("sketch", Place::Ram));
        assert_eq!(pinned[2], pin("locators", Place::Ssd));
        assert_eq!(budget, (reserve, 0));
        // RAM for the headers alone; disk for the sketch, none left for the locators.
        let (pinned, budget) = places(headers + reserve, headers + sketch, &[]);
        let two = [("headers", Place::Ram), ("sketch", Place::Ssd)];
        assert_eq!(pinned, two.map(|(part, place)| pin(part, place)));
        assert_eq!(budget, (reserve, 0));
        // Too little RAM for any pin besides the block cache: the headers go on disk.
        let (pinned, budget) = places(10, headers, &[]);
        assert_eq!(pinned, vec![pin("headers", Place::Ssd)]);
        assert_eq!(budget, (10, 0));
        assert!(places(0, 0, &[]).0.is_empty());
        let (pinned, _) = places(1 << 30, 1 << 30, &[Part::Packed(None)]);
        assert!(pinned.iter().all(|(_, place)| *place == Place::Ssd));
        assert_eq!(pinned.len(), 1);
        let error = Plan::choose(shard.head(), 1 << 30, 10, &[Part::Sketch]).unwrap_err();
        assert!(error.to_string().starts_with("pinning sketch needs"));
    }

    /// Pins are byte ranges: the seeds parts of the index file, a whole chunk for all packed
    /// sequences, and the exact range of a named entry.
    #[test]
    fn pins_are_ranges() {
        let directory = tempfile::tempdir().unwrap();
        let entries: Vec<Vec<Vec<u8>>> = (0..3).map(|e| vec![vec![b"ACG"[e]; 9_000]]).collect();
        let inputs = write_entries(directory.path(), &entries);
        let options = crate::index::BuildOptions {
            chunks: 2,
            ..build_options(directory.path(), 2)
        };
        build_shard(&inputs, &directory.path().join("shard"), &options).unwrap();
        let shard = Shard::open(&directory.path().join("shard.jam")).unwrap();
        let (head, manifest) = (shard.head(), shard.manifest());
        let ranges = |part: &Part| {
            let pins = part_pins(head, part, Place::Ssd).unwrap();
            let ranges = pins
                .iter()
                .map(|pin| (pin.file.clone(), pin.start..pin.end));
            ranges.collect::<Vec<_>>()
        };
        let index = "shard.jam".to_string();
        assert_eq!(
            ranges(&Part::Sketch),
            [(index.clone(), 0..manifest.sketch_part.end)]
        );
        let locators = manifest.locator_part.clone().unwrap();
        assert_eq!(ranges(&Part::Locators), [(index, locators)]);
        let files = &manifest.sequence_files;
        let whole: Vec<_> = files.iter().map(|f| (f.path.clone(), 0..f.bytes)).collect();
        assert_eq!(ranges(&Part::Packed(None)), whole);
        let sequence = manifest.entries[2].sequence.clone().unwrap();
        let file = files[sequence.file].path.clone();
        let named = Part::Packed(Some(vec!["entry2".into()]));
        assert_eq!(ranges(&named), [(file, sequence.range())]);
        let missing = Part::Packed(Some(vec!["other".into()]));
        assert!(part_pins(head, &missing, Place::Ssd).is_err());
        let expected: Vec<_> = files
            .iter()
            .map(|f| (f.path.clone(), 0..f.meta_bytes))
            .collect();
        assert_eq!(ranges(&Part::Headers), expected);
        let pin = &part_pins(head, &named, Place::Ssd).unwrap()[0];
        assert_eq!(pin.meta, Some(sequence.meta_range()));
        assert_eq!(pin.bytes(), sequence.meta_bytes + sequence.bytes);
    }

    #[test]
    fn plan_round_trip() {
        let directory = tempfile::tempdir().unwrap();
        let entries = vec![vec![vec![b'A'; 2_000]], vec![vec![b'C'; 3_000]]];
        let shard = test_shard(directory.path(), &entries);
        let manifest = shard.manifest();
        let mut pins = part_pins(shard.head(), &Part::Sketch, Place::Ram).unwrap();
        pins.extend(part_pins(shard.head(), &Part::Locators, Place::Ssd).unwrap());
        assert_eq!(
            part_pins(shard.head(), &Part::Packed(None), Place::Ssd)
                .unwrap()
                .len(),
            1
        );
        let named = Part::Packed(Some(vec!["entry1".into()]));
        pins.extend(part_pins(shard.head(), &named, Place::Ssd).unwrap());
        assert_eq!(pins[2].file, "shard.jamseq");
        assert_eq!(pins[0].bytes(), manifest.sketch_part.end);
        let missing = Part::Packed(Some(vec!["other".into()]));
        assert!(part_pins(shard.head(), &missing, Place::Ssd).is_err());
        let cache = directory.path().join("cache");
        assert_eq!(Plan::read(&cache, shard.digest()).unwrap(), None);
        let plan = Plan {
            shard: shard.digest().to_string(),
            memory: 1 << 30,
            disk: 1 << 40,
            pins,
        };
        plan.write(&cache).unwrap();
        plan.write(&cache).unwrap();
        assert_eq!(
            Plan::read(&cache, shard.digest()).unwrap(),
            Some(plan.clone())
        );
        let pin = &plan.pins[2];
        let path = plan.pin_path(&cache, pin);
        let meta = pin.meta.as_ref().unwrap();
        let name = format!(
            "packed/shard.jamseq.{}-{}.{}-{}",
            pin.start, pin.end, meta.start, meta.end
        );
        assert!(path.ends_with(name));
        let other = "0".repeat(64);
        std::fs::rename(cache.join(shard.digest()), cache.join(&other)).unwrap();
        assert!(Plan::read(&cache, &other).is_err());
    }
}
