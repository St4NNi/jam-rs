//! Where an open index reads its files: the index file and the sequence files next to it, each a
//! local file or an S3 object, optionally through a block cache shared by all files.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::manifest::{FileRecord, Manifest};
use super::packed::BLOCK_BYTES;
use super::plan::{Pin, Place, Plan, etag_file};
use super::seed_file::{Metadata, SEED_HEADER_BYTES};
use super::shard::ContigTables;
use super::{AtPath, IndexError};
use crate::RandomMap;
use crate::storage::{
    BlockCache, ChangeHook, Checked, LocalFile, MappedFile, PinnedSource, ReadAt, S3Config,
    S3Object, SliceSource,
};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

/// Where an index file lies: a local path or an S3 object. Its sequence files are named
/// relative to its directory.
#[derive(Clone)]
pub enum Location {
    /// A local file.
    File(PathBuf),
    /// An S3 object.
    S3 {
        /// The object, `s3://bucket/key`.
        location: String,
        /// The store, the credentials and the limits.
        config: Box<S3Config>,
    },
}

impl Location {
    /// The S3 object `s3://bucket/key` on the store of `config`.
    pub fn s3(location: &str, config: &S3Config) -> Result<Self, IndexError> {
        let parts = location
            .strip_prefix("s3://")
            .and_then(|rest| rest.split_once('/'));
        if !parts.is_some_and(|(bucket, key)| !bucket.is_empty() && !key.ends_with('/')) {
            return Err(IndexError::Input(format!(
                "{location} is not an S3 object like s3://bucket/prefix/NAME.jam"
            )));
        }
        let config = Box::new(config.clone());
        let location = location.to_string();
        Ok(Self::S3 { location, config })
    }

    /// The file name of the index file.
    pub(crate) fn file_name(&self) -> String {
        let text = self.to_string();
        text.rsplit('/').next().unwrap_or_default().to_string()
    }

    /// The S3 location of `name`, a path relative to the directory of the index file; `..`
    /// leaves a directory of the key.
    fn s3_location(location: &str, name: &str) -> String {
        let rest = location.strip_prefix("s3://").unwrap_or(location);
        let (bucket, key) = rest.split_once('/').unwrap_or((rest, ""));
        let mut parts: Vec<&str> = key.split('/').collect();
        parts.pop();
        for part in name.split('/') {
            match part {
                "" | "." => {}
                ".." => drop(parts.pop()),
                part => parts.push(part),
            }
        }
        format!("s3://{bucket}/{}", parts.join("/"))
    }

    /// The local path of the file `name`, relative to the directory of the index file, or
    /// `None` when it lies on S3.
    pub(crate) fn local_path(&self, name: &str) -> Option<PathBuf> {
        match self {
            Self::File(path) => Some(path.with_file_name("").join(name)),
            Self::S3 { .. } => None,
        }
    }

    /// The head of the index file at this location: its header and manifest. On S3 the first
    /// read learns the ETag of the object, or sends the known one.
    pub fn head(&self) -> Result<IndexHead, IndexError> {
        self.shard_head(false)
    }

    pub(crate) fn shard_head(&self, prefetch: bool) -> Result<IndexHead, IndexError> {
        let mut header = [0; SEED_HEADER_BYTES];
        let mut metadata = None;
        let changes = self.changes();
        // The size is not known before the header is read. The reads of an S3 object are bound
        // to one ETag, so they also check the object for this process.
        let file = self.file_name();
        let (manifest, digest, bytes) = match self.object(&file, u64::MAX)? {
            Some(object) => {
                let object = object.bind_changes(changes);
                let head =
                    Manifest::read_head(&object, &mut header, prefetch.then_some(&mut metadata))?;
                object.pass_check();
                head
            }
            None => Manifest::read_head(self.open(&file, 0)?.as_ref(), &mut header, None)?,
        };
        Ok(IndexHead {
            header,
            metadata,
            changes,
            manifest,
            digest,
            bytes,
            file,
        })
    }

    /// The S3 object of the file `name` of `bytes` bytes, or `None` for a local file. Nothing
    /// is sent, as the size is known.
    fn object(&self, name: &str, bytes: u64) -> Result<Option<S3Object>, IndexError> {
        Ok(match self {
            Self::File(_) => None,
            Self::S3 { location, config } => Some(S3Object::open(
                config,
                &Self::s3_location(location, name),
                bytes,
            )?),
        })
    }

    /// How often an S3 object of the store was found replaced; 0 for a local file.
    pub(crate) fn changes(&self) -> u64 {
        match self {
            Self::File(_) => 0,
            Self::S3 { config, .. } => config.changes(),
        }
    }

    /// Forgets the ETags of the S3 objects of `names`.
    fn forget_etags(&self, names: &[String]) {
        if let Self::S3 { location, config } = self {
            for name in names {
                config.forget_etag(&Self::s3_location(location, name));
            }
        }
    }

    /// Keeps the ETags of S3 objects in `directory` too, so a later run finds them.
    pub(crate) fn keep_etags(&self, directory: &Path) -> Result<(), IndexError> {
        if let Self::S3 { config, .. } = self {
            config.keep_etags(directory)?;
        }
        Ok(())
    }

    /// The ETag that the file `name` has on S3 now, learned with one byte; `None` for a local
    /// file.
    pub(crate) fn refresh_etag(
        &self,
        name: &str,
        bytes: u64,
    ) -> Result<Option<String>, IndexError> {
        match self.object(name, bytes)? {
            Some(object) => Ok(object.refresh().at(Path::new(name))?),
            None => Ok(None),
        }
    }

    /// Fails if the file `name` no longer has `etag` on S3, with one conditional byte; a missing
    /// ETag fails too. Nothing is checked for a local file.
    pub(crate) fn verify_etag(
        &self,
        name: &str,
        bytes: u64,
        etag: Option<&str>,
    ) -> Result<(), IndexError> {
        match (self.object(name, bytes)?, etag) {
            (Some(object), Some(etag)) => Ok(object.verify(etag).at(Path::new(name))?),
            (Some(_), None) => Err(IndexError::Input(format!("{name} has no ETag"))),
            (None, _) => Ok(()),
        }
    }

    /// Uploads all bytes of `source` as the S3 object of the file `name` and returns its new
    /// ETag; `None` for a local file, which is written elsewhere.
    pub(crate) fn upload(
        &self,
        name: &str,
        source: &dyn ReadAt,
    ) -> Result<Option<String>, IndexError> {
        match self {
            Self::File(_) => Ok(None),
            Self::S3 { location, config } => Ok(Some(
                config.upload(&Self::s3_location(location, name), source)?,
            )),
        }
    }

    /// Opens the file `name` of `bytes` bytes. On S3 nothing is sent, as the size is known.
    pub(crate) fn open(&self, name: &str, bytes: u64) -> Result<Arc<dyn ReadAt>, IndexError> {
        Ok(match self.object(name, bytes)? {
            Some(object) => Arc::new(object),
            None => Arc::new(LocalFile::open(self.local_path(name).unwrap_or_default())?),
        })
    }
}

impl std::fmt::Display for Location {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::File(path) => write!(formatter, "{}", path.display()),
            Self::S3 { location, .. } => formatter.write_str(location),
        }
    }
}

/// The head of an index file: its manifest, the SHA-256 digest of the manifest, which names this
/// version of the index, the size of the file and its name.
#[derive(Clone, Debug)]
pub struct IndexHead {
    pub(crate) header: [u8; SEED_HEADER_BYTES],
    pub(crate) metadata: Option<Metadata>,
    pub(crate) changes: u64,
    pub manifest: Manifest,
    pub digest: String,
    pub bytes: u64,
    pub file: String,
}

/// Removes the pin file at `path` and its ETag file. Open sources keep reading what they mapped.
pub(crate) fn remove_pin(path: &Path) {
    for file in [path.to_path_buf(), etag_file(path)] {
        let _ = std::fs::remove_file(file);
    }
}

/// How the `.jam` seeds file of a shard is backed in memory.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SeedLoad {
    /// Read from the underlying file, mapping, or cache on demand.
    Stream,
    /// Preload the entire `.jam` file once into huge-page anonymous RAM.
    Whole,
    /// Preload selected high-reuse byte ranges (sketch, then locators) into anonymous RAM.
    Ranges(Vec<Range<u64>>),
}

/// Automatic RAM-loading strategy chosen for one shard within a memory budget.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LoadPlan {
    /// Strategy for the `.jam` seeds file.
    pub seeds: SeedLoad,
    /// Indices of `.jamseq` sequence files preloaded into anonymous RAM.
    pub sequences: Vec<usize>,
    /// Total anonymous RAM bytes allocated by this plan.
    pub ram_bytes: u64,
}

impl LoadPlan {
    /// A zero-preload plan that streams all files from underlying storage.
    pub fn stream() -> Self {
        Self {
            seeds: SeedLoad::Stream,
            sequences: Vec::new(),
            ram_bytes: 0,
        }
    }

    /// Selects the highest-value shard parts that fit inside `ram_budget`: skips copying on
    /// `tmpfs` (already in RAM), then prefers whole `.jam`, else sketch/locators, then `.jamseq`.
    pub fn choose(head: &IndexHead, on_tmpfs: bool, ram_budget: u64) -> Self {
        Self::choose_for(head, on_tmpfs, ram_budget, false)
    }

    /// Like [`Self::choose`], preloading only the sketch range when `sketch_only` is true.
    pub fn choose_for(
        head: &IndexHead,
        on_tmpfs: bool,
        ram_budget: u64,
        sketch_only: bool,
    ) -> Self {
        if on_tmpfs || ram_budget == 0 {
            return Self::stream();
        }
        if sketch_only {
            let sketch = &head.manifest.sketch_part;
            let len = sketch.end.saturating_sub(sketch.start);
            return if len > 0 && len <= ram_budget {
                Self {
                    seeds: SeedLoad::Ranges(vec![sketch.clone()]),
                    sequences: Vec::new(),
                    ram_bytes: len,
                }
            } else {
                Self::stream()
            };
        }
        let mut left = ram_budget;
        let mut ram_bytes = 0u64;
        let seeds = if head.bytes > 0 && head.bytes <= left {
            left -= head.bytes;
            ram_bytes += head.bytes;
            SeedLoad::Whole
        } else {
            let mut ranges = Vec::new();
            let sketch = &head.manifest.sketch_part;
            let sketch_len = sketch.end.saturating_sub(sketch.start);
            if sketch_len > 0 && sketch_len <= left {
                ranges.push(sketch.clone());
                left -= sketch_len;
                ram_bytes += sketch_len;
            }
            if let Some(locators) = &head.manifest.locator_part {
                let loc_len = locators.end.saturating_sub(locators.start);
                if loc_len > 0 && loc_len <= left {
                    ranges.push(locators.clone());
                    left -= loc_len;
                    ram_bytes += loc_len;
                }
            }
            if ranges.is_empty() {
                SeedLoad::Stream
            } else {
                SeedLoad::Ranges(ranges)
            }
        };
        let mut sequences = Vec::new();
        if matches!(seeds, SeedLoad::Whole) {
            for (index, file) in head.manifest.sequence_files.iter().enumerate() {
                if file.bytes > 0 && file.bytes <= left {
                    sequences.push(index);
                    left -= file.bytes;
                    ram_bytes += file.bytes;
                }
            }
        }
        Self {
            seeds,
            sequences,
            ram_bytes,
        }
    }
}

/// How a shard opens its files.
#[derive(Clone, Default)]
pub struct ShardOptions {
    /// A block cache that every file except the sketch is read through. With it, each sequence
    /// file stays open after its first read, so its blocks are found again.
    pub cache: Option<Arc<BlockCache>>,
    /// A cache directory warmed by `jam index warm`; the ranges its plan pins are read from
    /// there. Without a plan for the shard nothing is pinned.
    pub pins: Option<PathBuf>,
    /// The decoded contig tables that the shards of a run keep together.
    pub tables: Option<Arc<ContigTables>>,
    /// Maximum anonymous RAM bytes to preload for this shard (0 disables auto-preloading).
    pub ram_budget: u64,
    /// When true, apply `ram_budget` only on network filesystems such as CephFS.
    pub network_only: bool,
    /// When true, preload only the sketch range and skip locators and sequence files.
    pub sketch_only: bool,
}

/// The file sources of one open shard.
pub(crate) struct ShardFiles {
    location: Location,
    pub(super) on_ceph: bool,
    /// CLI search on CephFS: the files take read-ahead advice and read range lists directly.
    pub(super) search: bool,
    /// The sequence files.
    files: Vec<FileRecord>,
    names: Arc<[String]>,
    pub(super) cache: Option<Arc<BlockCache>>,
    /// The pins of the plan with their local files, by file name relative to the shard.
    pins: RandomMap<String, Vec<(Pin, PathBuf)>>,
    /// The seeds file as a record: its size, and the manifest digest as its key.
    seeds: FileRecord,
    /// The sequence files, each opened at its first use.
    opened: Vec<OnceLock<Arc<dyn ReadAt>>>,
    /// The replaced objects counted when the files were opened.
    changes: u64,
    /// Automatic RAM-loading strategy chosen for this shard.
    load_plan: LoadPlan,
}

impl ShardFiles {
    /// The files of the shard at `location` with head `head`, opened as `options` say, with the
    /// pins of `plan` from the cache directory of `options`.
    pub(crate) fn new(
        location: &Location,
        options: &ShardOptions,
        head: &IndexHead,
        plan: Option<&Plan>,
        search: bool,
    ) -> Result<Self, IndexError> {
        let mut pins: RandomMap<String, Vec<(Pin, PathBuf)>> = RandomMap::new();
        if let Some(cache) = &options.pins
            && let Some(plan) = plan
        {
            for pin in &plan.pins {
                let path = plan.pin_path(cache, pin);
                pins.entry(pin.file.clone())
                    .or_default()
                    .push((pin.clone(), path));
            }
        }
        let (on_tmpfs, on_ceph) = match location.local_path(&head.file) {
            Some(path) => match LocalFile::open(&path) {
                Ok(file) => (file.is_tmpfs(), file.is_ceph()),
                Err(_) => (false, false),
            },
            None => (false, false),
        };
        let allow_ram = pins.is_empty() && (!options.network_only || on_ceph);
        let load_plan = if allow_ram {
            LoadPlan::choose_for(head, on_tmpfs, options.ram_budget, options.sketch_only)
        } else {
            LoadPlan::stream()
        };
        let files = head.manifest.sequence_files.clone();
        Ok(Self {
            on_ceph,
            search: search && on_ceph,
            location: location.clone(),
            names: std::iter::once(&head.file)
                .chain(files.iter().map(|file| &file.path))
                .cloned()
                .collect(),
            opened: files.iter().map(|_| OnceLock::new()).collect(),
            files,
            cache: options.cache.clone(),
            pins,
            seeds: FileRecord {
                path: head.file.clone(),
                bytes: head.bytes,
                meta_bytes: 0,
                meta_sha256: String::new(),
                sha256: head.digest.clone(),
            },
            changes: location.changes(),
            load_plan,
        })
    }

    /// The RAM of the block cache that the files are read through, if any.
    pub(crate) fn cache_ram(&self) -> Option<u64> {
        self.cache.as_ref().map(|cache| cache.ram_bytes())
    }

    /// Anonymous RAM bytes preloaded for this shard according to its load plan.
    pub(crate) fn ram_bytes(&self) -> u64 {
        self.load_plan.ram_bytes
    }

    /// The storage load plan chosen for this shard.
    pub(crate) fn load_plan(&self) -> &LoadPlan {
        &self.load_plan
    }

    pub(crate) fn is_remote(&self) -> bool {
        matches!(self.location, Location::S3 { .. })
    }

    /// Whether an object was found replaced since the files were opened. Their reads then fail.
    pub(crate) fn is_stale(&self) -> bool {
        self.location.changes() != self.changes
    }

    /// Commit RAM before searches can race to copy the same pin or measure free memory.
    pub(crate) fn preload_sequences(&self) -> Result<(), IndexError> {
        for &index in &self.load_plan.sequences {
            self.sequence(index)?;
        }
        for (index, file) in self.files.iter().enumerate() {
            let mut pins = self.pins.get(&file.path).into_iter().flatten();
            if pins.any(|(pin, _)| pin.place == Place::Ram) {
                self.sequence(index)?;
            }
        }
        Ok(())
    }

    /// The source of the index file: its pinned ranges locally, the rest through the cache if
    /// there is one, cached under the manifest digest.
    pub(crate) fn open_seeds(&self) -> Result<Arc<dyn ReadAt>, IndexError> {
        let (whole, ranges) = match &self.load_plan.seeds {
            SeedLoad::Stream => (false, &[][..]),
            SeedLoad::Whole => (true, &[][..]),
            SeedLoad::Ranges(ranges) => (false, ranges.as_slice()),
        };
        self.open_at(&self.seeds, None, whole, ranges)
    }

    /// The file of `record`, with its pins or RAM preload; cached in blocks of `block_bytes`,
    /// or of the cache's block size.
    fn open_at(
        &self,
        record: &FileRecord,
        block_bytes: Option<u64>,
        ram_whole: bool,
        ram_ranges: &[Range<u64>],
    ) -> Result<Arc<dyn ReadAt>, IndexError> {
        let (location, name) = (&self.location, record.path.as_str());
        let object = location.object(&record.path, record.bytes)?;
        let hook = self.forget(name, record, block_bytes);
        let object =
            object.map(|object| Arc::new(object.on_change(hook).bind_changes(self.changes)));
        let raw: Arc<dyn ReadAt> = match &object {
            Some(object) => object.clone(),
            None if self.search => {
                let path = location.local_path(&record.path).unwrap_or_default();
                Arc::new(LocalFile::open(path)?.for_search())
            }
            None => location.open(&record.path, record.bytes)?,
        };
        if ram_whole {
            let mapped: Arc<dyn ReadAt> = Arc::new(MappedFile::read_from(raw.as_ref())?);
            return Ok(match object {
                Some(object) => Arc::new(Checked::new(mapped, object)),
                None => mapped,
            });
        }
        let mut source = self.cached(Arc::clone(&raw), record, block_bytes)?;
        for range in ram_ranges {
            let slice = SliceSource::new(Arc::clone(&raw), range.clone())?;
            let mapped: Arc<dyn ReadAt> = Arc::new(MappedFile::read_from(&slice)?);
            source = Arc::new(PinnedSource::new(mapped, range.clone(), source));
        }
        // Each pin takes its range from the source before it, so several parts of one file can
        // be pinned. A pin of the whole file is wrapped too, so its reads are counted.
        for (pin, path) in self.pins.get(name).into_iter().flatten() {
            if !path.exists() || !Self::pin_current(object.as_deref(), path) {
                continue;
            }
            let file = LocalFile::open(path)?;
            if file.size() != pin.bytes() || pin.end > record.bytes {
                return Err(IndexError::format(format!(
                    "the pinned file {} differs from its plan",
                    path.display()
                )));
            }
            // A RAM pin already living on tmpfs is mapped directly instead of copying into a
            // second anonymous RAM buffer. An SSD pin on local block storage stays a `LocalFile`
            // so cold multi-span reads batch via Linux `io_uring` while warm reads use its
            // persistent read-only mapping without syscalls.
            let local: Arc<dyn ReadAt> = match pin.place {
                Place::Ram if file.is_tmpfs() => Arc::new(MappedFile::open(path, false)?),
                Place::Ram => Arc::new(MappedFile::read_from(&file)?),
                Place::Ssd if file.is_tmpfs() => Arc::new(MappedFile::open(path, false)?),
                Place::Ssd => Arc::new(file),
            };
            // A pin of clusters alone has no metadata before its bases.
            let data = if let Some(meta) = pin.meta.as_ref().filter(|meta| !meta.is_empty()) {
                let split = meta.end - meta.start;
                let prefix = SliceSource::new(local.clone(), 0..split)?;
                source = Arc::new(PinnedSource::new(Arc::new(prefix), meta.clone(), source));
                Arc::new(SliceSource::new(local, split..pin.bytes())?) as Arc<dyn ReadAt>
            } else {
                local
            };
            source = Arc::new(PinnedSource::new(data, pin.start..pin.end, source));
        }
        Ok(match object {
            Some(object) => Arc::new(Checked::new(source, object)),
            None => source,
        })
    }

    /// Whether the pin file at `path` holds bytes of the version that `object` has. Its ETag is
    /// taken as the known one if none is known. A pin without an ETag, or of another version, is
    /// not used and removed. Pins of a directory have no ETag.
    fn pin_current(object: Option<&S3Object>, path: &Path) -> bool {
        let Some(object) = object else {
            return true;
        };
        let etag = std::fs::read_to_string(etag_file(path)).ok();
        if etag.is_some_and(|etag| object.adopt(&etag)) {
            return true;
        }
        remove_pin(path);
        false
    }

    /// What to do when the file `name` of `record` is found replaced: forget the ETags of all
    /// files of the index, since an upload replaces all of them, drop the pins of the file by
    /// their exact paths, and drop its blocks of the old version.
    fn forget(&self, name: &str, record: &FileRecord, block_bytes: Option<u64>) -> ChangeHook {
        let cache = self.cache.clone();
        let (digest, size) = (record.sha256.clone(), record.bytes);
        let pins: Vec<PathBuf> = (self.pins.get(name).into_iter().flatten())
            .map(|(_, path)| path.clone())
            .collect();
        let location = self.location.clone();
        let names = Arc::clone(&self.names);
        Arc::new(move |version| {
            location.forget_etags(&names);
            for path in &pins {
                remove_pin(path);
            }
            if let Some(cache) = &cache {
                cache.forget(&digest, block_bytes, size, version);
            }
        })
    }

    /// The index file without the cache, for example to verify it.
    #[cfg(test)]
    pub(crate) fn open_seeds_uncached(&self) -> Result<Arc<dyn ReadAt>, IndexError> {
        self.location.open(&self.seeds.path, self.seeds.bytes)
    }

    /// The local path of sequence file `file`, or `None` when it lies on S3.
    #[cfg(test)]
    pub(crate) fn sequence_path(&self, file: usize) -> Option<PathBuf> {
        self.location.local_path(&self.files.get(file)?.path)
    }

    #[cfg(test)]
    pub(super) fn set_sequence(&self, file: usize, source: Arc<dyn ReadAt>) {
        assert!(self.opened[file].set(source).is_ok());
    }

    /// The source of sequence file `file`, opened once, through the cache if there is one. It
    /// is cached in the checked blocks of the packed sequences, so a window reads few bytes.
    pub(crate) fn sequence(&self, file: usize) -> Result<Arc<dyn ReadAt>, IndexError> {
        let (slot, record) = (self.opened.get(file).zip(self.files.get(file)))
            .ok_or_else(|| IndexError::format("the manifest names no such sequence file"))?;
        if let Some(source) = slot.get() {
            return Ok(Arc::clone(source));
        }
        let ram_whole = self.load_plan.sequences.contains(&file);
        let source = self.open_at(record, Some(BLOCK_BYTES), ram_whole, &[])?;
        if source.size() != record.bytes {
            let path = &record.path;
            return Err(IndexError::format(format!(
                "{path} differs from the manifest"
            )));
        }
        // Two threads may open the same file at once; both get the source that was kept.
        Ok(Arc::clone(slot.get_or_init(|| source)))
    }

    /// Sequence file `file` without the cache, with its record.
    #[cfg(test)]
    pub(crate) fn open_uncached(
        &self,
        file: usize,
    ) -> Result<(Arc<dyn ReadAt>, &FileRecord), IndexError> {
        let record = (self.files.get(file))
            .ok_or_else(|| IndexError::format("the manifest names no such sequence file"))?;
        Ok((self.location.open(&record.path, record.bytes)?, record))
    }

    /// `source` read through the cache, if there is one, under the digest of its record.
    fn cached(
        &self,
        source: Arc<dyn ReadAt>,
        record: &FileRecord,
        block_bytes: Option<u64>,
    ) -> Result<Arc<dyn ReadAt>, IndexError> {
        Ok(match &self.cache {
            Some(cache) => Arc::new(cache.wrap(source, &record.sha256, block_bytes)?),
            None => source,
        })
    }
}

use super::packed::{CleanPackedView, PackedSequence, PackedSpan};

/// Phase-normalized stream of 32-base 2-bit words over a verified [`CleanPackedView`].
struct ViewWords<'a>(&'a [&'a [u8]], usize, &'a [u8], u32, usize);

impl<'a> ViewWords<'a> {
    fn new(view: CleanPackedView<'a>) -> Self {
        let data = if view.len == 0 {
            &[][..]
        } else {
            &view.chunks[0][view.first_base_offset / 4..]
        };
        Self(
            view.chunks,
            0,
            data,
            ((view.first_base_offset & 3) * 2) as u32,
            view.len,
        )
    }

    fn take(&mut self, advance: bool) -> u8 {
        while self.2.is_empty() {
            self.1 += 1;
            self.2 = self.0[self.1];
        }
        let byte = self.2[0];
        if advance {
            self.2 = &self.2[1..];
        }
        byte
    }
}

impl Iterator for ViewWords<'_> {
    type Item = u64;

    fn next(&mut self) -> Option<u64> {
        let count = self.4.min(32);
        if count == 0 {
            return None;
        }
        self.4 -= count;
        let need = (self.3 as usize + 2 * count).div_ceil(8);
        let (low, extra) = if self.2.len() >= need.max(8) {
            let low = u64::from_le_bytes(self.2[..8].try_into().unwrap());
            let extra = if need == 9 { self.2[8] } else { 0 };
            self.2 = &self.2[8..];
            (low, extra)
        } else {
            let mut bytes = [0u8; 9];
            for slot in &mut bytes[..need.min(8)] {
                *slot = self.take(true);
            }
            if need == 9 {
                bytes[8] = self.take(count < 32);
            }
            (u64::from_le_bytes(bytes[..8].try_into().unwrap()), bytes[8])
        };
        let raw = ((u128::from(low) | (u128::from(extra) << 64)) >> self.3) as u64;
        Some(if count == 32 {
            raw
        } else {
            raw & ((1u64 << (2 * count)) - 1)
        })
    }
}

/// Phase-normalized stream of 32-base 2-bit words over packed blocks, skipping 4-byte CRCs.
struct PackedWords<'a>(&'a PackedSpan<'a>, usize, &'a [u8], u32, usize);

impl<'a> PackedWords<'a> {
    fn block(span: &'a PackedSpan<'a>, index: usize) -> &'a [u8] {
        let raw = match span {
            PackedSpan::Mapped(bytes) => {
                let start = index * BLOCK_BYTES as usize;
                &bytes[start..(start + BLOCK_BYTES as usize).min(bytes.len())]
            }
            PackedSpan::Cached(blocks) => &blocks[index],
        };
        &raw[..raw.len().saturating_sub(4)]
    }

    fn new(span: &'a PackedSpan<'a>, offset: u64, bases: usize) -> Self {
        let data = if bases == 0 {
            &[][..]
        } else {
            &Self::block(span, 0)[(offset / 4) as usize..]
        };
        Self(span, 0, data, ((offset & 3) * 2) as u32, bases)
    }

    fn take(&mut self, advance: bool) -> u8 {
        if self.2.is_empty() {
            self.1 += 1;
            self.2 = Self::block(self.0, self.1);
        }
        let byte = self.2[0];
        if advance {
            self.2 = &self.2[1..];
        }
        byte
    }
}

impl Iterator for PackedWords<'_> {
    type Item = u64;

    fn next(&mut self) -> Option<u64> {
        let count = self.4.min(32);
        if count == 0 {
            return None;
        }
        self.4 -= count;
        let need = (self.3 as usize + 2 * count).div_ceil(8);
        let (low, extra) = if self.2.len() >= need.max(8) {
            let low = u64::from_le_bytes(self.2[..8].try_into().unwrap());
            let extra = if need == 9 { self.2[8] } else { 0 };
            self.2 = &self.2[8..];
            (low, extra)
        } else {
            let mut bytes = [0u8; 9];
            for slot in &mut bytes[..need.min(8)] {
                *slot = self.take(true);
            }
            if need == 9 {
                bytes[8] = self.take(count < 32);
            }
            (u64::from_le_bytes(bytes[..8].try_into().unwrap()), bytes[8])
        };
        let raw = ((u128::from(low) | (u128::from(extra) << 64)) >> self.3) as u64;
        Some(if count == 32 {
            raw
        } else {
            raw & ((1u64 << (2 * count)) - 1)
        })
    }
}

impl PackedSequence {
    /// Phase-normalized 2-bit hash of a clean packed window, independent of `.jamseq` alignment.
    /// Tries zero-copy `visit_clean_packed` first so compressed standalone entries skip ASCII
    /// unpack and CRC repack.
    pub(crate) fn packed_window_hash(&self, contig: usize, range: Range<u64>) -> Option<u64> {
        use std::hash::Hasher;
        let len = usize::try_from(range.end.checked_sub(range.start)?).ok()?;
        match self.visit_clean_packed(contig, range.clone(), |view| {
            let mut hasher = crate::fast_hasher();
            ViewWords::new(view).for_each(|word| hasher.write_u64(word));
            hasher.finish()
        }) {
            Ok(Some(hash)) => return Some(hash),
            Err(_) => return None,
            Ok(None) => {}
        }
        self.with_packed(contig, range, |offset, span| {
            let mut hasher = crate::fast_hasher();
            PackedWords::new(&span, offset, len).for_each(|word| hasher.write_u64(word));
            hasher.finish()
        })
    }

    /// Phase-normalized 2-bit equality of two clean packed windows, checking mapped CRCs if needed.
    pub(crate) fn packed_windows_equal(
        &self,
        left: (usize, Range<u64>),
        other: &Self,
        right: (usize, Range<u64>),
    ) -> Option<bool> {
        let len = left.1.end.checked_sub(left.1.start)?;
        if len != right.1.end.checked_sub(right.1.start)? {
            return Some(false);
        }
        let len = usize::try_from(len).ok()?;
        match self.visit_clean_packed(left.0, left.1.clone(), |view_a| {
            other.visit_clean_packed(right.0, right.1.clone(), |view_b| {
                if view_a.first_base_offset == view_b.first_base_offset
                    && view_a.chunks == view_b.chunks
                {
                    return true;
                }
                ViewWords::new(view_a).eq(ViewWords::new(view_b))
            })
        }) {
            Ok(Some(Ok(Some(eq)))) => return Some(eq),
            Err(_) | Ok(Some(Err(_))) => return Some(false),
            Ok(None) | Ok(Some(Ok(None))) => {}
        }
        self.with_packed(left.0, left.1, |offset_a, span_a| {
            other.with_packed(right.0, right.1.clone(), |offset_b, span_b| {
                if offset_a == offset_b && span_a == span_b {
                    return span_a.verified();
                }
                PackedWords::new(&span_a, offset_a, len)
                    .eq(PackedWords::new(&span_b, offset_b, len))
                    && span_a.verified()
                    && span_b.verified()
            })
        })
        .flatten()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::Shard;
    use crate::test_support::{random_bases, rng, test_shard};

    #[test]
    fn preload_ram_headers() {
        let directory = tempfile::tempdir().unwrap();
        let shard = test_shard(directory.path(), &[vec![vec![b'A'; 2_000]]]);
        let location = Location::File(directory.path().join("shard.jam"));
        let head = shard.head();
        let cache = directory.path().join("cache");
        let mut plan =
            Plan::choose(head, 1 << 30, 1 << 30, &[crate::index::Part::Headers]).unwrap();
        crate::index::warm(&location, head, &plan, &cache).unwrap();
        let options = ShardOptions {
            pins: Some(cache),
            ..ShardOptions::default()
        };
        for place in [Place::Ram, Place::Ssd] {
            plan.pins[0].place = place;
            let files = ShardFiles::new(&location, &options, head, Some(&plan), false).unwrap();
            files.preload_sequences().unwrap();
            assert_eq!(files.opened[0].get().is_some(), place == Place::Ram);
        }
    }

    #[test]
    fn load_plan_tiers() {
        let dir = tempfile::tempdir().unwrap();
        let mut prng = rng(42);
        let entries: Vec<Vec<Vec<u8>>> = (0..3)
            .map(|_| vec![random_bases(&mut prng, 15_000)])
            .collect();
        let _built = test_shard(dir.path(), &entries);
        let loc = Location::File(dir.path().join("shard.jam"));
        let head = loc.head().unwrap();
        let seeds_len = head.bytes;
        let sketch_len = head.manifest.sketch_part.end - head.manifest.sketch_part.start;
        let locators = head.manifest.locator_part.as_ref().unwrap();
        let loc_len = locators.end - locators.start;
        let seq_len: u64 = head.manifest.sequence_files.iter().map(|f| f.bytes).sum();
        assert!(sketch_len > 0 && loc_len > 0 && seq_len > 0);

        // Zero budget or tmpfs never copies into anonymous RAM.
        assert_eq!(LoadPlan::choose(&head, false, 0), LoadPlan::stream());
        assert_eq!(
            LoadPlan::choose(&head, true, seeds_len + seq_len + 1024),
            LoadPlan::stream()
        );

        // Full shard fits: whole .jam plus all .jamseq files load into RAM.
        let full = LoadPlan::choose(&head, false, seeds_len + seq_len);
        assert_eq!(full.seeds, SeedLoad::Whole);
        assert_eq!(full.sequences, vec![0]);
        assert_eq!(full.ram_bytes, seeds_len + seq_len);

        // Only .jam fits: whole .jam loads, .jamseq stays streaming.
        let seeds_only = LoadPlan::choose(&head, false, seeds_len);
        assert_eq!(seeds_only.seeds, SeedLoad::Whole);
        assert!(seeds_only.sequences.is_empty());
        assert_eq!(seeds_only.ram_bytes, seeds_len);

        // Only sketch fits: sketch range loads via PinnedSource, rest streams.
        let sketch_only = LoadPlan::choose(&head, false, sketch_len);
        assert_eq!(
            sketch_only.seeds,
            SeedLoad::Ranges(vec![head.manifest.sketch_part.clone()])
        );
        assert!(sketch_only.sequences.is_empty());
        assert_eq!(sketch_only.ram_bytes, sketch_len);

        // Below sketch size but above locator size: falls back to locators only.
        if loc_len < sketch_len {
            let loc_only = LoadPlan::choose(&head, false, sketch_len - 1);
            assert_eq!(loc_only.seeds, SeedLoad::Ranges(vec![locators.clone()]));
            assert!(loc_only.sequences.is_empty());
            assert_eq!(loc_only.ram_bytes, loc_len);
        }

        // Below both sketch and locator sizes: falls back cleanly to streaming.
        let smallest = sketch_len.min(loc_len);
        assert_eq!(
            LoadPlan::choose(&head, false, smallest - 1),
            LoadPlan::stream()
        );

        // Sketch-only mode skips locators and .jamseq even when full shard fits.
        let survey = LoadPlan::choose_for(&head, false, seeds_len + seq_len, true);
        assert_eq!(
            survey.seeds,
            SeedLoad::Ranges(vec![head.manifest.sketch_part.clone()])
        );
        assert!(survey.sequences.is_empty() && survey.ram_bytes == sketch_len);
        assert_eq!(
            LoadPlan::choose_for(&head, false, sketch_len - 1, true),
            LoadPlan::stream()
        );
        assert_eq!(
            LoadPlan::choose_for(&head, true, seeds_len + seq_len, true),
            LoadPlan::stream()
        );
    }

    #[test]
    fn shard_preload_parity() {
        let dir = tempfile::tempdir().unwrap();
        let mut prng = rng(77);
        let entries: Vec<Vec<Vec<u8>>> = (0..2)
            .map(|_| vec![random_bases(&mut prng, 12_000)])
            .collect();
        let _built = test_shard(dir.path(), &entries);
        let path = dir.path().join("shard.jam");
        let on_tmpfs = LocalFile::open(&path).unwrap().is_tmpfs();
        let loc = Location::File(path);
        let head = loc.head().unwrap();
        let sketch_len = head.manifest.sketch_part.end - head.manifest.sketch_part.start;
        let total_len = head.bytes + head.manifest.sequence_files[0].bytes;

        let streamed = Shard::open_with(&loc, &ShardOptions::default()).unwrap();
        assert_eq!(streamed.ram_bytes(), 0);

        let partial = Shard::open_with(
            &loc,
            &ShardOptions {
                ram_budget: sketch_len,
                ..ShardOptions::default()
            },
        )
        .unwrap();
        let full = Shard::open_with(
            &loc,
            &ShardOptions {
                ram_budget: total_len,
                ..ShardOptions::default()
            },
        )
        .unwrap();
        if !on_tmpfs {
            assert_eq!(partial.ram_bytes(), sketch_len);
            assert!(matches!(partial.load_plan().seeds, SeedLoad::Ranges(_)));
            assert_eq!(full.ram_bytes(), total_len);
            assert_eq!(full.load_plan().seeds, SeedLoad::Whole);
            assert_eq!(full.load_plan().sequences, vec![0]);
        } else {
            assert_eq!(partial.ram_bytes(), 0);
            assert_eq!(full.ram_bytes(), 0);
        }

        // Packed sequence reads return identical bases across all three load tiers.
        for shard in [streamed, partial, full] {
            let mut bases = Vec::new();
            shard
                .packed(0)
                .unwrap()
                .read_bases(100..2_000, &mut bases)
                .unwrap();
            assert_eq!(bases, entries[0][0][100..2_000]);
        }
    }

    #[test]
    fn packed_phase_matches() {
        let (dir, mut prng) = (tempfile::tempdir().unwrap(), rng(9001));
        let core = random_bases(&mut prng, 17_000);
        let pads = [0u64, 1, 2, 3, 16_366];
        let mut entries: Vec<_> = pads
            .iter()
            .map(|&pad| {
                vec![
                    [
                        random_bases(&mut prng, pad as usize),
                        core.clone(),
                        vec![b'A'; 37],
                    ]
                    .concat(),
                ]
            })
            .collect();
        let mut mutant = core;
        mutant[16_367] = if mutant[16_367] == b'A' { b'C' } else { b'A' };
        entries.push(vec![mutant]);
        let shard = test_shard(dir.path(), &entries);
        let base = shard.packed(0).unwrap();
        let hash = base.packed_window_hash(0, 0..17_000).unwrap();
        let equal =
            |seq: &PackedSequence, span| seq.packed_windows_equal((0, span), &base, (0, 0..17_000));
        for (entry, &pad) in pads.iter().enumerate().skip(1) {
            let (other, range) = (shard.packed(entry as u32).unwrap(), pad..pad + 17_000);
            assert_eq!(other.packed_window_hash(0, range.clone()), Some(hash));
            assert_eq!(equal(&other, range), Some(true));
        }
        assert_eq!(equal(&shard.packed(5).unwrap(), 0..17_000), Some(false));
        let record = shard.manifest().entries[1].sequence.as_ref().unwrap();
        let path = dir
            .path()
            .join(&shard.manifest().sequence_files[record.file].path);
        let mut slice = std::fs::read(path).unwrap()
            [record.offset as usize..record.range().end as usize]
            .to_vec();
        slice[4095] ^= 0xff;
        let bad = shard.packed(1).unwrap().with_source(Arc::new(slice));
        assert_eq!(equal(&bad, 1..17_001), Some(false));
        let damaged = (0, 1..17_001);
        assert_eq!(
            base.packed_windows_equal((0, 0..17_000), &bad, damaged.clone()),
            Some(false)
        );
        assert_eq!(
            bad.packed_windows_equal(damaged.clone(), &bad, damaged),
            Some(false)
        );
        assert_eq!(base.packed_window_hash(0, 0..17_038), None);
        assert_eq!(base.packed_window_hash(0, 17_037..u64::MAX), None);
    }

    #[test]
    fn compressed_packed_matches() {
        let (dir, mut prng) = (tempfile::tempdir().unwrap(), rng(9002));
        // Single-entry repetitive > 64 KiB plasmid guarantees standalone compressed superblocks.
        let core = b"AAAATTTTCCCCGGGG".repeat(4_500);
        let open_one = |name: &str, seq: Vec<u8>| {
            let sub = dir.path().join(name);
            std::fs::create_dir_all(&sub).unwrap();
            let _built = test_shard(&sub, &[vec![seq]]);
            let options = ShardOptions {
                tables: Some(Arc::new(ContigTables::joint(128 << 20))),
                ..ShardOptions::default()
            };
            Shard::open_with(&Location::File(sub.join("shard.jam")), &options).unwrap()
        };
        let base_shard = open_one("base", core.clone());
        let base = base_shard.packed(0).unwrap();
        assert!(base.is_compressed());
        let len = core.len() as u64;
        let hash = base.packed_window_hash(0, 0..len).unwrap();
        for pad in [1u64, 2, 3] {
            let mut shifted = random_bases(&mut prng, pad as usize);
            shifted.extend_from_slice(&core);
            shifted.extend_from_slice(&[b'C'; 41]);
            let other_shard = open_one(&format!("pad{pad}"), shifted);
            let other = other_shard.packed(0).unwrap();
            assert!(other.is_compressed());
            assert_eq!(other.packed_window_hash(0, pad..pad + len), Some(hash));
            assert_eq!(
                other.packed_windows_equal((0, pad..pad + len), &base, (0, 0..len)),
                Some(true)
            );
        }
        let mut mutant = core;
        mutant[69_500] = if mutant[69_500] == b'A' { b'G' } else { b'A' };
        let diff_shard = open_one("diff", mutant);
        let diff = diff_shard.packed(0).unwrap();
        assert!(diff.is_compressed());
        assert_eq!(
            diff.packed_windows_equal((0, 0..len), &base, (0, 0..len)),
            Some(false)
        );
    }
}
