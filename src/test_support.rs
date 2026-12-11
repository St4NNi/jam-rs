//! Test data shared by all tests: seeded random bases and bytes, mutated copies, test shards, and
//! a small HTTP server on a local port that plays an S3 store.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use crate::align::{Alignment, Interval, Strand, parse_cigar};
use crate::decide::{Fragment, QueryCoverage};
use crate::index::{BuildOptions, EntryInput, Parameters, Shard, build_shard};
use crate::loss::MissModel;
use crate::search::{EntryEvent, SearchConfig, SearchControl, SearchSummary, Searcher};
use crate::seeds::SeedScheme;
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::sync_channel;
use std::sync::{Arc, Mutex, OnceLock};
use tokio::runtime::{Handle, Runtime};

/// The allocator of the tests: the system allocator, which also follows the bytes that the
/// current thread allocates and frees inside `allocation_peak`.
struct Counting;

thread_local! {
    /// The bytes held now and at most since `allocation_peak` began, on this thread.
    static COUNTED: std::cell::Cell<Option<(isize, isize)>> = const { std::cell::Cell::new(None) };
}

fn counted(bytes: isize) {
    let _ = COUNTED.try_with(|cell| {
        if let Some((held, peak)) = cell.get() {
            cell.set(Some((held + bytes, peak.max(held + bytes))));
        }
    });
}

// SAFETY: every call goes to the system allocator unchanged; the counting touches no memory.
unsafe impl std::alloc::GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: std::alloc::Layout) -> *mut u8 {
        // SAFETY: the caller's contract for `alloc` is passed on.
        let pointer = unsafe { std::alloc::System.alloc(layout) };
        if !pointer.is_null() {
            counted(layout.size() as isize);
        }
        pointer
    }

    unsafe fn alloc_zeroed(&self, layout: std::alloc::Layout) -> *mut u8 {
        // SAFETY: the caller's contract for `alloc_zeroed` is passed on.
        let pointer = unsafe { std::alloc::System.alloc_zeroed(layout) };
        if !pointer.is_null() {
            counted(layout.size() as isize);
        }
        pointer
    }

    unsafe fn dealloc(&self, pointer: *mut u8, layout: std::alloc::Layout) {
        // SAFETY: the caller's contract for `dealloc` is passed on.
        unsafe { std::alloc::System.dealloc(pointer, layout) };
        counted(-(layout.size() as isize));
    }

    unsafe fn realloc(&self, pointer: *mut u8, layout: std::alloc::Layout, size: usize) -> *mut u8 {
        // SAFETY: the caller's contract for `realloc` is passed on.
        let moved = unsafe { std::alloc::System.realloc(pointer, layout, size) };
        if !moved.is_null() {
            counted(size as isize - layout.size() as isize);
        }
        moved
    }
}

#[global_allocator]
static COUNTING: Counting = Counting;

/// Runs `work` and returns the most bytes it held at once on this thread beyond what it
/// started with (memory freed before it allocates more lowers the count).
pub fn allocation_peak(work: impl FnOnce()) -> isize {
    COUNTED.with(|cell| cell.set(Some((0, 0))));
    work();
    COUNTED.with(|cell| cell.take()).map_or(0, |(_, peak)| peak)
}

/// A random generator that gives the same values for the same seed on every run.
pub fn rng(seed: u64) -> StdRng {
    StdRng::seed_from_u64(seed)
}

/// `length` random bases, each of `A`, `C`, `G` and `T` with the same chance.
pub fn random_bases(rng: &mut StdRng, length: usize) -> Vec<u8> {
    (0..length)
        .map(|_| b"ACGT"[rng.random_range(0..4)])
        .collect()
}

/// `length` random bytes.
pub fn random_bytes(rng: &mut StdRng, length: usize) -> Vec<u8> {
    let mut bytes = vec![0; length];
    rng.fill(&mut bytes[..]);
    bytes
}

/// The handle of one tokio runtime shared by all tests.
pub fn runtime() -> Handle {
    static RUNTIME: OnceLock<Runtime> = OnceLock::new();
    RUNTIME
        .get_or_init(|| {
            // As many blocking threads as the command line may use for requests in flight.
            let mut builder = tokio::runtime::Builder::new_multi_thread();
            builder.enable_all().max_blocking_threads(4096 + 256);
            builder.build().unwrap()
        })
        .handle()
        .clone()
}

/// A copy of `bases` in which each base becomes another base with chance `1 - identity`.
pub fn with_substitutions(rng: &mut StdRng, bases: &[u8], identity: f64) -> Vec<u8> {
    bases
        .iter()
        .map(|&base| {
            if rng.random::<f64>() < identity {
                return base;
            }
            let others: Vec<u8> = b"ACGT"
                .iter()
                .copied()
                .filter(|&other| other != base)
                .collect();
            others[rng.random_range(0..others.len())]
        })
        .collect()
}

/// The FASTA text of the contigs of entry `entry`, named `entry{entry}_contig{index}`.
pub fn fasta_text(entry: usize, contigs: &[Vec<u8>]) -> Vec<u8> {
    let mut text = Vec::new();
    for (index, bases) in contigs.iter().enumerate() {
        text.extend_from_slice(format!(">entry{entry}_contig{index} description\n").as_bytes());
        for line in bases.chunks(70) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    text
}

/// Writes each entry (a list of contigs) to `directory/entry{index}.fa` and returns the inputs,
/// named `entry{index}`.
pub fn write_entries(directory: &Path, entries: &[Vec<Vec<u8>>]) -> Vec<EntryInput> {
    let inputs = entries.iter().enumerate().map(|(index, contigs)| {
        let path = directory.join(format!("entry{index}.fa"));
        std::fs::write(&path, fasta_text(index, contigs)).unwrap();
        EntryInput::from_path(path)
    });
    inputs.collect()
}

/// The parameters of the test shards: k 21, w 20 and bins of 256 bases, so short queries have
/// enough seeds.
pub fn parameters() -> Parameters {
    Parameters {
        scheme: SeedScheme {
            k: 21,
            w: 20,
            ..SeedScheme::default()
        },
        bin_bits: 8,
        ..Parameters::default()
    }
}

/// The build options of the test shards, with `parameters`.
pub fn build_options(directory: &Path, threads: usize) -> BuildOptions {
    BuildOptions {
        parameters: parameters(),
        bucket_bits: None,
        threads,
        temporary_directory: directory.to_path_buf(),
        singleton: false,
        sketch_only: false,
        chunks: 1,
    }
}

/// Builds and opens the index `directory/shard.jam` of `entries`, each a list of contigs, with
/// its sequence file `shard.jamseq`.
pub fn test_shard(directory: &Path, entries: &[Vec<Vec<u8>>]) -> Shard {
    shard_with_scheme(directory, entries, parameters().scheme)
}

/// As `test_shard`, with w 25 at least k, so seeds outside the gated main tier go to the
/// overflow tier.
pub fn gated_shard(directory: &Path, entries: &[Vec<Vec<u8>>]) -> Shard {
    let scheme = SeedScheme {
        w: 25,
        ..parameters().scheme
    };
    shard_with_scheme(directory, entries, scheme)
}

/// As `test_shard`, with the seed scheme `scheme`.
pub fn shard_with_scheme(directory: &Path, entries: &[Vec<Vec<u8>>], scheme: SeedScheme) -> Shard {
    let inputs = write_entries(directory, entries);
    let output = directory.join("shard.jam");
    let mut options = build_options(directory, 2);
    options.parameters.scheme = scheme;
    build_shard(&inputs, &output, &options).unwrap();
    Shard::open(&output).unwrap()
}

/// A copy of `bases` with exactly `1 - identity` of its bases changed, at random places.
pub fn diverged(rng: &mut StdRng, bases: &[u8], identity: f64) -> Vec<u8> {
    let mut copy = bases.to_vec();
    let changes = ((1.0 - identity) * bases.len() as f64).round() as usize;
    let mut places: Vec<usize> = (0..bases.len()).collect();
    for index in 0..changes {
        places.swap(index, rng.random_range(index..bases.len()));
        let at = places[index];
        let others: Vec<u8> = b"ACGT".iter().copied().filter(|&b| b != copy[at]).collect();
        copy[at] = others[rng.random_range(0..others.len())];
    }
    copy
}

/// The miss model of the test shards, for seeds hit exactly.
pub fn miss_model() -> &'static MissModel {
    static MODEL: OnceLock<MissModel> = OnceLock::new();
    MODEL.get_or_init(|| MissModel::new(parameters().scheme, 0).unwrap())
}

/// A search control without a deadline whose stop flag is never set.
pub fn no_stop() -> SearchControl<'static> {
    static NEVER: AtomicBool = AtomicBool::new(false);
    SearchControl {
        deadline: None,
        stop: &NEVER,
    }
}

/// 90% query coverage at 95% identity, on `threads` threads.
pub fn search_config(threads: usize) -> SearchConfig {
    let mut config = SearchConfig {
        threads,
        ..SearchConfig::default()
    };
    config.rule.min_identity = 0.95;
    config.rule.min_fragment_identity = 0.0;
    config.rule.min_query_coverage = QueryCoverage::Share {
        numerator: 9,
        decimal_places: 1,
    };
    config
}

/// Runs a search and returns the summary and the events of each entry, in order. With
/// `stop_early` the stop flag is set at the first event.
pub fn search_events(
    shard: &Shard,
    query: &[u8],
    circular: bool,
    config: &SearchConfig,
    stop_early: bool,
) -> (SearchSummary, BTreeMap<u32, Vec<EntryEvent>>) {
    let searcher = Searcher::new(shard).unwrap();
    search_with(&searcher, query, circular, config, stop_early)
}

/// The same with `searcher`.
pub fn search_with(
    searcher: &Searcher<'_>,
    query: &[u8],
    circular: bool,
    config: &SearchConfig,
    stop_early: bool,
) -> (SearchSummary, BTreeMap<u32, Vec<EntryEvent>>) {
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    // Without a buffer each event is handed over only when it is read, so a stop set at the first
    // event is seen before stage 2 starts.
    let (sender, receiver) = sync_channel(if stop_early { 0 } else { 16 });
    let mut events = BTreeMap::<u32, Vec<EntryEvent>>::new();
    let summary = std::thread::scope(|scope| {
        let search = scope.spawn(|| {
            let summary = searcher.search(query, circular, config, control, &sender);
            drop(sender);
            summary
        });
        for event in receiver {
            if stop_early {
                stop.store(true, Ordering::Relaxed);
            }
            events.entry(event.entry()).or_default().push(event);
        }
        search.join().unwrap().unwrap()
    });
    (summary, events)
}

/// The summary of a search without its times, as text to compare.
pub fn without_times(mut summary: SearchSummary) -> String {
    summary.sketch.seconds = 0.0;
    summary.locate.seconds = 0.0;
    summary.align.seconds = 0.0;
    summary.times = Default::default();
    format!("{summary:?}")
}

/// A forward alignment with `cigar` of the query bases `query` and the contig bases `contig`,
/// scored 1.
pub fn alignment(cigar: &str, query: (u64, u64), contig: (u64, u64)) -> Alignment {
    Alignment {
        score: 1,
        strand: Strand::Forward,
        query_interval: Interval::new(query.0, query.1).unwrap(),
        contig_interval: Interval::new(contig.0, contig.1).unwrap(),
        runs: parse_cigar(cigar).unwrap(),
    }
}

/// A forward fragment with `cigar`, scored 2 per match and -3 or -1 per other column, from
/// position 0 of the query and of the contig.
pub fn fragment(contig_index: u32, segments: &[(u64, u64)], cigar: &str) -> Fragment {
    let mut alignment = alignment(cigar, (0, 0), (0, 0));
    let counts = alignment.counts();
    alignment.score = 2 * counts.matches as i32
        - (3 * counts.substitutions + counts.insertions + counts.deletions) as i32;
    alignment.query_interval = Interval::new(0, counts.query_bases()).unwrap();
    alignment.contig_interval = Interval::new(0, counts.contig_bases()).unwrap();
    let segments = segments.iter();
    let segments = segments.map(|&(start, end)| Interval::new(start, end).unwrap());
    Fragment::new(contig_index, segments.collect(), alignment)
}

/// A request as the server saw it.
pub struct Request {
    pub method: String,
    pub path: String,
    pub headers: HashMap<String, String>,
    pub body: Vec<u8>,
}

impl Request {
    /// The first and last byte of the requested range, or `None` for the whole object.
    pub fn range(&self) -> Option<(usize, usize)> {
        let value = self.headers.get("range")?.strip_prefix("bytes=").unwrap();
        let (start, last) = value.split_once('-').unwrap();
        Some((start.parse().unwrap(), last.parse().unwrap()))
    }
}

/// An answer: status, headers, the length it declares and the body.
pub struct Reply {
    pub status: u16,
    pub headers: Vec<(String, String)>,
    pub declared: usize,
    pub body: Vec<u8>,
}

impl Reply {
    /// An answer with `status` and no body.
    pub fn status(status: u16) -> Self {
        let headers = Vec::new();
        let body = Vec::new();
        Self {
            status,
            headers,
            declared: 0,
            body,
        }
    }

    /// An answer with status 200 and `text` as its body.
    pub fn text(text: String) -> Self {
        let body = text.into_bytes();
        let (headers, declared) = (Vec::new(), body.len());
        Self {
            status: 200,
            headers,
            declared,
            body,
        }
    }

    /// The answer of a store that holds `data`: the requested range, or all of it, with the
    /// ETag of `data`; a GET whose If-Match names another ETag gets 412. HEAD is refused with
    /// 403, as some stores do.
    pub fn object(data: &[u8], request: &Request) -> Self {
        Self::object_tagged(data, request, etag_of(data))
    }

    /// Like [`Reply::object`], with the ETag `etag` for the object.
    pub fn object_tagged(data: &[u8], request: &Request, etag: String) -> Self {
        if request.method != "GET" {
            return Self::status(403);
        }
        if request
            .headers
            .get("if-match")
            .is_some_and(|wanted| *wanted != etag)
        {
            return Self::status(412);
        }
        let (status, body, mut headers) = match request.range() {
            None => (200, data.to_vec(), Vec::new()),
            Some((start, last)) => {
                let range = format!("bytes {start}-{last}/{}", data.len());
                let headers = vec![("Content-Range".into(), range)];
                (206, data[start..=last].to_vec(), headers)
            }
        };
        headers.push(("ETag".into(), etag));
        Self {
            status,
            headers,
            declared: body.len(),
            body,
        }
    }
}

/// The ETag that the test store gives `data`: a quoted digest of its bytes. (A CRC would not
/// do: files that end each block with its CRC-32 all have the same one.)
pub fn etag_of(data: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    format!("\"{}\"", hex::encode(&Sha256::digest(data)[..8]))
}

/// A store whose bucket `bucket` holds the files under `root`, keyed by their relative paths,
/// and the list of the keys it was asked for.
pub fn serve_directory(root: &Path) -> (Server, Arc<Mutex<Vec<String>>>) {
    let root = root.to_path_buf();
    let asked = Arc::new(Mutex::new(Vec::new()));
    let log = Arc::clone(&asked);
    let server = serve(move |_, request| {
        let key = request.path.strip_prefix("/bucket/").unwrap_or_default();
        log.lock().unwrap().push(key.to_string());
        match std::fs::read(root.join(key)) {
            Ok(data) => Reply::object(&data, request),
            Err(_) => Reply::status(404),
        }
    });
    (server, asked)
}

/// A request a store saw: its method, the key, and the If-Match it sent.
#[derive(Clone, Debug)]
pub struct Seen {
    pub method: String,
    pub key: String,
    pub if_match: Option<String>,
}

/// Like [`serve_directory`], but the list holds every request with its method and If-Match.
pub fn serve_seen(root: &Path) -> (Server, Arc<Mutex<Vec<Seen>>>) {
    let root = root.to_path_buf();
    let seen = Arc::new(Mutex::new(Vec::new()));
    let log = Arc::clone(&seen);
    let server = serve(move |_, request| {
        let key = request.path.strip_prefix("/bucket/").unwrap_or_default();
        log.lock().unwrap().push(Seen {
            method: request.method.clone(),
            key: key.to_string(),
            if_match: request.headers.get("if-match").cloned(),
        });
        match std::fs::read(root.join(key)) {
            Ok(data) => Reply::object(&data, request),
            Err(_) => Reply::status(404),
        }
    });
    (server, seen)
}

/// Like [`serve_seen`], and PUT and multipart uploads write files below `root`. The answer to an
/// upload names the ETag that later reads get.
pub fn serve_store(root: &Path) -> (Server, Arc<Mutex<Vec<Seen>>>) {
    let root = root.to_path_buf();
    let seen = Arc::new(Mutex::new(Vec::new()));
    let log = Arc::clone(&seen);
    let parts: Mutex<HashMap<(String, u32), Vec<u8>>> = Mutex::default();
    let server = serve(move |index, request| {
        let (path, query) = request.path.split_once('?').unwrap_or((&request.path, ""));
        let key = path
            .strip_prefix("/bucket/")
            .unwrap_or_default()
            .to_string();
        log.lock().unwrap().push(Seen {
            method: request.method.clone(),
            key: key.clone(),
            if_match: request.headers.get("if-match").cloned(),
        });
        let file = root.join(&key);
        let value = |name: &str| {
            let mut pairs = query.split('&');
            pairs.find_map(|pair| pair.strip_prefix(name)?.strip_prefix('='))
        };
        let write = |data: &[u8]| {
            std::fs::create_dir_all(file.parent().unwrap()).unwrap();
            std::fs::write(&file, data).unwrap();
        };
        match (request.method.as_str(), value("partNumber")) {
            ("GET", _) => match std::fs::read(&file) {
                Ok(data) => Reply::object(&data, request),
                Err(_) => Reply::status(404),
            },
            ("POST", _) if query.starts_with("uploads") => Reply::text(format!(
                "<InitiateMultipartUploadResult><Bucket>bucket</Bucket><Key>{key}</Key>\
                 <UploadId>u{index}</UploadId></InitiateMultipartUploadResult>"
            )),
            ("PUT", Some(number)) => {
                let number: u32 = number.parse().unwrap();
                parts
                    .lock()
                    .unwrap()
                    .insert((key, number), request.body.clone());
                let mut reply = Reply::status(200);
                reply
                    .headers
                    .push(("ETag".into(), format!("\"p{number}\"")));
                reply
            }
            ("POST", _) => {
                let mut parts = parts.lock().unwrap();
                let mut numbers: Vec<u32> = (parts.keys())
                    .filter(|(of, _)| *of == key)
                    .map(|(_, number)| *number)
                    .collect();
                numbers.sort_unstable();
                let data: Vec<u8> = (numbers.iter())
                    .flat_map(|n| parts.remove(&(key.clone(), *n)).unwrap())
                    .collect();
                write(&data);
                let etag = etag_of(&data).replace('"', "&quot;");
                let result = "CompleteMultipartUploadResult";
                Reply::text(format!("<{result}><ETag>{etag}</ETag></{result}>"))
            }
            ("PUT", None) => {
                write(&request.body);
                let mut reply = Reply::status(200);
                reply.headers.push(("ETag".into(), etag_of(&request.body)));
                reply
            }
            ("DELETE", _) if query.contains("uploadId=") => {
                parts.lock().unwrap().retain(|(of, _), _| *of != key);
                Reply::status(204)
            }
            _ => Reply::status(403),
        }
    });
    (server, seen)
}

/// A server that answers each request with `handler(index, request)`, where `index` counts
/// requests from 0. It stops when dropped.
pub struct Server {
    pub address: String,
    pub requests: Arc<AtomicUsize>,
    stop: Arc<AtomicBool>,
}

impl Drop for Server {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::SeqCst);
        // One more connection wakes the accepting thread, which then sees the stop flag.
        let _ = std::net::TcpStream::connect(self.address.trim_start_matches("http://"));
    }
}

/// Starts a server on a free local port.
pub fn serve(handler: impl Fn(usize, &Request) -> Reply + Send + Sync + 'static) -> Server {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    // Hundreds of requests may connect at once; the default queue of 128 would make some wait
    // a second for the retry of their connection.
    // SAFETY: listen only changes the queue length of this socket, which is already listening.
    unsafe { libc::listen(std::os::fd::AsRawFd::as_raw_fd(&listener), 4096) };
    let server = Server {
        address: format!("http://{}", listener.local_addr().unwrap()),
        requests: Arc::new(AtomicUsize::new(0)),
        stop: Arc::new(AtomicBool::new(false)),
    };
    let (requests, stop) = (Arc::clone(&server.requests), Arc::clone(&server.stop));
    let handler = Arc::new(handler);
    std::thread::spawn(move || {
        for stream in listener.incoming() {
            if stop.load(Ordering::SeqCst) {
                break;
            }
            let Ok(stream) = stream else {
                continue;
            };
            let index = requests.fetch_add(1, Ordering::SeqCst);
            let handler = Arc::clone(&handler);
            std::thread::spawn(move || answer(stream, index, &*handler));
        }
    });
    server
}

fn answer(
    mut stream: std::net::TcpStream,
    index: usize,
    handler: &dyn Fn(usize, &Request) -> Reply,
) {
    let mut reader = BufReader::new(stream.try_clone().unwrap());
    let mut first = String::new();
    reader.read_line(&mut first).unwrap();
    let mut parts = first.split_whitespace();
    let method = parts.next().unwrap().to_string();
    let path = parts.next().unwrap().to_string();
    let mut headers = HashMap::new();
    loop {
        let mut line = String::new();
        reader.read_line(&mut line).unwrap();
        let Some((name, value)) = line.trim_end().split_once(':') else {
            break;
        };
        headers.insert(name.to_ascii_lowercase(), value.trim().to_string());
    }
    let length = headers
        .get("content-length")
        .map_or(0, |n| n.parse().unwrap());
    let mut body = vec![0; length];
    std::io::Read::read_exact(&mut reader, &mut body).unwrap();
    let request = Request {
        method,
        path,
        headers,
        body,
    };
    let reply = handler(index, &request);
    let mut head = format!(
        "HTTP/1.1 {} reply\r\nContent-Length: {}\r\nConnection: close\r\n",
        reply.status, reply.declared
    );
    for (name, value) in &reply.headers {
        head.push_str(&format!("{name}: {value}\r\n"));
    }
    // The client may give up and close the connection, so write errors are fine.
    let _ = stream.write_all(format!("{head}\r\n").as_bytes());
    let _ = stream.write_all(&reply.body);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seeds_repeat_bases() {
        assert_eq!(random_bases(&mut rng(7), 50), random_bases(&mut rng(7), 50));
        assert_ne!(random_bases(&mut rng(7), 50), random_bases(&mut rng(8), 50));
    }

    #[test]
    fn substitutions_follow_identity() {
        let mut rng = rng(1);
        let bases = random_bases(&mut rng, 100_000);
        let copy = with_substitutions(&mut rng, &bases, 0.9);
        let same = bases.iter().zip(&copy).filter(|(a, b)| a == b).count();
        assert!((89_000..91_000).contains(&same), "{same}");
        assert_eq!(with_substitutions(&mut rng, &bases, 1.0), bases);
    }

    #[test]
    fn diverged_changes_exactly() {
        let mut rng = rng(2);
        let bases = random_bases(&mut rng, 1_000);
        let copy = diverged(&mut rng, &bases, 0.95);
        assert_eq!(bases.iter().zip(&copy).filter(|(a, b)| a != b).count(), 50);
    }
}
