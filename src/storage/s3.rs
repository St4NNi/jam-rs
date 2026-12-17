//! Objects on S3 and compatible stores, read with exact byte ranges through Apache OpenDAL over
//! pooled HTTP/1.1 connections and written via streaming multipart uploads.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::counts::{GETS, GetCounts};
use super::etags::{EtagBook, Latch, Start, Tag, changed_error, version_of};
use super::kept::KeptRanges;
use super::{ReadAt, ReadCost, StorageError, checked_end, lock};
use crate::RandomMap;
use base64::Engine as _;
use futures_util::{StreamExt, TryStreamExt, future::BoxFuture, stream};
use md5::{Digest as _, Md5};
use opendal::layers::{ConcurrentLimitLayer, RetryEvent, RetryLayer, TimeoutLayer};
use opendal::services::S3;
use opendal::{Buffer, HttpBody, HttpTransport, HttpTransporter, Operator};
use opendal_http_transport_reqwest::ReqwestTransport;
use rayon::prelude::*;
use reqsign_aws_v4::{DefaultCredentialProvider, RequestSigner as AwsV4Signer};
use reqsign_core::{Context as SignContext, OsEnv, ProvideCredentialChain, Signer};
use reqsign_file_read_tokio::TokioFileRead;
use serde::{Deserialize, Serialize};
use std::cell::Cell;
use std::io;
use std::ops::Range;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, OnceLock};
use std::task::Poll;
use std::time::Duration;
use tokio::runtime::Handle;
use tokio::task::JoinSet;
use tokio_util::bytes::Bytes;

/// Limits on requests to the store.
#[derive(Clone, Copy, Debug)]
pub struct S3Limits {
    /// The longest one request may take, from its start to its last byte.
    pub request_timeout: Duration,
    /// Tries of one request, the first included. A read fails after the last one.
    pub tries: u32,
    /// The wait after the first failed try; it triples after each further one.
    pub backoff: Duration,
    /// Requests in flight at once, over all objects of one config. S3 serves many in parallel
    /// best; some stores fail range reads when 128 run in parallel, so callers can set this
    /// lower.
    pub max_in_flight: usize,
}

impl Default for S3Limits {
    fn default() -> Self {
        Self {
            request_timeout: Duration::from_secs(60),
            tries: 7,
            backoff: Duration::from_millis(200),
            max_in_flight: 256,
        }
    }
}

/// The place of the store and the limits of its requests. Credentials come from the
/// environment or the AWS profile files. All objects of one config share its request limit.
#[derive(Clone)]
pub struct S3Config {
    region: String,
    endpoint: Option<String>,
    path_style: bool,
    limits: S3Limits,
    in_flight: ConcurrentLimitLayer,
    gets: Arc<GetCounts>,
    runtime: Handle,
    /// Shared HTTP/1.1 client used by OpenDAL operators so range reads use multiple pooled
    /// connections instead of multiplexing over one HTTP/2 socket.
    http: reqwest::Client,
    /// Dedicated HTTP/1.1 client for streaming multipart uploads without a short `read_timeout`.
    upload_http: reqwest::Client,
    /// Concurrent `UploadPart` tasks allowed per streaming multipart upload.
    upload_concurrency: usize,
    /// One operator per bucket, built at the first open.
    operators: Arc<Mutex<RandomMap<String, Operator>>>,
    /// The ETags of the objects read so far.
    etags: Arc<EtagBook>,
    /// Ranges of index heads kept in the cache directory, once one is given.
    kept: Arc<OnceLock<KeptRanges>>,
    /// Sends requests without signing them (tests against a local store).
    #[cfg(test)]
    unsigned: bool,
}

impl S3Config {
    /// A config for `region`. With an `endpoint` (for example `https://s3.example.org`) the store
    /// is not AWS; `path_style` puts the bucket in the path. Reads wait on `runtime`.
    pub fn new(
        region: &str,
        endpoint: Option<&str>,
        path_style: bool,
        limits: S3Limits,
        runtime: Handle,
    ) -> Result<Self, StorageError> {
        Self::new_with_slots(
            region,
            endpoint,
            path_style,
            limits,
            STREAMING_UPLOAD_CONCURRENCY,
            runtime,
        )
    }

    fn new_with_slots(
        region: &str,
        endpoint: Option<&str>,
        path_style: bool,
        limits: S3Limits,
        upload_slots: usize,
        runtime: Handle,
    ) -> Result<Self, StorageError> {
        if region.is_empty() {
            return Err(StorageError::Config("the region is empty".into()));
        }
        if limits.tries == 0 {
            return Err(StorageError::Config("at least one try is needed".into()));
        }
        if upload_slots == 0 {
            return Err(StorageError::Config(
                "upload concurrency must be at least 1".into(),
            ));
        }
        if let Some(endpoint) = endpoint
            && !["http://", "https://"]
                .iter()
                .any(|scheme| endpoint.len() > scheme.len() && endpoint.starts_with(scheme))
        {
            return Err(StorageError::Config(format!(
                "{endpoint:?} is not an http or https endpoint"
            )));
        }
        opendal::install_default();
        let upload_concurrency = upload_slots
            .min(MAX_UPLOAD_CONCURRENCY)
            .min(limits.max_in_flight.max(1));
        let connect_timeout = limits.request_timeout.min(Duration::from_secs(30));
        let http = reqwest::Client::builder()
            .http1_only()
            .connect_timeout(connect_timeout)
            .tcp_keepalive(Duration::from_secs(30))
            .read_timeout(limits.request_timeout)
            .pool_idle_timeout(Duration::from_secs(90))
            .pool_max_idle_per_host(limits.max_in_flight.max(1))
            .build()
            .map_err(|error| StorageError::Config(error.to_string()))?;
        let upload_http = build_upload_client(upload_concurrency)?;
        Ok(Self {
            region: region.to_string(),
            endpoint: endpoint.map(str::to_string),
            path_style,
            limits,
            in_flight: ConcurrentLimitLayer::new(limits.max_in_flight.max(1)),
            gets: Arc::clone(&GETS),
            runtime,
            http,
            upload_http,
            upload_concurrency,
            operators: Arc::default(),
            etags: Arc::default(),
            kept: Arc::default(),
            #[cfg(test)]
            unsigned: false,
        })
    }

    /// Overrides the concurrent `UploadPart` cap for streaming multipart uploads (`1..=64`).
    #[cfg(test)]
    pub(crate) fn with_upload_slots(mut self, slots: usize) -> Result<Self, StorageError> {
        if slots == 0 {
            return Err(StorageError::Config(
                "upload concurrency must be at least 1".into(),
            ));
        }
        let upload_concurrency = slots
            .min(MAX_UPLOAD_CONCURRENCY)
            .min(self.limits.max_in_flight.max(1));
        self.upload_http = build_upload_client(upload_concurrency)?;
        self.upload_concurrency = upload_concurrency;
        Ok(self)
    }

    /// Reads `AWS_REGION` (default `us-east-1`), `AWS_ENDPOINT_URL`, and optional
    /// `JAM_S3_UPLOAD_CONCURRENCY` (`1..=64`, default `4`).
    pub fn from_environment(limits: S3Limits, runtime: Handle) -> Result<Self, StorageError> {
        let variable = |name| std::env::var(name).ok().filter(|value| !value.is_empty());
        let region = variable("AWS_REGION").unwrap_or_else(|| "us-east-1".into());
        let endpoint = variable("AWS_ENDPOINT_URL");
        let upload_slots = parse_upload_slots(variable(UPLOAD_CONCURRENCY_ENV).as_deref())?;
        Self::new_with_slots(
            &region,
            endpoint.as_deref(),
            endpoint.is_some(),
            limits,
            upload_slots,
            runtime,
        )
    }

    pub(crate) fn request_limit(&self) -> usize {
        self.limits.max_in_flight.max(1)
    }

    /// The tokio runtime handle backing S3 requests on this config.
    pub(crate) fn runtime(&self) -> &Handle {
        &self.runtime
    }

    /// Keeps the ETags of the objects in `directory` as well, so a later run knows which version
    /// its cached blocks belong to, and the manifests of index files under their ETags. Call it
    /// before the first read.
    pub fn keep_etags(&self, directory: &Path) -> Result<(), StorageError> {
        let failed = |source| StorageError::File {
            path: directory.to_path_buf(),
            source,
        };
        self.etags.keep(directory).map_err(failed)?;
        if self.kept.get().is_none() {
            let origin = self.endpoint.as_deref().unwrap_or(&self.region);
            let _ = self
                .kept
                .set(KeptRanges::open(directory, origin).map_err(failed)?);
        }
        Ok(())
    }

    /// Forgets the ETag of the object `s3://bucket/key`. It is learned again at the next read.
    pub fn forget_etag(&self, location: &str) {
        self.etags.forget(location);
    }

    /// How often an object was found replaced while it was read.
    pub fn changes(&self) -> u64 {
        self.etags.changes()
    }

    /// Uploads a small byte buffer as `s3://bucket/key` in a single request and returns its ETag.
    pub fn put_bytes(&self, location: &str, bytes: Vec<u8>) -> Result<String, StorageError> {
        let (bucket, key) = split_location(location)?;
        let operator = self.operator(bucket)?;
        let failed = |source: io::Error| StorageError::Upload {
            location: location.to_string(),
            source,
        };
        let meta = self
            .runtime
            .block_on(operator.write(key, bytes))
            .map_err(|e| failed(e.into()))?;
        let etag = meta
            .etag()
            .ok_or_else(|| failed(invalid("the store sent no ETag")))?;
        self.etags.forget(location);
        let _ = self.etags.settle(location, etag);
        Ok(etag.to_string())
    }

    /// Uploads all bytes of `source` as the object `s3://bucket/key`, in parts that go up several
    /// at once, and returns the ETag of the new object from the store's answer. It becomes the
    /// known ETag, so later reads are bound to this version from their first one.
    pub fn upload(&self, location: &str, source: &dyn ReadAt) -> Result<String, StorageError> {
        let (bucket, key) = split_location(location)?;
        let operator = self.operator(bucket)?;
        let failed = |source: io::Error| StorageError::Upload {
            location: location.to_string(),
            source,
        };
        let size = source.size();
        // S3 takes at most 10,000 parts of one object.
        let part = PART_BYTES.max(size.div_ceil(9_999).next_multiple_of(1 << 20));
        let write = operator
            .writer_with(key)
            .concurrent(UPLOAD_PARTS)
            .chunk(part as usize);
        let writer = self.runtime.block_on(async { write.await });
        let mut writer = writer.map_err(|e| failed(e.into()))?;
        let starts: Vec<u64> = (0..size).step_by(part as usize).collect();
        // Each round reads the parts it uploads at once, then hands them over in order.
        for round in starts.chunks(UPLOAD_PARTS) {
            let parts = (round.par_iter())
                .map(|&start| {
                    let mut buffer = vec![0u8; (size - start).min(part) as usize];
                    source.read_exact_at(start, &mut buffer).map(|()| buffer)
                })
                .collect::<io::Result<Vec<_>>>()
                .map_err(failed)?;
            for buffer in parts {
                let written = self.runtime.block_on(writer.write(buffer));
                written.map_err(|e| failed(e.into()))?;
            }
        }
        let meta = (self.runtime.block_on(writer.close())).map_err(|e| failed(e.into()))?;
        let etag = (meta.etag()).ok_or_else(|| failed(invalid("the store sent no ETag")))?;
        self.etags.forget(location);
        let _ = self.etags.settle(location, etag);
        Ok(etag.to_string())
    }

    /// Starts a streaming multipart upload to `s3://bucket/key` that buffers only Part 1 (default
    /// `64 MiB`) in RAM so the caller can patch the object header at offset 0 once all body bytes
    /// have streamed to S3 in Parts `2..N`.
    pub fn start_multipart_upload(
        &self,
        location: &str,
    ) -> Result<S3MultipartUpload, StorageError> {
        self.start_multipart_upload_with_part_bytes(location, STREAMING_PART_BYTES)
    }

    /// Like [`S3Config::start_multipart_upload`], with an explicit part size (minimum 5 MiB on
    /// real S3; smaller values are accepted for local mock-store tests).
    pub fn start_multipart_upload_with_part_bytes(
        &self,
        location: &str,
        part_bytes: usize,
    ) -> Result<S3MultipartUpload, StorageError> {
        let (bucket, key) = split_location(location)?;
        let object_url = self.object_url(bucket, key)?;
        let part_bytes = part_bytes.max(1);
        let signer = self.make_signer();
        Ok(S3MultipartUpload {
            config: self.clone(),
            location: location.to_string(),
            object_url,
            signer,
            part_bytes,
            concurrency: self.upload_concurrency,
            part1: Vec::new(),
            part1_sealed: false,
            current: Vec::new(),
            upload_id: None,
            next_part: 2,
            completed: Vec::new(),
            tasks: JoinSet::new(),
            #[cfg(test)]
            unsigned: self.unsigned,
        })
    }

    /// The same config, sending requests without signatures.
    #[cfg(test)]
    pub(crate) fn unsigned(mut self) -> Self {
        self.unsigned = true;
        self
    }

    fn object_url(&self, bucket: &str, key: &str) -> Result<String, StorageError> {
        let encoded_key = percent_encode_path(key);
        match (&self.endpoint, self.path_style) {
            (Some(endpoint), true) => {
                let base = endpoint.trim_end_matches('/');
                Ok(format!("{base}/{bucket}/{encoded_key}"))
            }
            (Some(endpoint), false) => {
                let base = endpoint.trim_end_matches('/');
                let (scheme, rest) = base.split_once("://").ok_or_else(|| {
                    StorageError::Config(format!("{endpoint:?} is not an http or https endpoint"))
                })?;
                Ok(format!("{scheme}://{bucket}.{rest}/{encoded_key}"))
            }
            (None, true) => Ok(format!(
                "https://s3.{}.amazonaws.com/{bucket}/{encoded_key}",
                self.region
            )),
            (None, false) => Ok(format!(
                "https://{bucket}.s3.{}.amazonaws.com/{encoded_key}",
                self.region
            )),
        }
    }

    fn make_signer(&self) -> Arc<Signer<reqsign_aws_v4::Credential>> {
        let ctx = SignContext::new()
            .with_file_read(TokioFileRead)
            .with_env(OsEnv);
        let provider = ProvideCredentialChain::new()
            .push(DefaultCredentialProvider::builder().no_imds().build());
        Arc::new(Signer::new(
            ctx,
            provider,
            AwsV4Signer::new("s3", &self.region),
        ))
    }

    /// The operator of `bucket`, built once with our pooled HTTP/1.1 transport.
    fn operator(&self, bucket: &str) -> Result<Operator, StorageError> {
        let mut operators = lock(&self.operators);
        if let Some(operator) = operators.get(bucket) {
            return Ok(operator.clone());
        }
        let mut service = S3::default()
            .bucket(bucket)
            .region(&self.region)
            .disable_ec2_metadata();
        if let Some(endpoint) = &self.endpoint {
            service = service.endpoint(endpoint);
        }
        if !self.path_style {
            service = service.enable_virtual_host_style();
        }
        #[cfg(test)]
        if self.unsigned {
            service = service.skip_signature();
        }
        let limits = self.limits;
        let retry = RetryLayer::new()
            .with_max_times(limits.tries as usize - 1)
            .with_min_delay(limits.backoff)
            .with_factor(3.0)
            .with_max_delay(Duration::from_secs(60))
            .with_jitter()
            .with_notify(|_: RetryEvent<'_>| {
                let _ = RETRY.try_with(|retry| retry.set(true));
            });
        let timeout = TimeoutLayer::new()
            .with_timeout(limits.request_timeout)
            .with_io_timeout(limits.request_timeout);
        let transport = HttpTransporter::new(CountedTransport {
            inner: ReqwestTransport::new(self.http.clone()),
            gets: Arc::clone(&self.gets),
        });
        let base =
            Operator::new(service).map_err(|error| StorageError::Config(error.to_string()))?;
        let ctx = base.base_context().with_http_transport(transport);
        // Each try waits for a place in flight and is timed alone; the backoff runs outside.
        let operator = base
            .with_context(ctx)
            .layer(timeout)
            .layer(self.in_flight.clone())
            .layer(retry);
        operators.insert(bucket.to_string(), operator.clone());
        Ok(operator)
    }
}

/// Parts of one `S3Config::upload` in flight.
const UPLOAD_PARTS: usize = 8;
/// The smallest part of `S3Config::upload`; an object of many parts gets larger ones.
const PART_BYTES: u64 = 16 << 20;
/// Part size for streaming multipart uploads (`64 MiB` fits up to `~640 GiB` within S3's 10,000
/// part limit while keeping Part 1 buffering small).
const STREAMING_PART_BYTES: usize = 64 << 20;
/// Default concurrent `UploadPart` requests for one streaming multipart upload (`<= 256 MiB`
/// in flight at `64 MiB` parts). Override with `JAM_S3_UPLOAD_CONCURRENCY` (`1..=64`).
const STREAMING_UPLOAD_CONCURRENCY: usize = 4;
/// Upper bound on `JAM_S3_UPLOAD_CONCURRENCY` (`<= 4 GiB` in flight at `64 MiB` parts).
const MAX_UPLOAD_CONCURRENCY: usize = 64;
/// Environment variable overriding streaming multipart upload concurrency.
const UPLOAD_CONCURRENCY_ENV: &str = "JAM_S3_UPLOAD_CONCURRENCY";

fn build_upload_client(concurrency: usize) -> Result<reqwest::Client, StorageError> {
    reqwest::Client::builder()
        .http1_only()
        .connect_timeout(Duration::from_secs(30))
        .tcp_keepalive(Duration::from_secs(30))
        .pool_idle_timeout(Duration::from_secs(30))
        .pool_max_idle_per_host(concurrency.saturating_mul(2).max(16))
        .build()
        .map_err(|error| StorageError::Config(error.to_string()))
}

fn parse_upload_slots(raw: Option<&str>) -> Result<usize, StorageError> {
    let Some(text) = raw.map(str::trim).filter(|s| !s.is_empty()) else {
        return Ok(STREAMING_UPLOAD_CONCURRENCY);
    };
    let parsed = text.parse::<usize>().map_err(|_| {
        StorageError::Config(format!(
            "{UPLOAD_CONCURRENCY_ENV} must be a positive integer, got {text:?}"
        ))
    })?;
    if parsed == 0 {
        return Err(StorageError::Config(format!(
            "{UPLOAD_CONCURRENCY_ENV} must be at least 1"
        )));
    }
    Ok(parsed.min(MAX_UPLOAD_CONCURRENCY))
}
/// Minimum per-attempt timeout for `UploadPart` and `CompleteMultipartUpload` under production
/// limits (`request_timeout >= 10 s`). Short test timeouts are left unchanged.
const STREAMING_UPLOAD_MIN_TIMEOUT: Duration = Duration::from_secs(300);
/// Minimum attempts for `UploadPart` and `CompleteMultipartUpload` when retries are enabled.
const STREAMING_UPLOAD_MIN_TRIES: u32 = 6;
/// Upper bound on backoff between streaming upload retries.
const STREAMING_UPLOAD_MAX_BACKOFF: Duration = Duration::from_secs(30);

#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct InitiateMultipartXml {
    upload_id: String,
}

#[derive(Serialize)]
#[serde(rename = "CompleteMultipartUpload")]
struct CompleteMultipartXml {
    #[serde(rename = "Part")]
    parts: Vec<CompletePartXml>,
}

#[derive(Serialize)]
struct CompletePartXml {
    #[serde(rename = "PartNumber")]
    part_number: usize,
    #[serde(rename = "ETag")]
    etag: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct CompleteMultipartRespXml {
    #[serde(rename = "ETag", default)]
    etag: String,
}

/// Streaming S3 multipart uploader that keeps only Part 1 (`part_bytes`) in RAM while uploading
/// Parts `2..N` concurrently to S3. On [`S3MultipartUpload::finish`], the caller supplies the final
/// header bytes to patch at offset 0 of Part 1, Part 1 is uploaded last, and S3 assembles Parts
/// `1..=N` atomically. Aborts the multipart upload on error or drop before completion.
pub struct S3MultipartUpload {
    config: S3Config,
    location: String,
    object_url: String,
    signer: Arc<Signer<reqsign_aws_v4::Credential>>,
    part_bytes: usize,
    concurrency: usize,
    part1: Vec<u8>,
    part1_sealed: bool,
    current: Vec<u8>,
    upload_id: Option<String>,
    next_part: usize,
    completed: Vec<(usize, String)>,
    tasks: JoinSet<Result<(usize, String), StorageError>>,
    #[cfg(test)]
    unsigned: bool,
}

impl S3MultipartUpload {
    /// Streams `bytes` into the upload.
    pub fn write_all(&mut self, mut bytes: &[u8]) -> Result<(), StorageError> {
        while !bytes.is_empty() {
            if !self.part1_sealed {
                let space = self.part_bytes - self.part1.len();
                let take = bytes.len().min(space);
                self.part1.extend_from_slice(&bytes[..take]);
                bytes = &bytes[take..];
                if !bytes.is_empty() {
                    self.part1_sealed = true;
                    self.initiate()?;
                }
                continue;
            }
            if self.current.is_empty() {
                self.current.reserve(self.part_bytes);
            }
            let space = self.part_bytes - self.current.len();
            let take = bytes.len().min(space);
            self.current.extend_from_slice(&bytes[..take]);
            bytes = &bytes[take..];
            if self.current.len() == self.part_bytes {
                let body = std::mem::take(&mut self.current);
                let part_number = self.next_part;
                self.next_part += 1;
                self.spawn_part(part_number, body)?;
            }
        }
        Ok(())
    }

    /// Patches `header_patch` at offset `0` of Part 1, flushes the final part and Part 1, and
    /// completes the S3 object. Returns the object's ETag.
    pub fn finish(mut self, header_patch: &[u8]) -> Result<String, StorageError> {
        if header_patch.len() > self.part1.len() {
            self.abort_now();
            return Err(self.upload_error(invalid("header patch is longer than the bytes written")));
        }
        self.part1[..header_patch.len()].copy_from_slice(header_patch);
        let Some(upload_id) = self.upload_id.clone() else {
            let body = std::mem::take(&mut self.part1);
            return self.config.put_bytes(&self.location, body);
        };
        if !self.current.is_empty() {
            let body = std::mem::take(&mut self.current);
            let part_number = self.next_part;
            self.next_part += 1;
            if let Err(err) = self.spawn_part(part_number, body) {
                self.abort_now();
                return Err(err);
            }
        }
        let part1 = std::mem::take(&mut self.part1);
        if let Err(err) = self.spawn_part(1, part1) {
            self.abort_now();
            return Err(err);
        }
        while let Some(joined) = self.config.runtime.block_on(self.tasks.join_next()) {
            match joined {
                Ok(Ok(part)) => self.completed.push(part),
                Ok(Err(err)) => {
                    self.abort_now();
                    return Err(err);
                }
                Err(err) => {
                    self.abort_now();
                    return Err(self.upload_error(io::Error::other(err.to_string())));
                }
            }
        }
        self.completed.sort_unstable_by_key(|(num, _)| *num);
        let xml = CompleteMultipartXml {
            parts: self
                .completed
                .iter()
                .map(|(part_number, etag)| CompletePartXml {
                    part_number: *part_number,
                    etag: etag.clone(),
                })
                .collect(),
        };
        let body = quick_xml::se::to_string(&xml)
            .map_err(|e| self.upload_error(io::Error::other(e.to_string())))?;
        let url = format!(
            "{}?uploadId={}",
            self.object_url,
            percent_encode_query(&upload_id)
        );
        let resp = match self.send_with_retries(
            http::Method::POST,
            &url,
            body.into_bytes(),
            Some("application/xml"),
            false,
            true,
        ) {
            Ok(resp) => resp,
            Err(err) => {
                self.abort_now();
                return Err(err);
            }
        };
        // Object is now committed on S3; clear upload_id so Drop does not abort.
        self.upload_id = None;
        let etag = resp
            .etag
            .or_else(|| {
                let text = String::from_utf8_lossy(&resp.body);
                quick_xml::de::from_str::<CompleteMultipartRespXml>(&text)
                    .ok()
                    .map(|parsed| parsed.etag)
                    .filter(|s| !s.is_empty())
            })
            .ok_or_else(|| {
                let snippet: String = String::from_utf8_lossy(&resp.body)
                    .chars()
                    .take(200)
                    .collect();
                if snippet.trim().is_empty() {
                    self.upload_error(invalid("the store sent no ETag"))
                } else {
                    self.upload_error(invalid(&format!("the store sent no ETag: {snippet}")))
                }
            })?;
        self.config.etags.forget(&self.location);
        let _ = self.config.etags.settle(&self.location, &etag);
        Ok(etag)
    }

    fn initiate(&mut self) -> Result<(), StorageError> {
        let url = format!("{}?uploads", self.object_url);
        let resp =
            self.send_with_retries(http::Method::POST, &url, Vec::new(), None, false, false)?;
        let text = String::from_utf8(resp.body)
            .map_err(|e| self.upload_error(invalid(&format!("invalid upload response: {e}"))))?;
        let parsed: InitiateMultipartXml = quick_xml::de::from_str(&text).map_err(|e| {
            self.upload_error(invalid(&format!(
                "invalid InitiateMultipartUpload XML: {e}"
            )))
        })?;
        if parsed.upload_id.is_empty() {
            return Err(self.upload_error(invalid("empty UploadId from S3")));
        }
        self.upload_id = Some(parsed.upload_id);
        Ok(())
    }

    fn spawn_part(&mut self, part_number: usize, body: Vec<u8>) -> Result<(), StorageError> {
        if part_number > 10_000 {
            return Err(self.upload_error(invalid(
                "S3 multipart upload exceeds 10,000 parts; increase part size",
            )));
        }
        while self.tasks.len() >= self.concurrency {
            let joined = self
                .config
                .runtime
                .block_on(self.tasks.join_next())
                .expect("non-empty JoinSet");
            match joined {
                Ok(Ok(part)) => self.completed.push(part),
                Ok(Err(err)) => {
                    self.abort_now();
                    return Err(err);
                }
                Err(err) => {
                    self.abort_now();
                    return Err(self.upload_error(io::Error::other(err.to_string())));
                }
            }
        }
        let upload_id = self
            .upload_id
            .clone()
            .ok_or_else(|| self.upload_error(invalid("multipart upload not initiated")))?;
        let url = format!(
            "{}?partNumber={part_number}&uploadId={}",
            self.object_url,
            percent_encode_query(&upload_id)
        );
        let config = self.config.clone();
        let location = self.location.clone();
        let signer = Arc::clone(&self.signer);
        #[cfg(test)]
        let unsigned = self.unsigned;
        self.tasks.spawn_on(
            async move {
                let resp = send_s3_request_with_retries(
                    &config,
                    &location,
                    &signer,
                    http::Method::PUT,
                    &url,
                    Bytes::from(body),
                    None,
                    true,
                    true,
                    #[cfg(test)]
                    unsigned,
                )
                .await?;
                let etag = resp.etag.ok_or_else(|| StorageError::Upload {
                    location: location.clone(),
                    source: invalid("UploadPart response missing ETag"),
                })?;
                Ok((part_number, etag))
            },
            &self.config.runtime,
        );
        Ok(())
    }

    fn send_with_retries(
        &self,
        method: http::Method,
        url: &str,
        body: Vec<u8>,
        content_type: Option<&str>,
        with_content_md5: bool,
        extended_timeout: bool,
    ) -> Result<S3HttpResponse, StorageError> {
        self.config.runtime.block_on(send_s3_request_with_retries(
            &self.config,
            &self.location,
            &self.signer,
            method,
            url,
            Bytes::from(body),
            content_type,
            with_content_md5,
            extended_timeout,
            #[cfg(test)]
            self.unsigned,
        ))
    }

    fn abort_now(&mut self) {
        self.tasks.abort_all();
        let Some(upload_id) = self.upload_id.take() else {
            return;
        };
        let url = format!(
            "{}?uploadId={}",
            self.object_url,
            percent_encode_query(&upload_id)
        );
        let _ = self.config.runtime.block_on(send_s3_request_with_retries(
            &self.config,
            &self.location,
            &self.signer,
            http::Method::DELETE,
            &url,
            Bytes::new(),
            None,
            false,
            false,
            #[cfg(test)]
            self.unsigned,
        ));
    }

    fn upload_error(&self, source: io::Error) -> StorageError {
        StorageError::Upload {
            location: self.location.clone(),
            source,
        }
    }
}

impl Drop for S3MultipartUpload {
    fn drop(&mut self) {
        if self.upload_id.is_some() {
            self.abort_now();
        }
    }
}

struct S3HttpResponse {
    etag: Option<String>,
    body: Vec<u8>,
}

fn upload_timeout_for(base: Duration, extended: bool) -> Duration {
    if extended && base >= Duration::from_secs(10) {
        base.max(STREAMING_UPLOAD_MIN_TIMEOUT)
    } else {
        base
    }
}

fn upload_tries_for(base: u32, extended: bool) -> u32 {
    if extended && base > 1 {
        base.max(STREAMING_UPLOAD_MIN_TRIES)
    } else {
        base
    }
}

fn jittered_delay(delay: Duration, attempt: u32) -> Duration {
    use std::collections::hash_map::RandomState;
    use std::hash::BuildHasher as _;
    let pct = RandomState::new().hash_one(attempt) % 26;
    delay + delay.mul_f64(pct as f64 / 100.0)
}

/// Formats a `reqwest::Error` with its category flags and complete `source()` chain so network,
/// TLS, DNS, and timeout causes are never hidden behind `"error sending request for url (...)"`.
fn format_reqwest_error(err: &reqwest::Error) -> String {
    use std::error::Error as _;
    let mut flags = Vec::new();
    if err.is_timeout() {
        flags.push("timeout");
    }
    if err.is_connect() {
        flags.push("connect");
    }
    if err.is_request() {
        flags.push("request");
    }
    if err.is_body() {
        flags.push("body");
    }
    if err.is_decode() {
        flags.push("decode");
    }
    let status = err.status().map(|s| format!("status={s}"));
    if let Some(ref s) = status {
        flags.push(s.as_str());
    }
    let mut msg = err.to_string();
    if !flags.is_empty() {
        msg.push_str(" [");
        msg.push_str(&flags.join(", "));
        msg.push(']');
    }
    let mut source = err.source();
    while let Some(cause) = source {
        msg.push_str(": ");
        msg.push_str(&cause.to_string());
        source = cause.source();
    }
    msg
}

#[allow(clippy::too_many_arguments)]
async fn send_s3_request_with_retries(
    config: &S3Config,
    location: &str,
    signer: &Signer<reqsign_aws_v4::Credential>,
    method: http::Method,
    url: &str,
    body: Bytes,
    content_type: Option<&str>,
    with_content_md5: bool,
    extended_timeout: bool,
    #[cfg(test)] unsigned: bool,
) -> Result<S3HttpResponse, StorageError> {
    let body_len = body.len();
    let md5_b64 = with_content_md5
        .then(|| base64::engine::general_purpose::STANDARD.encode(Md5::digest(&body)));
    let limits = config.limits;
    let request_timeout = upload_timeout_for(limits.request_timeout, extended_timeout);
    let tries = upload_tries_for(limits.tries, extended_timeout);
    let mut delay = limits.backoff;
    for attempt in 0..tries {
        let mut req_builder = http::Request::builder()
            .method(method.clone())
            .uri(url)
            .header(http::header::CONTENT_LENGTH, body_len);
        if let Some(ct) = content_type {
            req_builder = req_builder.header(http::header::CONTENT_TYPE, ct);
        }
        if let Some(ref md5) = md5_b64 {
            req_builder = req_builder.header("content-md5", md5.as_str());
        }
        let mut parts = req_builder
            .body(())
            .map_err(|e| StorageError::Upload {
                location: location.to_string(),
                source: io::Error::other(e.to_string()),
            })?
            .into_parts()
            .0;
        #[cfg(test)]
        let skip_sign = unsigned;
        #[cfg(not(test))]
        let skip_sign = false;
        if !skip_sign {
            signer
                .sign(&mut parts, None)
                .await
                .map_err(|e| StorageError::Upload {
                    location: location.to_string(),
                    source: io::Error::other(format!("S3 request signing failed: {e}")),
                })?;
            parts.headers.remove(http::header::HOST);
        }
        let mut send_req = config
            .upload_http
            .request(method.clone(), url)
            .headers(parts.headers);
        if body_len > 0 {
            send_req = send_req.body(body.clone());
        }
        let started = std::time::Instant::now();
        let result = tokio::time::timeout(request_timeout, send_req.send()).await;
        let outcome: Result<S3HttpResponse, (bool, String, io::Error)> = match result {
            Err(_) => Err((
                true,
                "timeout".to_string(),
                io::Error::new(
                    io::ErrorKind::TimedOut,
                    format!(
                        "S3 {method} {url} ({body_len} bytes) timed out after {:.1}s (limit {:.1}s, attempt {}/{tries})",
                        started.elapsed().as_secs_f64(),
                        request_timeout.as_secs_f64(),
                        attempt + 1,
                    ),
                ),
            )),
            Ok(Err(err)) => Err((
                true,
                "transport error".to_string(),
                io::Error::other(format!(
                    "S3 {method} ({body_len} bytes, attempt {}/{tries} after {:.1}s): {}",
                    attempt + 1,
                    started.elapsed().as_secs_f64(),
                    format_reqwest_error(&err),
                )),
            )),
            Ok(Ok(resp)) => {
                let status = resp.status();
                let etag = resp
                    .headers()
                    .get(http::header::ETAG)
                    .and_then(|v| v.to_str().ok())
                    .map(str::to_string);
                match tokio::time::timeout(limits.request_timeout, resp.bytes()).await {
                    Err(_) => Err((
                        true,
                        "response timeout".to_string(),
                        io::Error::new(
                            io::ErrorKind::TimedOut,
                            format!(
                                "S3 {method} {url} response body timed out after {:.1}s (attempt {}/{tries})",
                                started.elapsed().as_secs_f64(),
                                attempt + 1,
                            ),
                        ),
                    )),
                    Ok(Err(err)) => Err((
                        true,
                        "response body error".to_string(),
                        io::Error::other(format!(
                            "S3 {method} response body failed (attempt {}/{tries} after {:.1}s): {}",
                            attempt + 1,
                            started.elapsed().as_secs_f64(),
                            format_reqwest_error(&err),
                        )),
                    )),
                    Ok(Ok(resp_bytes)) => {
                        if status.is_success() {
                            Ok(S3HttpResponse {
                                etag,
                                body: resp_bytes.to_vec(),
                            })
                        } else {
                            let retryable = status.is_server_error()
                                || status == http::StatusCode::TOO_MANY_REQUESTS
                                || status == http::StatusCode::REQUEST_TIMEOUT;
                            let snippet: String = String::from_utf8_lossy(&resp_bytes)
                                .chars()
                                .take(200)
                                .collect();
                            Err((
                                retryable,
                                format!("HTTP {}", status.as_u16()),
                                io::Error::other(format!(
                                    "S3 {method} {url} HTTP {status} (attempt {}/{tries} after {:.1}s): {snippet}",
                                    attempt + 1,
                                    started.elapsed().as_secs_f64(),
                                )),
                            ))
                        }
                    }
                }
            }
        };
        match outcome {
            Ok(ok) => return Ok(ok),
            Err((retryable, reason, err)) => {
                if !retryable || attempt + 1 == tries {
                    return Err(StorageError::Upload {
                        location: location.to_string(),
                        source: err,
                    });
                }
                if extended_timeout && limits.request_timeout >= Duration::from_secs(10) {
                    eprintln!(
                        "jam: S3 {method} retry {}/{tries} ({reason}, {body_len} bytes)",
                        attempt + 1,
                    );
                }
                tokio::time::sleep(jittered_delay(delay, attempt)).await;
                delay = delay.saturating_mul(3).min(STREAMING_UPLOAD_MAX_BACKOFF);
            }
        }
    }
    unreachable!("tries >= 1")
}

/// Percent-encodes an S3 key path, leaving `/` and AWS SigV4 unreserved characters untouched.
fn percent_encode_path(path: &str) -> String {
    let mut out = String::with_capacity(path.len());
    for byte in path.bytes() {
        if byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_' | b'.' | b'~' | b'/') {
            out.push(byte as char);
        } else {
            out.push_str(&format!("%{byte:02X}"));
        }
    }
    out
}

/// Percent-encodes an S3 query parameter value (`uploadId`).
fn percent_encode_query(value: &str) -> String {
    let mut out = String::with_capacity(value.len());
    for byte in value.bytes() {
        if byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_' | b'.' | b'~') {
            out.push(byte as char);
        } else {
            out.push_str(&format!("%{byte:02X}"));
        }
    }
    out
}

tokio::task_local! {
    // OpenDAL notifies before backoff. Only a retry that reaches the transport counts.
    static RETRY: Cell<bool>;
}

struct CountedTransport {
    inner: ReqwestTransport,
    gets: Arc<GetCounts>,
}

impl HttpTransport for CountedTransport {
    async fn fetch(
        &self,
        request: http::Request<Buffer>,
    ) -> opendal::Result<http::Response<HttpBody>> {
        if request.method() != http::Method::GET {
            return self.inner.fetch(request).await;
        }
        let requested = request
            .headers()
            .get(http::header::RANGE)
            .and_then(|range| {
                range
                    .to_str()
                    .ok()?
                    .parse::<opendal::BytesRange>()
                    .ok()?
                    .size()
            });
        let retry = RETRY.try_with(|flag| flag.replace(false)).unwrap_or(false);
        let mut flight = Some(self.gets.start(retry));
        let response = self.inner.fetch(request).await?;
        let success = response.status().is_success();
        let length = response
            .headers()
            .get(http::header::CONTENT_LENGTH)
            .and_then(|value| value.to_str().ok()?.parse::<u64>().ok());
        let mut bytes = 0;
        Ok(response.map(|body| {
            body.map_inner(|mut body| {
                Box::new(stream::poll_fn(move |context| {
                    let next = body.poll_next_unpin(context);
                    match &next {
                        Poll::Ready(Some(Ok(chunk))) => bytes += chunk.len() as u64,
                        Poll::Ready(None) => {
                            if let Some(get) = flight.take()
                                && success
                                && length.is_none_or(|length| bytes == length)
                                && requested.is_none_or(|size| bytes == size)
                            {
                                get.complete(bytes);
                            }
                        }
                        Poll::Ready(Some(Err(_))) => drop(flight.take()),
                        Poll::Pending => {}
                    }
                    next
                }))
            })
        }))
    }
}

/// An object `s3://bucket/key` of a known size. Every read is one ranged GET; the first learns
/// the ETag and later ones only succeed while the object has it. Opening sends no request, as
/// the size comes from the manifest and some stores refuse HEAD.
pub struct S3Object {
    operator: Operator,
    runtime: Handle,
    etags: Arc<EtagBook>,
    cached: OnceLock<Arc<Tag>>,
    location: String,
    key: String,
    size: u64,
    /// Called with the version of the old ETag when the object was found replaced.
    on_change: Option<ChangeHook>,
    /// Change count this handle is bound to; reads fail once the store moves past it.
    bound: Option<u64>,
    /// Requests in flight at once over the config.
    limit: usize,
    /// Ranges of index heads kept in the cache directory, shared with the config.
    kept: Arc<OnceLock<KeptRanges>>,
    /// Whether a GET of this handle has confirmed the ETag of the object.
    confirmed: AtomicBool,
}

/// What to do when an object is found replaced.
pub type ChangeHook = Arc<dyn Fn(u64) + Send + Sync>;

impl S3Object {
    /// Opens `s3://bucket/key`, an object of `size` bytes.
    pub fn open(config: &S3Config, location: &str, size: u64) -> Result<Self, StorageError> {
        let (bucket, key) = split_location(location)?;
        Ok(Self {
            operator: config.operator(bucket)?,
            runtime: config.runtime.clone(),
            etags: Arc::clone(&config.etags),
            cached: OnceLock::new(),
            location: location.to_string(),
            key: key.to_string(),
            size,
            on_change: None,
            bound: None,
            limit: config.limits.max_in_flight,
            kept: Arc::clone(&config.kept),
            confirmed: AtomicBool::new(false),
        })
    }

    /// The same object, calling `hook` when it is found replaced.
    pub fn on_change(mut self, hook: ChangeHook) -> Self {
        self.on_change = Some(hook);
        self
    }

    /// Binds reads on this handle to `changes` so it fails instead of re-learning after a change.
    pub fn bind_changes(mut self, changes: u64) -> Self {
        self.bound = Some(changes);
        self
    }

    /// The change count this handle is bound to, if any.
    pub(crate) fn bound(&self) -> Option<u64> {
        self.bound
    }

    fn tag(&self) -> io::Result<Option<Arc<Tag>>> {
        if self.bound.is_some_and(|at| self.changes() != at) {
            return Err(changed_error());
        }
        if let Some(tag) = self.cached.get().filter(|tag| tag.valid()) {
            return Ok(Some(Arc::clone(tag)));
        }
        let tag = self.etags.tag(&self.location, self.bound)?;
        // Bound handles reopen after replacement. A refreshed handle can still
        // read the new tag directly from the book.
        if let Some(tag) = &tag {
            let _ = self.cached.set(Arc::clone(tag));
        }
        Ok(tag)
    }

    fn get(&self, range: Range<u64>) -> io::Result<Bytes> {
        self.runtime.block_on(self.get_bytes(range))
    }

    /// One GET of `range`. It sends the known ETag as `If-Match`; without one it learns the ETag
    /// from the answer.
    pub(crate) async fn get_bytes(&self, range: Range<u64>) -> io::Result<Bytes> {
        Ok(self.get_tagged(range).await?.0)
    }

    /// Like `get_bytes`, but the head of an index file, opened before its size is known, keeps
    /// the ranges after its first read in the cache directory. A later run reads them there once
    /// its first read, a GET that must match the known ETag, confirmed the same ETag.
    async fn get_kept(&self, range: Range<u64>) -> io::Result<Bytes> {
        let head = self.size == u64::MAX && self.confirmed.load(Ordering::Acquire);
        let Some(kept) = self.kept.get().filter(|_| head) else {
            return self.get_bytes(range).await;
        };
        if let Some(tag) = self.tag()?
            && let Some(bytes) = kept.get(&self.location, &tag.text, range.clone())
        {
            return Ok(bytes.into());
        }
        let (bytes, etag) = self.get_tagged(range.clone()).await?;
        if let Some(etag) = etag {
            kept.put(&self.location, &etag, range, &bytes);
        }
        Ok(bytes)
    }

    /// One GET of `range`, and the ETag that its bytes have.
    async fn get_tagged(&self, range: Range<u64>) -> io::Result<(Bytes, Option<String>)> {
        let length = range
            .end
            .checked_sub(range.start)
            .filter(|_| range.end <= self.size)
            .ok_or_else(super::past_the_end)?;
        if length == 0 {
            return Ok((Bytes::new(), None));
        }
        let tag = self.tag()?;
        let known = tag.as_ref().map(|tag| tag.text.as_str());
        let key = &self.key;
        let read = async {
            if let Some(etag) = known {
                let read = (self.operator.read_with(key)).range(range).if_match(etag);
                return Ok((read.await?.to_bytes(), None));
            }
            let reader = self.operator.reader(key).await?;
            let bytes = reader.read(range).await?.to_bytes();
            let etag = (reader.metadata()).and_then(|meta| meta.etag().map(str::to_string));
            Ok::<_, opendal::Error>((bytes, etag))
        };
        let read = RETRY.scope(Cell::new(false), read).await;
        let (bytes, seen) = read.map_err(|error| match error.kind() {
            opendal::ErrorKind::ConditionNotMatch => self.changed(known),
            _ => opendal_io_error(error),
        })?;
        if bytes.len() as u64 != length {
            return Err(invalid(&format!(
                "S3 returned {} bytes for a range of {length}",
                bytes.len()
            )));
        }
        let etag = match known {
            None => {
                let seen =
                    seen.ok_or_else(|| invalid(&format!("{} has no ETag", self.location)))?;
                match self.etags.settle_at(&self.location, &seen, self.bound) {
                    Ok(()) => seen,
                    Err(Some(old)) => return Err(self.changed(Some(&old))),
                    Err(None) => return Err(changed_error()),
                }
            }
            Some(_)
                if tag.as_ref().is_some_and(|tag| !tag.valid())
                    || self.bound.is_some_and(|at| self.etags.changes() != at) =>
            {
                return Err(changed_error());
            }
            Some(etag) => etag.to_string(),
        };
        self.confirmed.store(true, Ordering::Release);
        Ok((bytes, Some(etag)))
    }

    /// Checks even a persisted ETag once before sharing it with another process.
    pub(crate) fn checked_etag(&self) -> io::Result<String> {
        self.checked_tag().map(|tag| tag.text.clone())
    }

    fn checked_tag(&self) -> io::Result<Arc<Tag>> {
        match self.begin_check() {
            Start::Passed => {}
            Start::Wait(latch) => latch.wait()?,
            Start::Run(latch) => {
                let result = self.get(0..1).map(drop);
                self.etags.end_check(&self.location, &latch, &result);
                result?;
            }
        }
        self.tag()?.ok_or_else(changed_error)
    }

    /// Takes `etag`, the ETag that a local copy of the object was read under, as the known one
    /// if none is known. Whether it is the known one.
    pub fn adopt(&self, etag: &str) -> bool {
        self.etags.settle(&self.location, etag).is_ok()
    }

    /// Forgets the known ETag and learns the one that the object has now, with a GET of its
    /// first byte.
    pub fn refresh(&self) -> io::Result<Option<String>> {
        self.etags.forget(&self.location);
        if self.size > 0 {
            self.get(0..1)?;
        }
        Ok(self.etags.get(&self.location))
    }

    /// Fails if the object no longer has `etag`, with a GET of its first byte that must match.
    pub fn verify(&self, etag: &str) -> io::Result<()> {
        if !self.adopt(etag) {
            return Err(self.changed(self.etags.get(&self.location).as_deref()));
        }
        self.get(0..1).map(drop)
    }

    /// Marks the check of this object as passed, after reads that its known ETag bound.
    pub(crate) fn pass_check(&self) {
        self.etags.pass_check(&self.location);
    }

    /// Asks for the check of this object.
    pub(crate) fn begin_check(&self) -> Start {
        self.etags.begin_check(&self.location)
    }

    /// Whether the ETag of the object is known.
    pub(crate) fn is_known(&self) -> bool {
        self.tag().is_ok_and(|tag| tag.is_some())
    }

    /// How often an object of the config was found replaced.
    pub(crate) fn changes(&self) -> u64 {
        self.etags.changes()
    }

    /// Runs the check that `latch` waits for: a GET of the first byte. With a known ETag it runs
    /// beside the caller; else the caller waits, as the GET teaches the ETag.
    pub(crate) fn run_check(self: &Arc<Self>, latch: &Arc<Latch>) {
        let (this, latch) = (Arc::clone(self), Arc::clone(latch));
        let check = async move {
            let result = match this.size {
                0 => Ok(()),
                _ => this.get_bytes(0..1).await.map(drop),
            };
            this.etags.end_check(&this.location, &latch, &result);
        };
        if self.is_known() {
            drop(self.runtime.spawn(check))
        } else {
            self.runtime.block_on(check)
        }
    }

    /// Forgets the ETag `old` of the object and gives the error of a replaced object.
    fn changed(&self, old: Option<&str>) -> io::Error {
        self.etags.changed(&self.location, old);
        if let (Some(hook), Some(old)) = (&self.on_change, old) {
            hook(version_of(old));
        }
        changed_error()
    }

    /// All bytes of the small object `s3://bucket/key`, read with one GET.
    pub fn read_whole(config: &S3Config, location: &str) -> Result<Vec<u8>, StorageError> {
        let (bucket, key) = split_location(location)?;
        let operator = config.operator(bucket)?;
        let read = config
            .runtime
            .block_on(RETRY.scope(Cell::new(false), operator.read(key)));
        let bytes = read.map_err(|error| StorageError::Object {
            location: location.to_string(),
            source: opendal_io_error(error),
        })?;
        Ok(bytes.to_vec())
    }
}

/// The bucket and key of `s3://bucket/key`.
fn split_location(location: &str) -> Result<(&str, &str), StorageError> {
    location
        .strip_prefix("s3://")
        .and_then(|rest| rest.split_once('/'))
        .filter(|(bucket, key)| !bucket.is_empty() && !key.is_empty())
        .ok_or_else(|| StorageError::Location(location.to_string()))
}

impl ReadAt for S3Object {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        let end = checked_end(offset, buffer.len(), self.size)?;
        buffer.copy_from_slice(&self.runtime.block_on(self.get_kept(offset..end))?);
        Ok(())
    }

    fn read_bytes(&self, range: Range<u64>) -> BoxFuture<'_, io::Result<Bytes>> {
        Box::pin(self.get_bytes(range))
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        self.runtime.block_on(
            stream::iter(ranges)
                .map(|(offset, buffer)| async move {
                    let end = checked_end(*offset, buffer.len(), self.size)?;
                    buffer.copy_from_slice(&self.get_kept(*offset..end).await?);
                    Ok(())
                })
                .buffer_unordered(self.limit.max(1))
                .try_for_each(|()| async { Ok(()) }),
        )
    }

    fn size(&self) -> u64 {
        self.size
    }

    fn read_cost(&self) -> ReadCost {
        ReadCost::Request
    }

    fn version(&self) -> io::Result<u64> {
        if self.size == 0 {
            return Ok(0);
        }
        // The first byte teaches the ETag if no read has yet.
        if let Some(version) = self.ready_version()? {
            return Ok(version);
        }
        self.checked_tag().map(|tag| tag.version)
    }

    fn ready_version(&self) -> io::Result<Option<u64>> {
        Ok(self.tag()?.map(|tag| tag.version))
    }
}

fn invalid(reason: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason.to_string())
}

/// Converts an OpenDAL error into an `io::Error` while preserving nested transport causes (such as
/// connect timeout, TLS, or reset) that `reqwest::Error`'s outer display string hides.
fn opendal_io_error(error: opendal::Error) -> io::Error {
    use std::error::Error as _;
    let mut causes = Vec::new();
    if let Some(first) = error.source() {
        let mut cur = first.source();
        while let Some(next) = cur {
            causes.push(next.to_string());
            cur = next.source();
        }
    }
    let io_err: io::Error = error.into();
    if causes.is_empty() {
        return io_err;
    }
    io::Error::new(io_err.kind(), format!("{io_err}: {}", causes.join(": ")))
}

#[cfg(test)]
#[path = "s3_tests.rs"]
mod tests;
