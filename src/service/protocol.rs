//! The messages of a remote search and how they travel over one QUIC stream: a length, then
//! postcard.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ServiceError;
use super::settings::SearchSettings;
use crate::report::{
    Confirmed, Dropped, Located, Possible, Record, ShardRecord, Summary, Unfinished,
};
use crate::search::{AlignStageWork, DropReason};
use futures_util::{SinkExt, StreamExt};
use iroh::endpoint::{RecvStream, SendStream};
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use tokio_util::bytes::Bytes;
use tokio_util::codec::{FramedRead, FramedWrite, LengthDelimitedCodec};

/// The ALPN of the protocol. Its last part is the version, so a client and a server of other
/// versions do not connect.
pub const ALPN: &[u8] = b"jam/3";

/// The largest message, so a damaged length cannot claim unbounded memory. It also bounds the
/// query length.
pub const MAX_MESSAGE_BYTES: usize = 64 << 20;

/// A search: the only message a client sends on its stream.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SearchRequest {
    /// The name the records of the search carry.
    pub query_name: String,
    /// The query bases.
    pub bases: Vec<u8>,
    /// The query is circular.
    pub circular: bool,
    /// The settings the client chose.
    pub settings: SearchSettings,
    /// Milliseconds from receipt until the search stops; the server's clock starts it.
    pub deadline_ms: Option<u64>,
    /// Search the server's own shard only. A coordinator sets it for its peers, so peers that
    /// name each other do not loop.
    pub local_only: bool,
    /// Include `Possible`, `Located`, and `Dropped` events in the reply stream for align-level
    /// searches. When false (default), only `Confirmed`, `Unfinished`, `Summary`, and `End` are
    /// sent for align searches.
    pub include_debug: bool,
}

/// One located entry's stage-3 alignment task stolen by an idle peer.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AlignTask {
    /// Shard name owning this entry.
    pub shard: String,
    /// Query name carried in any `Confirmed` record.
    pub query_name: String,
    /// Query bases.
    pub bases: Vec<u8>,
    /// Whether the query is circular.
    pub circular: bool,
    /// Client search settings applied against the peer's base config.
    pub settings: SearchSettings,
    /// Remaining deadline in milliseconds from receipt.
    pub deadline_ms: Option<u64>,
    /// Entry index in the owning shard.
    pub entry: u32,
    /// Entry name in the owning shard.
    pub entry_name: String,
    /// Stage-2 coverage bound.
    pub coverage_bound: u64,
    /// Stage-2 containment estimate.
    pub containment_estimate: f64,
    /// Path or `s3://bucket/key` of the sequence file holding this entry's packed sequence.
    pub sequence_location: String,
    /// Total byte length of the sequence file (for `S3Object::open`).
    pub sequence_file_bytes: u64,
    /// Byte offset of the entry's packed sequence within the sequence file.
    pub sequence_offset: u64,
    /// Byte length of the entry's packed sequence.
    pub sequence_bytes: u64,
    /// Expected encoded byte length of the contig table stored in the entry's packed sequence.
    pub sequence_table_bytes: u64,
    /// Alignment windows per contig as `(contig_index, Vec<(start, end)>)`.
    pub alignment_windows: Vec<(u32, Vec<(u64, u64)>)>,
}

/// A request sent on one QUIC bidirectional stream.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum WireRequest {
    /// Normal search over one shard (and its peers unless `local_only`).
    Search(SearchRequest),
    /// Stolen stage-3 alignment task for one located entry.
    Align(AlignTask),
    /// Coordinator-to-peer search stream where the peer may offer overflow stage-3 entries back
    /// to the coordinator via `Reply::StealOffer` and receive `PeerCommand` responses.
    PeerSearch(SearchRequest),
}

/// One located entry offered by a busy peer shard to the coordinator for cluster-wide stage-3
/// work stealing. Query bases and settings stay on the coordinator and are not resent.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StealOffer {
    /// Per-stream unique offer identifier echoed in `PeerCommand::StealResult`.
    pub offer_id: u64,
    /// Shard name owning this entry.
    pub shard: String,
    /// Entry index in the owning shard.
    pub entry: u32,
    /// Entry name in the owning shard.
    pub entry_name: String,
    /// Stage-2 coverage bound.
    pub coverage_bound: u64,
    /// Stage-2 containment estimate.
    pub containment_estimate: f64,
    /// Path or `s3://bucket/key` of the sequence file holding this entry's packed sequence.
    pub sequence_location: String,
    /// Total byte length of the sequence file (for `S3Object::open`).
    pub sequence_file_bytes: u64,
    /// Byte offset of the entry's packed sequence within the sequence file.
    pub sequence_offset: u64,
    /// Byte length of the entry's packed sequence.
    pub sequence_bytes: u64,
    /// Expected encoded byte length of the contig table stored in the entry's packed sequence.
    pub sequence_table_bytes: u64,
    /// Alignment windows per contig as `(contig_index, Vec<(start, end)>)`.
    pub alignment_windows: Vec<(u32, Vec<(u64, u64)>)>,
}

/// Outcome of a peer's `Reply::StealOffer`, returned by the coordinator.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum StealOutcome {
    /// An idle cluster worker completed stage 3 and emitted any `Confirmed`/`Dropped` record.
    Completed {
        work: AlignStageWork,
        resource_incomplete: bool,
    },
    /// No idle worker completed the task; the owning peer must align locally (zero loss).
    Declined,
}

/// Control messages sent from the coordinator back to a peer on an open `PeerSearch` stream.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum PeerCommand {
    /// Advises the peer whether at least one idle worker exists in the cluster.
    StealAvailable(bool),
    /// Result of an earlier `Reply::StealOffer`.
    StealResult {
        offer_id: u64,
        outcome: StealOutcome,
    },
}

/// Result payload of a completed remote stage-3 alignment task.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AlignCompleted {
    pub confirmed: Option<Confirmed>,
    pub dropped: Option<DropReason>,
    pub work: AlignStageWork,
    pub resource_incomplete: bool,
}

/// A peer's response to one `AlignTask`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum AlignReply {
    /// Stage 3 completed on the peer; carries the resulting `Confirmed` record or `DropReason`.
    Completed(Box<AlignCompleted>),
    /// Peer has no idle capacity or could not open the sequence; caller falls back locally.
    Refused { reason: String },
}

/// A message from the server: the records of every shard, each shard ending with one summary,
/// then `End`; or one `Refused`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Reply {
    /// A possible entry of a shard.
    Possible { shard: String, record: Possible },
    /// A located entry of a shard.
    Located { shard: String, record: Located },
    /// A confirmed entry of a shard.
    Confirmed { shard: String, record: Confirmed },
    /// A dropped entry of a shard.
    Dropped { shard: String, record: Dropped },
    /// An entry of a shard that the search did not finish.
    Unfinished { shard: String, record: Unfinished },
    /// The summary of a shard, its last record.
    Summary { shard: String, record: Box<Summary> },
    /// The server did not run the search: it is busy, or the settings are invalid.
    Refused { reason: String },
    /// The last message of a search.
    End,
    /// An overflow stage-3 entry offered by a peer shard to the coordinator for work stealing.
    /// Never forwarded to external search clients.
    StealOffer(Box<StealOffer>),
}

impl Reply {
    /// The message that carries `record` of `shard`.
    pub fn record(shard: String, record: Record) -> Self {
        match record {
            Record::Possible(record) => Self::Possible { shard, record },
            Record::Located(record) => Self::Located { shard, record },
            Record::Confirmed(record) => Self::Confirmed { shard, record },
            Record::Dropped(record) => Self::Dropped { shard, record },
            Record::Unfinished(record) => Self::Unfinished { shard, record },
            Record::Summary(record) => Self::Summary { shard, record },
        }
    }

    /// The failed summary of `shard`, for a search that could not run or a peer that failed.
    pub fn failed(shard: String, request: &SearchRequest, error: &ServiceError) -> Self {
        let length = request.bases.len() as u64;
        Self::record(shard, Record::failed(&request.query_name, length, error))
    }

    /// The record of this message with its shard, as `jam search` prints it; `None` for a
    /// refusal or the end.
    pub fn into_record(self) -> Option<ShardRecord> {
        let (shard, record) = match self {
            Self::Possible { shard, record } => (shard, Record::Possible(record)),
            Self::Located { shard, record } => (shard, Record::Located(record)),
            Self::Confirmed { shard, record } => (shard, Record::Confirmed(record)),
            Self::Dropped { shard, record } => (shard, Record::Dropped(record)),
            Self::Unfinished { shard, record } => (shard, Record::Unfinished(record)),
            Self::Summary { shard, record } => (shard, Record::Summary(record)),
            Self::Refused { .. } | Self::End | Self::StealOffer(_) => return None,
        };
        Some(ShardRecord { shard, record })
    }
}

/// The sending half of a stream, one message per frame.
pub type MessageWriter = FramedWrite<SendStream, LengthDelimitedCodec>;

/// The receiving half of a stream, one message per frame.
pub type MessageReader = FramedRead<RecvStream, LengthDelimitedCodec>;

/// Frames both halves of a stream.
pub fn framed(send: SendStream, receive: RecvStream) -> (MessageWriter, MessageReader) {
    let codec = LengthDelimitedCodec::builder()
        .max_frame_length(MAX_MESSAGE_BYTES)
        .new_codec();
    (
        FramedWrite::new(send, codec.clone()),
        FramedRead::new(receive, codec),
    )
}

/// Either a pre-encoded postcard frame forwarded verbatim from a peer, or a local `Reply`.
#[derive(Clone, Debug)]
pub enum OutboundFrame {
    Raw(Bytes),
    Message(Reply),
}

/// Classification of a raw postcard-encoded `Reply` frame from its discriminant byte alone.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RawReplyKind {
    Record,
    Summary,
    Refused,
    End,
    StealOffer,
    Unknown,
}

/// Classifies a raw postcard `Reply` frame by its first varint byte without decoding the body.
/// Variant order in `Reply`: 0=Possible, 1=Located, 2=Confirmed, 3=Dropped, 4=Unfinished,
/// 5=Summary, 6=Refused, 7=End, 8=StealOffer.
pub fn classify_reply_frame(bytes: &[u8]) -> RawReplyKind {
    match bytes.first().copied() {
        Some(0..=4) => RawReplyKind::Record,
        Some(5) => RawReplyKind::Summary,
        Some(6) => RawReplyKind::Refused,
        Some(7) => RawReplyKind::End,
        Some(8) => RawReplyKind::StealOffer,
        _ => RawReplyKind::Unknown,
    }
}

/// Writes one message.
pub async fn send(
    writer: &mut MessageWriter,
    message: &impl Serialize,
) -> Result<(), ServiceError> {
    let bytes = postcard::to_allocvec(message)?;
    writer.send(Bytes::from(bytes)).await?;
    Ok(())
}

/// Writes a pre-encoded postcard frame without re-encoding.
pub async fn send_raw(writer: &mut MessageWriter, bytes: Bytes) -> Result<(), ServiceError> {
    writer.send(bytes).await?;
    Ok(())
}

/// Reads the next raw frame without decoding, or `None` when the other side finished its stream.
pub async fn receive_raw(reader: &mut MessageReader) -> Result<Option<Bytes>, ServiceError> {
    match reader.next().await {
        Some(frame) => Ok(Some(frame?.freeze())),
        None => Ok(None),
    }
}

/// Reads the next message, or `None` when the other side finished its stream.
pub async fn receive<T: DeserializeOwned>(
    reader: &mut MessageReader,
) -> Result<Option<T>, ServiceError> {
    match reader.next().await {
        Some(frame) => Ok(Some(postcard::from_bytes(&frame?)?)),
        None => Ok(None),
    }
}
