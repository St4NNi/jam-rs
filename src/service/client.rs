//! Remote searches: one search sent to a server, its messages read as they arrive.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ServiceError;
use super::protocol::{
    ALPN, AlignReply, AlignTask, MessageReader, MessageWriter, RawReplyKind, Reply, SearchRequest,
    WireRequest, classify_reply_frame, framed, receive, receive_raw, send,
};
use crate::storage::lock;
use iroh::endpoint::Connection;
use iroh::{Endpoint, EndpointAddr, EndpointId};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};
use tokio_util::bytes::Bytes;

/// The messages of one search. Dropping it stops the stream, which stops the search.
pub struct Answer {
    reader: MessageReader,
    connection: Connection,
}

/// Bidirectional stream for a coordinator-to-peer `PeerSearch`, keeping `writer` open for
/// `PeerCommand` work-stealing responses.
pub(super) struct PeerStream {
    pub(super) writer: MessageWriter,
    pub(super) answer: Answer,
}

/// Persistent QUIC connection pool to peer servers, keyed by peer `EndpointId`.
#[derive(Default)]
pub struct PeerPool {
    slots: Mutex<HashMap<EndpointId, Arc<tokio::sync::Mutex<Option<Connection>>>>>,
}

impl PeerPool {
    pub fn new() -> Self {
        Self::default()
    }

    fn slot(&self, id: EndpointId) -> Arc<tokio::sync::Mutex<Option<Connection>>> {
        let mut slots = lock(&self.slots);
        Arc::clone(slots.entry(id).or_default())
    }

    /// Returns a live pooled connection to `peer`, connecting on demand.
    pub async fn connect(
        &self,
        endpoint: &Endpoint,
        peer: &EndpointAddr,
    ) -> Result<Connection, ServiceError> {
        let slot = self.slot(peer.id);
        let mut guard = slot.lock().await;
        if let Some(connection) = guard.as_ref()
            && connection.close_reason().is_none()
        {
            return Ok(connection.clone());
        }
        let connection = endpoint.connect(peer.clone(), ALPN).await?;
        *guard = Some(connection.clone());
        Ok(connection)
    }

    /// Drops a cached connection if it matches `broken` so the next call reconnects.
    pub(super) async fn drop_if_same(&self, id: EndpointId, broken: &Connection) {
        let slot = self.slot(id);
        let mut guard = slot.lock().await;
        if guard
            .as_ref()
            .is_some_and(|cached| cached.stable_id() == broken.stable_id())
        {
            *guard = None;
        }
    }

    /// Sends `request` to `peer` over a pooled connection, transparently reconnecting once if the
    /// cached connection was closed or reset.
    pub async fn search(
        &self,
        endpoint: &Endpoint,
        peer: EndpointAddr,
        request: &SearchRequest,
    ) -> Result<Answer, ServiceError> {
        let first = self.connect(endpoint, &peer).await?;
        match search_on(first.clone(), request).await {
            Ok(answer) => Ok(answer),
            Err(_) => {
                self.drop_if_same(peer.id, &first).await;
                let fresh = self.connect(endpoint, &peer).await?;
                search_on(fresh, request).await
            }
        }
    }

    /// Sends a steal-capable `PeerSearch` request to `peer` over a pooled connection, keeping the
    /// coordinator-to-peer send half open for `PeerCommand` frames.
    pub(super) async fn search_peer(
        &self,
        endpoint: &Endpoint,
        peer: EndpointAddr,
        request: &SearchRequest,
    ) -> Result<PeerStream, ServiceError> {
        let first = self.connect(endpoint, &peer).await?;
        match search_peer_on(first.clone(), request).await {
            Ok(stream) => Ok(stream),
            Err(_) => {
                self.drop_if_same(peer.id, &first).await;
                let fresh = self.connect(endpoint, &peer).await?;
                search_peer_on(fresh, request).await
            }
        }
    }

    /// Dispatches one stolen stage-3 `AlignTask` to `peer` over a pooled connection,
    /// transparently reconnecting once if the cached connection was closed or reset.
    pub async fn align_task(
        &self,
        endpoint: &Endpoint,
        peer: EndpointAddr,
        task: &AlignTask,
    ) -> Result<AlignReply, ServiceError> {
        let first = self.connect(endpoint, &peer).await?;
        match align_task_on(first.clone(), task).await {
            Ok(reply) => Ok(reply),
            Err(_) => {
                self.drop_if_same(peer.id, &first).await;
                let fresh = self.connect(endpoint, &peer).await?;
                align_task_on(fresh, task).await
            }
        }
    }

    /// Number of currently cached peer connections (for tests).
    #[cfg(test)]
    pub(crate) fn cached_count(&self) -> usize {
        lock(&self.slots).len()
    }
}

/// Sends `request` over an existing QUIC connection on a new bidirectional stream.
pub async fn search_on(
    connection: Connection,
    request: &SearchRequest,
) -> Result<Answer, ServiceError> {
    let (send_half, receive_half) = connection.open_bi().await?;
    let (mut writer, reader) = framed(send_half, receive_half);
    send(&mut writer, &WireRequest::Search(request.clone())).await?;
    writer.get_mut().finish()?;
    Ok(Answer { reader, connection })
}

/// Sends a steal-capable `PeerSearch` over an existing QUIC connection, keeping `writer` open.
async fn search_peer_on(
    connection: Connection,
    request: &SearchRequest,
) -> Result<PeerStream, ServiceError> {
    let (send_half, receive_half) = connection.open_bi().await?;
    let (mut writer, reader) = framed(send_half, receive_half);
    send(&mut writer, &WireRequest::PeerSearch(request.clone())).await?;
    Ok(PeerStream {
        writer,
        answer: Answer { reader, connection },
    })
}

/// Sends one stolen `AlignTask` over an existing QUIC connection and awaits its single reply.
async fn align_task_on(
    connection: Connection,
    task: &AlignTask,
) -> Result<AlignReply, ServiceError> {
    let (send_half, receive_half) = connection.open_bi().await?;
    let (mut writer, mut reader) = framed(send_half, receive_half);
    send(&mut writer, &WireRequest::Align(task.clone())).await?;
    writer.get_mut().finish()?;
    receive(&mut reader).await?.ok_or(ServiceError::EndedEarly)
}

/// Sends `request` to the server at `server` on its own connection and stream.
pub async fn search(
    endpoint: &Endpoint,
    server: EndpointAddr,
    request: &SearchRequest,
) -> Result<Answer, ServiceError> {
    let connection = endpoint.connect(server, ALPN).await?;
    search_on(connection, request).await
}

impl Answer {
    /// Underlying QUIC connection carrying this answer stream.
    pub(super) fn connection(&self) -> &Connection {
        &self.connection
    }

    /// The next record message, or `None` after the end. A refusal, or a stream that ends
    /// without its end message, is an error.
    pub async fn next(&mut self) -> Result<Option<Reply>, ServiceError> {
        match receive(&mut self.reader).await? {
            Some(Reply::End) => Ok(None),
            Some(Reply::Refused { reason }) => Err(ServiceError::Refused(reason)),
            Some(reply) => Ok(Some(reply)),
            None => Err(ServiceError::EndedEarly),
        }
    }

    /// The next raw postcard frame with its classification, or `None` after `Reply::End`.
    /// Decodes only `End` and `Refused` control frames so record/summary frames can be forwarded
    /// without decode and re-encode.
    pub async fn next_raw(&mut self) -> Result<Option<(RawReplyKind, Bytes)>, ServiceError> {
        let Some(frame) = receive_raw(&mut self.reader).await? else {
            return Err(ServiceError::EndedEarly);
        };
        match classify_reply_frame(&frame) {
            RawReplyKind::End => match postcard::from_bytes::<Reply>(&frame)? {
                Reply::End => Ok(None),
                Reply::Refused { reason } => Err(ServiceError::Refused(reason)),
                _ => Ok(Some((RawReplyKind::Record, frame))),
            },
            RawReplyKind::Refused => match postcard::from_bytes::<Reply>(&frame)? {
                Reply::Refused { reason } => Err(ServiceError::Refused(reason)),
                Reply::End => Ok(None),
                _ => Ok(Some((RawReplyKind::Record, frame))),
            },
            kind @ (RawReplyKind::Record | RawReplyKind::Summary | RawReplyKind::StealOffer) => {
                Ok(Some((kind, frame)))
            }
            // All 9 `Reply` variants (0..=8) canonically encode as a single leading byte.
            // Reject unknown or non-canonical varint discriminants without decoding the payload
            // so a hostile frame like `[0x88, 0x00, ...]` cannot bypass `MAX_STEAL_OFFER_BYTES`.
            RawReplyKind::Unknown => Err(ServiceError::Io(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "unknown or non-canonical reply discriminant",
            ))),
        }
    }
}
