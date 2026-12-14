//! The query as stage 3 uses it: its bases and its anchor tables, built once and shared by all
//! workers.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::{AlignStageConfig, AlignStageError};
use crate::align::{BatchKmers, Interval, QueryTable, TableScratch};

/// The query bases in upper case and the tables of its k-mers. Built once per query; all
/// workers share it.
pub struct PreparedQuery {
    /// The k-mers that pass the entropy limit, for anchors and chains.
    pub(super) table: QueryTable,
    /// The low-complexity k-mers, left to dense walks; `None` when the query has none.
    pub(super) low: Option<QueryTable>,
    /// Low-complexity query stretches, sorted and disjoint; they count toward no coverage in the
    /// decision. Empty from `new`; the search sets them.
    pub low_complexity: Vec<Interval>,
}

impl PreparedQuery {
    /// Prepares `query`, linear or circular, with the anchor settings of `config`. Bases are
    /// taken in upper case; other bytes such as IUPAC codes stay, as packed sequences keep them.
    pub fn new(
        query: &[u8],
        circular: bool,
        config: &AlignStageConfig,
    ) -> Result<Self, AlignStageError> {
        Self::new_for_walks(query, circular, config, true)
    }

    /// As [`Self::new`], without Rayon so callers holding a lock inside a Rayon pool cannot
    /// self-deadlock through work stealing.
    pub(crate) fn new_serial(
        query: &[u8],
        circular: bool,
        config: &AlignStageConfig,
    ) -> Result<Self, AlignStageError> {
        config.validate()?;
        if query.is_empty() {
            return Err(AlignStageError::EmptyQuery);
        }
        let bases = query.to_ascii_uppercase();
        let (table, low) =
            QueryTable::split_serial(&bases, circular, config.anchors, config.chains)?;
        Ok(Self {
            table,
            low: (low.max_occurrences() > 0).then_some(low),
            low_complexity: Vec::new(),
        })
    }

    /// Prepares `query`, linear or circular, with the anchor settings of `config`, skipping
    /// construction of the low-complexity anchor table when `low_complexity_walks` is false.
    pub fn new_for_walks(
        query: &[u8],
        circular: bool,
        config: &AlignStageConfig,
        low_complexity_walks: bool,
    ) -> Result<Self, AlignStageError> {
        config.validate()?;
        if query.is_empty() {
            return Err(AlignStageError::EmptyQuery);
        }
        let bases = query.to_ascii_uppercase();
        let (table, low) = QueryTable::split_optional(
            &bases,
            circular,
            config.anchors,
            config.chains,
            low_complexity_walks,
        )?;
        Ok(Self {
            table,
            low: low.filter(|low| low.max_occurrences() > 0),
            low_complexity: Vec::new(),
        })
    }

    /// Prepares `query` reusing `scratch` allocations and selecting parallel or serial table build.
    pub(crate) fn build_into(
        query: &[u8],
        circular: bool,
        config: &AlignStageConfig,
        low_complexity_walks: bool,
        parallel: bool,
        scratch: &mut TableScratch,
    ) -> Result<Self, AlignStageError> {
        config.validate()?;
        if query.is_empty() {
            return Err(AlignStageError::EmptyQuery);
        }
        let (table, low) = QueryTable::build_into(
            query,
            circular,
            config.anchors,
            config.chains,
            low_complexity_walks,
            parallel,
            scratch,
        )?;
        Ok(Self {
            table,
            low: low.filter(|low| low.max_occurrences() > 0),
            low_complexity: Vec::new(),
        })
    }

    pub(crate) fn bases_only(
        query: &[u8],
        config: &AlignStageConfig,
        parallel: bool,
        scratch: &mut TableScratch,
    ) -> Result<Self, AlignStageError> {
        config.validate()?;
        if query.is_empty() {
            return Err(AlignStageError::EmptyQuery);
        }
        let batch = BatchKmers::scan(query, config.anchors, config.chains, parallel, scratch)?;
        Ok(Self {
            table: batch.into_table(scratch),
            low: None,
            low_complexity: Vec::new(),
        })
    }

    pub(crate) fn batch(&mut self) -> Option<&BatchKmers> {
        self.table.batch()
    }

    /// Returns the main query-table allocations to `scratch` for reuse by the next batch.
    pub(crate) fn recycle(self, scratch: &mut TableScratch) {
        self.table.recycle(scratch);
    }

    /// Drops the low-complexity k-mers, so that their copies give no dense walks.
    pub fn skip_low_complexity_walks(&mut self) {
        self.low = None;
    }

    /// The query bases, in upper case.
    pub fn bases(&self) -> &[u8] {
        self.table.query()
    }

    /// The anchor and chaining table built for this query.
    pub(crate) fn table(&self) -> &QueryTable {
        &self.table
    }

    pub(crate) fn low_table(&self) -> Option<&QueryTable> {
        self.low.as_ref()
    }

    /// The number of query bases.
    pub fn length(&self) -> u64 {
        u64::from(self.table.query_length())
    }

    /// Whether the query is circular.
    pub fn circular(&self) -> bool {
        self.table.circular()
    }

    /// Checks that the query was prepared with the anchor settings of `config`.
    pub(super) fn check(&self, config: &AlignStageConfig) -> Result<(), AlignStageError> {
        if self.table.anchors() != config.anchors || self.table.chains() != config.chains {
            return Err(AlignStageError::InvalidConfig(
                "the query was prepared with other anchor settings",
            ));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn queries_upper_case() {
        let config = AlignStageConfig::default();
        let query = PreparedQuery::new(b"acgtRYacgt", true, &config).unwrap();
        assert_eq!(query.bases(), b"ACGTRYACGT");
        assert_eq!(query.length(), 10);
        assert!(query.circular());
        assert!(query.low.is_none());
        assert!(PreparedQuery::new(b"", false, &config).is_err());
        let homopolymer = PreparedQuery::new(&[b'A'; 100], false, &config).unwrap();
        assert!(homopolymer.low.is_some());
        homopolymer.check(&config).unwrap();
        let mut other = config;
        other.anchors.a = 17;
        assert!(homopolymer.check(&other).is_err());
    }

    #[test]
    fn scratch_uppercase() {
        let config = AlignStageConfig::default();
        let mut scratch = TableScratch::default();
        let bases = b"acgtacgtacgtacgtRYaaaaaaaaaaaaaaaa";
        for low in [false, true] {
            for circular in [false, true] {
                let built =
                    PreparedQuery::build_into(bases, circular, &config, low, false, &mut scratch)
                        .unwrap();
                assert_eq!(built.bases(), bases.to_ascii_uppercase());
                assert_eq!(
                    built.low.as_ref().map(QueryTable::query),
                    low.then(|| built.bases())
                );
                built.recycle(&mut scratch);
            }
        }
    }

    #[test]
    fn new_for_walks_matches_skip() {
        use crate::align::window_chains;
        use crate::test_support::{random_bases, rng};

        let config = AlignStageConfig::default();
        let mixed = [
            random_bases(&mut rng(41), 600),
            vec![b'A'; 200],
            random_bases(&mut rng(42), 600),
            b"AT".repeat(80),
        ]
        .concat();
        let window = [mixed.clone(), mixed[..200].to_vec()].concat();
        for circular in [false, true] {
            let mut skipped = PreparedQuery::new(&mixed, circular, &config).unwrap();
            assert!(skipped.low.is_some());
            skipped.skip_low_complexity_walks();
            let direct = PreparedQuery::new_for_walks(&mixed, circular, &config, false).unwrap();
            assert_eq!(direct.bases(), skipped.bases());
            assert_eq!(direct.length(), skipped.length());
            assert_eq!(direct.circular(), skipped.circular());
            assert!(direct.low.is_none());
            assert_eq!(
                direct.table.max_occurrences(),
                skipped.table.max_occurrences()
            );
            let (mut a, mut b) = (Vec::new(), Vec::new());
            let left = window_chains(
                &skipped.table,
                &window,
                &mut a,
                config.max_dense_bytes,
                config.max_examined,
                &|| false,
            )
            .unwrap();
            let right = window_chains(
                &direct.table,
                &window,
                &mut b,
                config.max_dense_bytes,
                config.max_examined,
                &|| false,
            )
            .unwrap();
            assert_eq!(a, b);
            assert_eq!(left.chains, right.chains);
            assert_eq!(left.dense_above, right.dense_above);
            let with_walks = PreparedQuery::new_for_walks(&mixed, circular, &config, true).unwrap();
            assert!(with_walks.low.is_some());
        }
    }
}
