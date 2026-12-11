//! The test fixture shared with the integration tests (`tests/common/fixture.rs`): random
//! and hand-built graphs, their `.bpcsr` bytes and a naive reference traversal.

pub(crate) use crate::model::Interval;

#[path = "../tests/common/fixture.rs"]
pub(crate) mod fixture;
