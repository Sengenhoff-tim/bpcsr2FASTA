//! Partitioning of the query intervals into passes; accession ids.

use crate::model::{ACC_BYTES, Interval, decode_accs, dedup_accs, encode_acc, split_intervals};

fn iv(lower: i64, upper: i64) -> Interval {
    Interval { lower, upper }
}

fn bounds(groups: &[Vec<Interval>]) -> Vec<Vec<(i64, i64)>> {
    groups
        .iter()
        .map(|g| g.iter().map(|i| (i.lower, i.upper)).collect())
        .collect()
}

#[test]
fn equal_intervals_split_evenly() {
    let ivs: Vec<_> = (0..9).map(|i| iv(i * 100, i * 100 + 9)).collect();
    let groups = split_intervals(&ivs, 3);
    assert_eq!(groups.iter().map(Vec::len).collect::<Vec<_>>(), [3, 3, 3]);
    // contiguous and complete, nothing cut
    assert_eq!(groups.concat().len(), 9);
    assert!(
        groups
            .concat()
            .iter()
            .zip(&ivs)
            .all(|(a, b)| (a.lower, a.upper) == (b.lower, b.upper))
    );
}

#[test]
fn groups_balance_width_not_count() {
    // widths 30, 10, 10, 10, 30 of 90: thirds at 30 and 60
    let ivs = [
        iv(0, 29),
        iv(100, 109),
        iv(200, 209),
        iv(300, 309),
        iv(400, 429),
    ];
    assert_eq!(
        bounds(&split_intervals(&ivs, 3)),
        [
            vec![(0, 29)],
            vec![(100, 109), (200, 209), (300, 309)],
            vec![(400, 429)]
        ]
    );
}

#[test]
fn wide_intervals_are_never_cut() {
    // one interval holds almost all width: fewer groups than asked, none empty
    let ivs = [iv(0, 9), iv(100, 1099), iv(2000, 2009)];
    let groups = split_intervals(&ivs, 4);
    assert!(groups.len() < 4);
    assert!(groups.iter().all(|g| !g.is_empty()));
    assert_eq!(groups.concat().len(), 3);
    assert!(
        groups
            .concat()
            .iter()
            .any(|i| (i.lower, i.upper) == (100, 1099))
    );
}

#[test]
fn edge_cases() {
    assert!(split_intervals(&[], 3).is_empty());
    assert_eq!(bounds(&split_intervals(&[iv(5, 5)], 3)), [vec![(5, 5)]]);
    let ivs = [iv(0, 9), iv(20, 29)];
    assert_eq!(split_intervals(&ivs, 1).len(), 1);
    assert_eq!(split_intervals(&ivs, 0).len(), 1);
    assert_eq!(split_intervals(&ivs, 10).len(), 2);
}

#[test]
fn accession_ids_roundtrip() {
    let ids = [0, 1, 1 << 24, u32::MAX];
    let bytes: Vec<u8> = ids.iter().flat_map(|&id| encode_acc(id)).collect();
    assert_eq!(bytes.len(), ids.len() * ACC_BYTES);
    assert_eq!(decode_accs(&bytes).collect::<Vec<_>>(), ids);
}

#[test]
fn accession_lists_are_deduplicated() {
    let ids = [200u32, 2, 200, 1 << 20, 2, 0];
    let mut bytes: Vec<u8> = ids.iter().flat_map(|&id| encode_acc(id)).collect();
    dedup_accs(&mut bytes);
    assert_eq!(
        decode_accs(&bytes).collect::<Vec<_>>(),
        [0, 2, 200, 1 << 20]
    );
}

#[test]
fn query_index_starts_at_or_before_the_first_query_reaching_the_mass() {
    use crate::model::QueryIndex;
    let iv = |lower, upper| Interval { lower, upper };
    // one query spanning many buckets, then two in one bucket
    let queries = [iv(5, 42), iv(50, 51), iv(53, 54)];
    let index = QueryIndex::with_bucket(queries.into(), 4);
    for mass in -10..70 {
        let first = queries.iter().position(|q| q.upper >= mass).unwrap_or(3);
        let start = index.start(mass);
        assert!(start <= first, "mass {mass}: start {start} past {first}");
        // the index skips everything ending below the mass's bucket
        assert!(queries[..start].iter().all(|q| q.upper < mass));
    }
    assert_eq!(index.start(1_000), 3);
    let empty = QueryIndex::with_bucket(Box::new([]), 4);
    assert_eq!(
        (empty.start(-1), empty.start(0), empty.start(1_000)),
        (0, 0, 0)
    );
    // production width (1 Da): these small masses all share bucket 0
    let index = QueryIndex::new(queries.into());
    assert_eq!((index.start(50), index.start(1_000_000_000_000)), (0, 3));
}
