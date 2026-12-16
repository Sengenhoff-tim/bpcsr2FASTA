//! Intervals (merging, splitting into passes), accession ids and residue codes.

use crate::model::{
    ACC_BYTES, Interval, WEIGHT_FACTOR, decode_accs, dedup_accs, encode_acc, encode_residue,
    merge_intervals, pack_codes_into, split_intervals, unpack_into,
};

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

// ---- single intervals ----

#[test]
fn intervals_overlap_with_inclusive_bounds() {
    assert!(iv(1, 5).overlaps(&iv(5, 9)), "touching at a bound");
    assert!(iv(1, 9).overlaps(&iv(3, 4)), "contained");
    assert!(iv(3, 3).overlaps(&iv(3, 3)));
    assert!(!iv(1, 4).overlaps(&iv(5, 9)));
    assert!(!iv(5, 9).overlaps(&iv(1, 4)));
}

#[test]
fn clamp_validate_and_display() {
    let mut a = iv(-5, 50);
    a.clamp(0, 20);
    assert_eq!(a, iv(0, 20));
    let mut outside = iv(30, 40);
    outside.clamp(0, 20);
    assert_eq!(
        outside,
        iv(20, 20),
        "an interval above the bounds shrinks to the bound"
    );

    assert!(iv(3, 3).validate().is_ok());
    let err = iv(4, 3).validate().unwrap_err().to_string();
    assert!(err.contains("lower bound above upper bound"), "{err}");

    let da = |x: f64| (x * WEIGHT_FACTOR as f64) as i64;
    assert_eq!(iv(da(500.0), da(600.25)).to_string(), "500..600.25");
}

// ---- merging ----

#[test]
fn merge_sorts_and_merges_overlapping_intervals() {
    assert!(merge_intervals(Vec::new()).is_empty());
    assert_eq!(*merge_intervals(vec![iv(3, 4)]), [iv(3, 4)]);
    let merged = merge_intervals(vec![
        iv(20, 30),
        iv(1, 5),
        iv(5, 8),   // touches the previous one
        iv(2, 3),   // contained
        iv(9, 10),  // adjacent but not overlapping: stays apart
        iv(25, 40), // overlaps the first
    ]);
    assert_eq!(*merged, [iv(1, 8), iv(9, 10), iv(20, 40)]);
    // the result is sorted and disjoint, as QueryIndex requires
    assert!(merged.windows(2).all(|w| w[0].upper < w[1].lower));
}

// ---- residue codes ----

#[test]
fn every_residue_letter_roundtrips() {
    let letters = b"ACDEFGHIKLMNPQRSTVWYBZXUOJ";
    let codes: Vec<u8> = letters
        .iter()
        .map(|&c| encode_residue(c).unwrap())
        .collect();
    assert!(codes.iter().all(|&c| (1..=26).contains(&c)), "{codes:?}");
    let mut sorted = codes.clone();
    sorted.sort();
    sorted.dedup();
    assert_eq!(sorted.len(), letters.len(), "codes are distinct");

    let (mut packed, mut back) = (Vec::new(), Vec::new());
    pack_codes_into(&mut packed, codes.iter().copied());
    assert_eq!(
        packed.len(),
        (letters.len() * 5).div_ceil(8),
        "5 bits per residue"
    );
    unpack_into(&mut back, packed.iter().copied());
    assert_eq!(back, letters);
}

#[test]
fn non_residue_bytes_have_no_code() {
    for c in [b'a', b'*', b'-', b'0', b' ', 0u8, 0xff] {
        assert_eq!(encode_residue(c), None, "{:?}", c as char);
    }
}
