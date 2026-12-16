//! Log wording helpers and the thread helpers' results.

use anyhow::bail;

use super::{count, join, join_all, spawn, spawn_scoped};

#[test]
fn count_pluralizes_unless_one() {
    assert_eq!(count(0u64, "graph"), "0 graphs");
    assert_eq!(count(1usize, "graph"), "1 graph");
    assert_eq!(count(2u32, "graph"), "2 graphs");
    assert_eq!(count(u64::MAX, "peptide"), format!("{} peptides", u64::MAX));
    // values that don't fit a u64 count as the largest one
    assert_eq!(count(u128::MAX, "graph"), format!("{} graphs", u64::MAX));
    // words ending in a hissing sound take "es"
    assert_eq!(count(2usize, "pass"), "2 passes");
    assert_eq!(count(1usize, "pass"), "1 pass");
    assert_eq!(count(3usize, "batch"), "3 batches");
    assert_eq!(count(2usize, "accession id"), "2 accession ids");
}

#[test]
fn join_returns_the_thread_result() {
    let ok = spawn("adder", || Ok(2 + 3)).unwrap();
    assert_eq!(join(ok).unwrap(), 5);

    let failed = spawn("reader", || -> anyhow::Result<()> { bail!("input gone") }).unwrap();
    assert_eq!(join(failed).unwrap_err().to_string(), "input gone");
}

#[test]
fn join_names_a_panicked_thread() {
    let handle = spawn("output", || -> anyhow::Result<()> { panic!("boom") }).unwrap();
    assert_eq!(join(handle).unwrap_err().to_string(), "output panicked");
}

#[test]
fn join_all_keeps_the_spawn_order() {
    let results = std::thread::scope(|s| {
        let handles = (0..8)
            .map(|i| spawn_scoped(s, format!("worker {i}"), move || Ok(i * 10)).unwrap())
            .collect();
        join_all(handles)
    });
    assert_eq!(results.unwrap(), (0..8).map(|i| i * 10).collect::<Vec<_>>());
}

#[test]
fn join_all_reports_a_panicked_pass_thread() {
    let result = std::thread::scope(|s| {
        let handles = vec![
            spawn_scoped(s, "worker 0".into(), || Ok(1)).unwrap(),
            spawn_scoped(s, "worker 1".into(), || -> anyhow::Result<i32> {
                panic!("boom")
            })
            .unwrap(),
        ];
        join_all(handles)
    });
    assert_eq!(result.unwrap_err().to_string(), "pipeline thread panicked");
}
