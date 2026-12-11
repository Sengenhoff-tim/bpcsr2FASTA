use tempfile::tempdir;

use super::RunRecord;
use crate::process_graphs::utilities::Interval;

fn record() -> RunRecord {
    RunRecord {
        max_vars: 3,
        max_ptms: 1,
        max_missed_cleavages: 30,
        intervals: vec![
            Interval {
                lower: 500_000_000_000,
                upper: 500_000_000_001,
            },
            Interval {
                lower: 600_123_456_789,
                upper: i64::MAX,
            },
        ],
    }
}

#[test]
fn run_record_roundtrips_exactly() {
    let dir = tempdir().unwrap();
    assert_eq!(
        RunRecord::read(dir.path()).unwrap(),
        None,
        "older runs have none"
    );
    record().write(dir.path()).unwrap();
    assert_eq!(RunRecord::read(dir.path()).unwrap(), Some(record()));
}

#[test]
fn malformed_run_records_are_refused() {
    let dir = tempdir().unwrap();
    let path = dir.path().join(super::RUN_PARAMS_FILE);
    let full = "max_vars=3\nmax_ptms=1\nmax_missed_cleavages=30\ninterval=1,2\n";
    for bad in [
        "max_vars=3\nmax_ptms=1\ninterval=1,2\n", // missing key
        "max_vars=x\nmax_ptms=1\nmax_missed_cleavages=30\n", // not a number
        &format!("{full}interval=5,4\n"),         // empty interval
        &format!("{full}interval=0,1\n"),         // not sorted
        &format!("{full}speed=fast\n"),           // unknown key
        &format!("{full}interval\n"),             // no '='
    ] {
        std::fs::write(&path, bad).unwrap();
        assert!(RunRecord::read(dir.path()).is_err(), "{bad:?}");
    }
    std::fs::write(&path, format!("# comment\n\n{full}")).unwrap();
    assert!(RunRecord::read(dir.path()).unwrap().is_some());
}
