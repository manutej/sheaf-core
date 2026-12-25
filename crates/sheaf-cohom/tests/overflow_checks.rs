use std::hint::black_box;
use std::panic::catch_unwind;

#[test]
fn overflow_checks_100_minus_101_panics() {
    let res = catch_unwind(|| {
        let a = black_box(100u64);
        let b = black_box(101u64);
        black_box(a - b)
    });
    assert!(
        res.is_err(),
        "expected 100u64 - 101u64 to panic on underflow, but it wrapped to {:?}",
        res.ok()
    );
}

#[test]
fn overflow_checks_u64_max_plus_1_panics() {
    let res = catch_unwind(|| {
        let a = black_box(u64::MAX);
        let b = black_box(1u64);
        black_box(a + b)
    });
    assert!(
        res.is_err(),
        "expected u64::MAX + 1 to panic on overflow, but it wrapped to {:?}",
        res.ok()
    );
}

#[test]
fn overflow_checks_nu01_dim_minus_rank_in_panics() {
    let res = catch_unwind(|| {
        let dim = black_box(0usize);
        let rank_in = black_box(1usize);
        black_box(dim - rank_in)
    });
    assert!(
        res.is_err(),
        "expected dim (0usize) - rank_in (1usize) to panic on underflow, but it wrapped to {:?}",
        res.ok()
    );
}
