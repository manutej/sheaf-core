//! SHC-010 traceability check: every requirement ID in `docs/SPEC.md` is either named in a Rust test
//! (outside the locked `crates/sheaf-contract/src/lib.rs` and outside this checker itself) or explicitly
//! marked `not-built-in-rust` in `docs/REQUIREMENTS-TRACE.md`. Also guards against `/home/` defaults in `python/m2`.
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .unwrap()
}

fn spec_requirement_ids(root: &Path) -> Vec<String> {
    let text = fs::read_to_string(root.join("docs/SPEC.md")).unwrap();
    let mut ids = Vec::new();
    for line in text.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("| R-") {
            if let Some(id_tail) = rest.split('|').next() {
                let id = format!("R-{}", id_tail.trim());
                if id
                    .chars()
                    .all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '-')
                {
                    ids.push(id);
                }
            }
        }
    }
    ids
}

fn rust_test_files(root: &Path) -> Vec<PathBuf> {
    let mut out = Vec::new();
    for entry in fs::read_dir(root.join("crates")).unwrap() {
        let tests_dir = entry.unwrap().path().join("tests");
        if !tests_dir.is_dir() {
            continue;
        }
        for file in fs::read_dir(tests_dir).unwrap() {
            let p = file.unwrap().path();
            if p.extension().and_then(|s| s.to_str()) == Some("rs")
                && p.file_name().and_then(|s| s.to_str()) != Some("requirements_trace.rs")
            {
                out.push(p);
            }
        }
    }
    out.sort();
    out
}

fn trace_table_statuses(root: &Path) -> BTreeMap<String, String> {
    let path = root.join("docs/REQUIREMENTS-TRACE.md");
    let Ok(text) = fs::read_to_string(path) else {
        return BTreeMap::new();
    };
    let mut map = BTreeMap::new();
    for line in text.lines() {
        let trimmed = line.trim();
        if !trimmed.starts_with("| R-") {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('|').map(str::trim).collect();
        if cols.len() >= 4 {
            map.insert(cols[1].to_string(), cols[2].to_string());
        }
    }
    map
}

#[test]
fn all_spec_requirements_are_traced_in_tests_or_marked_not_built() {
    let root = repo_root();
    let ids = spec_requirement_ids(&root);
    assert_eq!(
        ids.len(),
        24,
        "expected 24 R-* rows in docs/SPEC.md, got {}",
        ids.len()
    );

    let test_files = rust_test_files(&root);
    let mut covered_by_test: BTreeSet<String> = BTreeSet::new();
    for path in &test_files {
        let content = fs::read_to_string(path).unwrap();
        for id in &ids {
            if content.contains(id.as_str()) {
                covered_by_test.insert(id.clone());
            }
        }
    }

    let trace = trace_table_statuses(&root);
    let mut missing = Vec::new();
    let mut stale_not_built = Vec::new();
    for id in &ids {
        let in_test = covered_by_test.contains(id);
        let not_built = trace.get(id).map(String::as_str) == Some("not-built-in-rust");
        if !in_test && !not_built {
            missing.push(id.clone());
        }
        if in_test && not_built {
            stale_not_built.push(id.clone());
        }
    }
    assert!(
        missing.is_empty(),
        "SPEC requirement IDs neither in a Rust test nor marked not-built-in-rust: {missing:?}"
    );
    assert!(
        stale_not_built.is_empty(),
        "SPEC requirement IDs marked not-built-in-rust even though a Rust test covers them: {stale_not_built:?}"
    );
}

#[test]
fn python_m2_scripts_require_loader_without_home_defaults() {
    let root = repo_root();
    for rel in [
        "python/m2/m2_parity.py",
        "python/m2/test_m2_perf18_dtype.py",
    ] {
        let text = fs::read_to_string(root.join(rel)).unwrap();
        assert!(
            !text.contains("/home/box") && !text.contains("/home/claude"),
            "{rel} still contains a /home/ default path"
        );
    }
    let out = Command::new("python3")
        .arg(root.join("python/m2/m2_parity.py"))
        .env_remove("M2_LOADER")
        .output()
        .expect("run python3 python/m2/m2_parity.py");
    assert!(
        !out.status.success(),
        "m2_parity.py must fail when --loader / M2_LOADER is omitted"
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("M2_LOADER") || stderr.contains("--loader"),
        "expected clear loader message, got: {stderr}"
    );
}
