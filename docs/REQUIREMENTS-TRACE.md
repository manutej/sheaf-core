# SPEC v1.18 Requirement Traceability (Rust)

Maps all 24 `R-*` requirements from [SPEC.md](SPEC.md) to their Rust test coverage in this repository, or marks them `not-built-in-rust` when they belong solely to the FRONTIER gate / private corpus / Python spec builder. Enforced by `crates/sheaf-cli/tests/requirements_trace.rs`.

Note: `crates/sheaf-contract/src/lib.rs` is locked and byte-identical to the FRONTIER gated crate, so traceability below points to Rust tests outside that file (alongside the locked crate's own unit tests where applicable).

| ID | Status | Rust test coverage / reason |
|---|---|---|
| R-SCHEMA-01 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_mutation_table` (114-row shared table via `sheaf_cli::m1::analyze`) |
| R-DIM-02 | tested | `crates/sheaf-cell/tests/adversarial.rs::check_edges_refuses_each_bad_edge`, `m1_error_messages_carry_spec_prefixes`; `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_mutation_table` |
| R-TYPE-03 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_mutation_table` |
| R-NONID-04 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_path_follows_r_nonid_04`, `m1_parity_mutation_table` |
| R-PROV-04 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_mutation_table` |
| R-STATUS-05 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_mutation_table` |
| R-CLAIM-01 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_mutation_table` |
| R-ORIENT-01 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_mutation_table` |
| R-ID-01 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_mutation_table` |
| R-FINITE-01 | tested | `crates/sheaf-cell/tests/adversarial.rs::check_edges_refuses_each_bad_edge`, `m1_error_messages_carry_spec_prefixes` |
| R-COB-06 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_random_and_edge_cases`; `crates/sheaf-cli/tests/contract_parity.rs::m1_discord_equals_cohom_coboundary_per_edge` |
| R-LAP-07 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_random_and_edge_cases` (L = δᵀδ parity, symmetry, PSD floor) |
| R-H0-08 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_random_and_edge_cases`, `m1_h0_requires_contract_policy`; `crates/sheaf-cohom/tests/adversarial.rs::m1_h0_invariant_under_explicit_zeros` |
| R-ENERGY-09 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_random_and_edge_cases`, `m1_parity_spec_fixture`; `crates/sheaf-cli/tests/contract_parity.rs::m1_discord_equals_cohom_coboundary_per_edge` |
| R-META-10 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_metamorphic_properties_r_meta_10_11_12` |
| R-META-11 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_metamorphic_properties_r_meta_10_11_12` |
| R-META-12 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_metamorphic_properties_r_meta_10_11_12` |
| R-GOLD-16 | not-built-in-rust | Private frozen Notion research-graph `spec.json` is not shipped in this repo (`fixtures/m1/spec.json` is synthetic; see `README.md`). |
| R-PERF-18 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_perf_18_dense_caps_enforced` (`MAX_DENSE_DIM` / `MAX_DENSE_BYTES` dense-cap guards; Python-ref timing & sparse-storage admission stay in Python/gate). |
| R-DETECT-19 | not-built-in-rust | Semantic stalk encoding (`s`, `a`, gain `g = 4`, `> 0.5` flag) lives in FRONTIER's spec builder / contradiction detector (`build_spec.py` / `contradictions.py`), not in `sheaf-core`. |
| R-RUST-20 | tested | `crates/sheaf-cli/tests/m1_parity.rs::m1_parity_spec_fixture` (plus locked `crates/sheaf-contract/src/lib.rs` tests) |
| R-LOCK-21 | not-built-in-rust | FRONTIER gate lock manifest (`LOCK.public`, `LOCK.env`, `envlock.sh`, closed-world check); CI here only verifies `crates/sheaf-contract/src/lib.rs` sha256. |
| R-GATE-22 | not-built-in-rust | FRONTIER gate runner (`contract/conform.sh`, bubblewrap/seccomp sandbox, nonce runner). |
| R-DATA-23 | not-built-in-rust | FRONTIER corpus validator (`tools/contract/validate.py --strict --models` on Notion/wiki corpus). |
