#!/usr/bin/env bash
set -uo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DAG_SCRIPT="$REPO_ROOT/scripts/check-dag.sh"
CI_YML="$REPO_ROOT/.github/workflows/ci.yml"

pass=0
fail=0

assert_ok() {
  local name="$1"
  shift
  if "$@"; then
    echo "PASS: $name"
    pass=$((pass + 1))
  else
    echo "FAIL: $name (expected exit 0, got $?)"
    fail=$((fail + 1))
  fi
}

assert_fail() {
  local name="$1"
  shift
  if "$@"; then
    echo "FAIL: $name (expected non-zero exit, got 0)"
    fail=$((fail + 1))
  else
    echo "PASS: $name (failed as expected, exit $?)"
    pass=$((pass + 1))
  fi
}

cd "$REPO_ROOT"

# 1. Real crate names must pass
assert_ok "real crate names pass DAG check" "$DAG_SCRIPT"

# 2. Misspelt crate names must fail
assert_fail "misspelt solve crate fails DAG check" "$DAG_SCRIPT" sheaf-solv sheaf-cell sheaf-contract
assert_fail "misspelt cell crate fails DAG check" "$DAG_SCRIPT" sheaf-solve sheaf-cel sheaf-contract
assert_fail "misspelt contract crate fails DAG check" "$DAG_SCRIPT" sheaf-solve sheaf-cell sheaf-contrct

# 3. Failing cargo command must fail
assert_fail "failing cargo tree fails DAG check" env CARGO=false "$DAG_SCRIPT"

# 4. Empty cargo tree output must fail
EMPTY_STUB="$(mktemp)"
trap 'rm -f "$EMPTY_STUB"' EXIT
printf '#!/usr/bin/env bash\nexit 0\n' > "$EMPTY_STUB"
chmod +x "$EMPTY_STUB"
assert_fail "empty cargo tree output fails DAG check" env CARGO="$EMPTY_STUB" "$DAG_SCRIPT"

# 5. Known forbidden dependencies must still fail
assert_fail "forbidden dep (sheaf-cli as solve) fails DAG check" "$DAG_SCRIPT" sheaf-cli sheaf-cell sheaf-contract
assert_fail "forbidden dep (sheaf-cli as cell) fails DAG check" "$DAG_SCRIPT" sheaf-solve sheaf-cli sheaf-contract
assert_fail "forbidden dep (sheaf-cli as contract) fails DAG check" "$DAG_SCRIPT" sheaf-solve sheaf-cell sheaf-cli

# 6. ci.yml rust job must not have continue-on-error; ci.yml must not have (advisory) for fmt/clippy, and must call check-dag.sh
RUST_JOB_BLOCK="$(awk '
  /^jobs:[[:space:]]*(#.*)?$/ { in_jobs = 1; next }
  in_jobs && /^[^[:space:]#]/ { in_jobs = 0 }
  in_jobs && /^  rust:[[:space:]]*(#.*)?$/ { in_rust = 1; print; next }
  in_rust && (/^  [^[:space:]#]/ || /^[^[:space:]#]/) { exit }
  in_rust { print }
' "$CI_YML")"
assert_ok "ci.yml rust job block found" test -n "$RUST_JOB_BLOCK"
assert_fail "ci.yml rust job has no continue-on-error" grep -q 'continue-on-error' <<< "$RUST_JOB_BLOCK"
assert_fail "ci.yml has no (advisory) steps" grep -q '(advisory)' "$CI_YML"
assert_ok "ci.yml invokes scripts/check-dag.sh" grep -q 'scripts/check-dag.sh' "$CI_YML"

echo "Summary: $pass passed, $fail failed"
[[ "$fail" -eq 0 ]]
