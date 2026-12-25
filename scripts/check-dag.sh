#!/usr/bin/env bash
set -euo pipefail

# Check crate dependency DAG (ADR-014):
#   cell -> {cohom, solve} -> cli; contract -> cli.
# Usage: scripts/check-dag.sh [solve_crate] [cell_crate] [contract_crate]

SOLVE_CRATE="${1:-sheaf-solve}"
CELL_CRATE="${2:-sheaf-cell}"
CONTRACT_CRATE="${3:-sheaf-contract}"
CARGO="${CARGO:-cargo}"

check_forbid() {
  local crate="$1"
  local pattern="$2"
  local message="$3"
  local tree
  local rc=0

  tree="$("$CARGO" tree -p "$crate" -e normal --prefix none --locked)"
  if [[ -z "$tree" ]]; then
    echo "cargo tree returned empty output for $crate" >&2
    exit 1
  fi
  grep -Eq "$pattern" <<< "$tree" || rc=$?
  if [[ "$rc" -eq 0 ]]; then
    echo "$message" >&2
    exit 1
  elif [[ "$rc" -ne 1 ]]; then
    echo "grep failed (exit $rc) checking $crate" >&2
    exit 1
  fi
}

check_forbid "$SOLVE_CRATE" '^sheaf-cohom' "sheaf-solve must not depend on sheaf-cohom"
check_forbid "$CELL_CRATE" '^sheaf-(contract|cohom|solve|cli) ' "sheaf-cell must be the bottom crate"
check_forbid "$CONTRACT_CRATE" '^faer ' "sheaf-contract must stay faer-free"
