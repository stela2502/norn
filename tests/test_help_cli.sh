#!/usr/bin/env bash
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
if ! nextflow run "$repo" --help > help.log 2>&1; then
    cat help.log >&2
    exit 1
fi
for expected in 'Norn - single-cell sequencing workflow' '--splice_index' '--container'; do
    if ! grep -Fq -- "$expected" help.log; then
        cat help.log >&2
        echo "Missing help text: $expected" >&2
        exit 1
    fi
done
echo 'Norn CLI help test passed'
