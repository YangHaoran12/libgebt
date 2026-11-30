#!/bin/sh
# Regenerates one golden file from kynema-fmb. Run this whenever a case definition changes on
# either side, and record the new measured worst-case in xval/README.md.
#
#   ./regenerate.sh <case> [rtol] [atol] [step_gap]
#
# The integers written as "# tol:" are the acceptance criterion used by the libgebt-side test:
#   |libgebt - kynema| <= atol + rtol * |kynema|
# They must be derived from the measured worst case (README), never guessed: a tolerance that is
# too tight fails on round-off, one that is too loose stops detecting real regressions.
set -eu

case_name=${1:?usage: regenerate.sh <case> [rtol] [atol] [step_gap]}
rtol=${2:-1e-6}
atol=${3:-1e-8}
step_gap=${4:-1}

here=$(cd "$(dirname "$0")" && pwd)
src="$here/gen_$case_name.cpp"
if [ ! -f "$src" ]; then
    echo "regenerate.sh: no generator at $src" >&2
    exit 1
fi

mkdir -p "$here/bin" "$here/../data"
bin="$here/bin/gen_$case_name"
sh "$here/build.sh" "$src" "$bin"

# Cases that read upstream test data need to know where it lives (see xval/README.md).
repo_root=$(cd "$here/../../.." && pwd)
kynema_tests=${GEBT_KYNEMA_TESTS:-"$repo_root/.refsrc/kynema-fmb-be5bd1b-tests"}
export GEBT_XVAL_DATA_DIR="$here/../data"
export GEBT_XVAL_IEA15MW_YAML="$kynema_tests/regression_tests/interfaces/interfaces_test_files/IEA-15-240-RWT.yaml"

out="$here/../golden/$case_name.tsv"
mkdir -p "$(dirname "$out")"
{
    echo "# case: $case_name"
    echo "# upstream: kynema-fmb be5bd1b (vendor/kynema-fmb-be5bd1b.tar.gz, git archive of the tagged tree)"
    echo "# generator: xval/kynema/gen_$case_name.cpp sha256=$(sha256sum "$src" | cut -d' ' -f1)"
    echo "# compile: xval/kynema/build.sh (${CXX:-g++} -std=c++20 -O2)"
    echo "# kynema install: ${KYNEMA_FMB_PREFIX:-/home/yhr/spack/opt/spack/linux-skylake/kynema-fmb-main-local} (with patches/README.md rank patch)"
    echo "# date: $(date -Iseconds)"
    echo "# tol: rtol=$rtol atol=$atol"
    echo "# step_gap: $step_gap"
    "$bin"
} > "$out"

rows=$(grep -vc '^#' "$out" 2>/dev/null || true)
echo "regenerate.sh: wrote $out ($rows data rows)"
