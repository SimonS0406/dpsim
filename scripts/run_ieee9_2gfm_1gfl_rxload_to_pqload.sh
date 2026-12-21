#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0

set -euo pipefail

root=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
cd "$root"
target=EMT_Ph3_IEEE9_Validation_Cases
transfer=EMT_Ph3_IEEE9_2GFM_1GFL_RXLoad_to_PQLoad
cmake -S . -B build
cmake --build build --target "$target" --parallel 4

run_case() {
    local suffix=$1 mode=$2 step=$3 duration=$4 status=0
    local name="${transfer}${suffix}${mode}"
    local folder="logs/$name"
    mkdir -p "$folder"
    "build/dpsim/examples/cxx/$target" --case "${transfer}${mode}" -n "$name" -d "$duration" -t "$step" \
        > "$folder/console.log" 2>&1 || status=$?
    if [[ $status != 0 && ! ( $mode == _cold_PQ && $status == 2 ) ]]; then
        tail -n 8 "$folder/console.log" >&2
        return "$status"
    fi
}

run_case ""    ""       20e-6 9
run_case _10us ""       10e-6 9
run_case ""    _cold_PQ 20e-6 1
run_case _10us _cold_PQ 10e-6 1
run_case _5us  _cold_PQ  5e-6 1
run_case _2us  _cold_PQ  2e-6 1
