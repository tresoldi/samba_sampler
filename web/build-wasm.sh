#!/usr/bin/env bash
#
# Builds SAMBA for the browser and Node. Requires the Emscripten SDK:
#
#   source ~/emsdk/emsdk_env.sh
#   ./web/build-wasm.sh
#
# The artifacts (samba.js, samba.wasm) are committed: rerun this after any
# change under src/, include/ or web/samba_wasm.c and commit them with
# web/BUILD_INFO, whose input hash the Python tests recompute
# (tools/wasm_inputs.py), so a stale build fails the tests.
set -euo pipefail

script_dir="$(cd "$(dirname "$0")" && pwd)"
repo_dir="$(cd "$script_dir/.." && pwd)"

if ! command -v emcc >/dev/null 2>&1; then
    echo "build-wasm: emcc not found; run 'source ~/emsdk/emsdk_env.sh' first" >&2
    exit 2
fi

emcc \
    -O3 -std=c99 -ffp-contract=off \
    -Wall -Wextra -Wpedantic -Wshadow -Wstrict-prototypes -Wmissing-prototypes -Werror \
    -I"$repo_dir/include" -I"$repo_dir/src" \
    "$repo_dir"/src/*.c "$script_dir/samba_wasm.c" \
    -sFILESYSTEM=0 \
    -sMODULARIZE=1 \
    -sEXPORT_NAME=createSamba \
    -sALLOW_MEMORY_GROWTH=1 \
    -sENVIRONMENT=web,worker,node \
    -sEXPORTED_FUNCTIONS='["_samba_dataset_new","_samba_dataset_free","_samba_dataset_load_languages","_samba_dataset_add_tree","_samba_dataset_add_matrix","_samba_dataset_set_label","_samba_sample","_samba_evaluate","_samba_great_circle_km","_samba_version","_samba_free","_malloc","_free"]' \
    -sEXPORTED_RUNTIME_METHODS='["UTF8ToString","stringToNewUTF8"]' \
    -o "$script_dir/samba.js"

emscripten="$(emcc --version | sed -n '1s/.* \([0-9][0-9.]*\) (.*/\1/p')"
{
    printf 'emscripten %s\n' "${emscripten:-unknown}"
    printf 'inputs %s\n' "$(python3 "$repo_dir/tools/wasm_inputs.py")"
} > "$script_dir/BUILD_INFO"
echo "built web/samba.js and web/samba.wasm"
