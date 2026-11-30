#!/usr/bin/env bash
# Rebuild every C golden generator against ../swisseph/libswe.a and regenerate
# tests/golden-data/*.json.
#
# Prerequisites (in ../swisseph):
#   - tests/c-gen/swecl-test-hook.patch applied (gen_eclipse needs swi_test_eclipse_where_dcore)
#   - `make libswe.a` run after any source change
#
# Generators run from tests/c-gen/ so their "../../ephe" paths resolve to swisseph-rs/ephe.
# Usage: tools/regen-golden.sh [gen_name ...]   (default: all)
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
SWE="$(cd "$ROOT/../swisseph" && pwd)"
CGEN="$ROOT/tests/c-gen"
OUT="$ROOT/tests/golden-data"
LOG="${TMPDIR:-/tmp}/swisseph-rs-regen-golden"
mkdir -p "$LOG"

nm "$SWE/libswe.a" 2>/dev/null | grep swi_test_eclipse_where_dcore >/dev/null || {
    echo "libswe.a lacks swi_test_eclipse_where_dcore: apply tests/c-gen/swecl-test-hook.patch in $SWE and rebuild" >&2
    exit 1
}

# Generator name -> output JSON stem, where they differ.
json_name() {
    case "$1" in
        cross) echo crossings ;;
        *) echo "$1" ;;
    esac
}

# Debug-only generators with no golden output.
SKIP=" rotback_debug "

if [ $# -gt 0 ]; then
    gens=("$@")
else
    gens=()
    for f in "$CGEN"/gen_*.c; do
        g="$(basename "$f" .c)"; g="${g#gen_}"
        [[ "$SKIP" == *" $g "* ]] || gens+=("$g")
    done
fi

cd "$CGEN"
fail=0
for g in "${gens[@]}"; do
    g="${g#gen_}"
    out="$OUT/$(json_name "$g").json"
    if ! cc -g -Wall -I"$SWE" -o "gen_$g" "gen_$g.c" "$SWE/libswe.a" -lm -ldl 2>"$LOG/$g.build"; then
        echo "BUILD FAIL gen_$g (see $LOG/$g.build)"; fail=1; continue
    fi
    if ./"gen_$g" >"$out.tmp" 2>"$LOG/$g.stderr"; then
        mv "$out.tmp" "$out"; echo "ok   $g -> $(basename "$out")"
    else
        echo "RUN FAIL gen_$g (exit $?, see $LOG/$g.stderr)"; mv "$out.tmp" "$LOG/$g.partial.json"; fail=1
    fi
done

# date.json / math.json come from tools/golden_gen.
if [ $# -eq 0 ]; then
    make -C "$ROOT/tools" -B generate SWISSEPH_DIR="$SWE" >"$LOG/tools.log" 2>&1 \
        && echo "ok   tools/golden_gen -> date.json math.json" \
        || { echo "FAIL tools/golden_gen (see $LOG/tools.log)"; fail=1; }
fi

exit $fail
