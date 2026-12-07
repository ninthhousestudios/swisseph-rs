#!/usr/bin/env bash
# Rebuild every C golden generator against its C oracle and regenerate tests/golden-data/*.json.
#
# Two oracles (see docs/golden-testing.md § "C oracles"):
#   se3  Swiss Ephemeris 3.00   ../swisseph3   default for everything without Moshier
#   se2  Swiss Ephemeris 2.10.04 ../swisseph   Moshier suites (SE3 removed Moshier) and suites
#                                              whose SE3 semantics the port has not adopted yet
# Every generator (tests/c-gen/gen_*.c, tools/golden_gen.c) declares its oracle in a comment:
#   golden-oracle: se3
#   golden-oracle: se2 moshier <why>            permanent: needs Moshier / Moshier fallback / .se1 files
#   golden-oracle: se2 pending swisseph-rs/N    flip to se3 when task N lands
# A generator without the line is an error.
#
# Each oracle is built out of tree in target/golden-oracle/<name> from the source checkout, with
# tests/c-gen/swecl-test-hook.patch applied (gen_eclipse needs swi_test_eclipse_where_dcore); the
# checkouts are never modified. Incremental: only changed sources recompile.
#
# Ephemeris files: generators run from tests/c-gen/, so "../../ephe" is swisseph-rs/ephe (.se1).
# SE3 cannot read .se1 planet files, so se3 runs set SE_EPHE_PATH=swisseph-rs/ephe:swisseph3/ephe.
# SE_EPHE_PATH overrides every swe_set_ephe_path() call, so a se3 generator may only use
# "../../ephe" or NULL; the script refuses any other path. Fixed stars, seorbel and asteroid
# files resolve from swisseph-rs/ephe first.
#
# Usage: tools/regen-golden.sh [gen_name ...]   (default: all)
#        GOLDEN_ORACLE=se2|se3 tools/regen-golden.sh gen ...   override the declared oracle
#                                                             (triage only; never commit the output)
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CGEN="$ROOT/tests/c-gen"
OUT="$ROOT/tests/golden-data"
LOG="${TMPDIR:-/tmp}/swisseph-rs-regen-golden"
ORACLE_DIR="$ROOT/target/golden-oracle"
PATCH="$CGEN/swecl-test-hook.patch"
mkdir -p "$LOG" "$ORACLE_DIR"

oracle_src() {
    case "$1" in
        se2) cd "$ROOT/../swisseph" && pwd ;;
        se3) cd "$ROOT/../swisseph3" && pwd ;;
        *) echo "unknown oracle '$1'" >&2; return 1 ;;
    esac
}

# Build target/golden-oracle/<name>/libswe.a from the oracle checkout (once per run).
declare -A BUILT=()
build_oracle() {
    local name="$1" src dir f
    [ -n "${BUILT[$name]:-}" ] && return 0
    src="$(oracle_src "$name")"
    dir="$ORACLE_DIR/$name"
    mkdir -p "$dir"
    # Copy only what changed, keeping mtimes so make stays incremental.
    for f in "$src"/*.c "$src"/*.h "$src"/makefile "$src"/Makefile; do
        [ -e "$f" ] || continue
        if ! cmp -s "$f" "$dir/$(basename "$f").orig" 2>/dev/null; then
            cp -p "$f" "$dir/$(basename "$f").orig"
            cp -p "$f" "$dir/$(basename "$f")"
        fi
    done
    if ! grep -q swi_test_eclipse_where_dcore "$dir/swecl.c"; then
        patch -s -d "$dir" -p1 <"$PATCH" || { echo "cannot apply $PATCH to $name" >&2; return 1; }
    fi
    if ! make -C "$dir" libswe.a >"$LOG/oracle-$name.build" 2>&1; then
        echo "BUILD FAIL oracle $name (see $LOG/oracle-$name.build)" >&2; return 1
    fi
    # grep -c, not -q: -q exits early, nm gets SIGPIPE and pipefail reports failure.
    [ "$(nm "$dir/libswe.a" 2>/dev/null | grep -c swi_test_eclipse_where_dcore)" -gt 0 ] \
        || { echo "oracle $name lacks swi_test_eclipse_where_dcore" >&2; return 1; }
    BUILT[$name]=1
}

# Declared oracle of a generator source: first word after "golden-oracle:".
declared_oracle() {
    local o
    o="$(sed -nE 's/.*golden-oracle:[[:space:]]*([a-z0-9]+).*/\1/p' "$1" | head -1)"
    [ -n "$o" ] || { echo "$1: missing 'golden-oracle:' declaration" >&2; return 1; }
    echo "$o"
}

# SE_EPHE_PATH overrides swe_set_ephe_path(), so se3 generators must not need a custom path.
check_se3_paths() {
    local bad
    bad="$(grep -oE 'swe_set_ephe_path\([^)]*\)' "$1" | grep -vE '\("\.\./\.\./ephe"\)|\(NULL\)' || true)"
    [ -z "$bad" ] || { echo "$1: se3 oracle but sets a custom ephe path ($bad)" >&2; return 1; }
}

oracle_for() {
    local o
    o="${GOLDEN_ORACLE:-$(declared_oracle "$1")}" || return 1
    if [ "$o" = se3 ]; then check_se3_paths "$1" || return 1; fi
    echo "$o"
}

oracle_env() {
    if [ "$1" = se3 ]; then
        echo "SE_EPHE_PATH=$ROOT/ephe:$(oracle_src se3)/ephe"
    fi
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
    o="$(oracle_for "gen_$g.c")" && build_oracle "$o" || { fail=1; continue; }
    lib="$ORACLE_DIR/$o"
    if ! cc -g -Wall -I"$lib" -o "gen_$g" "gen_$g.c" "$lib/libswe.a" -lm -ldl 2>"$LOG/$g.build"; then
        echo "BUILD FAIL gen_$g [$o] (see $LOG/$g.build)"; fail=1; continue
    fi
    # `env -u` first: an inherited SE_EPHE_PATH would silently redirect a se2 run.
    if env -u SE_EPHE_PATH $(oracle_env "$o") ./"gen_$g" >"$out.tmp" 2>"$LOG/$g.stderr"; then
        mv "$out.tmp" "$out"; echo "ok   $g [$o] -> $(basename "$out")"
    else
        echo "RUN FAIL gen_$g [$o] (exit $?, see $LOG/$g.stderr)"; mv "$out.tmp" "$LOG/$g.partial.json"; fail=1
    fi
done

# date.json / math.json come from tools/golden_gen.
if [ $# -eq 0 ]; then
    if o="$(oracle_for "$ROOT/tools/golden_gen.c")" && build_oracle "$o"; then
        make -C "$ROOT/tools" -B generate SWISSEPH_DIR="$ORACLE_DIR/$o" >"$LOG/tools.log" 2>&1 \
            && echo "ok   tools/golden_gen [$o] -> date.json math.json" \
            || { echo "FAIL tools/golden_gen (see $LOG/tools.log)"; fail=1; }
    else
        fail=1
    fi
fi

exit $fail
