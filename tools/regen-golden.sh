#!/usr/bin/env bash
# Rebuild every C golden generator against its C oracle and regenerate tests/golden-data/*.json.
#
# Two oracles (see docs/golden-testing.md § "C oracles"):
#   se3  Swiss Ephemeris 3.02.00 ../swisseph3  default for everything without Moshier
#   se2  Swiss Ephemeris 2.10.04 ../swisseph   Moshier suites (SE3 removed Moshier) and suites
#                                              whose SE3 semantics the port has not adopted yet
# Every generator (tests/c-gen/gen_*.c, tools/golden_gen.c) declares its oracle in a comment:
#   golden-oracle: se3
#   golden-oracle: se2 moshier <why>            permanent: needs Moshier / Moshier fallback / .se1 files
#   golden-oracle: se2 pending swisseph-rs/N    flip to se3 when task N lands
#   golden-oracle: split                        Moshier + Swiss/JPL cases (tests/c-gen/golden_split.h):
#   golden-oracle-files: se3 | se2 ...          run twice, GEN_BACKENDS=moshier against se2 -> <name>.json,
#                                               GEN_BACKENDS=files against this oracle -> <name>_files.json
# A generator without the line is an error.
#
# Each oracle is built out of tree in target/golden-oracle/<name> from the source checkout, with
# tests/c-gen/swecl-test-hook-<name>.patch applied (gen_eclipse needs swi_test_eclipse_where_dcore;
# one patch per oracle because SE3 3.01 passes the state, `struct swe_data *`, to eclipse_where); the
# checkouts are never modified. Incremental: only changed sources recompile.
#
# Ephemeris files: generators run from tests/c-gen/, so "../../ephe" is swisseph-rs/ephe (.se1).
# SE3 cannot read .se1 planet files, so se3 runs set SE_EPHE_PATH=swisseph-rs/ephe:swisseph3/ephe.
# SE_EPHE_PATH overrides every swe_set_ephe_path() call, so a se3 generator may only use
# "../../ephe" or NULL; the script refuses any other path. Fixed stars, seorbel and asteroid
# files resolve from swisseph-rs/ephe first.
#
# Every JSON written is stamped in tests/golden-data/oracle-commits.tsv with the oracle and the
# checkout commit its libswe.a was built from ("-dirty" if tracked top-level C sources or the
# makefile in the checkout differ from that commit). Compare a stamp with `git -C ../swisseph3 rev-parse HEAD`
# to find suites generated before an upstream pull.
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
STAMP="$OUT/oracle-commits.tsv"
mkdir -p "$LOG" "$ORACLE_DIR"

oracle_src() {
    case "$1" in
        se2) cd "$ROOT/../swisseph" && pwd ;;
        se3) cd "$ROOT/../swisseph3" && pwd ;;
        *) echo "unknown oracle '$1'" >&2; return 1 ;;
    esac
}

# Commit of an oracle checkout, "-dirty" if the files build_oracle copies differ from it.
oracle_rev() {
    local src="$1" rev
    rev="$(git -C "$src" rev-parse --short=12 HEAD)" || return 1
    if [ -n "$(git -C "$src" status --porcelain --untracked-files=no -- ':(glob)*.c' ':(glob)*.h' makefile Makefile)" ]; then
        rev="$rev-dirty"
    fi
    echo "$rev"
}

# Record that tests/golden-data/$1 was generated against oracle $2 (built this run).
stamp() {
    local json="$1" o="$2" rows
    rows="$( { [ -f "$STAMP" ] && awk -F'\t' -v j="$json" '!/^#/ && $1 != j' "$STAMP";
               printf '%s\t%s\t%s\n' "$json" "$o" "${REV[$o]}"; } | sort)"
    { echo "# golden JSON <TAB> oracle <TAB> oracle checkout commit; written by tools/regen-golden.sh"
      echo "$rows"; } >"$STAMP.tmp"
    mv "$STAMP.tmp" "$STAMP"
}

# Build target/golden-oracle/<name>/libswe.a from the oracle checkout (once per run).
declare -A BUILT=() REV=()
build_oracle() {
    local name="$1" src dir f patch="$CGEN/swecl-test-hook-$1.patch"
    [ -n "${BUILT[$name]:-}" ] && return 0
    src="$(oracle_src "$name")"
    REV[$name]="$(oracle_rev "$src")" || { echo "cannot read the commit of $src" >&2; return 1; }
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
        patch -s -d "$dir" -p1 <"$patch" || { echo "cannot apply $patch to $name" >&2; return 1; }
    fi
    if ! make -C "$dir" libswe.a >"$LOG/oracle-$name.build" 2>&1; then
        echo "BUILD FAIL oracle $name (see $LOG/oracle-$name.build)" >&2; return 1
    fi
    # grep -c, not -q: -q exits early, nm gets SIGPIPE and pipefail reports failure.
    [ "$(nm "$dir/libswe.a" 2>/dev/null | grep -c swi_test_eclipse_where_dcore)" -gt 0 ] \
        || { echo "oracle $name lacks swi_test_eclipse_where_dcore" >&2; return 1; }
    BUILT[$name]=1
}

# Declared oracle of a generator source: first word after "golden-oracle<suffix>:".
declared_oracle() {
    local o key="golden-oracle${2:-}"
    o="$(sed -nE "s/.*${key}:[[:space:]]*([a-z0-9]+).*/\\1/p" "$1" | head -1)"
    [ -n "$o" ] || { echo "$1: missing '$key:' declaration" >&2; return 1; }
    echo "$o"
}

# SE_EPHE_PATH overrides swe_set_ephe_path(), so se3 generators must not need a custom path.
# A generator that declares `golden-se3-paths: own (<why>)` manages SE_EPHE_PATH itself (it unsets it
# for a custom-dir scenario and restores it) and is exempt.
check_se3_paths() {
    local bad
    grep -q 'golden-se3-paths: own' "$1" && return 0
    bad="$(grep -oE 'swe_set_ephe_path\([^)]*\)' "$1" | grep -vE '\("\.\./\.\./ephe"\)|\(NULL\)' || true)"
    [ -z "$bad" ] || { echo "$1: se3 oracle but sets a custom ephe path ($bad)" >&2; return 1; }
}

# Oracle for one run of a generator. $2 is the split half ("moshier"/"files"), empty otherwise.
# GOLDEN_ORACLE overrides a plain generator or a split generator's files half, never Moshier.
oracle_for() {
    local o
    case "${2:-}" in
        moshier) echo se2; return 0 ;;
        files) o="${GOLDEN_ORACLE:-$(declared_oracle "$1" -files)}" || return 1 ;;
        *) o="${GOLDEN_ORACLE:-$(declared_oracle "$1")}" || return 1 ;;
    esac
    case "$o" in se2|se3) ;; *) echo "$1: bad oracle '$o'" >&2; return 1 ;; esac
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

# Build gen_$1 against oracle $2 and run it (GEN_BACKENDS=$3 when split) into $4.
run_gen() {
    local g="$1" o="$2" half="$3" out="$4" lib tag exe
    build_oracle "$o" || return 1
    lib="$ORACLE_DIR/$o"
    tag="$g${half:+.$half}"
    exe="gen_$g.$o"
    if ! cc -g -Wall -I"$lib" -o "$exe" "gen_$g.c" "$lib/libswe.a" -lm -ldl 2>"$LOG/$tag.build"; then
        echo "BUILD FAIL gen_$g [$o] (see $LOG/$tag.build)"; return 1
    fi
    # `env -u` first: an inherited SE_EPHE_PATH would silently redirect a se2 run.
    if env -u SE_EPHE_PATH -u GEN_BACKENDS $(oracle_env "$o") ${half:+GEN_BACKENDS=$half} \
        ./"$exe" >"$out.tmp" 2>"$LOG/$tag.stderr"; then
        mv "$out.tmp" "$out"; stamp "$(basename "$out")" "$o"
        echo "ok   $g${half:+ ($half)} [$o] -> $(basename "$out") @ ${REV[$o]}"
    else
        echo "RUN FAIL gen_$g${half:+ ($half)} [$o] (exit $?, see $LOG/$tag.stderr)"
        mv "$out.tmp" "$LOG/$tag.partial.json"; return 1
    fi
}

cd "$CGEN"
fail=0
for g in "${gens[@]}"; do
    g="${g#gen_}"
    stem="$OUT/$(json_name "$g")"
    d="$(declared_oracle "gen_$g.c")" || { fail=1; continue; }
    if [ "$d" = split ]; then
        o="$(oracle_for "gen_$g.c" moshier)" && run_gen "$g" "$o" moshier "$stem.json" || fail=1
        o="$(oracle_for "gen_$g.c" files)" && run_gen "$g" "$o" files "${stem}_files.json" || fail=1
    else
        o="$(oracle_for "gen_$g.c")" && run_gen "$g" "$o" "" "$stem.json" || fail=1
    fi
done

# date.json / math.json come from tools/golden_gen.
if [ $# -eq 0 ]; then
    if o="$(oracle_for "$ROOT/tools/golden_gen.c")" && build_oracle "$o"; then
        make -C "$ROOT/tools" -B generate SWISSEPH_DIR="$ORACLE_DIR/$o" >"$LOG/tools.log" 2>&1 \
            && stamp date.json "$o" && stamp math.json "$o" \
            && echo "ok   tools/golden_gen [$o] -> date.json math.json @ ${REV[$o]}" \
            || { echo "FAIL tools/golden_gen (see $LOG/tools.log)"; fail=1; }
    else
        fail=1
    fi
fi

exit $fail
