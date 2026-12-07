/*
 * Split generators (swisseph-rs/240).
 *
 * SE3 removed Moshier (SEFLG_MOSEPH is an alias of SEFLG_SWIEPH), so a generator that
 * mixes Moshier and Swiss/JPL cases cannot run against one oracle. A split generator
 * declares
 *     golden-oracle: split
 *     golden-oracle-files: se3 | se2 pending swisseph-rs/N
 * and tools/regen-golden.sh runs it twice:
 *     GEN_BACKENDS=moshier  against se2   -> <name>.json
 *     GEN_BACKENDS=files    against the golden-oracle-files oracle -> <name>_files.json
 * Both runs print the same JSON shape; a case or section of the other half is left out
 * (sections stay as empty arrays), so the Rust test deserializes both files the same way.
 *
 * "moshier" = every case whose result depends on the Moshier backend; "files" = Swiss/JPL
 * cases and cases that use no ephemeris at all.
 */
#ifndef GOLDEN_SPLIT_H
#define GOLDEN_SPLIT_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "swephexp.h"

/* SE3 defines SEFLG_MOSEPH as SEFLG_SWIEPH (2), which would make every Moshier case look
 * Swiss in the files-half build. Pin the 2.10.04 bit so gen_want() can tell them apart; the
 * files half never passes it to SE3 because it skips those cases. Include this header after
 * swephexp.h and before any use of SEFLG_MOSEPH. */
#undef SEFLG_MOSEPH
#define SEFLG_MOSEPH 4

enum { GEN_HALF_MOSHIER = 1, GEN_HALF_FILES = 2 };

static int gen_half(void) {
    static int half = 0;
    if (half == 0) {
        const char *v = getenv("GEN_BACKENDS");
        if (v != NULL && strcmp(v, "moshier") == 0) {
            half = GEN_HALF_MOSHIER;
        } else if (v != NULL && strcmp(v, "files") == 0) {
            half = GEN_HALF_FILES;
        } else {
            fprintf(stderr, "split generator: set GEN_BACKENDS=moshier|files (got '%s')\n",
                    v != NULL ? v : "");
            exit(2);
        }
    }
    return half;
}

/* Emit the Moshier half? */
static int gen_moshier(void) { return gen_half() == GEN_HALF_MOSHIER; }

/* Emit the Swiss/JPL (and ephemeris-free) half? */
static int gen_files(void) { return gen_half() == GEN_HALF_FILES; }

/* Does a case run with these flags belong to the current half? */
static int gen_want(int32 iflag) {
    return (iflag & SEFLG_MOSEPH) ? gen_moshier() : gen_files();
}

#endif
