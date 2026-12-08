/* golden-oracle: se2 moshier (.se1 file selection/partial installs; SE3 reads only .se3 -- swisseph-rs/220, /239) */
/*
 * Golden data for a PARTIAL .se1 file set: per-file Moshier fallback
 * (swisseph-rs/206).
 *
 * C falls back per file, not wholesale:
 *  - only sepl_18: Sun/planets from the planet file; the Moon file is not
 *    found, so sweplan() substitutes swi_moshmoon() for the geocentric Moon
 *    (sweph.c:2019 "using Moshier eph. for moon") in the Earth = EMB - Moon
 *    offset and in the SE_MOON result itself (flags keep SWIEPH).
 *  - only semo_18: anything needing the planet file (incl. the Moon, whose
 *    sweplan() needs the barycentric Sun first) falls back to Moshier; the
 *    osculating node/apogee read only the Moon file and stay SWIEPH.
 *  - empty dir: everything Moshier; BARYCTR on that fallback computes the
 *    Moshier heliocentric frame (swisseph-rs/212).
 *
 * Subset dirs are built under /tmp from symlinks into ../../ephe; the Rust
 * test (tests/golden/partial_files.rs) builds the same subsets.
 * swe_close() before every case: C's fallbacks reuse cached state.
 *
 * Run (from tests/c-gen): ./gen_partial_files > ../golden-data/partial_files.json
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <limits.h>
#include "swephexp.h"

struct scenario {
    const char *name;
    const char *files[2];
    int nfiles;
};

static struct scenario scenarios[] = {
    { "sepl_only", { "sepl_18.se1", NULL }, 1 },
    { "semo_only", { "semo_18.se1", NULL }, 1 },
    { "empty", { NULL, NULL }, 0 },
};
#define NSCEN 3

static int bodies[] = { SE_SUN, SE_MOON, SE_MERCURY, SE_MARS, SE_PLUTO, SE_EARTH,
                        SE_MEAN_NODE, SE_TRUE_NODE, SE_MEAN_APOG, SE_OSCU_APOG,
                        SE_INTP_APOG, SE_INTP_PERG, SE_ECL_NUT };
#define NBODIES 13

static int flagsets[] = {
    SEFLG_SWIEPH,
    SEFLG_SWIEPH | SEFLG_SPEED,
    SEFLG_SWIEPH | SEFLG_SPEED3,
    SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_HELCTR,
    SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_BARYCTR,
    SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_EQUATORIAL | SEFLG_J2000,
    SEFLG_SPEED | SEFLG_BARYCTR, /* no ephemeris bit: C's implicit SWIEPH */
};
#define NFLAGS 7

static double jds[] = { 2451545.0, 2378496.5 + 30.0, 2500000.5 };
#define NJDS 3

static void json_str(const char *s) {
    putchar('"');
    for (; *s; s++) {
        if (*s == '"' || *s == '\\') putchar('\\');
        if (*s == '\n') { fputs("\\n", stdout); continue; }
        putchar(*s);
    }
    putchar('"');
}

/* json_str(), with the random mkdtemp() directory written as "<dir>" so that
 * regenerating does not rewrite every serr (the Rust test ignores serr). */
static void json_serr(const char *s, const char *dir) {
    char buf[AS_MAXCH * 2], *o = buf;
    size_t n = strlen(dir);
    while (*s && o < buf + sizeof(buf) - 8) {
        if (strncmp(s, dir, n) == 0) {
            memcpy(o, "<dir>", 5);
            o += 5;
            s += n;
        } else {
            *o++ = *s++;
        }
    }
    *o = '\0';
    json_str(buf);
}

int main(void) {
    char cwd[PATH_MAX], src[PATH_MAX + 64], dst[PATH_MAX + 64];
    char dirs[NSCEN][64];
    if (getcwd(cwd, sizeof(cwd)) == NULL) {
        perror("getcwd");
        return 1;
    }
    for (int is = 0; is < NSCEN; is++) {
        snprintf(dirs[is], sizeof(dirs[is]), "/tmp/swe-partial-files-XXXXXX");
        if (mkdtemp(dirs[is]) == NULL) {
            perror("mkdtemp");
            return 1;
        }
        for (int i = 0; i < scenarios[is].nfiles; i++) {
            snprintf(src, sizeof(src), "%s/../../ephe/%s", cwd, scenarios[is].files[i]);
            snprintf(dst, sizeof(dst), "%s/%s", dirs[is], scenarios[is].files[i]);
            if (symlink(src, dst) != 0) {
                perror("symlink");
                return 1;
            }
        }
    }

    int first = 1;
    printf("[\n");
    for (int is = 0; is < NSCEN; is++)
        for (int ib = 0; ib < NBODIES; ib++)
            for (int ij = 0; ij < NJDS; ij++)
                for (int ifl = 0; ifl < NFLAGS; ifl++) {
                    char serr[AS_MAXCH];
                    double xx[6];
                    memset(xx, 0, sizeof(xx));
                    *serr = '\0';
                    swe_close();
                    swe_set_ephe_path(dirs[is]);
                    int rc = swe_calc(jds[ij], bodies[ib], flagsets[ifl], xx, serr);
                    if (rc < 0)
                        memset(xx, 0, sizeof(xx));
                    if (!first) printf(",\n");
                    first = 0;
                    printf("  {\"scenario\": \"%s\", \"body\": %d, \"jd\": %.17g, "
                           "\"flags\": %d, \"retflags\": %d, \"serr\": ",
                           scenarios[is].name, bodies[ib], jds[ij], flagsets[ifl], rc);
                    json_serr(serr, dirs[is]);
                    printf(", \"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
                           xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
                }
    printf("\n]\n");

    swe_close();
    for (int is = 0; is < NSCEN; is++) {
        for (int i = 0; i < scenarios[is].nfiles; i++) {
            snprintf(dst, sizeof(dst), "%s/%s", dirs[is], scenarios[is].files[i]);
            unlink(dst);
        }
        rmdir(dirs[is]);
    }
    return 0;
}
