/* golden-oracle: se3 */
/* golden-se3-paths: own (a dir without seorbel.txt; unsets SE_EPHE_PATH and restores it after) */
/*
 * Golden data for the built-in fictitious bodies (seorbel_dat.c swi_builtin_fict[], every
 * record of seorbel.txt since SE3 3.02.00), which C uses only when no seorbel.txt is found
 * (swisseph-rs/253, /270, docs/c-ref-se3-delta.md D61, D71). Every other fictitious suite reads ephe/seorbel.txt.
 *
 * The ephe dir holds only symlinks to ephe/se3/sepl_12.se3 and sepl_18.se3 (the same
 * files SE3 has built in, D54), so the planets are served for 1200-2400 and the
 * fictitious elements come from the built-in table. SE_EPHE_PATH is unset for the run:
 * it would override swe_set_ephe_path() and lead C to ../swisseph3/ephe/seorbel.txt.
 *
 * Bodies 40..69 (the 30 built-in records) and 70 (past the last record, so ERR).
 * Each case: body, jd, flags, retflag, serr, output (6 values; zero on ERR).
 *
 * Run via tools/regen-golden.sh fictitious_builtin.
 */

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include "swephexp.h"

#define DIR_PATH "/tmp/swisseph-rs-fictitious-builtin"

static void json_str(const char *s) {
    putchar('"');
    for (; *s; s++) {
        if (*s == '"' || *s == '\\') putchar('\\');
        if (*s == '\n') { fputs("\\n", stdout); continue; }
        putchar(*s);
    }
    putchar('"');
}

static void link_file(const char *name) {
    char src[PATH_MAX], rel[PATH_MAX], dst[PATH_MAX];
    snprintf(rel, sizeof(rel), "../../ephe/se3/%s", name);
    if (realpath(rel, src) == NULL) {
        perror(rel);
        exit(1);
    }
    snprintf(dst, sizeof(dst), "%s/%s", DIR_PATH, name);
    unlink(dst);
    if (symlink(src, dst) != 0) {
        perror(dst);
        exit(1);
    }
}

int main(void) {
    const char *env = getenv("SE_EPHE_PATH");
    char saved[4096] = "";
    if (env != NULL) snprintf(saved, sizeof(saved), "%s", env);

    mkdir(DIR_PATH, 0755);
    char orbel[PATH_MAX];
    snprintf(orbel, sizeof(orbel), "%s/seorbel.txt", DIR_PATH);
    if (access(orbel, F_OK) == 0) {
        fprintf(stderr, "%s must not exist\n", orbel);
        return 1;
    }
    link_file("sepl_12.se3");
    link_file("sepl_18.se3");

    unsetenv("SE_EPHE_PATH");
    swe_set_ephe_path(DIR_PATH);

    static const double jds[] = {
        2195870.5, /* 1300-01-01 */
        2305447.5, /* 1600-01-01 */
        2415020.0, /* J1900 (element epoch) */
        2451545.0, /* J2000 */
        2461041.5, /* 2026-01-01 */
        2524593.5, /* 2200-01-01 */
        2597640.5, /* 2399-12-01 */
    };
    static const int flagsets[] = {
        SEFLG_SWIEPH | SEFLG_SPEED,
        SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_EQUATORIAL,
        SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_HELCTR,
        SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_XYZ | SEFLG_J2000 | SEFLG_NONUT,
    };
    int first = 1;
    printf("[\n");
    for (int ipl = SE_FICT_OFFSET; ipl <= SE_FICT_OFFSET + 30; ipl++) {
        for (int ij = 0; ij < (int) (sizeof(jds) / sizeof(jds[0])); ij++) {
            for (int ifl = 0; ifl < (int) (sizeof(flagsets) / sizeof(flagsets[0])); ifl++) {
                char serr[AS_MAXCH] = "";
                double xx[6] = {0};
                int rc = swe_calc(jds[ij], ipl, flagsets[ifl], xx, serr);
                if (!first) printf(",\n");
                first = 0;
                printf("  {\"body\": %d, \"jd\": %.17g, \"flags\": %d, \"retflag\": %d, \"serr\": ",
                       ipl, jds[ij], flagsets[ifl], rc);
                json_str(serr);
                printf(", \"output\": [");
                for (int i = 0; i < 6; i++) printf("%s%.17g", i ? ", " : "", rc < 0 ? 0.0 : xx[i]);
                printf("]}");
            }
        }
    }
    printf("\n]\n");
    swe_close();
    if (env != NULL) setenv("SE_EPHE_PATH", saved, 1);
    return 0;
}
