/* golden-oracle: se2 moshier (.se1 file selection/partial installs; SE3 reads only .se3 -- swisseph-rs/220, /239) */
/*
 * Golden data for .se1 file selection with a PARTIAL install: only
 * sepl_18.se1 + semo_18.se1 (the most common deployment), swisseph-rs/181.
 *
 * C 2.10.04 sweph() opens the file swi_gen_filename(tsel) names; when that
 * file is not installed it returns NOT_AVAILABLE (no reselect by tjd) and
 * swecalc falls back to Moshier. So in the overlap of an installed file past
 * its nominal block (sepl_18/semo_18 run ~10 days past 2400-01-01, semo_18
 * starts before 1800-01-01) C computes with Moshier even though the
 * installed file covers the date.
 *
 * The subset dir is built here from symlinks into ../../ephe; the Rust test
 * (tests/golden/partial_install.rs) builds the same subset. Dates are taken
 * relative to the nominal block edges and the files' actual tfstart/tfend.
 *
 * swe_close() before every case: unlike the file choice (history-independent
 * since 2.10.04, see gen_file_boundary.c), C's Moshier fallback reuses state
 * cached by earlier calls, which a stateless port cannot reproduce.
 *
 * Cases with rc < 0 are recorded (retflags = rc, zero output); the Rust
 * test then expects an error.
 *
 * Run (from tests/c-gen): ./gen_partial_install > ../golden-data/partial_install.json
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <limits.h>
#include "swephexp.h"

static const char *subset[] = { "sepl_18.se1", "semo_18.se1" };
#define NSUBSET 2

static int bodies[] = { SE_SUN, SE_MOON, SE_MARS, SE_PLUTO };
static const char *body_names[] = { "Sun", "Moon", "Mars", "Pluto" };
#define NBODIES 4

/* Pluto's light-time (~0.23 d) reaches into the 0.3-day slop past a file end. */
static double offsets[] = { -1.5, -0.5, -0.2, -0.00001, 0.0, 0.00001, 0.1, 0.2, 0.25, 0.5, 1.5 };
#define NOFFSETS 11

struct flag_combo {
    int flag;
    const char *name;
};

static struct flag_combo flag_combos[] = {
    { SEFLG_SPEED,  "speed" },
    { SEFLG_SPEED3, "speed3" },
};
#define NFLAGS 2

static int first = 1;
static char subset_dir[64];

static void emit(int ib, double jd, const char *edge, int ifl) {
    char serr[AS_MAXCH];
    int flags = SEFLG_SWIEPH | flag_combos[ifl].flag;
    double xx[6];
    memset(xx, 0, sizeof(xx));
    *serr = '\0';
    /* fresh state per case: the Moshier fallback is history-dependent in C
     * (cached positions from earlier calls shift Mars by up to 1.3e-8 deg) */
    swe_close();
    swe_set_ephe_path(subset_dir);
    int rc = swe_calc(jd, bodies[ib], flags, xx, serr);
    if (rc < 0)
        memset(xx, 0, sizeof(xx));
    if (!first) printf(",\n");
    first = 0;
    printf("  {\"body\": %d, \"body_name\": \"%s\", \"edge\": \"%s\", "
           "\"jd\": %.17g, \"flags\": %d, \"flag_name\": \"%s\", "
           "\"retflags\": %d, \"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
           bodies[ib], body_names[ib], edge, jd, flags, flag_combos[ifl].name,
           rc, xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
}

int main(void) {
    char dir[] = "/tmp/swe-partial-XXXXXX";
    char cwd[PATH_MAX], src[PATH_MAX + 64], dst[PATH_MAX + 64];
    if (mkdtemp(dir) == NULL || getcwd(cwd, sizeof(cwd)) == NULL) {
        perror("setup");
        return 1;
    }
    for (int i = 0; i < NSUBSET; i++) {
        snprintf(src, sizeof(src), "%s/../../ephe/%s", cwd, subset[i]);
        snprintf(dst, sizeof(dst), "%s/%s", dir, subset[i]);
        if (symlink(src, dst) != 0) {
            perror("symlink");
            return 1;
        }
    }
    snprintf(subset_dir, sizeof(subset_dir), "%s", dir);
    swe_set_ephe_path(dir);

    /* actual file ranges: open both files with one in-range Moon calc */
    double xx[6], pl0, pl1, mo0, mo1;
    char serr[AS_MAXCH];
    int denum;
    swe_calc(2451545.0, SE_MOON, SEFLG_SWIEPH, xx, serr);
    swe_get_current_file_data(0, &pl0, &pl1, &denum);
    swe_get_current_file_data(1, &mo0, &mo1, &denum);
    fprintf(stderr, "sepl_18 %.6f..%.6f  semo_18 %.6f..%.6f\n", pl0, pl1, mo0, mo1);

    struct { const char *name; double jd; } edges[] = {
        { "nominal_start_1800", swe_julday(1800, 1, 1, 0, SE_GREG_CAL) },
        { "nominal_end_2400",   swe_julday(2400, 1, 1, 0, SE_GREG_CAL) },
        { "sepl_tfstart",       pl0 },
        { "sepl_tfend",         pl1 },
        { "semo_tfstart",       mo0 },
        { "semo_tfend",         mo1 },
    };
    int nedges = (int) (sizeof(edges) / sizeof(edges[0]));

    printf("[\n");
    /* interior control dates: SWIEPH throughout */
    for (int ib = 0; ib < NBODIES; ib++)
        for (int ifl = 0; ifl < NFLAGS; ifl++) {
            emit(ib, 2378496.5 + 30.0, "interior", ifl);
            emit(ib, 2451545.0, "interior", ifl);
            emit(ib, 2597641.5 - 30.0, "interior", ifl);
        }
    for (int ie = 0; ie < nedges; ie++)
        for (int io = 0; io < NOFFSETS; io++)
            for (int ib = 0; ib < NBODIES; ib++)
                for (int ifl = 0; ifl < NFLAGS; ifl++)
                    emit(ib, edges[ie].jd + offsets[io], edges[ie].name, ifl);
    printf("\n]\n");

    for (int i = 0; i < NSUBSET; i++) {
        snprintf(dst, sizeof(dst), "%s/%s", dir, subset[i]);
        unlink(dst);
    }
    rmdir(dir);
    return 0;
}
