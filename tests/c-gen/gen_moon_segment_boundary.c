/* golden-oracle: se3 */
/*
 * Golden data for the apparent Moon around Earth (EMB) segment boundaries of
 * the Swiss files (SE3 3.02.00 §28.4 b, upstream 7922b61), swisseph-rs/264.
 *
 * "moon": the Moon every 0.2 s from -2.9 s to +2.9 s around several boundaries.
 * During the light-time (~1.3 s) after a boundary, the Earth at t - dt lies in
 * the segment before that of t. The boundary time is read from the library's
 * own state (pldat[SEI_EMB].tseg1). The two "file" rows are no EMB boundary:
 * they straddle the nominal start of a file's 600-year block and the end of its
 * first day, where C changes files.
 * "mooncross": swe_mooncross_ut() for a longitude inside the old step, which did
 * not return before 3.01.01.
 *
 * Run through tools/regen-golden.sh moon_segment_boundary.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "swephexp.h"
#include "sweph.h"

static const struct { int flag; const char *name; } combos[] = {
    { SEFLG_SPEED,                                 "speed" },
    { 0,                                           "nospeed" },
    { SEFLG_SPEED | SEFLG_EQUATORIAL | SEFLG_J2000, "equ_j2000" },
    { SEFLG_SPEED | SEFLG_TOPOCTR,                 "topo" },
    { SEFLG_SPEED | SEFLG_HELCTR,                  "helctr" },
    { SEFLG_SPEED | SEFLG_BARYCTR,                 "baryctr" },
    { SEFLG_SPEED | SEFLG_TRUEPOS,                 "truepos" },
};
#define NCOMBOS ((int)(sizeof(combos) / sizeof(combos[0])))

static int first = 1;

static void fail(const char *what, const char *serr) {
    fprintf(stderr, "%s: %s\n", what, serr);
    exit(1);
}

static void sample(const char *kind, double tb) {
    char serr[AS_MAXCH];
    for (int k = -15; k < 15; k++) {
        double jd = tb + (k + 0.5) * 0.2 / 86400.0;
        for (int ic = 0; ic < NCOMBOS; ic++) {
            double xx[6] = {0};
            int rc = swe_calc(jd, SE_MOON, SEFLG_SWIEPH | combos[ic].flag, xx, serr);
            if (rc < 0) fail("swe_calc", serr);
            printf("%s\n    {\"kind\": \"%s\", \"boundary\": %.17g, \"jd\": %.17g, \"flags\": %d, "
                   "\"flag_name\": \"%s\", \"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
                   first ? "" : ",", kind, tb, jd, SEFLG_SWIEPH | combos[ic].flag, combos[ic].name,
                   xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
            first = 0;
        }
    }
}

/* End of the EMB segment that serves jd. */
static double emb_segment_end(double jd) {
    char serr[AS_MAXCH];
    double xx[6];
    if (swe_calc(jd, SE_SUN, SEFLG_SWIEPH | SEFLG_TRUEPOS, xx, serr) < 0) fail("swe_calc", serr);
    return swed.pldat[SEI_EMB].tseg1;
}

int main(void) {
    static const double dates[] = {
        625000.5, 1356000.5, 2283520.5, 2378500.5, 2451545.0, 2460000.5, 2597650.5, 5000000.5,
    };
    char serr[AS_MAXCH];
    swe_set_ephe_path("../../ephe");
    swe_set_topo(8.55, 47.37, 400);
    printf("{\n  \"moon\": [");
    for (int i = 0; i < (int)(sizeof(dates) / sizeof(dates[0])); i++)
        sample("segment", emb_segment_end(dates[i]));
    /* 1800-01-01: sepl_12 -> sepl_18 */
    double block = swe_julday(1800, 1, 1, 0, SE_GREG_CAL);
    emb_segment_end(block + 10);
    double tfstart = swed.pldat[SEI_EMB].tfstart;
    sample("file", block);
    sample("file", tfstart + 1);
    /* the first EMB boundary inside the new file */
    sample("segment", emb_segment_end(tfstart + 1.5));
    printf("\n  ],\n  \"mooncross\": [");
    double x2cross = 353.29116375, start = 2283500.8126717205;
    double t = swe_mooncross_ut(x2cross, start, SEFLG_SWIEPH, serr);
    if (t < start) fail("swe_mooncross_ut", serr);
    printf("\n    {\"x2cross\": %.17g, \"jd_start\": %.17g, \"jd_result\": %.17g}\n  ]\n}\n",
           x2cross, start, t);
    return 0;
}
