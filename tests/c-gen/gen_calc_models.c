/* golden-oracle: se2 moshier (Moshier cases; SE3 aliases SEFLG_MOSEPH to SWIEPH -- split: swisseph-rs/240) */
/*
 * Generates golden reference data for Moshier swe_calc under non-default
 * precession models (swe_set_astro_models slots 1/2).
 *
 * The Moshier backend itself is model-dependent: embofs_mosh (EMB -> Earth)
 * and swi_moshmoon rotate the Moon by the obliquity of date (swi_epsiln) and
 * precess it to J2000 (swi_precess), both of which follow swed.astro_models.
 * A non-default model therefore moves the geocentric Sun distance, not just
 * the final ecliptic-of-date rotation (swisseph-rs/189).
 *
 * swe_close() before each model switch: C's position cache (pldat teval) is
 * keyed on date and ephemeris, not on the model, and swe_close also zeroes
 * astro_models, so the models are re-applied after it.
 *
 * Run (via tools/regen-golden.sh calc_models):
 *   ./gen_calc_models > ../golden-data/calc_models.json
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"

/* {long-term precession, short-term precession}; 0 = C default. */
static const int prec_models[][2] = {
    { 1, 0 },   /* IAU 1976 long, default short (the 189 repro) */
    { 1, 1 },   /* IAU 1976 both */
    { 2, 0 },   /* Laskar 1986 */
    { 4, 0 },   /* Williams 1994 */
    { 6, 6 },   /* IAU 2000 both */
    { 10, 0 },  /* Owen 1990 */
    { 11, 0 },  /* Newcomb */
    { 0, 1 },   /* default long, IAU 1976 short */
};
#define NMODELS 8

static const int bodies[] = { SE_SUN, SE_MOON, SE_MERCURY, SE_MARS };
static const char *body_names[] = { "Sun", "Moon", "Mercury", "Mars" };
#define NBODIES 4

static const double epochs[] = {
    2451545.0,    /* J2000.0 */
    2415020.5,    /* 1900-Jan-0.5 */
    2086307.5,    /* 1000-Jan-1 (189 repro) */
    1990669.5,    /* 0738-ish, mid-range */
    990557.5,     /* -2000 */
    2817152.5,    /* 3000 */
    2488069.5,    /* 2100-Jan-1 */
};
#define NEPOCHS 7

struct flag_combo {
    int flag;
    const char *name;
};

static const struct flag_combo flag_combos[] = {
    { SEFLG_SPEED,                    "default" },
    { SEFLG_SPEED | SEFLG_J2000,      "J2000" },
    { SEFLG_SPEED | SEFLG_EQUATORIAL, "EQUATORIAL" },
    { SEFLG_SPEED | SEFLG_XYZ,        "XYZ" },
};
#define NFLAGS 4

int main(void) {
    char serr[256], amod[64];
    int first = 1;
    printf("[\n");
    for (int im = 0; im < NMODELS; im++) {
        swe_close();
        swe_set_ephe_path("../../ephe");
        snprintf(amod, sizeof(amod), "0,%d,%d", prec_models[im][0], prec_models[im][1]);
        swe_set_astro_models(amod, 0);
        for (int ib = 0; ib < NBODIES; ib++) {
            for (int ie = 0; ie < NEPOCHS; ie++) {
                for (int ifl = 0; ifl < NFLAGS; ifl++) {
                    int flags = SEFLG_MOSEPH | flag_combos[ifl].flag;
                    double xx[6];
                    memset(xx, 0, sizeof(xx));
                    int rc = swe_calc(epochs[ie], bodies[ib], flags, xx, serr);
                    if (rc < 0) {
                        fprintf(stderr, "skipping: %s amod=%s body=%d jd=%.1f flags=0x%x\n",
                                serr, amod, bodies[ib], epochs[ie], flags);
                        continue;
                    }
                    if (!first) printf(",\n");
                    first = 0;
                    printf("  {\"prec_long\": %d, \"prec_short\": %d, "
                           "\"body\": %d, \"body_name\": \"%s\", "
                           "\"jd\": %.20e, \"flags\": %d, \"flag_name\": \"%s\", "
                           "\"output\": [%.20e, %.20e, %.20e, %.20e, %.20e, %.20e]}",
                           prec_models[im][0], prec_models[im][1],
                           bodies[ib], body_names[ib],
                           epochs[ie], flags, flag_combos[ifl].name,
                           xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
                }
            }
        }
    }
    printf("\n]\n");
    return 0;
}
