/* golden-oracle: se2 pending swisseph-rs/230,231 (SE3: Moon light-time D4-D6, SPEED3 D8; non-Moon, non-SPEED3 cases match SE3 since 229) */
/*
 * Golden data for .se1 file selection at every 600-year file boundary
 * (sepl/semo/seas), swisseph-rs/168.
 *
 * C 2.10.04 chooses the file for every evaluation of one swe_calc() by the
 * calc date (tsel) plus the first-day rule: the first day of a file
 * (tjd < tfstart + 1) belongs to the previous file. Offsets straddle the
 * boundary itself, the light-time of the Moon (~1.3 s) and of the planets,
 * and both ends of the first-day window.
 *
 * Deliberately NO swe_close() between cases: since 2.10.04 C's file choice is
 * history-independent, so a long-running process must agree with the
 * stateless port case by case.
 *
 * Run (from tests/c-gen): ./gen_file_boundary > ../golden-data/file_boundary.json
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"

static int bodies[] = { SE_SUN, SE_MOON, SE_MERCURY, SE_JUPITER, SE_PLUTO, SE_CERES };
static const char *body_names[] = { "Sun", "Moon", "Mercury", "Jupiter", "Pluto", "Ceres" };
#define NBODIES 6

static double offsets[] = { -0.00001, 0.0, 0.00001, 0.1, 0.9999, 1.0001 };
#define NOFFSETS 6

struct flag_combo {
    int flag;
    const char *name;
};

static struct flag_combo flag_combos[] = {
    { SEFLG_SPEED,                 "speed" },
    { SEFLG_SPEED3,                "speed3" },
    { SEFLG_SPEED | SEFLG_HELCTR,  "helctr" },
};
#define NFLAGS 3

int main(void) {
    char serr[AS_MAXCH];
    int first = 1;
    swe_set_ephe_path("../../ephe");
    printf("[\n");
    /* nominal block starts of the files in ephe/: -5400 .. +16800 */
    for (int y = -5400; y <= 16800; y += 600) {
        double jd0 = swe_julday(y, 1, 1, 0, y >= 1600 ? SE_GREG_CAL : SE_JUL_CAL);
        for (int io = 0; io < NOFFSETS; io++) {
            double jd = jd0 + offsets[io];
            for (int ib = 0; ib < NBODIES; ib++) {
                for (int ifl = 0; ifl < NFLAGS; ifl++) {
                    int flags = SEFLG_SWIEPH | flag_combos[ifl].flag;
                    double xx[6];
                    memset(xx, 0, sizeof(xx));
                    *serr = '\0';
                    int rc = swe_calc(jd, bodies[ib], flags, xx, serr);
                    if (rc < 0) {
                        fprintf(stderr, "skip %s jd=%.5f %s: %s\n", body_names[ib], jd,
                                flag_combos[ifl].name, serr);
                        continue;
                    }
                    if (!first) printf(",\n");
                    first = 0;
                    printf("  {\"body\": %d, \"body_name\": \"%s\", \"year\": %d, "
                           "\"jd\": %.17g, \"flags\": %d, \"flag_name\": \"%s\", "
                           "\"retflags\": %d, \"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
                           bodies[ib], body_names[ib], y, jd, flags, flag_combos[ifl].name,
                           rc, xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
                }
            }
        }
    }
    printf("\n]\n");
    return 0;
}
