/* golden-oracle: se3 */
/*
 * Heliocentric fixed stars in two call orders (swisseph-rs/258).
 *
 * Before SE3 3.01.00, C's fixstar_calc_from_struct() skipped main_planet_bary() under
 * SEFLG_HELCTR and took the Sun from a static array filled by an earlier call (release note
 * 28.3 e), so the result depended on call history. gen_fixstar.c and gen_fixstar_dist_speed.c
 * cannot show that: a geocentric call at the same epoch always runs first there, and the
 * leftover Sun is the right one. Here every case starts from swe_close():
 *   "cold"       the HELCTR call is the first call
 *   "after_geo"  a geocentric call for the same star at tjd - 3000 runs first
 * Near stars show the effect best (parallax): Rigil Kentaurus, Sirius; Spica is the distant one.
 *
 * Build/run: tools/regen-golden.sh gen_fixstar_helctr_order
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "swephexp.h"

static const char *stars[] = { "Rigil Kentaurus", "Sirius", "Spica" };
static const double epochs[] = { 2451545.0, 2415020.0, 2460000.5 };
static const struct { int32 flag; const char *name; } backends[] = {
    { SEFLG_SWIEPH, "swieph" },
    { SEFLG_JPLEPH, "jpl" },
};
static const char *orders[] = { "cold", "after_geo" };

#define COUNT(a) ((int)(sizeof(a) / sizeof((a)[0])))

/* Exit on error: a failed call must not become a golden row. */
static int32 fixstar(const char *star, double tjd, int32 iflag, char *star_out, double *xx) {
    char serr[AS_MAXCH] = "";
    strcpy(star_out, star);
    int32 ret = swe_fixstar2(star_out, tjd, iflag, xx, serr);
    if (ret == ERR) {
        fprintf(stderr, "swe_fixstar2(%s, %.1f, %d): %s\n", star, tjd, iflag, serr);
        exit(1);
    }
    return ret;
}

int main(void) {
    const char *sep = "";
    printf("[\n");
    for (int b = 0; b < COUNT(backends); b++) {
        for (int s = 0; s < COUNT(stars); s++) {
            for (int e = 0; e < COUNT(epochs); e++) {
                for (int o = 0; o < COUNT(orders); o++) {
                    char star_out[AS_MAXCH];
                    double xx[6];
                    int32 iflag = backends[b].flag | SEFLG_SPEED | SEFLG_HELCTR;

                    swe_close();
                    swe_set_ephe_path("../../ephe");
                    swe_set_jpl_file("de441.eph");
                    if (strcmp(orders[o], "after_geo") == 0) {
                        fixstar(stars[s], epochs[e] - 3000, backends[b].flag | SEFLG_SPEED,
                                star_out, xx);
                    }
                    int32 ret = fixstar(stars[s], epochs[e], iflag, star_out, xx);
                    printf("%s  {\"star\": \"%s\", \"tjd\": %.1f, \"iflag\": %d,"
                           " \"flag_name\": \"%s_HELCTR_%s\","
                           " \"xx\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g],"
                           " \"retflag\": %d, \"star_out\": \"%s\"}",
                           sep, stars[s], epochs[e], iflag, backends[b].name, orders[o],
                           xx[0], xx[1], xx[2], xx[3], xx[4], xx[5], ret, star_out);
                    sep = ",\n";
                }
            }
        }
    }
    printf("\n]\n");
    swe_close();
    return 0;
}
