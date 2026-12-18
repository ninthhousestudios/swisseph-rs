/* golden-oracle: se3 */
/*
 * Topocentric fixed stars (swisseph-rs/283).
 *
 * C's fixstar_calc_from_struct() adds the observer to the Earth for parallax and aberration
 * (xobs), but passes only the SPEED bit to swi_deflect_light(), so the light deflection uses
 * the geocentric Earth (pedp->x) even under SEFLG_TOPOCTR. The port used xobs there too, which
 * moved topocentric stars by up to ~3e-10 deg (Mintaka, 1700); near a pole the rise/set search
 * amplifies that into ~1e-6 day. gen_fixstar.c has no TOPOCTR cases. The tolerances in
 * fixstar.rs::golden_fixstar_topo are far below 3e-10 deg.
 *
 * Every case starts from swe_close() + swe_set_topo(), so no state is carried between cases.
 *
 * Build/run: tools/regen-golden.sh gen_fixstar_topo
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "swephexp.h"
#include "golden_star.h"

static const char *stars[] = { "Mintaka", "Spica", "Sirius", "Rigil Kentaurus", "Aldebaran" };
static const double epochs[] = { 2342145.4, 2451545.0, 2460000.5, 2524593.5 };
static const double geopos[][3] = { { 10.0, 47.0, 0.0 }, { 10.0, 89.9999, 0.0 }, { -70.0, -33.5, 2500.0 } };
static const struct { int32 flag; const char *name; } backends[] = {
    { SEFLG_SWIEPH, "swieph" },
    { SEFLG_JPLEPH, "jpl" },
};
static const struct { int32 flag; const char *name; } frames[] = {
    { 0, "ecl" },
    { SEFLG_EQUATORIAL, "equ" },
};

#define COUNT(a) ((int)(sizeof(a) / sizeof((a)[0])))

int main(void) {
    const char *sep = "";
    printf("[\n");
    for (int b = 0; b < COUNT(backends); b++)
    for (int s = 0; s < COUNT(stars); s++)
    for (int e = 0; e < COUNT(epochs); e++)
    for (int g = 0; g < COUNT(geopos); g++)
    for (int f = 0; f < COUNT(frames); f++) {
        char star_out[AS_MAXCH], serr[AS_MAXCH] = "";
        double xx[6];
        int32 iflag = backends[b].flag | frames[f].flag | SEFLG_SPEED | SEFLG_TOPOCTR;
        swe_close();
        swe_set_ephe_path("../../ephe");
        swe_set_jpl_file("de441.eph");
        swe_set_topo(geopos[g][0], geopos[g][1], geopos[g][2]);
        gen_star_buf(star_out, sizeof(star_out), stars[s]);
        int32 ret = swe_fixstar2(star_out, epochs[e], iflag, xx, serr);
        if (ret == ERR) {
            fprintf(stderr, "swe_fixstar2(%s, %.1f, %d): %s\n", stars[s], epochs[e], iflag, serr);
            exit(1);
        }
        printf("%s  {\"star\": \"%s\", \"tjd\": %.17g, \"iflag\": %d,"
               " \"flag_name\": \"%s_TOPOCTR_%s\", \"geopos\": [%.17g, %.17g, %.17g],"
               " \"xx\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g],"
               " \"retflag\": %d, \"star_out\": \"%s\"}",
               sep, stars[s], epochs[e], iflag, backends[b].name, frames[f].name,
               geopos[g][0], geopos[g][1], geopos[g][2],
               xx[0], xx[1], xx[2], xx[3], xx[4], xx[5], ret, star_out);
        sep = ",\n";
    }
    printf("\n]\n");
    swe_close();
    return 0;
}
