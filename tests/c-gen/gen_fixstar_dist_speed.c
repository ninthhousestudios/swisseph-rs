/* golden-oracle: se3 */
/*
 * Golden data for the SE3 fixed-star distance speed (SE3 §29.3 g, swisseph-rs/224,
 * docs/c-ref-se3-delta.md D47): xx[5] of swe_fixstar2 + SEFLG_SPEED is the geometric
 * radial velocity of the star relative to the observer (before deflection and
 * aberration), not the numerical speed that carried rounding noise up to 100 % of the
 * value for distant stars.
 *
 * Covers: Swiss (.se3) + JPL; the nearest star (Proxima Centauri), Sirius, Polaris
 * (,alfUMi — the task's example of a noisy distance speed), Spica, and two parallax-free
 * built-ins (,GPol ICRS; ,GP1958 B1950/FK4 path) whose distance is the 1e9 AU default;
 * ecliptic of date, equatorial, J2000, XYZ, HELCTR, BARYCTR, TRUEPOS, NOABERR, NOGDEFL
 * and traditional sidereal (Lahiri).
 *
 * Kept out until other SE3 tasks land (fixstar's files half covers them after its flip):
 * - ",SgrA*" (D49 built-in record in ICRS, swisseph-rs/237).
 * - Angular speeds in the ecliptic of date are NOT asserted by the Rust test (D3
 *   obliquity rate, swisseph-rs/229). D3 adds a frame-rotation velocity perpendicular to
 *   the position, so positions and the distance speed are asserted for every row.
 *
 * Build/run: tools/regen-golden.sh gen_fixstar_dist_speed
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"

static const char *stars[] = {
    "Proxima Centauri",
    "Sirius",
    ",alfUMi",
    "Spica",
    ",GPol",
    ",GP1958",
};
#define NSTARS ((int)(sizeof(stars) / sizeof(stars[0])))

static double epochs[] = {
    2451545.0, /* J2000.0 */
    2415020.0, /* J1900.0 */
    2469807.5, /* 2050-Jan-1 */
    2086302.5, /* ~1000 AD */
};
#define NEPOCHS ((int)(sizeof(epochs) / sizeof(epochs[0])))

struct flag_combo {
    int flag;
    const char *name;
};

static struct flag_combo flag_combos[] = {
    { SEFLG_SPEED,                                       "ecl_date" },
    { SEFLG_SPEED | SEFLG_EQUATORIAL,                    "equatorial" },
    { SEFLG_SPEED | SEFLG_J2000,                         "ecl_j2000" },
    { SEFLG_SPEED | SEFLG_J2000 | SEFLG_EQUATORIAL,      "equ_j2000" },
    { SEFLG_SPEED | SEFLG_NONUT,                         "nonut" },
    { SEFLG_SPEED | SEFLG_XYZ,                           "xyz_ecl_date" },
    { SEFLG_SPEED | SEFLG_XYZ | SEFLG_EQUATORIAL | SEFLG_J2000, "xyz_equ_j2000" },
    { SEFLG_SPEED | SEFLG_EQUATORIAL | SEFLG_ICRS,       "icrs" },
    { SEFLG_SPEED | SEFLG_RADIANS,                       "radians" },
    { SEFLG_SPEED | SEFLG_HELCTR,                        "helctr" },
    { SEFLG_SPEED | SEFLG_BARYCTR,                       "baryctr" },
    { SEFLG_SPEED | SEFLG_TRUEPOS,                       "truepos" },
    { SEFLG_SPEED | SEFLG_NOABERR,                       "noaberr" },
    { SEFLG_SPEED | SEFLG_NOGDEFL,                       "nogdefl" },
    { SEFLG_SPEED | SEFLG_SIDEREAL,                      "sidereal_lahiri" },
};
#define NFLAGS ((int)(sizeof(flag_combos) / sizeof(flag_combos[0])))

struct backend {
    int flag;
    const char *name;
};

static struct backend backends[] = {
    { SEFLG_SWIEPH, "sweph" },
    { SEFLG_JPLEPH, "jpl" },
};
#define NBACKENDS ((int)(sizeof(backends) / sizeof(backends[0])))

int main(void) {
    double xx[6];
    char serr[256];
    char star_buf[512];
    int first = 1;

    swe_set_ephe_path("../../ephe");
    swe_set_jpl_file("de441.eph");
    swe_set_sid_mode(SE_SIDM_LAHIRI, 0, 0);

    printf("[\n");
    for (int b = 0; b < NBACKENDS; b++) {
        for (int i = 0; i < NSTARS; i++) {
            for (int j = 0; j < NEPOCHS; j++) {
                for (int k = 0; k < NFLAGS; k++) {
                    int iflag = backends[b].flag | flag_combos[k].flag;
                    strncpy(star_buf, stars[i], sizeof(star_buf) - 1);
                    star_buf[sizeof(star_buf) - 1] = '\0';
                    serr[0] = '\0';
                    int retflag = swe_fixstar2(star_buf, epochs[j], iflag, xx, serr);
                    if (retflag < 0) {
                        fprintf(stderr, "%s %s %.1f %s: %s\n", backends[b].name,
                                stars[i], epochs[j], flag_combos[k].name, serr);
                        return 1;
                    }
                    if (!first) printf(",\n");
                    first = 0;
                    printf("  {\"backend\": \"%s\", \"star\": \"%s\", \"jd\": %.1f,"
                           " \"flags\": %d, \"flag_name\": \"%s\", \"retflag\": %d,"
                           " \"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
                           backends[b].name, stars[i], epochs[j], iflag,
                           flag_combos[k].name, retflag,
                           xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
                }
            }
        }
    }
    printf("\n]\n");
    swe_close();
    return 0;
}
