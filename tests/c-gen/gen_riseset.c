/* golden-oracle: split (Moshier + Swiss/JPL cases, tests/c-gen/golden_split.h) */
/* golden-oracle-files: se3 */
/*
 * Generates golden reference data for the rise/set/meridian-transit full algorithm:
 * swe_rise_trans_true_hor (SE_BIT_FORCE_SLOW_METHOD is included in rsmi for clarity, though it
 * has no effect on this function -- it only matters to the swe_rise_trans dispatcher, RSE 4).
 *
 * Compile (from repo root):
 *   cc -O2 -I../swisseph -o tests/c-gen/gen_riseset tests/c-gen/gen_riseset.c \
 *      -L../swisseph -lswe -lm
 * Run:
 *   ./tests/c-gen/gen_riseset > tests/golden-data/riseset.json
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"
#include "golden_split.h"
#include "golden_star.h"

struct geopos_t { double lon, lat, height; const char *name; };
static struct geopos_t geoposs[] = {
    { 8.55, 47.37, 500.0, "Zurich" },
    { 0.0, 0.0, 0.0, "Null Island" },
    { 18.95, 69.65, 10.0, "Tromso" },
};
#define N_GEOPOS (sizeof(geoposs) / sizeof(geoposs[0]))

static int bodies[] = { SE_SUN, SE_MOON };
static const char *body_names[] = { "Sun", "Moon" };
#define N_BODY (sizeof(bodies) / sizeof(bodies[0]))

static double tjd_uts[] = { 2451545.0, 2459000.5 };
#define N_TJD (sizeof(tjd_uts) / sizeof(tjd_uts[0]))

static int rsmis[] = { SE_CALC_RISE, SE_CALC_SET, SE_CALC_MTRANSIT };
static const char *rsmi_names[] = { "RISE", "SET", "MTRANSIT" };
#define N_RSMI (sizeof(rsmis) / sizeof(rsmis[0]))

int main(void) {
    int first;
    swe_set_ephe_path("../../ephe");

    printf("{\n");
    printf("  \"full\": [\n");
    first = 1;
    if (gen_moshier())
    for (size_t ig = 0; ig < N_GEOPOS; ig++) {
        for (size_t ib = 0; ib < N_BODY; ib++) {
            for (size_t it = 0; it < N_TJD; it++) {
                for (size_t ir = 0; ir < N_RSMI; ir++) {
                    double geopos[3] = { geoposs[ig].lon, geoposs[ig].lat, geoposs[ig].height };
                    double tjd_ut = tjd_uts[it];
                    int32 ipl = bodies[ib];
                    int32 rsmi = rsmis[ir] | SE_BIT_FORCE_SLOW_METHOD;
                    double tret[10] = { 0 };
                    char serr[256] = { 0 };
                    int32 retval = swe_rise_trans_true_hor(
                        tjd_ut, ipl, NULL, SEFLG_MOSEPH, rsmi, geopos,
                        1013.25, 15.0, 0.0, tret, serr);
                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"geopos\": [%.17g, %.17g, %.17g], \"geopos_name\": \"%s\", "
                           "\"body\": \"%s\", \"tjd_ut\": %.17g, \"rsmi\": \"%s\", "
                           "\"retval\": %d, \"tret0\": %.20e}",
                           geopos[0], geopos[1], geopos[2], geoposs[ig].name,
                           body_names[ib], tjd_ut, rsmi_names[ir], (int)retval, tret[0]);
                }
            }
        }
    }
    printf("\n  ],\n");

    /* "dip" -- horhgt == -100 (auto horizon-dip sentinel) crossed with atpress == 0
     * (auto-pressure-estimate sentinel elsewhere in the codebase, but calc_dip/swecl.c:4415-4416
     * pass atpress straight through unmodified). Locks in that the two sentinels do NOT combine
     * into a barometric estimate inside calc_dip. Uses NO_REFRACTION | DISC_CENTER so horhgt is
     * compared directly against true (unrefracted) altitude -- the default refracted round-trip
     * path damps sensitivity to horhgt near the horizon (refraction flattens apparent altitude
     * there), which made a real atpress-handling bug produce a sub-microsecond-day time delta
     * and go undetected at 1e-6 day tolerance. */
    printf("  \"dip\": [\n");
    first = 1;
    if (gen_moshier())
    {
        static double dip_atpresses[] = { 0.0, 1013.25 };
        for (size_t ig = 0; ig < N_GEOPOS; ig++) {
            for (size_t ia = 0; ia < 2; ia++) {
                double geopos[3] = { geoposs[ig].lon, geoposs[ig].lat, geoposs[ig].height };
                double tjd_ut = 2451545.0;
                double tret[10] = { 0 };
                char serr[256] = { 0 };
                int32 retval = swe_rise_trans_true_hor(
                    tjd_ut, SE_SUN, NULL, SEFLG_MOSEPH,
                    SE_CALC_RISE | SE_BIT_NO_REFRACTION | SE_BIT_DISC_CENTER | SE_BIT_FORCE_SLOW_METHOD,
                    geopos, dip_atpresses[ia], 15.0, -100.0, tret, serr);
                if (!first) printf(",\n");
                first = 0;
                printf("    {\"geopos\": [%.17g, %.17g, %.17g], \"geopos_name\": \"%s\", "
                       "\"tjd_ut\": %.17g, \"atpress\": %.17g, "
                       "\"retval\": %d, \"tret0\": %.20e}",
                       geopos[0], geopos[1], geopos[2], geoposs[ig].name,
                       tjd_ut, dip_atpresses[ia], (int)retval, tret[0]);
            }
        }
    }
    printf("\n  ],\n");

    /* "mtrans_flags" -- meridian/anti-meridian transit with SEFLG_NONUT | SEFLG_TRUEPOS set on
     * epheflag. calc_mer_trans (swecl.c:4701) masks epheflag down to SEFLG_EPHMASK only, dropping
     * NONUT/TRUEPOS -- unlike the rise/set branch, which keeps them (swecl.c:4425). */
    printf("  \"mtrans_flags\": [\n");
    first = 1;
    if (gen_moshier())
    {
        static int32 mtrans_rsmis[] = { SE_CALC_MTRANSIT, SE_CALC_ITRANSIT };
        static const char *mtrans_rsmi_names[] = { "MTRANSIT", "ITRANSIT" };
        for (size_t ig = 0; ig < N_GEOPOS; ig++) {
            for (size_t ib = 0; ib < N_BODY; ib++) {
                for (size_t ir = 0; ir < 2; ir++) {
                    double geopos[3] = { geoposs[ig].lon, geoposs[ig].lat, geoposs[ig].height };
                    double tjd_ut = 2451545.0;
                    int32 ipl = bodies[ib];
                    double tret[10] = { 0 };
                    char serr[256] = { 0 };
                    int32 retval = swe_rise_trans_true_hor(
                        tjd_ut, ipl, NULL, SEFLG_MOSEPH | SEFLG_NONUT | SEFLG_TRUEPOS,
                        mtrans_rsmis[ir], geopos, 1013.25, 15.0, 0.0, tret, serr);
                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"geopos\": [%.17g, %.17g, %.17g], \"geopos_name\": \"%s\", "
                           "\"body\": \"%s\", \"tjd_ut\": %.17g, \"rsmi\": \"%s\", "
                           "\"retval\": %d, \"tret0\": %.20e}",
                           geopos[0], geopos[1], geopos[2], geoposs[ig].name,
                           body_names[ib], tjd_ut, mtrans_rsmi_names[ir], (int)retval, tret[0]);
                }
            }
        }
    }
    printf("\n  ],\n");

    /* "fast" -- swe_rise_trans dispatcher's fast path (rise_set_fast): 3 geopos (all |lat| <=
     * 60, so all are fast-eligible for both Sun and Moon) x 2 bodies x 2 epochs x RISE/SET (no
     * FORCE_SLOW -- that's what routes swe_rise_trans through the fast algorithm). */
    printf("  \"fast\": [\n");
    first = 1;
    if (gen_moshier())
    {
        static struct geopos_t fast_geoposs[] = {
            { 8.55, 47.37, 500.0, "Zurich" },
            { 0.0, 0.0, 0.0, "Null Island" },
            { 139.7, 35.7, 40.0, "Tokyo" },
        };
        size_t n_fast_geopos = sizeof(fast_geoposs) / sizeof(fast_geoposs[0]);
        static int32 fast_rsmis[] = { SE_CALC_RISE, SE_CALC_SET };
        static const char *fast_rsmi_names[] = { "RISE", "SET" };
        for (size_t ig = 0; ig < n_fast_geopos; ig++) {
            for (size_t ib = 0; ib < N_BODY; ib++) {
                for (size_t it = 0; it < N_TJD; it++) {
                    for (size_t ir = 0; ir < 2; ir++) {
                        double geopos[3] = { fast_geoposs[ig].lon, fast_geoposs[ig].lat, fast_geoposs[ig].height };
                        double tjd_ut = tjd_uts[it];
                        int32 ipl = bodies[ib];
                        int32 rsmi = fast_rsmis[ir];
                        double tret[10] = { 0 };
                        char serr[256] = { 0 };
                        int32 retval = swe_rise_trans(
                            tjd_ut, ipl, NULL, SEFLG_MOSEPH, rsmi, geopos,
                            1013.25, 15.0, tret, serr);
                        if (!first) printf(",\n");
                        first = 0;
                        printf("    {\"geopos\": [%.17g, %.17g, %.17g], \"geopos_name\": \"%s\", "
                               "\"body\": \"%s\", \"tjd_ut\": %.17g, \"rsmi\": \"%s\", "
                               "\"retval\": %d, \"tret0\": %.20e}",
                               geopos[0], geopos[1], geopos[2], fast_geoposs[ig].name,
                               body_names[ib], tjd_ut, fast_rsmi_names[ir], (int)retval, tret[0]);
                    }
                }
            }
        }
    }
    printf("\n  ],\n");

    /* "asteroid" -- rise/set/transit for numbered asteroid Eros (433) via SWIEPH, exercising
     * disc_diameter_m's asteroid-metadata branch (reads ast_diam from the SE1 file). SWIEPH is
     * required: MOSEPH asteroid calc depends on C's global sun_bary cache state. FORCE_SLOW
     * routes through rise_trans_true_hor which calls disc_diameter_m directly. */
    printf("  \"asteroid\": [\n");
    first = 1;
    if (gen_files())
    {
        static int32 ast_rsmis[] = { SE_CALC_RISE, SE_CALC_SET, SE_CALC_MTRANSIT };
        static const char *ast_rsmi_names[] = { "RISE", "SET", "MTRANSIT" };
        double geopos[3] = { 8.55, 47.37, 500.0 };
        double tjd_ut = 2451545.0;
        int32 ipl = SE_AST_OFFSET + 433;
        for (size_t ir = 0; ir < 3; ir++) {
            int32 rsmi = ast_rsmis[ir] | SE_BIT_FORCE_SLOW_METHOD;
            double tret[10] = { 0 };
            char serr[256] = { 0 };
            int32 retval = swe_rise_trans_true_hor(
                tjd_ut, ipl, NULL, SEFLG_SWIEPH, rsmi, geopos,
                1013.25, 15.0, 0.0, tret, serr);
            if (!first) printf(",\n");
            first = 0;
            printf("    {\"geopos\": [%.17g, %.17g, %.17g], \"geopos_name\": \"Zurich\", "
                   "\"body\": \"Eros_433\", \"tjd_ut\": %.17g, \"rsmi\": \"%s\", "
                   "\"iflag\": %d, \"retval\": %d, \"tret0\": %.20e}",
                   geopos[0], geopos[1], geopos[2],
                   tjd_ut, ast_rsmi_names[ir], SEFLG_SWIEPH, (int)retval, tret[0]);
        }
    }
    printf("\n  ],\n");

    /* "swiss" -- swe_rise_trans (dispatcher) on SWIEPH: D42 (fast-method latitude limits 56/63,
     * SE 2.10.04 60/65: lat 58 is fast for Sun only in SE3, lat 64 fast for no body in SE3 but
     * for the Sun in 2.10.04) and D43 (transit step 360.985647 - RA speed, fixed stars
     * recomputed every iteration). Fixed stars always take the slow method (swisseph-rs/235). */
    printf("  \"swiss\": [\n");
    first = 1;
    if (gen_files())
    {
        static struct geopos_t sw_geoposs[] = {
            { 8.55, 47.37, 500.0, "Zurich" },
            { -3.2, 58.0, 50.0, "lat58" },
            { 14.4, 64.0, 20.0, "lat64" },
        };
        static int32 sw_bodies[] = { SE_SUN, SE_MOON, SE_JUPITER, -1, -1 };
        static const char *sw_body_names[] = { "Sun", "Moon", "Jupiter", "Polaris", "Sirius" };
        static double sw_tjds[] = { 2451545.0, 2460700.5 };
        static int32 sw_rsmis[] = { SE_CALC_RISE, SE_CALC_SET, SE_CALC_MTRANSIT, SE_CALC_ITRANSIT };
        static const char *sw_rsmi_names[] = { "RISE", "SET", "MTRANSIT", "ITRANSIT" };
        for (size_t ig = 0; ig < 3; ig++) {
            for (size_t ib = 0; ib < 5; ib++) {
                for (size_t it = 0; it < 2; it++) {
                    for (size_t ir = 0; ir < 4; ir++) {
                        double geopos[3] = { sw_geoposs[ig].lon, sw_geoposs[ig].lat, sw_geoposs[ig].height };
                        char star[64] = { 0 };
                        int32 ipl = sw_bodies[ib];
                        double tret[10] = { 0 };
                        char serr[256] = { 0 };
                        int32 retval;
                        if (ipl < 0) {
                            gen_star_buf(star, sizeof(star), sw_body_names[ib]);
                            ipl = 0;
                        }
                        retval = swe_rise_trans(
                            sw_tjds[it], ipl, ipl == 0 && star[0] ? star : NULL, SEFLG_SWIEPH,
                            sw_rsmis[ir], geopos, 1013.25, 15.0, tret, serr);
                        if (!first) printf(",\n");
                        first = 0;
                        printf("    {\"geopos\": [%.17g, %.17g, %.17g], \"geopos_name\": \"%s\", "
                               "\"body\": \"%s\", \"tjd_ut\": %.17g, \"rsmi\": \"%s\", "
                               "\"retval\": %d, \"tret0\": %.20e}",
                               geopos[0], geopos[1], geopos[2], sw_geoposs[ig].name,
                               sw_body_names[ib], sw_tjds[it], sw_rsmi_names[ir], (int)retval, tret[0]);
                    }
                }
            }
        }
    }
    printf("\n  ],\n");

    /* "pole" -- swe_rise_trans_true_hor on SWIEPH at or near a pole (swisseph-rs/281). At lat +-90
     * a star's altitude is flat: find_maximum divides by zero and the culmination times are NaN or
     * inf, which C 3.02 never inserts into the mesh (`tculm[i] < tc[j]` is false); it also keeps at
     * most 4 culminations (swecl.c:4725). The lat 89.9 Sun cases near the equinoxes do find a
     * crossing. */
    printf("  \"pole\": [\n");
    first = 1;
    if (gen_files())
    {
        static const struct { double lat; const char *body; double tjd_ut; int set; } pc[] = {
            { 90.0, "Aldebaran", 2460549.05, 1 },  /* 5+ extrema: the cap decides */
            { 90.0, "Aldebaran", 2460592.55, 1 },
            { 90.0, "Regulus", 2460374.85, 1 },
            { 90.0, "Spica", 2451609.55, 1 },      /* NaN culminations */
            { 90.0, "Spica", 2460407.6, 1 },
            { -90.0, "Spica", 2451788.95, 1 },
            { -90.0, "Regulus", 2460403.85, 1 },
            { 90.0, "Aldebaran", 2451633.05, 1 },
            { 90.0, "Spica", 2451609.55, 0 },
            { 89.9, "Sun", 2451620.8, 0 },
            { 89.9, "Sun", 2451811.2, 1 },
            /* lat 89.9999: the star's altitude swings by 1e-4 deg a day, so a 3e-10 deg error in
             * the topocentric star (deflection from xobs, swisseph-rs/283) moved these by up to
             * 4e-6 day; each also depends on C's xc round trip in rise_app_height */
            { 89.9999, "Mintaka", 2342145.4, 0 },
            { 89.9999, "Mintaka", 2342145.4, 1 },
            { 89.9999, "Mintaka", 2342145.5, 0 },
            { 89.9999, "Mintaka", 2342145.5, 1 },
            { 89.9999, "Mintaka", 2342145.6, 1 },
            { 89.9999, "Mintaka", 2341120.2, 0 },  /* without the xc round trip: 9e-10 day off */
            { 89.9999, "Zaniah", 2444603.5, 0 },
            { 89.9999, "Zaniah", 2444603.5, 1 },
        };
        for (size_t i = 0; i < sizeof(pc) / sizeof(pc[0]); i++) {
            double geopos[3] = { 10.0, pc[i].lat, 0.0 };
            char star[64] = { 0 };
            int32 ipl = SE_SUN;
            double tret[10] = { 0 };
            char serr[256] = { 0 };
            int32 rsmi = (pc[i].set ? SE_CALC_SET : SE_CALC_RISE) | SE_BIT_FORCE_SLOW_METHOD;
            if (strcmp(pc[i].body, "Sun") != 0)
                gen_star_buf(star, sizeof(star), pc[i].body);
            int32 retval = swe_rise_trans_true_hor(
                pc[i].tjd_ut, ipl, star[0] ? star : NULL, SEFLG_SWIEPH, rsmi, geopos,
                1013.25, 15.0, 0.0, tret, serr);
            if (!first) printf(",\n");
            first = 0;
            printf("    {\"geopos\": [%.17g, %.17g, %.17g], \"geopos_name\": \"pole\", "
                   "\"body\": \"%s\", \"tjd_ut\": %.17g, \"rsmi\": \"%s\", "
                   "\"retval\": %d, \"tret0\": %.20e}",
                   geopos[0], geopos[1], geopos[2], pc[i].body, pc[i].tjd_ut,
                   pc[i].set ? "SET" : "RISE", (int)retval, tret[0]);
        }
    }
    printf("\n  ]\n");

    printf("}\n");
    return 0;
}
