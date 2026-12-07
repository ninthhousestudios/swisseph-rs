/* golden-oracle: se3 */
/*
 * Golden data for SE3 swi_vec_angle (atan2 instead of acos of the dot product; SE3 §29.3 h, m,
 * swisseph-rs/225, docs/c-ref-se3-delta.md D31, D45). acos() has steps of ~1.5e-8 rad near 0.
 *
 * Sections:
 * - "houses": swe_houses_ex2 + SEFLG_SIDEREAL with SE_SIDBIT_ECL_T0 / SE_SIDBIT_SSY_PLANE (D45:
 *   dvpxe, the frame angle on the sidereal plane, is near 0 close to t0). Dates cluster around
 *   the Lahiri t0 (2435553.5 TT), where the acos steps show in the last digits of the cusps.
 *   Speeds are included.
 * - "pheno": swe_pheno attr[0..3] (D31: phase angle, elongation) for Sun and Mercury..Pluto,
 *   incl. the Mercury and Venus transits (small elongations).
 *
 * Kept out until other SE3 tasks land (their own suites cover them after their flips):
 * - Eclipses and occultations: every D31 site there also carries D32 (umbra factor), D33/D34
 *   (eclipse_where), D38 (occult maximum) or the WGS84 Earth radius. eclipse, eclipse_files
 *   pass vs se3 at their tolerances with D31 adopted (swisseph-rs/225 triage), except
 *   occ_where (swisseph-rs/234).
 * - The Moon in pheno (untriaged ~3e-7 deg phase angle vs se3, see gen_pheno.c), Saturn's
 *   magnitude attr[4] (D41, swisseph-rs/235), TOPOCTR (swisseph-rs/232), house system H
 *   (D44, swisseph-rs/236), dates after 2026 (delta T, swisseph-rs/226).
 *
 * Build/run: tools/regen-golden.sh gen_vec_angle
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"

/* Lahiri (1) and Fagan/Bradley (0), each with either geometric bit. */
static const int sid_modes[] = {
    SE_SIDM_LAHIRI | SE_SIDBIT_ECL_T0,
    SE_SIDM_LAHIRI | SE_SIDBIT_SSY_PLANE,
    SE_SIDM_FAGAN_BRADLEY | SE_SIDBIT_ECL_T0,
    SE_SIDM_FAGAN_BRADLEY | SE_SIDBIT_SSY_PLANE,
};
#define NSID ((int)(sizeof(sid_modes) / sizeof(sid_modes[0])))

/* UT; the Lahiri t0 is 2435553.5 TT (delta T ~ 31 s). */
static const double house_dates[] = {
    2435553.4996, 2435553.49, 2435553.4, 2435553.6, 2435554.5, 2435563.5,
    2433282.42, 2451545.0,
};
#define NHDATES ((int)(sizeof(house_dates) / sizeof(house_dates[0])))

static const char hsystems[] = { 'P', 'K', 'O', 'R', 'C', 'E', 'W', 'B' };
#define NHSYS ((int)(sizeof(hsystems) / sizeof(hsystems[0])))

static const double lats[] = { 47.4, 0.0, -33.9 };
#define NLATS ((int)(sizeof(lats) / sizeof(lats[0])))

static const int pheno_bodies[] = { SE_SUN, SE_MERCURY, SE_VENUS, SE_MARS, SE_JUPITER,
                                    SE_SATURN, SE_URANUS, SE_NEPTUNE, SE_PLUTO };
#define NPBODIES ((int)(sizeof(pheno_bodies) / sizeof(pheno_bodies[0])))

/* TT. 2456085.6: Venus transit 2012-06-06; 2458799.1: Mercury transit 2019-11-11. */
static const double pheno_dates[] = {
    2451545.0, 2456085.6, 2458799.1, 2433282.5, 2415020.0, 2460310.5,
};
#define NPDATES ((int)(sizeof(pheno_dates) / sizeof(pheno_dates[0])))

static const int pheno_flags[] = { SEFLG_SWIEPH, SEFLG_SWIEPH | SEFLG_TRUEPOS,
                                   SEFLG_SWIEPH | SEFLG_HELCTR };
#define NPFLAGS ((int)(sizeof(pheno_flags) / sizeof(pheno_flags[0])))

static void print_arr(const char *name, const double *x, int from, int to, int last)
{
    printf("\"%s\": [", name);
    for (int i = from; i <= to; i++)
        printf("%.17g%s", x[i], i < to ? ", " : "");
    printf("]%s", last ? "" : ", ");
}

int main(void)
{
    double cusp[13], ascmc[10], cusp_speed[13], ascmc_speed[10], attr[20];
    char serr[256];
    int first;

    printf("{\n  \"houses\": [\n");
    first = 1;
    for (int s = 0; s < NSID; s++) {
        for (int d = 0; d < NHDATES; d++) {
            for (int h = 0; h < NHSYS; h++) {
                for (int l = 0; l < NLATS; l++) {
                    /* Fresh C state per case. */
                    swe_close();
                    swe_set_ephe_path("../../ephe");
                    swe_set_sid_mode(sid_modes[s], 0, 0);
                    memset(cusp, 0, sizeof(cusp));
                    memset(ascmc, 0, sizeof(ascmc));
                    memset(cusp_speed, 0, sizeof(cusp_speed));
                    memset(ascmc_speed, 0, sizeof(ascmc_speed));
                    serr[0] = '\0';
                    int retc = swe_houses_ex2(house_dates[d], SEFLG_SIDEREAL, lats[l], 8.55,
                                              hsystems[h], cusp, ascmc, cusp_speed,
                                              ascmc_speed, serr);
                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"tjd_ut\": %.17g, \"geolat\": %.17g, \"geolon\": 8.55, "
                           "\"hsys\": \"%c\", \"sid_mode\": %d, \"retc\": %d, ",
                           house_dates[d], lats[l], hsystems[h], sid_modes[s], retc);
                    print_arr("cusps", cusp, 1, 12, 0);
                    print_arr("cusp_speed", cusp_speed, 1, 12, 0);
                    print_arr("ascmc", ascmc, 0, 7, 0);
                    print_arr("ascmc_speed", ascmc_speed, 0, 7, 1);
                    printf("}");
                }
            }
        }
    }
    printf("\n  ],\n  \"pheno\": [\n");
    first = 1;
    for (int b = 0; b < NPBODIES; b++) {
        for (int d = 0; d < NPDATES; d++) {
            for (int f = 0; f < NPFLAGS; f++) {
                if (pheno_bodies[b] == SE_SUN && (pheno_flags[f] & SEFLG_HELCTR))
                    continue;
                swe_close();
                swe_set_ephe_path("../../ephe");
                memset(attr, 0, sizeof(attr));
                serr[0] = '\0';
                int retflag = swe_pheno(pheno_dates[d], pheno_bodies[b], pheno_flags[f], attr,
                                        serr);
                if (retflag < 0) {
                    fprintf(stderr, "pheno %d %.1f %d: %s\n", pheno_bodies[b], pheno_dates[d],
                            pheno_flags[f], serr);
                    return 1;
                }
                if (!first) printf(",\n");
                first = 0;
                printf("    {\"ipl\": %d, \"tjd_et\": %.17g, \"iflag\": %d, \"retflag\": %d, ",
                       pheno_bodies[b], pheno_dates[d], pheno_flags[f], retflag);
                print_arr("attr", attr, 0, 3, 1);
                printf("}");
            }
        }
    }
    printf("\n  ]\n}\n");
    swe_close();
    return 0;
}
