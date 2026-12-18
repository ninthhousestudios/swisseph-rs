/* golden-oracle: split (Moshier + Swiss/JPL cases, tests/c-gen/golden_split.h) */
/* golden-oracle-files: se3 */
/*
 * Generates golden reference data for swe_houses_armc_ex2 (house systems).
 *
 * Compile (from repo root):
 *   cc -O2 -I../swisseph -o tests/c-gen/gen_houses tests/c-gen/gen_houses.c \
 *      -L../swisseph -lswe -lm
 * Run:
 *   ./tests/c-gen/gen_houses > tests/golden-data/houses.json
 */

#include <stdio.h>
#include <string.h>
#include <math.h>
#include "swephexp.h"
#include "golden_split.h"
#include "golden_star.h"

/* Pre-fill for the swisseph-rs/163 sections: any element C leaves unwritten shows up as -999
 * in the golden instead of passing for a deliberate 0 (e.g. Gauquelin 13..36 on failure). */
#define SENTINEL (-999.0)
static void fill_sentinel(double *a, int n) {
    int i;
    for (i = 0; i < n; i++)
        a[i] = SENTINEL;
}

/* Battery reused across all houses sub-tasks. */
static double armcs[] = { 0.0, 47.5, 123.4, 215.7, 290.1, 350.0 };
#define N_ARMC (sizeof(armcs) / sizeof(armcs[0]))

static double geolats[] = { 51.5, -33.87, 0.0, 64.0, -64.0 };
#define N_GEOLAT (sizeof(geolats) / sizeof(geolats[0]))

static double epss[] = { 23.4392911 };
#define N_EPS (sizeof(epss) / sizeof(epss[0]))

static char equal_family_systems[] = { 'A', 'D', 'N', 'V', 'W' };
#define N_EQUAL_FAMILY (sizeof(equal_family_systems) / sizeof(equal_family_systems[0]))

static char quad_arith_systems[] = { 'O', 'S', 'X', 'M', 'F', 'B' };
#define N_QUAD_ARITH (sizeof(quad_arith_systems) / sizeof(quad_arith_systems[0]))

static char great_circle_systems[] = { 'R', 'C', 'T', 'H', 'J' };
#define N_GREAT_CIRCLE (sizeof(great_circle_systems) / sizeof(great_circle_systems[0]))

static char iterative_systems[] = { 'P', 'K' };
#define N_ITERATIVE (sizeof(iterative_systems) / sizeof(iterative_systems[0]))

static char closed_form_misc_systems[] = { 'U', 'Y', 'L', 'Q' };
#define N_CLOSED_FORM_MISC (sizeof(closed_form_misc_systems) / sizeof(closed_form_misc_systems[0]))

static char sunshine_systems[] = { 'I', 'i' };
#define N_SUNSHINE (sizeof(sunshine_systems) / sizeof(sunshine_systems[0]))

/* Sun declinations spanning the year, one assigned per (armc, geolat) case (rotated) rather
 * than full cross-product, to bound case count to N_SUNSHINE * N_ARMC * N_GEOLAT = 60. */
static double sundecs[] = { -23.0, -10.0, 0.0, 10.0, 23.0 };
#define N_SUNDEC (sizeof(sundecs) / sizeof(sundecs[0]))

/* Polar-circle geolats, added to this task's battery only, to exercise the Placidus/Koch/
 * Gauquelin Porphyry fallback (|fi| >= 90-eps, eps=23.4392911 => cutoff ~66.56 deg). */
static double polar_geolats[] = { 51.5, -33.87, 0.0, 64.0, -64.0, 78.0, -78.0 };
#define N_POLAR_GEOLAT (sizeof(polar_geolats) / sizeof(polar_geolats[0]))

/* --- Houses 7/9 (Ephemeris UT wrappers + traditional sidereal) --- */

struct ut_triple { double tjd_ut, geolat, geolon; };

static struct ut_triple ut_triples[] = {
    { 2451545.0,  51.5,    -0.13  },  /* J2000.0, London */
    { 2460310.5, -33.87,  151.21  },  /* 2024-Jan-1, Sydney */
    { 2433282.5,   0.0,     0.0   },  /* 1950-Jan-1, equator */
    { 2488069.5,  40.71,  -74.01  },  /* 2100-Jan-1, New York */
    { 2378496.5,  64.0,    10.0   },  /* 1800-Jan-1, near-polar N */
    { 2305447.5, -64.0,   151.0   },  /* 1600-Jan-1, near-polar S */
};
#define N_UT_TRIPLE (sizeof(ut_triples) / sizeof(ut_triples[0]))

static char ut_wrapper_systems[] = { 'P', 'K', 'C', 'R', 'W', 'I' };
#define N_UT_WRAPPER_SYS (sizeof(ut_wrapper_systems) / sizeof(ut_wrapper_systems[0]))

static char sidereal_trad_systems[] = { 'P', 'W', 'E' };
#define N_SIDEREAL_TRAD_SYS (sizeof(sidereal_trad_systems) / sizeof(sidereal_trad_systems[0]))

/* --- Houses 9/9 (ECL_T0 / SSY_PLANE geometric sidereal projections) --- */

static char sidereal_geom_systems[] = { 'P', 'C', 'W', 'N' };
#define N_SIDEREAL_GEOM_SYS (sizeof(sidereal_geom_systems) / sizeof(sidereal_geom_systems[0]))

static int sidereal_geom_modes[] = {
    SE_SIDM_LAHIRI | SE_SIDBIT_ECL_T0,
    SE_SIDM_LAHIRI | SE_SIDBIT_SSY_PLANE,
};
#define N_SIDEREAL_GEOM_MODES (sizeof(sidereal_geom_modes) / sizeof(sidereal_geom_modes[0]))

int main(void) {
    int ia, ig, ie, is;
    int first;
    double cusp[40], cusp_speed[40], ascmc[10], ascmc_speed[10];
    char serr[256];

    printf("{\n");

    /* --- angles_special: the 8 ascmc special points + speeds, system-independent --- */
    printf("  \"angles_special\": [\n");
    first = 1;
    if (gen_files())
    for (ia = 0; ia < N_ARMC; ia++) {
        for (ig = 0; ig < N_GEOLAT; ig++) {
            for (ie = 0; ie < N_EPS; ie++) {
                double armc = armcs[ia];
                double geolat = geolats[ig];
                double eps = epss[ie];
                int retc;

                memset(cusp, 0, sizeof(cusp));
                memset(cusp_speed, 0, sizeof(cusp_speed));
                memset(ascmc, 0, sizeof(ascmc));
                memset(ascmc_speed, 0, sizeof(ascmc_speed));
                serr[0] = '\0';

                retc = swe_houses_armc_ex2(armc, geolat, eps, 'P', cusp, ascmc,
                                            cusp_speed, ascmc_speed, serr);
                (void)retc;

                if (!first) printf(",\n");
                first = 0;
                printf("    {\"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                       "\"ascmc\": [%.20e, %.20e, %.20e, %.20e, %.20e, %.20e, %.20e, %.20e], "
                       "\"ascmc_speed\": [%.20e, %.20e, %.20e, %.20e, %.20e, %.20e, %.20e, %.20e]}",
                       armc, geolat, eps,
                       ascmc[0], ascmc[1], ascmc[2], ascmc[3], ascmc[4], ascmc[5], ascmc[6], ascmc[7],
                       ascmc_speed[0], ascmc_speed[1], ascmc_speed[2], ascmc_speed[3],
                       ascmc_speed[4], ascmc_speed[5], ascmc_speed[6], ascmc_speed[7]);
            }
        }
    }
    printf("\n  ],\n");

    /* --- equal_family: cusps[1..12] + speeds for A/D/N/V/W --- */
    printf("  \"equal_family\": [\n");
    first = 1;
    if (gen_files())
    for (is = 0; is < N_EQUAL_FAMILY; is++) {
        char hsys = equal_family_systems[is];
        for (ia = 0; ia < N_ARMC; ia++) {
            for (ig = 0; ig < N_GEOLAT; ig++) {
                for (ie = 0; ie < N_EPS; ie++) {
                    double armc = armcs[ia];
                    double geolat = geolats[ig];
                    double eps = epss[ie];
                    int retc, i;

                    memset(cusp, 0, sizeof(cusp));
                    memset(cusp_speed, 0, sizeof(cusp_speed));
                    memset(ascmc, 0, sizeof(ascmc));
                    memset(ascmc_speed, 0, sizeof(ascmc_speed));
                    serr[0] = '\0';

                    retc = swe_houses_armc_ex2(armc, geolat, eps, hsys, cusp, ascmc,
                                                cusp_speed, ascmc_speed, serr);
                    (void)retc;

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"hsys\": \"%c\", \"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                           "\"cusps\": [", hsys, armc, geolat, eps);
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                    }
                    printf("], \"cusp_speed\": [");
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                    }
                    printf("]}");
                }
            }
        }
    }
    printf("\n  ],\n");

    /* --- quad_arith: cusps[1..12] + speeds for O/S/X/M/F --- */
    printf("  \"quad_arith\": [\n");
    first = 1;
    if (gen_files())
    for (is = 0; is < N_QUAD_ARITH; is++) {
        char hsys = quad_arith_systems[is];
        for (ia = 0; ia < N_ARMC; ia++) {
            for (ig = 0; ig < N_GEOLAT; ig++) {
                for (ie = 0; ie < N_EPS; ie++) {
                    double armc = armcs[ia];
                    double geolat = geolats[ig];
                    double eps = epss[ie];
                    int retc, i;

                    memset(cusp, 0, sizeof(cusp));
                    memset(cusp_speed, 0, sizeof(cusp_speed));
                    memset(ascmc, 0, sizeof(ascmc));
                    memset(ascmc_speed, 0, sizeof(ascmc_speed));
                    serr[0] = '\0';

                    retc = swe_houses_armc_ex2(armc, geolat, eps, hsys, cusp, ascmc,
                                                cusp_speed, ascmc_speed, serr);
                    (void)retc;

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"hsys\": \"%c\", \"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                           "\"cusps\": [", hsys, armc, geolat, eps);
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                    }
                    printf("], \"cusp_speed\": [");
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                    }
                    printf("]}");
                }
            }
        }
    }
    /* Alcabitius near-polar supplement: exercise the r-clamp boundary (|r| → 1). */
    if (gen_files())
    {
        double polar_lats[] = { 78.0, -78.0 };
        int np = sizeof(polar_lats) / sizeof(polar_lats[0]);
        int ip;
        for (ia = 0; ia < N_ARMC; ia++) {
            for (ip = 0; ip < np; ip++) {
                for (ie = 0; ie < N_EPS; ie++) {
                    double armc = armcs[ia];
                    double geolat = polar_lats[ip];
                    double eps = epss[ie];
                    int retc, i;

                    memset(cusp, 0, sizeof(cusp));
                    memset(cusp_speed, 0, sizeof(cusp_speed));
                    memset(ascmc, 0, sizeof(ascmc));
                    memset(ascmc_speed, 0, sizeof(ascmc_speed));
                    serr[0] = '\0';

                    retc = swe_houses_armc_ex2(armc, geolat, eps, 'B', cusp, ascmc,
                                                cusp_speed, ascmc_speed, serr);
                    (void)retc;

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"hsys\": \"B\", \"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                           "\"cusps\": [", armc, geolat, eps);
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                    }
                    printf("], \"cusp_speed\": [");
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                    }
                    printf("]}");
                }
            }
        }
    }
    printf("\n  ],\n");

    /* --- great_circle: cusps[1..12] + speeds for R/C/T/H/J --- */
    printf("  \"great_circle\": [\n");
    first = 1;
    if (gen_files())
    for (is = 0; is < N_GREAT_CIRCLE; is++) {
        char hsys = great_circle_systems[is];
        for (ia = 0; ia < N_ARMC; ia++) {
            for (ig = 0; ig < N_GEOLAT; ig++) {
                for (ie = 0; ie < N_EPS; ie++) {
                    double armc = armcs[ia];
                    double geolat = geolats[ig];
                    double eps = epss[ie];
                    int retc, i;

                    memset(cusp, 0, sizeof(cusp));
                    memset(cusp_speed, 0, sizeof(cusp_speed));
                    memset(ascmc, 0, sizeof(ascmc));
                    memset(ascmc_speed, 0, sizeof(ascmc_speed));
                    serr[0] = '\0';

                    retc = swe_houses_armc_ex2(armc, geolat, eps, hsys, cusp, ascmc,
                                                cusp_speed, ascmc_speed, serr);
                    (void)retc;

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"hsys\": \"%c\", \"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                           "\"cusps\": [", hsys, armc, geolat, eps);
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                    }
                    printf("], \"cusp_speed\": [");
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                    }
                    printf("]}");
                }
            }
        }
    }
    printf("\n  ],\n");

    /* --- iterative: cusps[1..12] + speeds for P/K, incl. polar-circle geolats --- */
    printf("  \"iterative\": [\n");
    first = 1;
    if (gen_files())
    for (is = 0; is < N_ITERATIVE; is++) {
        char hsys = iterative_systems[is];
        for (ia = 0; ia < N_ARMC; ia++) {
            for (ig = 0; ig < N_POLAR_GEOLAT; ig++) {
                for (ie = 0; ie < N_EPS; ie++) {
                    double armc = armcs[ia];
                    double geolat = polar_geolats[ig];
                    double eps = epss[ie];
                    int retc, i;

                    memset(cusp, 0, sizeof(cusp));
                    memset(cusp_speed, 0, sizeof(cusp_speed));
                    memset(ascmc, 0, sizeof(ascmc));
                    memset(ascmc_speed, 0, sizeof(ascmc_speed));
                    serr[0] = '\0';

                    retc = swe_houses_armc_ex2(armc, geolat, eps, hsys, cusp, ascmc,
                                                cusp_speed, ascmc_speed, serr);
                    (void)retc;

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"hsys\": \"%c\", \"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                           "\"cusps\": [", hsys, armc, geolat, eps);
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                    }
                    printf("], \"cusp_speed\": [");
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                    }
                    printf("]}");
                }
            }
        }
    }
    printf("\n  ],\n");

    /* --- gauquelin36: cusps[1..36] + speeds for G, incl. polar-circle geolats --- */
    printf("  \"gauquelin36\": [\n");
    first = 1;
    if (gen_files())
    for (ia = 0; ia < N_ARMC; ia++) {
        for (ig = 0; ig < N_POLAR_GEOLAT; ig++) {
            for (ie = 0; ie < N_EPS; ie++) {
                double armc = armcs[ia];
                double geolat = polar_geolats[ig];
                double eps = epss[ie];
                int retc, i;

                memset(cusp, 0, sizeof(cusp));
                memset(cusp_speed, 0, sizeof(cusp_speed));
                memset(ascmc, 0, sizeof(ascmc));
                memset(ascmc_speed, 0, sizeof(ascmc_speed));
                serr[0] = '\0';

                retc = swe_houses_armc_ex2(armc, geolat, eps, 'G', cusp, ascmc,
                                            cusp_speed, ascmc_speed, serr);
                (void)retc;

                if (!first) printf(",\n");
                first = 0;
                printf("    {\"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                       "\"cusps\": [", armc, geolat, eps);
                for (i = 1; i <= 36; i++) {
                    printf("%.20e%s", cusp[i], (i < 36) ? ", " : "");
                }
                printf("], \"cusp_speed\": [");
                for (i = 1; i <= 36; i++) {
                    printf("%.20e%s", cusp_speed[i], (i < 36) ? ", " : "");
                }
                printf("]}");
            }
        }
    }
    printf("\n  ],\n");

    /* --- closed_form_misc: cusps[1..12] + speeds for U/Y/L/Q --- */
    printf("  \"closed_form_misc\": [\n");
    first = 1;
    if (gen_files())
    for (is = 0; is < N_CLOSED_FORM_MISC; is++) {
        char hsys = closed_form_misc_systems[is];
        for (ia = 0; ia < N_ARMC; ia++) {
            for (ig = 0; ig < N_GEOLAT; ig++) {
                for (ie = 0; ie < N_EPS; ie++) {
                    double armc = armcs[ia];
                    double geolat = geolats[ig];
                    double eps = epss[ie];
                    int retc, i;

                    memset(cusp, 0, sizeof(cusp));
                    memset(cusp_speed, 0, sizeof(cusp_speed));
                    memset(ascmc, 0, sizeof(ascmc));
                    memset(ascmc_speed, 0, sizeof(ascmc_speed));
                    serr[0] = '\0';

                    retc = swe_houses_armc_ex2(armc, geolat, eps, hsys, cusp, ascmc,
                                                cusp_speed, ascmc_speed, serr);
                    (void)retc;

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"hsys\": \"%c\", \"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                           "\"cusps\": [", hsys, armc, geolat, eps);
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                    }
                    printf("], \"cusp_speed\": [");
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                    }
                    printf("]}");
                }
            }
        }
    }
    printf("\n  ],\n");

    /* --- sunshine: cusps[1..12] + speeds for I/i, across a battery of Sun declinations.
     * ascmc[9] must be set BEFORE calling swe_houses_armc_ex2 -- that is how the ARMC-based
     * entry point receives Sun declination (c-ref-houses.md S11). */
    printf("  \"sunshine\": [\n");
    first = 1;
    if (gen_files())
    for (is = 0; is < N_SUNSHINE; is++) {
        char hsys = sunshine_systems[is];
        for (ia = 0; ia < N_ARMC; ia++) {
            for (ig = 0; ig < N_GEOLAT; ig++) {
                double armc = armcs[ia];
                double geolat = geolats[ig];
                double eps = epss[0];
                double sundec = sundecs[(ia * N_GEOLAT + ig) % N_SUNDEC];
                int retc, i;

                memset(cusp, 0, sizeof(cusp));
                memset(cusp_speed, 0, sizeof(cusp_speed));
                memset(ascmc, 0, sizeof(ascmc));
                memset(ascmc_speed, 0, sizeof(ascmc_speed));
                serr[0] = '\0';
                ascmc[9] = sundec;

                retc = swe_houses_armc_ex2(armc, geolat, eps, hsys, cusp, ascmc,
                                            cusp_speed, ascmc_speed, serr);
                (void)retc;

                if (!first) printf(",\n");
                first = 0;
                printf("    {\"hsys\": \"%c\", \"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                       "\"sundec\": %.20e, \"cusps\": [", hsys, armc, geolat, eps, sundec);
                for (i = 1; i <= 12; i++) {
                    printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                }
                printf("], \"cusp_speed\": [");
                for (i = 1; i <= 12; i++) {
                    printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                }
                printf("]}");
            }
        }
    }
    /* Circumpolar-Sun combinations (|tand(geolat)*tand(sundec)| >= 1): exercises Makransky's
     * sunshine_init ERR -> Porphyry fallback (swehouse.c:1175-1180, c-ref-houses.md S5 "I/i").
     * Treindl is included at the same combinations for contrast -- it never short-circuits on
     * this condition (sunshine_init's ERR is ignored), so 'I' should compute normally here. */
    if (gen_files())
    {
        double polar_lats[] = { 70.0, -70.0 };
        double polar_decs[] = { 23.0, -23.0 };
        double polar_armcs[] = { 0.0, 215.7 };
        int ip, id, ipa;
        for (is = 0; is < N_SUNSHINE; is++) {
            char hsys = sunshine_systems[is];
            for (ipa = 0; ipa < 2; ipa++) {
                for (ip = 0; ip < 2; ip++) {
                    for (id = 0; id < 2; id++) {
                        double armc = polar_armcs[ipa];
                        double geolat = polar_lats[ip];
                        double eps = epss[0];
                        double sundec = polar_decs[id];
                        int retc, i;

                        memset(cusp, 0, sizeof(cusp));
                        memset(cusp_speed, 0, sizeof(cusp_speed));
                        memset(ascmc, 0, sizeof(ascmc));
                        memset(ascmc_speed, 0, sizeof(ascmc_speed));
                        serr[0] = '\0';
                        ascmc[9] = sundec;

                        retc = swe_houses_armc_ex2(armc, geolat, eps, hsys, cusp, ascmc,
                                                    cusp_speed, ascmc_speed, serr);
                        (void)retc;

                        printf(",\n");
                        printf("    {\"hsys\": \"%c\", \"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                               "\"sundec\": %.20e, \"cusps\": [", hsys, armc, geolat, eps, sundec);
                        for (i = 1; i <= 12; i++) {
                            printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                        }
                        printf("], \"cusp_speed\": [");
                        for (i = 1; i <= 12; i++) {
                            printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                        }
                        printf("]}");
                    }
                }
            }
        }
    }
    printf("\n  ]\n");

    /* --- ut_wrapper: swe_houses_ex2 (UT-based, date-aware entry point). Exercises
     * Ephemeris::houses_ex2's own ARMC/obliquity/nutation/sidtime setup, plus the
     * self-computed Sun declination for hsys='I'. One triple gets a NONUT variant. */
    printf(",\n  \"ut_wrapper\": [\n");
    first = 1;
    if (gen_files())
    {
        int it, is2;
        for (it = 0; it < N_UT_TRIPLE; it++) {
            for (is2 = 0; is2 < N_UT_WRAPPER_SYS; is2++) {
                double tjd_ut = ut_triples[it].tjd_ut;
                double geolat = ut_triples[it].geolat;
                double geolon = ut_triples[it].geolon;
                char hsys = ut_wrapper_systems[is2];
                int retc, i;

                memset(cusp, 0, sizeof(cusp));
                memset(cusp_speed, 0, sizeof(cusp_speed));
                memset(ascmc, 0, sizeof(ascmc));
                memset(ascmc_speed, 0, sizeof(ascmc_speed));
                serr[0] = '\0';
                /* Fresh C state per case (see speed_edges_ut). */
                swe_close();
                swe_set_ephe_path("../../ephe");

                retc = swe_houses_ex2(tjd_ut, 0, geolat, geolon, hsys, cusp, ascmc,
                                       cusp_speed, ascmc_speed, serr);
                (void)retc;

                if (!first) printf(",\n");
                first = 0;
                printf("    {\"tjd_ut\": %.20e, \"geolat\": %.20e, \"geolon\": %.20e, "
                       "\"hsys\": \"%c\", \"nonut\": false, \"cusps\": [",
                       tjd_ut, geolat, geolon, hsys);
                for (i = 1; i <= 12; i++) {
                    printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                }
                printf("], \"cusp_speed\": [");
                for (i = 1; i <= 12; i++) {
                    printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                }
                printf("], \"ascmc\": [");
                for (i = 0; i < 8; i++) {
                    printf("%.20e%s", ascmc[i], (i < 7) ? ", " : "");
                }
                printf("], \"ascmc_speed\": [");
                for (i = 0; i < 8; i++) {
                    printf("%.20e%s", ascmc_speed[i], (i < 7) ? ", " : "");
                }
                printf("]}");
            }
        }

        /* NONUT variant: one triple (index 0), all systems in the subset. */
        for (is2 = 0; is2 < N_UT_WRAPPER_SYS; is2++) {
            double tjd_ut = ut_triples[0].tjd_ut;
            double geolat = ut_triples[0].geolat;
            double geolon = ut_triples[0].geolon;
            char hsys = ut_wrapper_systems[is2];
            int retc, i;

            memset(cusp, 0, sizeof(cusp));
            memset(cusp_speed, 0, sizeof(cusp_speed));
            memset(ascmc, 0, sizeof(ascmc));
            memset(ascmc_speed, 0, sizeof(ascmc_speed));
            serr[0] = '\0';
            swe_close();
            swe_set_ephe_path("../../ephe");

            retc = swe_houses_ex2(tjd_ut, SEFLG_NONUT, geolat, geolon, hsys, cusp, ascmc,
                                   cusp_speed, ascmc_speed, serr);
            (void)retc;

            printf(",\n");
            printf("    {\"tjd_ut\": %.20e, \"geolat\": %.20e, \"geolon\": %.20e, "
                   "\"hsys\": \"%c\", \"nonut\": true, \"cusps\": [",
                   tjd_ut, geolat, geolon, hsys);
            for (i = 1; i <= 12; i++) {
                printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
            }
            printf("], \"cusp_speed\": [");
            for (i = 1; i <= 12; i++) {
                printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
            }
            printf("], \"ascmc\": [");
            for (i = 0; i < 8; i++) {
                printf("%.20e%s", ascmc[i], (i < 7) ? ", " : "");
            }
            printf("], \"ascmc_speed\": [");
            for (i = 0; i < 8; i++) {
                printf("%.20e%s", ascmc_speed[i], (i < 7) ? ", " : "");
            }
            printf("]}");
        }
    }
    printf("\n  ]\n");

    /* --- sidereal_trad: swe_houses_ex2 with SEFLG_SIDEREAL, traditional (non ECL_T0/SSY_PLANE)
     * mode, Lahiri ayanamsa. Reuses the first 3 ut_triples. */
    swe_set_sid_mode(SE_SIDM_LAHIRI, 0, 0);
    printf(",\n  \"sidereal_trad\": [\n");
    first = 1;
    if (gen_files())
    {
        int it, is2;
        for (it = 0; it < 3; it++) {
            for (is2 = 0; is2 < N_SIDEREAL_TRAD_SYS; is2++) {
                double tjd_ut = ut_triples[it].tjd_ut;
                double geolat = ut_triples[it].geolat;
                double geolon = ut_triples[it].geolon;
                char hsys = sidereal_trad_systems[is2];
                int retc, i;

                memset(cusp, 0, sizeof(cusp));
                memset(cusp_speed, 0, sizeof(cusp_speed));
                memset(ascmc, 0, sizeof(ascmc));
                memset(ascmc_speed, 0, sizeof(ascmc_speed));
                serr[0] = '\0';

                retc = swe_houses_ex2(tjd_ut, SEFLG_SIDEREAL, geolat, geolon, hsys, cusp, ascmc,
                                       cusp_speed, ascmc_speed, serr);
                (void)retc;

                if (!first) printf(",\n");
                first = 0;
                printf("    {\"tjd_ut\": %.20e, \"geolat\": %.20e, \"geolon\": %.20e, "
                       "\"hsys\": \"%c\", \"sid_mode\": %d, \"cusps\": [",
                       tjd_ut, geolat, geolon, hsys, SE_SIDM_LAHIRI);
                for (i = 1; i <= 12; i++) {
                    printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                }
                printf("], \"cusp_speed\": [");
                for (i = 1; i <= 12; i++) {
                    printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                }
                printf("], \"ascmc\": [");
                for (i = 0; i < 8; i++) {
                    printf("%.20e%s", ascmc[i], (i < 7) ? ", " : "");
                }
                printf("], \"ascmc_speed\": [");
                for (i = 0; i < 8; i++) {
                    printf("%.20e%s", ascmc_speed[i], (i < 7) ? ", " : "");
                }
                printf("]}");
            }
        }
    }
    printf("\n  ],\n");

    /* --- sidereal_geom: swe_houses_ex2 with SEFLG_SIDEREAL, ECL_T0/SSY_PLANE geometric
     * projection modes (swehouse.c:318-532), Lahiri t0/ayan_t0. Reuses the first 3 ut_triples. */
    printf("  \"sidereal_geom\": [\n");
    first = 1;
    if (gen_files())
    {
        int it, is2, im;
        for (im = 0; im < N_SIDEREAL_GEOM_MODES; im++) {
            swe_set_sid_mode(sidereal_geom_modes[im], 0, 0);
            for (it = 0; it < 3; it++) {
                for (is2 = 0; is2 < N_SIDEREAL_GEOM_SYS; is2++) {
                    double tjd_ut = ut_triples[it].tjd_ut;
                    double geolat = ut_triples[it].geolat;
                    double geolon = ut_triples[it].geolon;
                    char hsys = sidereal_geom_systems[is2];
                    int retc, i;

                    memset(cusp, 0, sizeof(cusp));
                    memset(cusp_speed, 0, sizeof(cusp_speed));
                    memset(ascmc, 0, sizeof(ascmc));
                    memset(ascmc_speed, 0, sizeof(ascmc_speed));
                    serr[0] = '\0';

                    retc = swe_houses_ex2(tjd_ut, SEFLG_SIDEREAL, geolat, geolon, hsys, cusp, ascmc,
                                           cusp_speed, ascmc_speed, serr);
                    (void)retc;

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"tjd_ut\": %.20e, \"geolat\": %.20e, \"geolon\": %.20e, "
                           "\"hsys\": \"%c\", \"sid_mode\": %d, \"cusps\": [",
                           tjd_ut, geolat, geolon, hsys, sidereal_geom_modes[im]);
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp[i], (i < 12) ? ", " : "");
                    }
                    printf("], \"cusp_speed\": [");
                    for (i = 1; i <= 12; i++) {
                        printf("%.20e%s", cusp_speed[i], (i < 12) ? ", " : "");
                    }
                    printf("], \"ascmc\": [");
                    for (i = 0; i < 8; i++) {
                        printf("%.20e%s", ascmc[i], (i < 7) ? ", " : "");
                    }
                    printf("], \"ascmc_speed\": [");
                    for (i = 0; i < 8; i++) {
                        printf("%.20e%s", ascmc_speed[i], (i < 7) ? ", " : "");
                    }
                    printf("]}");
                }
            }
        }
    }
    printf("\n  ],\n");

    /* --- house_pos: swe_house_pos (planet -> continuous house position) across all house
     * system chars, a couple of (armc, geolat, eps) triples (one temperate, one polar -- chosen
     * to exercise Koch's genuine circumpolar-failure branch, confirmed by a targeted scan: at
     * armc=105/geolat=67 two of the three xpin below succeed and one hits Koch's hpos=0
     * sentinel), and a few planet positions. The static sundec cache used internally by 'I'/'i'
     * (c-ref-houses.md S11) is primed via a swe_houses_armc_ex2 call with ascmc[9]=sundec set,
     * immediately before each swe_house_pos call -- harmless for non-Sunshine systems.
     *
     * "err" is driven by hpos==0.0, NOT by serr being non-empty: several systems (P/G's "Otto
     * Ludwig" circumpolar note, J/L/Q/default's "using simplified algorithm" note) set an
     * informational serr on a perfectly valid, non-zero hpos. Koch's hpos==0.0 is the one
     * genuine failure sentinel in this function -- no successful branch produces exactly 0.0. */
    printf("  \"house_pos\": [\n");
    first = 1;
    if (gen_files())
    {
        static char hp_systems[] = {
            'A', 'B', 'C', 'D', 'F', 'G', 'H', 'I', 'i', 'J', 'K', 'L', 'M', 'N',
            'O', 'P', 'Q', 'R', 'S', 'T', 'U', 'V', 'W', 'X', 'Y'
        };
        int n_hp_systems = sizeof(hp_systems) / sizeof(hp_systems[0]);
        struct hp_triple { double armc, geolat, eps; };
        struct hp_triple hp_triples[] = {
            { 47.5,  51.5, 23.4392911 },
            { 105.0, 67.0, 23.4392911 },
        };
        int n_hp_triples = sizeof(hp_triples) / sizeof(hp_triples[0]);
        double hp_xpins[][2] = { { 10.0, 0.0 }, { 123.4, 2.5 }, { 280.0, -1.0 } };
        int n_hp_xpins = sizeof(hp_xpins) / sizeof(hp_xpins[0]);
        double sundec = 10.0;
        int is3, it3, ix;

        for (is3 = 0; is3 < n_hp_systems; is3++) {
            char hsys = hp_systems[is3];
            for (it3 = 0; it3 < n_hp_triples; it3++) {
                double armc = hp_triples[it3].armc;
                double geolat = hp_triples[it3].geolat;
                double eps = hp_triples[it3].eps;
                for (ix = 0; ix < n_hp_xpins; ix++) {
                    double xpin[6];
                    double hpos;
                    int has_err;

                    xpin[0] = hp_xpins[ix][0];
                    xpin[1] = hp_xpins[ix][1];

                    serr[0] = '\0';
                    memset(cusp, 0, sizeof(cusp));
                    memset(ascmc, 0, sizeof(ascmc));
                    ascmc[9] = sundec;
                    swe_houses_armc_ex2(armc, geolat, eps, hsys, cusp, ascmc, NULL, NULL, serr);

                    serr[0] = '\0';
                    hpos = swe_house_pos(armc, geolat, eps, hsys, xpin, serr);
                    has_err = (hpos == 0.0);

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"hsys\": \"%c\", \"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                           "\"xpin\": [%.20e, %.20e], \"sundec\": %.20e, \"hpos\": %.20e, "
                           "\"err\": %s}",
                           hsys, armc, geolat, eps, xpin[0], xpin[1], sundec, hpos,
                           has_err ? "true" : "false");
                }
            }
        }
    }
    printf("\n  ],\n");

    /* --- house_pos_mc: swe_house_pos for the systems whose result uses the MC (D, O, S) with
     * ARMC in (90, 180), where C 3.02's swe_degnorm(swi_armc_to_mc()) and the pre-3.01 static
     * armc_to_mc() differ in the last digit (SE3 3.02.00 S28.3 e, swisseph-rs/279). All ARMCs
     * but 123.4 hit a differing MC; xpin are off the cusps. Compared bit for bit. */
    printf("  \"house_pos_mc\": [\n");
    first = 1;
    if (gen_files())
    {
        static char mc_systems[] = { 'D', 'O', 'S' };
        double mc_armcs[] = { 91.0, 100.3, 123.4, 137.9, 150.0, 172.5 };
        double mc_geolats[] = { 51.5, -33.9 };
        double mc_xpins[][2] = { { 17.3, 0.0 }, { 133.7, 2.5 }, { 251.1, -1.0 } };
        double eps = 23.4392911;
        int is4, ia4, ig4, ix4;

        for (is4 = 0; is4 < 3; is4++) {
            for (ia4 = 0; ia4 < 6; ia4++) {
                for (ig4 = 0; ig4 < 2; ig4++) {
                    for (ix4 = 0; ix4 < 3; ix4++) {
                        double xpin[6];
                        double hpos;
                        xpin[0] = mc_xpins[ix4][0];
                        xpin[1] = mc_xpins[ix4][1];
                        serr[0] = '\0';
                        hpos = swe_house_pos(mc_armcs[ia4], mc_geolats[ig4], eps,
                                             mc_systems[is4], xpin, serr);
                        if (!first) printf(",\n");
                        first = 0;
                        printf("    {\"hsys\": \"%c\", \"armc\": %.20e, \"geolat\": %.20e, "
                               "\"eps\": %.20e, \"xpin\": [%.20e, %.20e], \"hpos\": %.20e}",
                               mc_systems[is4], mc_armcs[ia4], mc_geolats[ig4], eps,
                               xpin[0], xpin[1], hpos);
                    }
                }
            }
        }
    }
    printf("\n  ],\n");

    /* --- gauquelin_riseset: swe_gauquelin_sector, imeth in {0,1,2,3,4,5} via the full dispatcher.
     * Planet cases: 6 ut_triples x 3 bodies x 4 imeth(2-5) = 72 cases.
     * Star cases: 2 ut_triples x Aldebaran x 3 imeth(0,1,2) = 6 cases. */
    printf("  \"gauquelin_riseset\": [\n");
    first = 1;
    if (gen_moshier())
    {
        int gq_bodies[] = { SE_SUN, SE_MOON, SE_MARS };
        int n_gq_bodies = sizeof(gq_bodies) / sizeof(gq_bodies[0]);
        int it5, ib5, im5;
        int gq_imeths[] = { 2, 3, 4, 5 };
        int n_gq_imeths = sizeof(gq_imeths) / sizeof(gq_imeths[0]);

        for (it5 = 0; it5 < N_UT_TRIPLE; it5++) {
            for (ib5 = 0; ib5 < n_gq_bodies; ib5++) {
                for (im5 = 0; im5 < n_gq_imeths; im5++) {
                    double t_ut = ut_triples[it5].tjd_ut;
                    double geopos[3];
                    double dgsect = 0;
                    int32 retc;

                    geopos[0] = ut_triples[it5].geolon;
                    geopos[1] = ut_triples[it5].geolat;
                    geopos[2] = 0.0;
                    serr[0] = '\0';

                    retc = swe_gauquelin_sector(t_ut, gq_bodies[ib5], NULL, SEFLG_MOSEPH,
                                                 gq_imeths[im5], geopos, 0, 0, &dgsect, serr);

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"tjd_ut\": %.20e, \"ipl\": %d, \"imeth\": %d, "
                           "\"geolon\": %.20e, \"geolat\": %.20e, "
                           "\"dgsect\": %.20e, \"retval\": %d}",
                           t_ut, gq_bodies[ib5], gq_imeths[im5], geopos[0], geopos[1],
                           dgsect, retc);
                }
            }
        }

        /* Fixed-star cases: Aldebaran at 2 mid-latitude triples x imeth {0, 1, 2}.
         * swe_fixstar strcpy()s into its starname argument, so use a local char[].
         * Set ephe_path here (not at top) so sefstars.txt is findable without
         * contaminating earlier Sunshine (I/i) cases that rely on Moshier fallback. */
        swe_set_ephe_path("../../ephe");
        {
            int star_triples[] = { 0, 1 };
            int star_imeths[] = { 0, 1, 2 };
            int n_star_triples = sizeof(star_triples) / sizeof(star_triples[0]);
            int n_star_imeths = sizeof(star_imeths) / sizeof(star_imeths[0]);
            int ist, ism;

            for (ist = 0; ist < n_star_triples; ist++) {
                for (ism = 0; ism < n_star_imeths; ism++) {
                    int idx = star_triples[ist];
                    double t_ut = ut_triples[idx].tjd_ut;
                    double geopos[3];
                    double dgsect = 0;
                    int32 retc;
                    char starname[256];

                    gen_star_buf(starname, sizeof(starname), "Aldebaran");
                    geopos[0] = ut_triples[idx].geolon;
                    geopos[1] = ut_triples[idx].geolat;
                    geopos[2] = 0.0;
                    serr[0] = '\0';

                    retc = swe_gauquelin_sector(t_ut, SE_SUN, starname, SEFLG_MOSEPH,
                                                 star_imeths[ism], geopos, 0, 0, &dgsect, serr);

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"tjd_ut\": %.20e, \"ipl\": %d, \"imeth\": %d, "
                           "\"starname\": \"Aldebaran\", "
                           "\"geolon\": %.20e, \"geolat\": %.20e, "
                           "\"dgsect\": %.20e, \"retval\": %d}",
                           t_ut, SE_SUN, star_imeths[ism], geopos[0], geopos[1],
                           dgsect, retc);
                }
            }
        }
    }
    printf("\n  ],\n");

    /* --- gauquelin_sector: swe_gauquelin_sector, imeth in {0,1} (geometric, via house_pos 'G'). */
    printf("  \"gauquelin_sector\": [\n");
    first = 1;
    if (gen_moshier())
    {
        int gq_bodies[] = { SE_SUN, SE_MOON, SE_MARS };
        int n_gq_bodies = sizeof(gq_bodies) / sizeof(gq_bodies[0]);
        int it4, ib4, im4;

        for (it4 = 0; it4 < N_UT_TRIPLE; it4++) {
            for (ib4 = 0; ib4 < n_gq_bodies; ib4++) {
                for (im4 = 0; im4 < 2; im4++) {
                    double t_ut = ut_triples[it4].tjd_ut;
                    double geopos[3];
                    double dgsect;
                    int32 retc;

                    geopos[0] = ut_triples[it4].geolon;
                    geopos[1] = ut_triples[it4].geolat;
                    geopos[2] = 0.0;
                    serr[0] = '\0';

                    retc = swe_gauquelin_sector(t_ut, gq_bodies[ib4], NULL, SEFLG_MOSEPH,
                                                 im4, geopos, 0, 0, &dgsect, serr);
                    (void)retc;

                    if (!first) printf(",\n");
                    first = 0;
                    printf("    {\"tjd_ut\": %.20e, \"ipl\": %d, \"imeth\": %d, "
                           "\"geolon\": %.20e, \"geolat\": %.20e, \"dgsect\": %.20e}",
                           t_ut, gq_bodies[ib4], im4, geopos[0], geopos[1], dgsect);
                }
            }
        }
    }
    printf("\n  ],\n");

    /* --- speed_edges (swisseph-rs/163): C 2.10.04 analytic cusp speeds at the inputs the
     * rework was about, across all 25 house-system letters. Non-finite values print as null.
     *   - ecliptic-horizon tangency (armc 90/270 at 66.5607, plus 66.0 / 66.5 near it)
     *   - Placidus/Gauquelin near the polar circle (66.5 / 66.5606 armc 268.7, both converge);
     *     the |lat| 70 / 75 points are inside the polar circle, where G fails and must clear
     *     cusps 13..36
     *   - APC equator band (lat 5e-11, armc 242)
     *   - Sunshine exact landings (Sun dec 0, armc multiple of 30, north and south)
     *   - Sunshine 'I' NaN cusps at -70 / dec -20 (non-finite -> interpolation fallback) */
    printf("  \"speed_edges\": [\n");
    first = 1;
    if (gen_files())
    {
        static char se_systems[] = {
            'A', 'B', 'C', 'D', 'F', 'G', 'H', 'I', 'i', 'J', 'K', 'L', 'M', 'N',
            'O', 'P', 'Q', 'R', 'S', 'T', 'U', 'V', 'W', 'X', 'Y'
        };
        int n_se = sizeof(se_systems) / sizeof(se_systems[0]);
        struct se_pt { double armc, geolat, sundec; };
        struct se_pt se_pts[] = {
            { 270.0, 66.5607, 10.0 },
            {  90.0, 66.5607, -10.0 },
            { 270.0, 66.0, 5.0 },
            { 268.7, 66.5, 0.0 },
            { 268.7, 66.5606, 0.0 },
            { 242.0, 5e-11, 0.0 },
            {  30.0, 47.4, 0.0 },
            {  60.0, -35.0, 0.0 },
            { 180.0, 52.0, 0.0 },
            { 120.0, 75.0, 20.0 },
            { 300.0, -75.0, -20.0 },
            {   0.0, -70.0, -20.0 },
            {  60.0, -70.0, -20.0 },
        };
        int n_pts = sizeof(se_pts) / sizeof(se_pts[0]);
        double eps = 23.4392911;
        int ip, is5, i;
        for (ip = 0; ip < n_pts; ip++) {
            for (is5 = 0; is5 < n_se; is5++) {
                char hsys = se_systems[is5];
                int ito = (hsys == 'G') ? 36 : 12;
                int retc;
                fill_sentinel(cusp, 40);
                fill_sentinel(cusp_speed, 40);
                fill_sentinel(ascmc, 10);
                fill_sentinel(ascmc_speed, 10);
                ascmc[9] = se_pts[ip].sundec;
                retc = swe_houses_armc_ex2(se_pts[ip].armc, se_pts[ip].geolat, eps, hsys,
                                           cusp, ascmc, cusp_speed, ascmc_speed, serr);
                if (!first) printf(",\n");
                first = 0;
                printf("    {\"hsys\": \"%c\", \"armc\": %.20e, \"geolat\": %.20e, \"eps\": %.20e, "
                       "\"sundec\": %.20e, \"retc\": %d, \"cusps\": [",
                       hsys, se_pts[ip].armc, se_pts[ip].geolat, eps, se_pts[ip].sundec, retc);
                for (i = 1; i <= ito; i++) {
                    if (isfinite(cusp[i])) printf("%.20e", cusp[i]); else printf("null");
                    printf("%s", (i < ito) ? ", " : "");
                }
                printf("], \"cusp_speed\": [");
                for (i = 1; i <= ito; i++) {
                    if (isfinite(cusp_speed[i])) printf("%.20e", cusp_speed[i]); else printf("null");
                    printf("%s", (i < ito) ? ", " : "");
                }
                printf("], \"ascmc_speed\": [");
                for (i = 0; i < 8; i++) {
                    printf("%.20e%s", ascmc_speed[i], (i < 7) ? ", " : "");
                }
                printf("]}");
            }
        }
    }
    printf("\n  ],\n");

    /* --- speed_edges_ut (swisseph-rs/163): swe_houses_ex2 paths whose speed contract changed
     * in 2.10.04: SEFLG_RADIANS speeds, traditional sidereal (ayanamsa rate; W/N pinned; G),
     * ECL_T0 near t0 (one-sided frame rate) and with NONUT, SSY_PLANE. */
    printf("  \"speed_edges_ut\": [\n");
    first = 1;
    if (gen_files())
    {
        struct se_ut { double tjd_ut, geolat, geolon; int32 iflag; int sid_mode; char hsys; };
        /* Lahiri t0 is 2435553.5 (TT); 2435553.45 UT is within 0.1 day of it. */
        struct se_ut cases[] = {
            { 2451545.0,  51.5, -0.13, SEFLG_RADIANS, -1, 'P' },
            { 2451545.0,  51.5, -0.13, SEFLG_RADIANS, -1, 'Y' },
            { 2451545.0,  51.5, -0.13, SEFLG_RADIANS, -1, 'G' },
            { 2451545.0,  51.5, -0.13, SEFLG_SIDEREAL | SEFLG_RADIANS, SE_SIDM_FAGAN_BRADLEY, 'K' },
            { 2451545.0,  51.5, -0.13, SEFLG_SIDEREAL, SE_SIDM_FAGAN_BRADLEY, 'W' },
            { 2451545.0,  51.5, -0.13, SEFLG_SIDEREAL, SE_SIDM_FAGAN_BRADLEY, 'N' },
            { 2451545.0,  51.5, -0.13, SEFLG_SIDEREAL, SE_SIDM_FAGAN_BRADLEY, 'G' },
            { 2451545.0,  51.5, -0.13, SEFLG_SIDEREAL, SE_SIDM_FAGAN_BRADLEY, 'Y' },
            { 2451545.0,  51.5, -0.13, SEFLG_SIDEREAL, SE_SIDM_FAGAN_BRADLEY, 'i' },
            { 2451545.0,  70.0, -0.13, SEFLG_SIDEREAL, SE_SIDM_FAGAN_BRADLEY, 'G' },
            { 2435553.45, 47.4,  8.5,  SEFLG_SIDEREAL, SE_SIDM_LAHIRI | SE_SIDBIT_ECL_T0, 'P' },
            { 2435553.55, 47.4,  8.5,  SEFLG_SIDEREAL, SE_SIDM_LAHIRI | SE_SIDBIT_ECL_T0, 'P' },
            { 2435553.55, 47.4,  8.5,  SEFLG_SIDEREAL, SE_SIDM_LAHIRI | SE_SIDBIT_ECL_T0, 'N' },
            { 2460310.5, -33.87, 151.21, SEFLG_SIDEREAL | SEFLG_NONUT, SE_SIDM_LAHIRI | SE_SIDBIT_ECL_T0, 'Q' },
            { 2460310.5, -33.87, 151.21, SEFLG_SIDEREAL, SE_SIDM_LAHIRI | SE_SIDBIT_SSY_PLANE, 'G' },
            { 2460310.5,  70.0, 151.21, SEFLG_SIDEREAL, SE_SIDM_LAHIRI | SE_SIDBIT_SSY_PLANE, 'G' },
        };
        int n_cases = sizeof(cases) / sizeof(cases[0]);
        int ic, i;
        for (ic = 0; ic < n_cases; ic++) {
            struct se_ut *c = &cases[ic];
            int ito = (c->hsys == 'G') ? 36 : 12;
            int retc;
            /* Fresh C state per case: the Sunshine Sun declination otherwise depends on which
             * sections ran before in this process (swisseph-rs/240 split exposed it). */
            swe_close();
            swe_set_ephe_path("../../ephe");
            if (c->sid_mode >= 0)
                swe_set_sid_mode(c->sid_mode, 0, 0);
            fill_sentinel(cusp, 40);
            fill_sentinel(cusp_speed, 40);
            fill_sentinel(ascmc, 10);
            fill_sentinel(ascmc_speed, 10);
            retc = swe_houses_ex2(c->tjd_ut, c->iflag, c->geolat, c->geolon, c->hsys, cusp, ascmc,
                                  cusp_speed, ascmc_speed, serr);
            if (!first) printf(",\n");
            first = 0;
            printf("    {\"tjd_ut\": %.20e, \"geolat\": %.20e, \"geolon\": %.20e, \"iflag\": %d, "
                   "\"sid_mode\": %d, \"hsys\": \"%c\", \"retc\": %d, \"cusps\": [",
                   c->tjd_ut, c->geolat, c->geolon, c->iflag, c->sid_mode, c->hsys, retc);
            for (i = 1; i <= ito; i++)
                printf("%.20e%s", cusp[i], (i < ito) ? ", " : "");
            printf("], \"cusp_speed\": [");
            for (i = 1; i <= ito; i++)
                printf("%.20e%s", cusp_speed[i], (i < ito) ? ", " : "");
            printf("], \"ascmc\": [");
            for (i = 0; i < 8; i++)
                printf("%.20e%s", ascmc[i], (i < 7) ? ", " : "");
            printf("], \"ascmc_speed\": [");
            for (i = 0; i < 8; i++)
                printf("%.20e%s", ascmc_speed[i], (i < 7) ? ", " : "");
            printf("]}");
        }
    }
    printf("\n  ]\n");

    printf("}\n");
    return 0;
}
