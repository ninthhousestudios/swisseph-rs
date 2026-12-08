/* golden-oracle: se3 */
/*
 * Golden data for the SE3 delta T table and the fixed leap-second table (SE3 §29.3 j, e;
 * swisseph-rs/226, docs/c-ref-se3-delta.md D18, D22).
 *
 * Sections:
 * - "deltat": swe_deltat_ex(tjd, -1) for every delta T model, 2015-2040 every 0.1 year (the
 *   2023.0 data correction, the IERS 2027.0 value, the start of the polynomial transition)
 *   and 2040-2200 every year (the 100-year transition to 2127 and beyond). Tidal acceleration
 *   only matters before 1955.5, so the -1 sentinel does not show here.
 * - "deltat_tidacc": swe_deltat_ex(tjd, 0 | SEFLG_SWIEPH), -3000..1900, cold and after a
 *   swe_calc_ut that opens the ephemeris files (D20, swisseph-rs/238: SE3 takes the tidal
 *   acceleration for epheflag 0 from the SWIEPH file too). SE3 has no Moshier, so its
 *   SEFLG_MOSEPH is SEFLG_SWIEPH; the port's Moshier path keeps 2.10.04's DE404 (gen_deltat).
 * - "utc_to_jd": swe_utc_to_jd incl. leap seconds 1972-2016, a rejected :60, and dates after
 *   the table up to 2200 where delta T - 69.184 s >= 1 s (SE2 switched to UT1 there, SE3 keeps
 *   UTC = TAI - 37 s; D23, swisseph-rs/238).
 * - "jdet_to_utc", "jdut1_to_utc": the inverse, around leap seconds and up to 2200.
 *
 * Build/run: tools/regen-golden.sh gen_deltat_se3
 */

#include <stdio.h>
#include "swephexp.h"

static const char *model_names[] = {
    "StephensonMorrison1984", "Stephenson1997", "StephensonMorrison2004",
    "EspenakMeeus2006", "StephensonEtc2016", "StephensonEtc2020",
};
#define NMODELS 6

struct utc { int y, m, d, h, mi; double s; };

static const struct utc utc_in[] = {
    {1956, 3, 1, 12, 0, 0.0},
    {1971, 12, 31, 23, 59, 59.5},
    {1972, 1, 1, 0, 0, 0.0},
    {1972, 6, 30, 23, 59, 60.0},
    {1972, 6, 30, 23, 59, 60.75},
    {1972, 7, 1, 0, 0, 0.0},
    {1990, 12, 31, 23, 59, 60.25},
    {2000, 1, 1, 12, 0, 0.0},
    {2015, 6, 30, 23, 59, 60.5},
    {2016, 12, 31, 23, 59, 59.0},
    {2016, 12, 31, 23, 59, 60.0},
    {2016, 12, 31, 23, 59, 60.999},
    {2017, 1, 1, 0, 0, 0.0},
    {2018, 12, 31, 23, 59, 60.0}, /* no leap second: rejected */
    {2023, 1, 1, 0, 0, 0.0},
    {2026, 6, 1, 18, 30, 15.25},
    {2026, 12, 31, 23, 59, 59.0},
    /* after the table, delta T - 69.184 s >= 1 s (D23) */
    {2030, 1, 1, 0, 0, 0.0},
    {2035, 7, 1, 6, 15, 30.5},
    {2050, 1, 1, 0, 0, 0.0},
    {2100, 3, 1, 12, 0, 0.0},
    {2150, 12, 31, 23, 59, 59.0},
    {2200, 1, 1, 0, 0, 0.0},
    {2100, 6, 30, 23, 59, 60.0}, /* no leap second: rejected */
};
#define NUTC ((int)(sizeof(utc_in) / sizeof(utc_in[0])))

/* TT for jdet_to_utc and UT1 for jdut1_to_utc. */
static const double jd_in[] = {
    2435535.0,   /* 1956 */
    2441317.5,   /* 1972-01-01 */
    2441499.5005, 2441499.5008, 2441499.501, /* around the 1972-06-30 leap second (TT ~ +42 s) */
    2451545.0,
    2457754.5005, 2457754.5008, 2457754.501, /* around the 2016-12-31 leap second (TT ~ +69 s) */
    2459945.5,   /* 2023-01-01 */
    2460500.25,
    2461041.5,   /* 2026-01-01 */
    2461375.75,  /* 2026-12-01 */
    /* after the table (D23) */
    2462502.5,   /* 2030-01-01 */
    2464500.25,
    2469807.5,   /* 2050-01-01 */
    2488128.0,   /* 2100-03-01 */
    2506000.75,
    2524593.5,   /* 2200-01-01 */
};
#define NJD ((int)(sizeof(jd_in) / sizeof(jd_in[0])))

static void print_utc(int y, int m, int d, int h, int mi, double s)
{
    printf("\"year\": %d, \"month\": %d, \"day\": %d, \"hour\": %d, \"minute\": %d, "
           "\"second\": %.17g", y, m, d, h, mi, s);
}

int main(void)
{
    char serr[256], buf[64];
    double dret[2];
    int first = 1;

    printf("{\n  \"deltat\": [\n");
    for (int m = 0; m < NMODELS; m++) {
        swe_close();
        swe_set_ephe_path(NULL);
        snprintf(buf, sizeof(buf), "%d,0,0,0,0,0,0,0", m + 1);
        swe_set_astro_models(buf, 0);
        for (int k = 0; k <= 250 + 160; k++) {
            double year = k <= 250 ? 2015.0 + 0.1 * k : 2040.0 + (k - 250);
            double tjd = 2451544.5 + (year - 2000.0) * 365.25;
            double dt = swe_deltat_ex(tjd, -1, serr);
            printf("%s    {\"model\": \"%s\", \"tjd\": %.17g, \"expected\": %.17g}",
                   first ? "" : ",\n", model_names[m], tjd, dt);
            first = 0;
        }
    }
    swe_close();
    swe_set_ephe_path(NULL);
    swe_set_astro_models("0,0,0,0,0,0,0,0", 0);

    printf("\n  ],\n  \"deltat_tidacc\": [\n");
    first = 1;
    {
        static const double years[] = {-3000, -1000, 500, 1000, 1600, 1900};
        static const int32 flags[] = {0, SEFLG_SWIEPH};
        double xx[6];
        for (int warm = 0; warm < 2; warm++) {
            swe_close();
            swe_set_ephe_path(NULL);
            if (warm)
                swe_calc_ut(2451545.0, SE_MOON, SEFLG_SWIEPH, xx, serr);
            for (int f = 0; f < 2; f++) {
                for (int k = 0; k < (int)(sizeof(years) / sizeof(years[0])); k++) {
                    double tjd = 2451544.5 + (years[k] - 2000.0) * 365.25;
                    double dt = swe_deltat_ex(tjd, flags[f], serr);
                    printf("%s    {\"warm\": %s, \"iflag\": %d, \"tjd\": %.17g, \"expected\": %.17g}",
                           first ? "" : ",\n", warm ? "true" : "false", flags[f], tjd, dt);
                    first = 0;
                }
            }
        }
    }
    swe_close();
    swe_set_ephe_path(NULL);

    printf("\n  ],\n  \"utc_to_jd\": [\n");
    for (int i = 0; i < NUTC; i++) {
        const struct utc *u = &utc_in[i];
        dret[0] = dret[1] = 0;
        int ret = swe_utc_to_jd(u->y, u->m, u->d, u->h, u->mi, u->s, SE_GREG_CAL, dret, serr);
        printf("%s    {", i ? ",\n" : "");
        print_utc(u->y, u->m, u->d, u->h, u->mi, u->s);
        printf(", \"ok\": %s, \"tt\": %.17g, \"ut1\": %.17g}", ret == OK ? "true" : "false",
               dret[0], dret[1]);
    }

    for (int pass = 0; pass < 2; pass++) {
        printf("\n  ],\n  \"%s\": [\n", pass == 0 ? "jdet_to_utc" : "jdut1_to_utc");
        for (int i = 0; i < NJD; i++) {
            int y, m, d, h, mi;
            double s;
            if (pass == 0)
                swe_jdet_to_utc(jd_in[i], SE_GREG_CAL, &y, &m, &d, &h, &mi, &s);
            else
                swe_jdut1_to_utc(jd_in[i], SE_GREG_CAL, &y, &m, &d, &h, &mi, &s);
            printf("%s    {\"jd\": %.17g, ", i ? ",\n" : "", jd_in[i]);
            print_utc(y, m, d, h, mi, s);
            printf("}");
        }
    }
    printf("\n  ]\n}\n");
    return 0;
}
