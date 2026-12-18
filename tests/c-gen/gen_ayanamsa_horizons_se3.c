/* golden-oracle: se3 */
/*
 * Golden data for the ayanamsa and the Gauquelin sector with the JPL Horizons flags
 * (SE3 3.02.00 §28.3 l, swisseph-rs/277), Swiss (.se3) and JPL (de441.eph).
 *
 * swi_get_ayanamsa_ex masks iflag to SEFLG_EPHMASK | SEFLG_NONUT (swesid.c:295), so the
 * Horizons bits reach only the outer nutation of swe_get_ayanamsa_ex, which passes the raw
 * iflag to calc_nutation. Without EOP tables 3.02 clears SEFLG_JPLHOR there and adds
 * SEFLG_JPLHOR_APPROX when SEFLG_JPLEPH is set (swephlib.c:2150-2158). swe_gauquelin_sector
 * passes its raw iflag to the nutation the same way.
 *
 * Sections:
 * - "ayanamsa": swe_get_ayanamsa_ex and swe_get_ayanamsa_ex_ut for {SWIEPH, JPLEPH, no
 *   ephemeris bit} x {none, JPLHOR, JPLHOR_APPROX, both} x {-, NONUT} x 1900/2000/2023 x
 *   {Lahiri, Lahiri | ECL_DATE, Fagan/Bradley}. 1900 is in the JPLHOR_APPROX pre-1962 branch.
 * - "gauquelin": swe_gauquelin_sector imeth 0, Sun and Mars, with JPLHOR and JPLHOR_APPROX.
 *
 * Every case starts cold (swe_close): swe_get_ayanamsa_ex reuses swed->nut when its date
 * matches, whatever flags filled it.
 *
 * Build/run: tools/regen-golden.sh ayanamsa_horizons_se3
 */

#include <stdio.h>
#include <stdlib.h>
#include "swephexp.h"

struct combo {
    int flag;
    const char *name;
};

static struct combo backends[] = {
    {SEFLG_SWIEPH, "SWIEPH"},
    {SEFLG_JPLEPH, "JPLEPH"},
    {0, "NONE"},
};
#define NBACKENDS ((int)(sizeof(backends) / sizeof(backends[0])))

static struct combo hor_flags[] = {
    {0, "PLAIN"},
    {SEFLG_JPLHOR, "JPLHOR"},
    {SEFLG_JPLHOR_APPROX, "JPLHOR_APPROX"},
    {SEFLG_JPLHOR | SEFLG_JPLHOR_APPROX, "JPLHOR_BOTH"},
};
#define NHOR ((int)(sizeof(hor_flags) / sizeof(hor_flags[0])))

static struct combo sid_modes[] = {
    {SE_SIDM_LAHIRI, "LAHIRI"},
    {SE_SIDM_LAHIRI | SE_SIDBIT_ECL_DATE, "LAHIRI_ECL_DATE"},
    {SE_SIDM_FAGAN_BRADLEY, "FAGAN_BRADLEY"},
};
#define NSID ((int)(sizeof(sid_modes) / sizeof(sid_modes[0])))

static const double epochs[] = {2415020.5, 2451545.0, 2460000.5};
#define NEPOCHS ((int)(sizeof(epochs) / sizeof(epochs[0])))

static int first_case;

static void begin_section(const char *name, int is_first) {
    printf("%s  \"%s\": [\n", is_first ? "" : ",\n", name);
    first_case = 1;
}

static void end_section(void) { printf("\n  ]"); }

static void sep(void) {
    if (!first_case)
        printf(",\n");
    first_case = 0;
}

static void fail(const char *what, double jd, int flags, const char *serr) {
    fprintf(stderr, "gen_ayanamsa_horizons_se3: %s jd=%.1f flags=%d: %s\n", what, jd, flags,
            serr);
    exit(1);
}

static void reset(int backend, int sid_mode) {
    swe_close();
    swe_set_ephe_path("../../ephe");
    if (backend == SEFLG_JPLEPH)
        swe_set_jpl_file("de441.eph");
    swe_set_sid_mode(sid_mode, 0, 0);
}

int main(void) {
    char serr[AS_MAXCH];
    printf("{\n");

    begin_section("ayanamsa", 1);
    for (int ib = 0; ib < NBACKENDS; ib++)
        for (int is = 0; is < NSID; is++)
            for (int ih = 0; ih < NHOR; ih++)
                for (int nonut = 0; nonut < 2; nonut++)
                    for (int ie = 0; ie < NEPOCHS; ie++) {
                        int be = backends[ib].flag;
                        int flags = be | hor_flags[ih].flag | (nonut ? SEFLG_NONUT : 0);
                        double jd = epochs[ie], aya, aya_ut;
                        reset(be, sid_modes[is].flag);
                        serr[0] = '\0';
                        if (swe_get_ayanamsa_ex(jd, flags, &aya, serr) < 0)
                            fail("swe_get_ayanamsa_ex", jd, flags, serr);
                        reset(be, sid_modes[is].flag);
                        if (swe_get_ayanamsa_ex_ut(jd, flags, &aya_ut, serr) < 0)
                            fail("swe_get_ayanamsa_ex_ut", jd, flags, serr);
                        sep();
                        printf("    {\"backend\": \"%s\", \"sid_mode\": %d, \"sid_name\": "
                               "\"%s\", \"flags\": %d, \"flag_name\": \"%s%s\", \"jd\": "
                               "%.17e, \"aya\": %.17e, \"aya_ut\": %.17e}",
                               backends[ib].name, sid_modes[is].flag, sid_modes[is].name, flags,
                               hor_flags[ih].name, nonut ? "|NONUT" : "", jd, aya, aya_ut);
                    }
    end_section();

    begin_section("gauquelin", 0);
    {
        static const int bodies[] = {SE_SUN, SE_MARS};
        double geopos[3] = {2.35, 48.85, 0.0};
        for (int ib = 0; ib < 2; ib++)
            for (int ih = 1; ih < NHOR; ih++)
                for (int ip = 0; ip < 2; ip++)
                    for (int ie = 0; ie < NEPOCHS; ie++) {
                        int be = backends[ib].flag;
                        int flags = be | hor_flags[ih].flag;
                        double jd = epochs[ie], sect;
                        reset(be, SE_SIDM_FAGAN_BRADLEY);
                        serr[0] = '\0';
                        if (swe_gauquelin_sector(jd, bodies[ip], NULL, flags, 0, geopos, 0, 0,
                                                 &sect, serr) < 0)
                            fail("swe_gauquelin_sector", jd, flags, serr);
                        sep();
                        printf("    {\"backend\": \"%s\", \"body\": %d, \"flags\": %d, "
                               "\"flag_name\": \"%s\", \"jd_ut\": %.17e, \"geopos\": [%.17e, "
                               "%.17e, %.17e], \"sector\": %.17e}",
                               backends[ib].name, bodies[ip], flags, hor_flags[ih].name, jd,
                               geopos[0], geopos[1], geopos[2], sect);
                    }
    }
    end_section();

    printf("\n}\n");
    return 0;
}
