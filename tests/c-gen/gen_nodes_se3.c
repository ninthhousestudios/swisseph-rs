/* golden-oracle: se3 */
/*
 * Golden data for the SE3 nodes / apsides / mean lunar elements (swisseph-rs/233,
 * docs/c-ref-se3-delta.md D15, D24-D29), Swiss (.se3) and JPL (de441.eph).
 *
 * Sections:
 * - "calc": swe_calc of SE_MEAN_NODE / SE_MEAN_APOG with SPEED, epochs from -7700 to
 *   +15000. These cover the DE441 correction tables (D24), including the
 *   (1000, 3000) Julian band and its two edges, where the correction ramps to zero.
 *   Frames: ecliptic of date (D3 obliquity rate), NONUT, J2000, EQUATORIAL, XYZ, and
 *   SIDEREAL with Lahiri / ECL_T0 / SSY_PLANE (D13 precession speed). Before this suite
 *   the mean-element SPEED outputs of 229 were only checked against SE 2.10.04.
 * - "nodaps": swe_nod_aps, Moon mean at the same epochs (D24 through
 *   swi_mean_lunar_elements), planets mean (D25 perihelion latitude speed) and
 *   osculating (D27 single frame bias), with J2000 (D26 obliquity of date, D28 NONUT),
 *   SIDEREAL (D28), EQUATORIAL and NONUT.
 * - "after_calc": swe_calc(te, ipl, fl) directly followed by swe_nod_aps(te, ipl, fl,
 *   OSCU) on JPL with the Horizons flags. SE3 resets its obliquity/nutation caches when
 *   the JPLHOR bits change (D15), so the result must equal a cold, stateless nod_aps.
 *   1950 is in the JPLHOR_APPROX pre-1962 branch; 2012-2013 (D14) is avoided.
 *
 * Interpolated apsides speeds (EQUATORIAL, SIDEREAL) are covered by intp_apsides' files
 * half, and true node / osculating apogee equatorial speeds (D29) by truenode's.
 *
 * Build/run: tools/regen-golden.sh gen_nodes_se3
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "swephexp.h"

static double epochs[] = {
    2451545.0, /* J2000.0 */
    2305447.5, /* 1600-Jan-1 */
    2816907.5, /* 3000 Jul + 100 d: just above the band */
    2816807.5, /* 1 Jan 3000 Jul: band edge T2 (dcor0 = 0) */
    2816700.5, /* just inside the band */
    2086400.5, /* just inside the band */
    2086307.5, /* 1 Jan 1000 Jul: band edge T1 (dcor1 = 0) */
    2086200.5, /* just below the band */
    2013243.5, /* 800 */
    1720693.5, /* 0 */
    990557.5,  /* -2000 */
    -1000000.5, /* ~ -7450 */
    3547000.5, /* ~ 5000 */
    7200000.5, /* ~ 15000 */
};
#define NEPOCHS ((int)(sizeof(epochs) / sizeof(epochs[0])))

struct combo {
    int flag;
    const char *name;
};

static struct combo calc_flags[] = {
    {0, "ECL"},
    {SEFLG_NONUT, "NONUT"},
    {SEFLG_J2000, "J2000"},
    {SEFLG_EQUATORIAL, "EQUATORIAL"},
    {SEFLG_XYZ, "XYZ"},
    {SEFLG_J2000 | SEFLG_EQUATORIAL, "J2000_EQU"},
};
#define NCALCFLAGS ((int)(sizeof(calc_flags) / sizeof(calc_flags[0])))

static struct combo sid_modes[] = {
    {SE_SIDM_LAHIRI, "LAHIRI"},
    {SE_SIDM_LAHIRI | SE_SIDBIT_ECL_T0, "ECL_T0"},
    {SE_SIDM_LAHIRI | SE_SIDBIT_SSY_PLANE, "SSY_PLANE"},
};
#define NSID ((int)(sizeof(sid_modes) / sizeof(sid_modes[0])))

static struct combo backends[] = {
    {SEFLG_SWIEPH, "SWIEPH"},
    {SEFLG_JPLEPH, "JPLEPH"},
};
#define NBACKENDS 2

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

static void print6(const char *key, const double *x) {
    printf("\"%s\": [%.17e, %.17e, %.17e, %.17e, %.17e, %.17e]", key, x[0], x[1], x[2], x[3],
           x[4], x[5]);
}

static void fail(const char *what, int ipl, double jd, int flags, const char *serr) {
    fprintf(stderr, "gen_nodes_se3: %s ipl=%d jd=%.1f flags=%d: %s\n", what, ipl, jd, flags, serr);
    exit(1);
}

static void reset(int backend) {
    swe_close();
    swe_set_ephe_path("../../ephe");
    if (backend == SEFLG_JPLEPH)
        swe_set_jpl_file("de441.eph");
}

static void emit_calc(int backend, const char *bname, int ipl, double jd, int flags,
                      const char *fname, int sid_mode) {
    double xx[6];
    char serr[AS_MAXCH] = "";
    int32 ret = swe_calc(jd, ipl, flags, xx, serr);
    if (ret < 0)
        fail("swe_calc", ipl, jd, flags, serr);
    sep();
    printf("    {\"backend\": \"%s\", \"body\": %d, \"jd\": %.17e, \"flags\": %d, "
           "\"flag_name\": \"%s\", \"sid_mode\": %d, ",
           bname, ipl, jd, flags, fname, sid_mode);
    print6("out", xx);
    printf("}");
}

static void emit_nodaps(const char *bname, int ipl, double jd, int flags, const char *fname,
                        int sid_mode, int method, int after_calc) {
    double xa[6], xd[6], xp[6], xq[6], xx[6];
    char serr[AS_MAXCH] = "";
    if (after_calc && swe_calc(jd, ipl, flags, xx, serr) < 0)
        fail("swe_calc", ipl, jd, flags, serr);
    if (swe_nod_aps(jd, ipl, flags, method, xa, xd, xp, xq, serr) < 0)
        fail("swe_nod_aps", ipl, jd, flags, serr);
    sep();
    printf("    {\"backend\": \"%s\", \"body\": %d, \"jd\": %.17e, \"flags\": %d, "
           "\"flag_name\": \"%s\", \"sid_mode\": %d, \"method\": %d, ",
           bname, ipl, jd, flags, fname, sid_mode, method);
    print6("asc", xa);
    printf(", ");
    print6("desc", xd);
    printf(", ");
    print6("peri", xp);
    printf(", ");
    print6("aphe", xq);
    printf("}");
}

int main(void) {
    static const int mean_bodies[] = {SE_MEAN_NODE, SE_MEAN_APOG};
    printf("{\n");

    /* --- swe_calc of the mean node / mean apogee --- */
    begin_section("calc", 1);
    for (int ib = 0; ib < NBACKENDS; ib++) {
        int be = backends[ib].flag;
        reset(be);
        for (int ip = 0; ip < 2; ip++)
            for (int ie = 0; ie < NEPOCHS; ie++) {
                for (int ifl = 0; ifl < NCALCFLAGS; ifl++)
                    emit_calc(be, backends[ib].name, mean_bodies[ip], epochs[ie],
                              be | SEFLG_SPEED | calc_flags[ifl].flag, calc_flags[ifl].name, 0);
                for (int is = 0; is < NSID; is++) {
                    swe_set_sid_mode(sid_modes[is].flag, 0, 0);
                    emit_calc(be, backends[ib].name, mean_bodies[ip], epochs[ie],
                              be | SEFLG_SPEED | SEFLG_SIDEREAL, sid_modes[is].name,
                              sid_modes[is].flag);
                }
                swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
            }
    }
    end_section();

    /* --- swe_nod_aps --- */
    begin_section("nodaps", 0);
    {
        static struct combo nflags[] = {
            {SEFLG_SPEED, "SPEED"},
            {SEFLG_SPEED | SEFLG_NONUT, "NONUT"},
            {SEFLG_SPEED | SEFLG_J2000, "J2000"},
            {SEFLG_SPEED | SEFLG_EQUATORIAL, "EQUATORIAL"},
            {SEFLG_SPEED | SEFLG_J2000 | SEFLG_EQUATORIAL, "J2000_EQU"},
            {SEFLG_J2000, "J2000_NOSPEED"},
        };
        const int nnflags = (int)(sizeof(nflags) / sizeof(nflags[0]));
        static const int planets[] = {SE_SUN, SE_MERCURY, SE_MARS, SE_JUPITER, SE_URANUS};
        const int nplanets = (int)(sizeof(planets) / sizeof(planets[0]));
        static const double pl_epochs[] = {2451545.0, 2460310.5, 2305447.5};
        static const int methods[] = {SE_NODBIT_MEAN, SE_NODBIT_OSCU};
        for (int ib = 0; ib < NBACKENDS; ib++) {
            int be = backends[ib].flag;
            const char *bn = backends[ib].name;
            reset(be);
            /* Moon, mean: D24 at every epoch. */
            for (int ie = 0; ie < NEPOCHS; ie++) {
                for (int ifl = 0; ifl < nnflags; ifl++)
                    emit_nodaps(bn, SE_MOON, epochs[ie], be | nflags[ifl].flag, nflags[ifl].name,
                                0, SE_NODBIT_MEAN, 0);
                for (int is = 0; is < NSID; is++) {
                    swe_set_sid_mode(sid_modes[is].flag, 0, 0);
                    emit_nodaps(bn, SE_MOON, epochs[ie], be | SEFLG_SPEED | SEFLG_SIDEREAL,
                                sid_modes[is].name, sid_modes[is].flag, SE_NODBIT_MEAN, 0);
                }
                swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
            }
            /* Moon osculating and the planets, mean and osculating. */
            for (int im = 0; im < 2; im++)
                for (int ip = -1; ip < nplanets; ip++) {
                    int ipl = ip < 0 ? SE_MOON : planets[ip];
                    if (ipl == SE_MOON && methods[im] == SE_NODBIT_MEAN)
                        continue;
                    for (int ie = 0; ie < 3; ie++) {
                        for (int ifl = 0; ifl < nnflags; ifl++)
                            emit_nodaps(bn, ipl, pl_epochs[ie], be | nflags[ifl].flag,
                                        nflags[ifl].name, 0, methods[im], 0);
                        for (int is = 0; is < NSID; is++) {
                            swe_set_sid_mode(sid_modes[is].flag, 0, 0);
                            emit_nodaps(bn, ipl, pl_epochs[ie], be | SEFLG_SPEED | SEFLG_SIDEREAL,
                                        sid_modes[is].name, sid_modes[is].flag, methods[im], 0);
                        }
                        swe_set_sid_mode(SE_SIDM_FAGAN_BRADLEY, 0, 0);
                    }
                }
        }
    }
    end_section();

    /* --- swe_calc then swe_nod_aps with the Horizons flags (D15) --- */
    begin_section("after_calc", 0);
    {
        static struct combo hflags[] = {
            {SEFLG_JPLEPH | SEFLG_JPLHOR_APPROX, "JPLHOR_APPROX"},
            {SEFLG_JPLEPH | SEFLG_JPLHOR_APPROX | SEFLG_SPEED, "JPLHOR_APPROX_SPEED"},
            {SEFLG_JPLEPH | SEFLG_JPLHOR, "JPLHOR"},
            {SEFLG_JPLEPH | SEFLG_JPLHOR | SEFLG_SPEED, "JPLHOR_SPEED"},
        };
        static const int bodies[] = {SE_MARS, SE_JUPITER, SE_URANUS};
        static const double hepochs[] = {2433282.5, 2451545.0}; /* 1950 (pre-1962), J2000 */
        reset(SEFLG_JPLEPH);
        for (int ip = 0; ip < 3; ip++)
            for (int ie = 0; ie < 2; ie++)
                for (int ifl = 0; ifl < 4; ifl++)
                    emit_nodaps("JPLEPH", bodies[ip], hepochs[ie], hflags[ifl].flag,
                                hflags[ifl].name, 0, SE_NODBIT_OSCU, 1);
    }
    end_section();

    printf("\n}\n");
    swe_close();
    return 0;
}
