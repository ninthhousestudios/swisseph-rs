/* golden-oracle: split (Moshier + Swiss/JPL cases, tests/c-gen/golden_split.h) */
/* golden-oracle-files: se2 pending swisseph-rs/233 (SE3: light-time on x D30 ~1 mas; far-epoch D12 already adopted; TOPOCTR D9-D11 landed in 232) */
/*
 * Generates golden reference data for the interpolated lunar apsides
 * SE_INTP_APOG (21) / SE_INTP_PERG (22) through swe_calc (intp_apsides +
 * swi_intp_apsides), swisseph-rs/195.
 *
 * Bodies:   SE_INTP_APOG, SE_INTP_PERG.
 * Backends: MOSEPH, SWIEPH, JPLEPH (de441.eph) — C computes these with Moshier
 *           lunar math whatever the source, and echoes the requested bit.
 * Epochs:   9 (the gen_calc.c set plus the MOSHLUEPH range edges and a
 *           fractional-day epoch).
 * Tropical: 11 flag combos per (body, backend, epoch).
 * Sidereal: 4 sid combos (Lahiri traditional, Lahiri|J2000, ECL_T0, SSY_PLANE).
 * Center:   HELCTR, BARYCTR (zeros + flags, no error; BARYCTR|MOSEPH is ERR).
 * Range:    out-of-range epochs return ERR with C's message.
 *
 * Records xx[0..6), the swe_calc return value, sid_mode, and serr when rc < 0.
 * All observers are set with swe_set_topo(TOPO_*), matching the Rust config.
 *
 * Run via tools/regen-golden.sh intp_apsides (from tests/c-gen/, so "../../ephe"
 * resolves to swisseph-rs/ephe).
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"
#include "golden_split.h"

#define TOPO_LON 10.0
#define TOPO_LAT 50.0
#define TOPO_ALT 100.0

static int bodies[] = {SE_INTP_APOG, SE_INTP_PERG};
static const char *body_names[] = {"IntpApogee", "IntpPerigee"};
#define NBODIES 2

static double epochs[] = {
    2451545.0,   /* J2000.0 */
    2460310.5,   /* 2024-Jan-1 */
    2433282.5,   /* 1950-Jan-1 */
    2488069.5,   /* 2100-Jan-1 */
    2305447.5,   /* 1600-Jan-1 */
    1000000.25,  /* -1975, fractional day */
    2459000.73,  /* 2020, fractional day */
    625000.5,    /* MOSHLUEPH_START (inclusive) */
    2818000.5,   /* MOSHLUEPH_END (inclusive) */
};
#define NEPOCHS 9

struct combo {
    int flag;
    const char *name;
};

static struct combo flag_combos[] = {
    {SEFLG_SPEED, "SPEED"},
    {SEFLG_SPEED | SEFLG_EQUATORIAL, "EQUATORIAL"},
    {SEFLG_SPEED | SEFLG_XYZ, "XYZ"},
    {SEFLG_SPEED | SEFLG_NONUT, "NONUT"},
    {SEFLG_SPEED | SEFLG_J2000, "J2000"},
    {SEFLG_SPEED | SEFLG_J2000 | SEFLG_EQUATORIAL, "J2000_EQU"},
    {SEFLG_SPEED | SEFLG_TRUEPOS, "TRUEPOS"},
    {SEFLG_SPEED | SEFLG_NOABERR | SEFLG_NOGDEFL, "NOABERR"},
    {SEFLG_SPEED | SEFLG_TOPOCTR, "TOPOCTR"},
    {SEFLG_SPEED | SEFLG_RADIANS, "RADIANS"},
    {0, "no_speed"},
};
#define NFLAGS 11

static struct combo eph_combos[] = {
    {SEFLG_MOSEPH, "MOSEPH"},
    {SEFLG_SWIEPH, "SWIEPH"},
    {SEFLG_JPLEPH, "JPLEPH"},
};
#define NEPH 3

struct sid_combo {
    int sid_mode;
    int extra;
    const char *name;
};

static struct sid_combo sid_combos[] = {
    {SE_SIDM_LAHIRI, 0, "LAHIRI"},
    {SE_SIDM_LAHIRI, SEFLG_J2000, "LAHIRI_J2000"},
    {SE_SIDM_LAHIRI | SE_SIDBIT_ECL_T0, 0, "ECL_T0"},
    {SE_SIDM_LAHIRI | SE_SIDBIT_SSY_PLANE, 0, "SSY_PLANE"},
};
#define NSID 4

static struct combo center_combos[] = {
    {SEFLG_SPEED | SEFLG_HELCTR, "HELCTR"},
    {SEFLG_SPEED | SEFLG_BARYCTR, "BARYCTR"},
    {SEFLG_SPEED | SEFLG_HELCTR | SEFLG_TOPOCTR, "HELCTR_TOPOCTR"},
};
#define NCENTER 3

static double bad_epochs[] = {625000.4, 2818000.6, 500000.0, 2451545.123456};
#define NBAD 3 /* the last entry is in range; kept as a control below */

static int first = 1;

static void emit(int ib, double jd, int flags, const char *flag_name,
                 const char *eph_name, int sid_mode, int rc, const double *xx,
                 const char *serr) {
    if (!first) printf(",\n");
    first = 0;
    printf("  {\"body\": %d, \"body_name\": \"%s\", "
           "\"jd\": %.20e, \"flags\": %d, \"flag_name\": \"%s\", "
           "\"eph_name\": \"%s\", \"sid_mode\": %d, \"retflag\": %d, "
           "\"serr\": \"%s\", "
           "\"output\": [%.20e, %.20e, %.20e, %.20e, %.20e, %.20e]}",
           bodies[ib], body_names[ib], jd, flags, flag_name, eph_name, sid_mode,
           rc, rc < 0 ? serr : "", xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
}

static void run(int ib, double jd, int flags, const char *flag_name,
                const char *eph_name, int sid_mode) {
    char serr[256];
    double xx[6];
    if (!gen_want(flags)) return;
    serr[0] = '\0';
    memset(xx, 0, sizeof(xx));
    int rc = swe_calc(jd, bodies[ib], flags, xx, serr);
    emit(ib, jd, flags, flag_name, eph_name, sid_mode, rc, xx, serr);
}

int main(void) {
    swe_set_ephe_path("../../ephe");
    swe_set_jpl_file("de441.eph");
    swe_set_topo(TOPO_LON, TOPO_LAT, TOPO_ALT);
    printf("[\n");
    for (int ib = 0; ib < NBODIES; ib++) {
        for (int iep = 0; iep < NEPH; iep++) {
            int eph = eph_combos[iep].flag;
            const char *en = eph_combos[iep].name;
            for (int ie = 0; ie < NEPOCHS; ie++)
                for (int ifl = 0; ifl < NFLAGS; ifl++)
                    run(ib, epochs[ie], eph | flag_combos[ifl].flag,
                        flag_combos[ifl].name, en, 0);
            for (int is = 0; is < NSID; is++) {
                swe_set_sid_mode(sid_combos[is].sid_mode, 0, 0);
                for (int ie = 0; ie < NEPOCHS; ie++)
                    run(ib, epochs[ie],
                        eph | SEFLG_SIDEREAL | SEFLG_SPEED | sid_combos[is].extra,
                        sid_combos[is].name, en, sid_combos[is].sid_mode);
            }
            for (int ic = 0; ic < NCENTER; ic++)
                run(ib, epochs[0], eph | center_combos[ic].flag,
                    center_combos[ic].name, en, 0);
            for (int ib2 = 0; ib2 < NBAD + 1; ib2++)
                run(ib, bad_epochs[ib2], eph | SEFLG_SPEED, "RANGE", en, 0);
        }
    }
    printf("\n]\n");
    return 0;
}
