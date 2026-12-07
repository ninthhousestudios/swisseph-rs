/* golden-oracle: se2 pending swisseph-rs/229,224 */
/*
 * Golden data for C's denum < 403 frame-bias gate on the non-swe_calc paths
 * (swisseph-rs/185), using de200.eph (denum 200, already FK5/J2000).
 * swe_calc itself is covered by gen_jpl_moshier_fallback.
 *
 * Cases (all at jd inside de200's range):
 *   fixstar2  -- epoch != 0 FK5 path (sweph.c:6786) + step-10 bias with its
 *                BARYCTR exception (sweph.c:6864)
 *   calc_pctr -- bias gate at sweph.c:8505
 *   nod_aps   -- OSCU: swi_plan_for_osc_elem bias gate (sweph.c:6048)
 *
 * de200.eph is not in the repo's ephe/ by default; copy it there.
 * Run from tests/c-gen/: ./gen_jpl_denum > ../golden-data/jpl_denum.json
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"

static double jds[] = {2415020.5, 2451545.0, 2488000.25};
#define NJD 3
static const char *stars[] = {"Sirius", "Aldebaran", "Spica"};
#define NST 3
static int star_flags[] = {
    SEFLG_JPLEPH | SEFLG_SPEED,
    SEFLG_JPLEPH | SEFLG_SPEED | SEFLG_EQUATORIAL,
    SEFLG_JPLEPH | SEFLG_SPEED | SEFLG_BARYCTR,
};
#define NSF 3
static int pctr_pairs[][2] = {{SE_MARS, SE_JUPITER}, {SE_MOON, SE_VENUS}};
#define NPC 2
static int nodaps_bodies[] = {SE_MOON, SE_MARS, SE_JUPITER};
#define NNA 3

static void reset(void) {
    swe_close();
    swe_set_ephe_path("../../ephe");
    swe_set_jpl_file("de200.eph");
}

static void vec(const double *x) {
    printf("[%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]", x[0], x[1], x[2], x[3], x[4], x[5]);
}

int main(void) {
    char serr[AS_MAXCH], sname[AS_MAXCH];
    double xx[6], xa[6], xd[6], xp[6], xe[6];
    int first;

    printf("{\n\"fixstar\": [\n");
    first = 1;
    for (int is = 0; is < NST; is++)
        for (int ij = 0; ij < NJD; ij++)
            for (int ifl = 0; ifl < NSF; ifl++) {
                reset();
                strcpy(sname, stars[is]);
                memset(xx, 0, sizeof(xx));
                int rc = swe_fixstar2(sname, jds[ij], star_flags[ifl], xx, serr);
                if (rc < 0) fprintf(stderr, "fixstar %s: %s\n", stars[is], serr);
                printf("%s  {\"star\": \"%s\", \"jd\": %.17g, \"flags\": %d, \"retflag\": %d, \"output\": ",
                       first ? "" : ",\n", stars[is], jds[ij], star_flags[ifl], rc);
                vec(xx);
                printf("}");
                first = 0;
            }
    printf("\n],\n\"pctr\": [\n");
    first = 1;
    for (int ip = 0; ip < NPC; ip++)
        for (int ij = 0; ij < NJD; ij++) {
            reset();
            int fl = SEFLG_JPLEPH | SEFLG_SPEED;
            memset(xx, 0, sizeof(xx));
            int rc = swe_calc_pctr(jds[ij], pctr_pairs[ip][0], pctr_pairs[ip][1], fl, xx, serr);
            if (rc < 0) fprintf(stderr, "pctr: %s\n", serr);
            printf("%s  {\"body\": %d, \"center\": %d, \"jd\": %.17g, \"flags\": %d, \"retflag\": %d, \"output\": ",
                   first ? "" : ",\n", pctr_pairs[ip][0], pctr_pairs[ip][1], jds[ij], fl, rc);
            vec(xx);
            printf("}");
            first = 0;
        }
    printf("\n],\n\"nodaps\": [\n");
    first = 1;
    for (int ib = 0; ib < NNA; ib++)
        for (int ij = 0; ij < NJD; ij++) {
            reset();
            int fl = SEFLG_JPLEPH | SEFLG_SPEED;
            memset(xa, 0, sizeof(xa)); memset(xd, 0, sizeof(xd));
            memset(xp, 0, sizeof(xp)); memset(xe, 0, sizeof(xe));
            int rc = swe_nod_aps(jds[ij], nodaps_bodies[ib], fl, SE_NODBIT_OSCU, xa, xd, xp, xe, serr);
            if (rc < 0) fprintf(stderr, "nodaps: %s\n", serr);
            printf("%s  {\"body\": %d, \"jd\": %.17g, \"flags\": %d, \"retflag\": %d, \"outputs\": [",
                   first ? "" : ",\n", nodaps_bodies[ib], jds[ij], fl, rc);
            vec(xa); printf(", "); vec(xd); printf(", "); vec(xp); printf(", "); vec(xe);
            printf("]}");
            first = 0;
        }
    printf("\n]\n}\n");
    swe_close();
    return 0;
}
