/* golden-oracle: se3 */
/*
 * Golden data for the SE3 heliocentric aberration (SE3 §29.3 f, swisseph-rs/223,
 * docs/c-ref-se3-delta.md D7): SEFLG_HELCTR positions of the Moon, Mercury-Pluto,
 * the Earth and the asteroids include the aberration from the Sun's motion around
 * the barycenter, and swe_calc no longer returns SEFLG_NOABERR for them.
 *
 * Covers: Swiss (.se3) + JPL; the Moon (with the D4-D6 light-time, swisseph-rs/230),
 * Mercury..Pluto, Earth, Chiron..Vesta, (433) Eros;
 * the bodies that stay without it (Sun, mean/true node, osculating apogee);
 * a planetary moon (9501) and a center of body (9599), which DO get it although
 * the plaus_iflag comment says otherwise: swe_calc maps them to the parent planet
 * before swecalc calls plaus_iflag (sweph.c:437-440, 609); HELCTR|NOABERR (the
 * old astrometric result) and HELCTR|TRUEPOS; swe_calc_pctr with HELCTR (C's
 * plaus_iflag gets ipl, so NOABERR is no longer forced there either).
 *
 * Kept out until other SE3 tasks land (calc_helctr covers them after its flip):
 * - ecliptic-of-date SPEEDS (D3 obliquity rate, swisseph-rs/229): speeds only in
 *   J2000 or equatorial frames; ecliptic-of-date rows without SEFLG_SPEED.
 *
 * Build/run: tools/regen-golden.sh gen_helctr_aberr
 */

#include <fcntl.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include "swephexp.h"

static int suppress_stdout(void) {
    fflush(stdout);
    int saved = dup(STDOUT_FILENO);
    int null_fd = open("/dev/null", O_WRONLY);
    dup2(null_fd, STDOUT_FILENO);
    close(null_fd);
    return saved;
}

static void restore_stdout(int saved) {
    fflush(stdout);
    dup2(saved, STDOUT_FILENO);
    close(saved);
}

static int bodies[] = {
    /* with heliocentric aberration */
    SE_MOON, SE_MERCURY, SE_VENUS, SE_MARS, SE_JUPITER, SE_SATURN, SE_URANUS,
    SE_NEPTUNE, SE_PLUTO, SE_EARTH, SE_CHIRON, SE_PHOLUS, SE_CERES,
    SE_PALLAS, SE_JUNO, SE_VESTA, SE_AST_OFFSET + 433,
    SE_PLMOON_OFFSET + 501, SE_PLMOON_OFFSET + 599, /* Io, Jupiter COB */
    /* without */
    SE_SUN, SE_MEAN_NODE, SE_TRUE_NODE, SE_OSCU_APOG,
};
#define NBODIES ((int)(sizeof(bodies) / sizeof(bodies[0])))

static double epochs[] = {
    2451545.0, /* J2000.0 */
    2460310.5, /* 2024-Jan-1 */
    2433282.5, /* 1950-Jan-1 */
};
#define NEPOCHS 3

struct flag_combo {
    int flag;
    const char *name;
};

static struct flag_combo flag_combos[] = {
    { SEFLG_HELCTR,                                                  "polar_nospeed" },
    { SEFLG_HELCTR | SEFLG_XYZ,                                      "xyz_nospeed" },
    { SEFLG_HELCTR | SEFLG_SPEED | SEFLG_J2000,                      "j2000" },
    { SEFLG_HELCTR | SEFLG_SPEED | SEFLG_J2000 | SEFLG_EQUATORIAL | SEFLG_XYZ, "xyz_equ_j2000" },
    { SEFLG_HELCTR | SEFLG_SPEED | SEFLG_EQUATORIAL,                 "equatorial" },
    { SEFLG_HELCTR | SEFLG_SPEED | SEFLG_J2000 | SEFLG_EQUATORIAL | SEFLG_XYZ | SEFLG_ICRS, "xyz_icrs" },
    { SEFLG_HELCTR | SEFLG_SPEED | SEFLG_J2000 | SEFLG_EQUATORIAL | SEFLG_XYZ | SEFLG_NOABERR, "noaberr" },
    { SEFLG_HELCTR | SEFLG_SPEED | SEFLG_J2000 | SEFLG_EQUATORIAL | SEFLG_XYZ | SEFLG_TRUEPOS, "truepos" },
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
#define NBACKENDS 2

static int first = 1;

static void emit(const char *kind, const char *backend, int body, int center,
                 double jd, int flags, const char *name, int rc, const double *xx) {
    if (!first) printf(",\n");
    first = 0;
    printf("  {\"kind\": \"%s\", \"backend\": \"%s\", \"body\": %d, \"center\": %d, "
           "\"jd\": %.20e, \"flags\": %d, \"flag_name\": \"%s\", \"retflag\": %d, "
           "\"output\": [",
           kind, backend, body, center, jd, flags, name, rc);
    for (int k = 0; k < 6; k++)
        printf("%.20e%s", xx[k], k < 5 ? ", " : "");
    printf("]}");
}

static void reset(int is_jpl) {
    /* Fresh C state per case: the Rust port is stateless. */
    swe_close();
    swe_set_ephe_path("../../ephe");
    if (is_jpl)
        swe_set_jpl_file("de441.eph");
}

int main(void) {
    char serr[256];
    double xx[6];
    printf("[\n");
    for (int be = 0; be < NBACKENDS; be++) {
        int is_jpl = backends[be].flag == SEFLG_JPLEPH;
        for (int ib = 0; ib < NBODIES; ib++) {
            for (int ie = 0; ie < NEPOCHS; ie++) {
                for (int ifl = 0; ifl < NFLAGS; ifl++) {
                    int flags = backends[be].flag | flag_combos[ifl].flag;
                    memset(xx, 0, sizeof(xx));
                    reset(is_jpl);
                    int saved = suppress_stdout();
                    int rc = swe_calc(epochs[ie], bodies[ib], flags, xx, serr);
                    restore_stdout(saved);
                    if (rc < 0) {
                        fprintf(stderr, "skipping calc: %s backend=%s body=%d jd=%.1f flags=0x%x\n",
                                serr, backends[be].name, bodies[ib], epochs[ie], flags);
                        continue;
                    }
                    emit("calc", backends[be].name, bodies[ib], -1, epochs[ie], flags,
                         flag_combos[ifl].name, rc, xx);
                }
            }
        }
        /* swe_calc_pctr: Mars seen from Jupiter, Venus from Mars. */
        static const int pctr[][2] = { { SE_MARS, SE_JUPITER }, { SE_VENUS, SE_MARS } };
        for (int ip = 0; ip < 2; ip++) {
            for (int ie = 0; ie < NEPOCHS; ie++) {
                int flags = backends[be].flag | SEFLG_HELCTR | SEFLG_SPEED | SEFLG_J2000
                            | SEFLG_EQUATORIAL | SEFLG_XYZ;
                memset(xx, 0, sizeof(xx));
                reset(is_jpl);
                int saved = suppress_stdout();
                int rc = swe_calc_pctr(epochs[ie], pctr[ip][0], pctr[ip][1], flags, xx, serr);
                restore_stdout(saved);
                if (rc < 0) {
                    fprintf(stderr, "skipping pctr: %s\n", serr);
                    continue;
                }
                emit("pctr", backends[be].name, pctr[ip][0], pctr[ip][1], epochs[ie], flags,
                     "pctr_xyz_equ_j2000", rc, xx);
            }
        }
    }
    printf("\n]\n");
    return 0;
}
