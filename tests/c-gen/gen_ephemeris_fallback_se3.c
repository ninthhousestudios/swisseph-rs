/* golden-oracle: se3 */
/* golden-se3-paths: own (empty-dir scenario; unsets SE_EPHE_PATH for it and restores it after) */
/*
 * Golden data for SE3's ephemeris "fallback" semantics (swisseph-rs/249,
 * docs/c-ref-se3-delta.md D52, D53, D56): where 2.10.04 substituted Moshier
 * (missing file, date beyond the Swiss/JPL range) or retried Swiss (JPL file
 * missing), SE3 returns ERR. The inputs follow the se2-pinned fallback suites
 * (baryctr_fallback, nodaps_bar_fallback, pctr_fallback, jpl_moshier_fallback,
 * partial_files, partial_install).
 *
 * Scenarios (fresh state per case: swe_close + path + JPL file):
 *   se3          the full SE3 install (SE_EPHE_PATH from tools/regen-golden.sh)
 *   empty        an empty dir under /tmp, SE_EPHE_PATH unset: only SE3's
 *                built-in sepl_12/sepl_18 (1200-2400, D54) serve
 *   jpl_missing  se3 install, swe_set_jpl_file("de_missing.eph")
 *   de200        se3 install, swe_set_jpl_file("de200.eph") (2305424.5..2513392.5)
 *
 * Each case: fn (calc | pctr | nodaps), scenario, body, center, jd, flags,
 * retflag, serr, output (calc/pctr: 6 values, nodaps: 4 x 6). rc < 0 zeroes
 * the output.
 *
 * Run via tools/regen-golden.sh ephemeris_fallback_se3.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include "swephexp.h"

#define EMPTY_DIR "/tmp/swisseph-rs-empty-ephe"
#define DE200_START 2305424.5
#define DE200_END 2513392.5

static char saved_env[4096];
static int have_env;
static int first = 1;

static void json_str(const char *s) {
    putchar('"');
    for (; *s; s++) {
        if (*s == '"' || *s == '\\') putchar('\\');
        if (*s == '\n') { fputs("\\n", stdout); continue; }
        putchar(*s);
    }
    putchar('"');
}

static void setup(const char *scenario) {
    swe_close();
    if (strcmp(scenario, "empty") == 0) {
        unsetenv("SE_EPHE_PATH");
        swe_set_ephe_path(EMPTY_DIR);
        if (have_env) setenv("SE_EPHE_PATH", saved_env, 1);
        return;
    }
    swe_set_ephe_path("../../ephe");
    if (strcmp(scenario, "jpl_missing") == 0) swe_set_jpl_file("de_missing.eph");
    if (strcmp(scenario, "de200") == 0) swe_set_jpl_file("de200.eph");
}

static void emit(const char *fn, const char *scenario, int body, int center, double jd,
                 int flags, int rc, const char *serr, const double *x, int n) {
    if (!first) printf(",\n");
    first = 0;
    printf("  {\"fn\": \"%s\", \"scenario\": \"%s\", \"body\": %d, \"center\": %d, "
           "\"jd\": %.17g, \"flags\": %d, \"retflag\": %d, \"serr\": ",
           fn, scenario, body, center, jd, flags, rc);
    json_str(serr);
    printf(", \"output\": [");
    for (int i = 0; i < n; i++) printf("%s%.17g", i ? ", " : "", rc < 0 ? 0.0 : x[i]);
    printf("]}");
}

static void do_calc(const char *scenario, int body, double jd, int flags) {
    char serr[AS_MAXCH] = "";
    double xx[6] = {0};
    setup(scenario);
    int rc = swe_calc(jd, body, flags, xx, serr);
    emit("calc", scenario, body, -1, jd, flags, rc, serr, xx, 6);
}

static void do_pctr(const char *scenario, int body, int center, double jd, int flags) {
    char serr[AS_MAXCH] = "";
    double xx[6] = {0};
    setup(scenario);
    int rc = swe_calc_pctr(jd, body, center, flags, xx, serr);
    emit("pctr", scenario, body, center, jd, flags, rc, serr, xx, 6);
}

static void do_nodaps(const char *scenario, int body, double jd, int flags) {
    char serr[AS_MAXCH] = "";
    double x[24] = {0};
    setup(scenario);
    int rc = swe_nod_aps(jd, body, flags, SE_NODBIT_OSCU_BAR, x, x + 6, x + 12, x + 18, serr);
    emit("nodaps", scenario, body, -1, jd, flags, rc, serr, x, 24);
}

/* Bodies of the calc matrix: planets, Moon, the file-free mean node, the
 * osculating node/apogee (Moon file), Chiron and Ceres/Vesta (asteroids in
 * the planet file), a numbered asteroid (ast0/), and a fictitious body. */
static int bodies[] = {SE_SUN,  SE_MOON,       SE_MARS,  SE_JUPITER, SE_MEAN_NODE,
                       SE_TRUE_NODE, SE_OSCU_APOG, SE_CHIRON, SE_CERES, SE_VESTA,
                       SE_AST_OFFSET + 433, SE_CUPIDO};
#define NB ((int) (sizeof(bodies) / sizeof(bodies[0])))

static void calc_matrix(const char *scenario, const double *jds, int njd, const int *flagsets,
                        int nfl) {
    for (int ib = 0; ib < NB; ib++)
        for (int ij = 0; ij < njd; ij++)
            for (int ifl = 0; ifl < nfl; ifl++) do_calc(scenario, bodies[ib], jds[ij], flagsets[ifl]);
}

static int pairs[][2] = {{SE_MARS, SE_JUPITER}, {SE_MOON, SE_MARS}, {SE_SUN, SE_MARS},
                         {SE_VENUS, SE_SUN}};
#define NP 4
static int nodaps_bodies[] = {SE_MARS, SE_JUPITER};
#define NNB 2

static void pctr_nodaps(const char *scenario, const double *jds, int njd, int flags) {
    for (int ij = 0; ij < njd; ij++) {
        for (int ip = 0; ip < NP; ip++) do_pctr(scenario, pairs[ip][0], pairs[ip][1], jds[ij], flags);
        for (int ib = 0; ib < NNB; ib++) do_nodaps(scenario, nodaps_bodies[ib], jds[ij], flags);
    }
}

int main(void) {
    const char *env = getenv("SE_EPHE_PATH");
    if (env != NULL) {
        snprintf(saved_env, sizeof(saved_env), "%s", env);
        have_env = 1;
    }
    mkdir(EMPTY_DIR, 0755);

    static const int swiss[] = {SEFLG_SWIEPH | SEFLG_SPEED, SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_BARYCTR};
    static const int jpl[] = {SEFLG_JPLEPH | SEFLG_SPEED, SEFLG_JPLEPH | SEFLG_SPEED | SEFLG_BARYCTR};

    printf("[\n");

    /* Empty dir: 1000 and 2500 lie outside the built-in 1200-2400 (ERR);
     * J2000 is served by the built-in sepl_18 (no ERR). */
    static const double empty_jds[] = {2086302.5, 2634167.5, 2451545.0};
    calc_matrix("empty", empty_jds, 3, swiss, 2);
    pctr_nodaps("empty", empty_jds, 3, SEFLG_SWIEPH | SEFLG_SPEED);

    /* Full SE3 install, dates beyond every .se3 file (-13200 .. 17191). */
    static const double beyond_jds[] = {-3200000.5, 8100000.5};
    calc_matrix("se3", beyond_jds, 2, swiss, 2);
    pctr_nodaps("se3", beyond_jds, 2, SEFLG_SWIEPH | SEFLG_SPEED);

    /* D53: JPL file missing. ERR except the barycentric Sun, which still
     * retries Swiss (sweph.c sweph_sbar). */
    static const double jplm_jds[] = {2451545.0, 2415020.5};
    calc_matrix("jpl_missing", jplm_jds, 2, jpl, 2);
    pctr_nodaps("jpl_missing", jplm_jds, 2, SEFLG_JPLEPH | SEFLG_SPEED);

    /* D52 on JPL: de200 beyond its range (and light-time points beyond it). */
    static const double de200_jds[] = {DE200_START - 1.0, DE200_START + 1e-6, DE200_START + 1e-4,
                                       DE200_START + 2.0, DE200_END - 1.0, DE200_END + 1.0};
    calc_matrix("de200", de200_jds, 6, jpl, 2);
    pctr_nodaps("de200", de200_jds, 6, SEFLG_JPLEPH | SEFLG_SPEED);

    /* D56: Ceres..Vesta only within MAINAST_START..MAINAST_END (-1127891.5 .. 4789096.5),
     * although the .se3 files carry them further. */
    static const double mainast_jds[] = {-1128000.5, -1127800.5, 4789000.5, 4898000.5};
    static const int mainast[] = {SE_CERES, SE_PALLAS, SE_JUNO, SE_VESTA, SE_CHIRON};
    for (int ib = 0; ib < 5; ib++)
        for (int ij = 0; ij < 4; ij++) do_calc("se3", mainast[ib], mainast_jds[ij], SEFLG_SWIEPH | SEFLG_SPEED);

    printf("\n]\n");
    swe_close();
    return 0;
}
