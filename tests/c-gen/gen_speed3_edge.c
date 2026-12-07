/* golden-oracle: se2 moshier (Swiss -> Moshier fallback at a missing-file edge, removed in SE3 -- swisseph-rs/239) */
/*
 * Golden data for SPEED3 stencils that straddle a Swiss -> Moshier fallback
 * edge (swisseph-rs/42).
 *
 * C swe_calc computes SPEED3 from three independent swecalc() calls
 * (tjd-dt, tjd+dt, tjd; sweph.c:520-525). Each falls back to Moshier on its
 * own, so a stencil that straddles the edge differences positions from two
 * backends, and the returned flags are those of the last call (the centre).
 *
 * Inside the Moshier window, the only such edge a planet stencil can straddle
 * is the start of an installed file with no predecessor. All three samples
 * name their file by the same tsel (the swe_calc date), so they agree at every
 * other edge. Near tfstart the light-time epoch of a sample can fall before
 * tfstart, and sweph() returns NOT_AVAILABLE for that sample alone.
 *
 * Install: sepl_18 + semo_18 (as gen_partial_install.c). For each body the
 * generator bisects the date B where a plain (no-speed) swe_calc flips from
 * MOSEPH to SWIEPH, then emits SPEED3 and SPEED cases at B + k*dt. With
 * k in (-1, 0) the centre is Moshier and the +dt sample is Swiss; with k in
 * (0, 1) the centre is Swiss and the -dt sample is Moshier. |k| > 1 are
 * uniform controls.
 *
 * swe_close() before every case (C's Moshier fallback reuses state from the
 * aborted SWIEPH pass; see gen_partial_install.c).
 *
 * Run (from tests/c-gen): ./gen_speed3_edge > ../golden-data/speed3_edge.json
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <limits.h>
#include "swephexp.h"

static const char *subset[] = { "sepl_18.se1", "semo_18.se1" };
#define NSUBSET 2

static int bodies[] = { SE_SUN, SE_MOON, SE_MERCURY, SE_MARS, SE_JUPITER, SE_PLUTO };
static const char *body_names[] = { "Sun", "Moon", "Mercury", "Mars", "Jupiter", "Pluto" };
#define NBODIES 6

/* multiples of the body's SPEED3 interval dt, relative to the flip date */
static double ks[] = { -1.5, -0.75, -0.5, -0.25, 0.25, 0.5, 0.75, 1.5 };
#define NKS 8

static int first = 1;
static char subset_dir[64];

static int calc_fresh(double jd, int ipl, int flags, double *xx, char *serr) {
    memset(xx, 0, 6 * sizeof(double));
    *serr = '\0';
    swe_close();
    swe_set_ephe_path(subset_dir);
    int rc = swe_calc(jd, ipl, flags, xx, serr);
    if (rc < 0)
        memset(xx, 0, 6 * sizeof(double));
    return rc;
}

static int is_moseph(int rc) {
    return rc >= 0 && (rc & SEFLG_MOSEPH);
}

/* Smallest date (to ~1e-13 d) in [lo, hi] where a plain calc is not MOSEPH. */
static double flip_date(int ipl, double lo, double hi) {
    double xx[6];
    char serr[AS_MAXCH];
    for (int i = 0; i < 60; i++) {
        double mid = 0.5 * (lo + hi);
        int rc = calc_fresh(mid, ipl, SEFLG_SWIEPH, xx, serr);
        if (rc < 0 || is_moseph(rc))
            lo = mid;
        else
            hi = mid;
    }
    return hi;
}

static void emit(int ib, double flip, double dt, double k, int flag, const char *flag_name) {
    char serr[AS_MAXCH];
    double xx[6];
    double jd = flip + k * dt;
    int flags = SEFLG_SWIEPH | flag;
    int rc = calc_fresh(jd, bodies[ib], flags, xx, serr);
    if (!first) printf(",\n");
    first = 0;
    printf("  {\"body\": %d, \"body_name\": \"%s\", \"flip\": %.17g, \"k\": %g, "
           "\"jd\": %.17g, \"flags\": %d, \"flag_name\": \"%s\", "
           "\"retflags\": %d, \"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
           bodies[ib], body_names[ib], flip, k, jd, flags, flag_name,
           rc, xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
}

int main(void) {
    char dir[] = "/tmp/swe-speed3-edge-XXXXXX";
    char cwd[PATH_MAX], src[PATH_MAX + 64], dst[PATH_MAX + 64];
    if (mkdtemp(dir) == NULL || getcwd(cwd, sizeof(cwd)) == NULL) {
        perror("setup");
        return 1;
    }
    for (int i = 0; i < NSUBSET; i++) {
        snprintf(src, sizeof(src), "%s/../../ephe/%s", cwd, subset[i]);
        snprintf(dst, sizeof(dst), "%s/%s", dir, subset[i]);
        if (symlink(src, dst) != 0) {
            perror("symlink");
            return 1;
        }
    }
    snprintf(subset_dir, sizeof(subset_dir), "%s", dir);

    /* sepl_18 tfstart = 1800-01-01 0h; every one-way light-time < 0.3 d */
    double tfstart = swe_julday(1800, 1, 1, 0, SE_GREG_CAL);

    printf("[\n");
    for (int ib = 0; ib < NBODIES; ib++) {
        double dt = bodies[ib] == SE_MOON ? 0.00005 : 0.0001;
        double flip = flip_date(bodies[ib], tfstart, tfstart + 0.3);
        fprintf(stderr, "%s flip at tfstart + %.12f d\n", body_names[ib], flip - tfstart);
        for (int ik = 0; ik < NKS; ik++) {
            emit(ib, flip, dt, ks[ik], SEFLG_SPEED3, "speed3");
            emit(ib, flip, dt, ks[ik], SEFLG_SPEED, "speed");
        }
    }
    printf("\n]\n");

    for (int i = 0; i < NSUBSET; i++) {
        snprintf(dst, sizeof(dst), "%s/%s", dir, subset[i]);
        unlink(dst);
    }
    rmdir(dir);
    return 0;
}
