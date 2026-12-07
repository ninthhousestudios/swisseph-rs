/* golden-oracle: se3 */
/*
 * Golden data for an SE1 evaluation at exactly a body's file tfend
 * (2.10.04 get_new_segment clamp: iseg == nndx -> nndx - 1; swisseph-rs/169).
 *
 * Numbered-asteroid files are single files, so C's file selection cannot step
 * past the edge to a neighbour; swe_calc at tfend evaluates the last segment.
 * Flags keep the pipeline minimal and edge-only: TRUEPOS (no light-time
 * retardation), no SPEED (no samples past tfend), barycentric J2000 ICRS XYZ.
 *
 * Run from tests/c-gen/: ./gen_tfend_edge > ../golden-data/tfend_edge.json
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"

static int asteroids[] = {5, 6, 7, 433};
#define NAST 4
#define FLAGS (SEFLG_SWIEPH | SEFLG_TRUEPOS | SEFLG_J2000 | SEFLG_ICRS | \
               SEFLG_NONUT | SEFLG_XYZ | SEFLG_BARYCTR)

int main(void) {
    char serr[AS_MAXCH];
    int first = 1;

    printf("[\n");
    for (int i = 0; i < NAST; i++) {
        int ipl = SE_AST_OFFSET + asteroids[i];
        double xx[6], tfstart, tfend;
        int denum;

        swe_close();
        swe_set_ephe_path("../../ephe");
        if (swe_calc(2451545.0, ipl, FLAGS, xx, serr) < 0) {
            fprintf(stderr, "load failed for %d: %s\n", ipl, serr);
            return 1;
        }
        /* ifno 3: numbered asteroid file */
        if (swe_get_current_file_data(3, &tfstart, &tfend, &denum) == NULL) {
            fprintf(stderr, "no file data for %d\n", ipl);
            return 1;
        }

        swe_close();
        swe_set_ephe_path("../../ephe");
        memset(xx, 0, sizeof(xx));
        int rc = swe_calc(tfend, ipl, FLAGS, xx, serr);
        if (rc < 0) {
            fprintf(stderr, "swe_calc(tfend) failed for %d: %s\n", ipl, serr);
            return 1;
        }
        if (!first) printf(",\n");
        first = 0;
        printf("  {\"body\": %d, \"jd\": %.17g, \"flags\": %d, \"retflag\": %d, "
               "\"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
               ipl, tfend, FLAGS, rc, xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
    }
    printf("\n]\n");
    swe_close();
    return 0;
}
