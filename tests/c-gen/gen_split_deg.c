/* golden-oracle: se3 */
/*
 * Golden data for swe_split_deg with SE_SPLIT_DEG_NAKSHATRA (swisseph-rs/216):
 * C split_deg_nakshatra, its KEEP_SIGN/KEEP_DEG/ROUND_* interaction, the 2.10.04
 * rounding zeros, negative inputs (which bypass the nakshatra path), and the
 * Sheoran 3°20' shift C reads from the global sidereal mode.
 *
 * Run via tools/regen-golden.sh split_deg
 */

#include <stdio.h>
#include "swephexp.h"

static const double VALUES[] = {
    0.0, 1e-12, 3.333333333333, 3.33333333333333, 13.3333333333, 13.33333333333333,
    13.333333333334, 13.9999, 26.6666666, 26.66666666666666, 29.99999, 45.0,
    123.456789, 199.991666, 200.0, 266.6666666666666, 333.3333, 346.6666666666666,
    356.66666, 359.99, 359.9999, 359.999999, 360.0, 360.5, 373.3333333333333,
    719.99999, -0.1, -13.5, -123.456789, 6.6597222, 13.3249, 13.3330,
    13.33319, 77.7777777, 286.6583333,
};

static const int FLAGS[] = {
    0,
    SE_SPLIT_DEG_ROUND_SEC, SE_SPLIT_DEG_ROUND_MIN, SE_SPLIT_DEG_ROUND_DEG,
    SE_SPLIT_DEG_ROUND_SEC | SE_SPLIT_DEG_KEEP_SIGN,
    SE_SPLIT_DEG_ROUND_MIN | SE_SPLIT_DEG_KEEP_SIGN,
    SE_SPLIT_DEG_ROUND_DEG | SE_SPLIT_DEG_KEEP_SIGN,
    SE_SPLIT_DEG_ROUND_SEC | SE_SPLIT_DEG_KEEP_DEG,
    SE_SPLIT_DEG_ROUND_MIN | SE_SPLIT_DEG_KEEP_DEG,
    SE_SPLIT_DEG_ROUND_DEG | SE_SPLIT_DEG_KEEP_DEG,
    SE_SPLIT_DEG_ROUND_DEG | SE_SPLIT_DEG_KEEP_DEG | SE_SPLIT_DEG_KEEP_SIGN,
    SE_SPLIT_DEG_ZODIACAL,
    SE_SPLIT_DEG_ZODIACAL | SE_SPLIT_DEG_ROUND_MIN | SE_SPLIT_DEG_KEEP_SIGN,
};

/* -1 = never call swe_set_sid_mode (C default state). */
static const int SID_MODES[] = { -1, SE_SIDM_LAHIRI, SE_SIDM_TRUE_SHEORAN, SE_SIDM_USER };

int main(void) {
    int nv = sizeof VALUES / sizeof VALUES[0];
    int nf = sizeof FLAGS / sizeof FLAGS[0];
    int nm = sizeof SID_MODES / sizeof SID_MODES[0];
    int first = 1;
    printf("{\"cases\": [\n");
    for (int m = 0; m < nm; m++) {
        if (SID_MODES[m] >= 0)
            swe_set_sid_mode(SID_MODES[m], 2451545.0, 23.0);
        for (int f = 0; f < nf; f++) {
            for (int v = 0; v < nv; v++) {
                int flags = FLAGS[f] | SE_SPLIT_DEG_NAKSHATRA;
                int32 ideg, imin, isec, isgn;
                double dsecfr;
                swe_split_deg(VALUES[v], flags, &ideg, &imin, &isec, &dsecfr, &isgn);
                printf("%s  {\"sid_mode\": %d, \"ddeg\": %.17g, \"flags\": %d, "
                       "\"deg\": %d, \"min\": %d, \"sec\": %d, \"secfr\": %.17g, \"sign\": %d}",
                       first ? "" : ",\n", SID_MODES[m], VALUES[v], flags,
                       ideg, imin, isec, dsecfr, isgn);
                first = 0;
            }
        }
    }
    printf("\n]}\n");
    swe_close();
    return 0;
}
