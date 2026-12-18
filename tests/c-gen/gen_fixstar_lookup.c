/* golden-oracle: se3 (test checks name lookup + positions only; xx[3..5] in the JSON are SE3 speeds, see swisseph-rs/229, /224) */
/*
 * Golden data for swe_fixstar2 NAME RESOLUTION (swisseph-rs/214):
 *  - every traditional name that occurs more than once in sefstars.txt
 *    (C 255717a: sort ties broken by recno, search walks back to the first
 *    equal key -> the FIRST record in file order wins)
 *  - '%' wildcard searches (first match in sorted-skey order)
 *  - a few Bayer lookups
 * Positions are included so a wrong record with the same name is caught.
 *
 * Run from tests/c-gen/ via tools/regen-golden.sh fixstar_lookup.
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"

/* Names (lowercased, spaces removed) occurring more than once in sefstars.txt.
 * The test records (aa11, gcrs00, sunpole, test, ze200, zl200) were dropped when
 * the catalogue commented them out (swisseph3 44da1c6, swisseph-rs/284). */
static const char *dup_names[] = {
    "62sgr", "aco3558", "algieba", "alphapiscisaustrini", "apex",
    "chicancri", "dabih", "dcen", "dvel", "eeri", "evel", "feri", "fuyue", "ga",
    "gammapiscium", "gcliu", "gequ", "geri", "gp1958", "gpol",
    "gpplan", "gsco", "gscorpii", "hip87261", "hipparcoscataloguepeg",
    "hipparcoscataloguepsc", "idrag", "iotaaquarii", "jabhatalakrab",
    "kappageminorum", "kappaleonis", "kuma", "mabsuthat", "menkar", "ngc4194",
    "ngc869", "nuvirginis", "omicrontauri", "phiaquarii", "psrb1257+12", "pvel",
    "qcar", "qvel", "seri", "sgra*", "sn1987a", "tabit",
    "tauscorpii", "tcrb", "trappist01", "trappist1", "tvel",
    "virgocluster", "yeri",
    /* mixed-case / spaced spellings of duplicated names */
    "Nu Virginis", "nuVirginis", "G Scorpii", "tCrB", "TCrB",
};

static const char *wildcards[] = {
    "al%", "a%", "ga%", "g%", "nu%", "s%", "t%", "ze%", "62%", "Nu V%",
};

static const char *bayers[] = {
    ",nuVir", ",nu.Vir", ",tCrB", ",TCrB", ",gSco", ",GSco", ",alTau",
};

#define N(a) ((int) (sizeof(a) / sizeof((a)[0])))

static const double tjd = 2378497.0;
static int first = 1;

static void emit(const char *kind, const char *star)
{
    double xx[6] = {0};
    char serr[256] = "";
    char buf[512];
    int ret;
    strncpy(buf, star, sizeof(buf) - 1);
    buf[sizeof(buf) - 1] = '\0';
    ret = swe_fixstar2(buf, tjd, SEFLG_SWIEPH | SEFLG_SPEED, xx, serr);
    if (!first) printf(",\n");
    first = 0;
    printf("    {\"kind\": \"%s\", \"star\": \"%s\", \"tjd\": %.1f, \"iflag\": %d,"
           " \"xx\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g],"
           " \"retflag\": %d, \"star_out\": \"%s\"}",
           kind, star, tjd, SEFLG_SWIEPH | SEFLG_SPEED,
           xx[0], xx[1], xx[2], xx[3], xx[4], xx[5],
           ret, ret < 0 ? "" : buf);
}

int main(void)
{
    int i;
    swe_set_ephe_path("../../ephe");
    printf("{\n  \"cases\": [\n");
    for (i = 0; i < N(dup_names); i++) emit("name", dup_names[i]);
    for (i = 0; i < N(wildcards); i++) emit("wildcard", wildcards[i]);
    for (i = 0; i < N(bayers); i++) emit("bayer", bayers[i]);
    printf("\n  ]\n}\n");
    swe_close();
    return 0;
}
