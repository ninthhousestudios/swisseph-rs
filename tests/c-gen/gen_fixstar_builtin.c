/* golden-oracle: se3 */
/* golden-se3-paths: own (a dir without sefstars.txt; unsets SE_EPHE_PATH and restores it after) */
/*
 * Golden data for the built-in fixed stars (sefstars_dat.c swi_builtin_stars[], since SE3
 * 3.02.00), which C uses only when neither sefstars.txt nor fixstars.cat is found
 * (swisseph-rs/271, docs/c-ref-se3-delta.md D72). Every other star suite reads ephe/sefstars.txt.
 *
 * The ephe dir is empty: the Earth comes from the built-in sepl_18.se3. SE_EPHE_PATH is unset
 * for the run, since it would override swe_set_ephe_path().
 *
 * "numbers": sequential numbers 1.. until C errors, then the failing number itself.
 * "keys":    every name and designation of those stars and of swi_builtin_stars[], and some
 *            wildcards and failures.
 * Each case: star, retflag, star_out, xx (swe_fixstar2, J2000 epoch), mag_ret, mag
 * (swe_fixstar2_mag, which does not know the 8 ayanamsa reference stars).
 *
 * Run via tools/regen-golden.sh fixstar_builtin.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include "swephexp.h"
#include "sweph.h"

#define DIR_PATH "/tmp/swisseph-rs-fixstar-builtin"

static int first;

static void json_str(const char *s) {
    putchar('"');
    for (; *s; s++) {
        if (*s == '"' || *s == '\\') putchar('\\');
        putchar(*s);
    }
    putchar('"');
}

/* Returns the swe_fixstar2 return value. */
static int emit(const char *star) {
    char serr[AS_MAXCH] = "", buf[AS_MAXCH], magbuf[AS_MAXCH];
    double xx[6] = {0}, mag = 0;
    snprintf(buf, sizeof(buf), "%s", star);
    snprintf(magbuf, sizeof(magbuf), "%s", star);
    int ret = swe_fixstar2(buf, 2451545.0, SEFLG_SWIEPH | SEFLG_SPEED, xx, serr);
    int mag_ret = swe_fixstar2_mag(magbuf, &mag, serr);
    printf("%s    {\"star\": ", first ? "" : ",\n");
    first = 0;
    json_str(star);
    printf(", \"retflag\": %d, \"star_out\": ", ret);
    json_str(ret < 0 ? "" : buf);
    printf(", \"xx\": [");
    for (int i = 0; i < 6; i++) printf("%s%.17g", i ? ", " : "", ret < 0 ? 0.0 : xx[i]);
    printf("], \"mag_ret\": %d, \"mag\": %.17g}", mag_ret, mag);
    return ret;
}

int main(void) {
    static const char *others[] = {
        "al%", "Gal%", "zz%", "SIRIUS", "Gal. Center", "galcenter", ",ALCMA", "nosuchstar",
        ",noBay", "Sirius,alCMa", "nosuchstar,alCMa",
    };
    const char *env = getenv("SE_EPHE_PATH");
    char saved[4096] = "", key[AS_MAXCH];
    if (env != NULL) snprintf(saved, sizeof(saved), "%s", env);

    mkdir(DIR_PATH, 0755);
    if (access(DIR_PATH "/sefstars.txt", F_OK) == 0 || access(DIR_PATH "/fixstars.cat", F_OK) == 0) {
        fprintf(stderr, "%s must not hold a star file\n", DIR_PATH);
        return 1;
    }
    unsetenv("SE_EPHE_PATH");
    swe_set_ephe_path(DIR_PATH);

    first = 1;
    printf("{\n  \"numbers\": [\n");
    for (int n = 1;; n++) {
        snprintf(key, sizeof(key), "%d", n);
        if (emit(key) < 0) break;
    }
    first = 1;
    printf("\n  ],\n  \"keys\": [\n");
    for (int i = 0; i < swi_builtin_nstars; i++) {
        const struct fixed_star *s = &swi_builtin_stars[i];
        if (*s->starname != '\0') emit(s->starname);
        snprintf(key, sizeof(key), ",%s", s->starbayer);
        emit(key);
    }
    for (size_t i = 0; i < sizeof(others) / sizeof(others[0]); i++) emit(others[i]);
    printf("\n  ]\n}\n");
    swe_close();
    if (env != NULL) setenv("SE_EPHE_PATH", saved, 1);
    return 0;
}
