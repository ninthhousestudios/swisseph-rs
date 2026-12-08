/*
 * Star-name guard for golden generators (swisseph-rs/246).
 *
 * The C functions that take a star name -- swe_rise_trans*, swe_lun_occult_*, swe_heliacal_*,
 * swe_vis_limit_mag, swe_gauquelin_sector -- resolve it with the legacy swe_fixstar lookup:
 * the first record in file order whose name STARTS WITH the input. A name that is not an exact
 * catalogue key makes C compute a different star, and the generator emits plausible but wrong
 * oracle data ("Polaris" -> "Polaris Australis", swisseph-rs/235). The Rust port resolves names
 * exactly (fixstar2), so such a case either errors or, once the name is added, silently
 * disagrees with the oracle.
 *
 * gen_require_star(name) aborts the generator unless
 *   1. swe_fixstar2_mag (exact key lookup) finds the name,
 *   2. for a traditional name, the found record's traditional name equals the input
 *      (spaces stripped, case-insensitive), and
 *   3. legacy swe_fixstar_mag (prefix lookup) finds the very same record.
 * Call it on every star name before passing it to a legacy-lookup C function. Uses the _mag
 * lookups only, so it needs no ephemeris files and works against both oracles.
 *
 * Include after swephexp.h.
 */
#ifndef GOLDEN_STAR_H
#define GOLDEN_STAR_H

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "swephexp.h"

/* Lowercase, spaces stripped, cut at the first ','. */
static void gen_star_norm(const char *in, char *out, size_t outsz) {
    size_t n = 0;
    for (const char *p = in; *p != '\0' && *p != ',' && n + 1 < outsz; p++) {
        if (*p != ' ')
            out[n++] = (char)tolower((unsigned char)*p);
    }
    out[n] = '\0';
}

static void gen_require_star(const char *name) {
    char exact[AS_MAXCH], legacy[AS_MAXCH], serr[AS_MAXCH];
    double mag = 0;
    if (name == NULL || strlen(name) >= sizeof(exact)) {
        fprintf(stderr, "gen_require_star: missing or overlong star name\n");
        exit(3);
    }
    strcpy(exact, name);
    serr[0] = '\0';
    if (swe_fixstar2_mag(exact, &mag, serr) == ERR) {
        fprintf(stderr, "gen_require_star: '%s' is not an exact catalogue name: %s\n", name, serr);
        exit(3);
    }
    if (name[0] != ',' && strchr(name, ',') == NULL) {
        char want[AS_MAXCH], got[AS_MAXCH];
        gen_star_norm(name, want, sizeof(want));
        gen_star_norm(exact, got, sizeof(got));
        if (strcmp(want, got) != 0) {
            fprintf(stderr, "gen_require_star: '%s' resolves to '%s', not an exact name\n",
                    name, exact);
            exit(3);
        }
    }
    strcpy(legacy, name);
    serr[0] = '\0';
    if (swe_fixstar_mag(legacy, &mag, serr) == ERR) {
        fprintf(stderr, "gen_require_star: legacy lookup of '%s' failed: %s\n", name, serr);
        exit(3);
    }
    if (strcmp(exact, legacy) != 0) {
        fprintf(stderr, "gen_require_star: '%s' is '%s' by exact lookup but '%s' by the legacy "
                "prefix lookup the C function uses\n", name, exact, legacy);
        exit(3);
    }
}

/* Copy a star name into a writable buffer for a C call that strcpy()s its result into it;
 * NULL (a planet case) stays NULL. Aborts like gen_require_star. */
static char *gen_star_buf(char *buf, size_t bufsz, const char *name) {
    if (name == NULL)
        return NULL;
    gen_require_star(name);
    if (strlen(name) >= bufsz) {
        fprintf(stderr, "gen_star_buf: '%s' does not fit the buffer\n", name);
        exit(3);
    }
    strcpy(buf, name);
    return buf;
}

/* swe_heliacal_* / swe_vis_limit_mag object: planets by name prefix (swehel.c DeterObject),
 * asteroids by number, anything else is a star name. */
static void gen_require_heliacal_object(const char *obj) {
    static const char *planets[] = {
        "sun", "venus", "mars", "mercur", "jupiter", "saturn", "uranus", "neptun", "moon",
    };
    char s[AS_MAXCH];
    size_t n = 0;
    for (const char *p = obj; *p != '\0' && n + 1 < sizeof(s); p++)
        s[n++] = (char)tolower((unsigned char)*p);
    s[n] = '\0';
    for (size_t i = 0; i < sizeof(planets) / sizeof(planets[0]); i++) {
        if (strncmp(s, planets[i], strlen(planets[i])) == 0)
            return;
    }
    if (atoi(s) > 0)
        return;
    gen_require_star(obj);
}

#endif
