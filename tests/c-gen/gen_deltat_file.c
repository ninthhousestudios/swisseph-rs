/* golden-oracle: se2 moshier (Moshier cases; SE3 aliases SEFLG_MOSEPH to SWIEPH -- split: swisseph-rs/240) */
/* Golden data for the external delta-T table (C init_dt, swephlib.c:3249-3293):
 * swe_deltat.txt / sedeltat.txt in the ephemeris path override and extend dt[].
 *
 * C reads the file once per process (swed.init_dt_done is never reset), so each fixture
 * directory runs in its own forked child. Fixtures live in ../golden-data/deltat-file/<name>/.
 *
 * Each child first evaluates one table-range epoch: C's 1600-1620 blend reads dt[0] without
 * calling init_dt, so it only sees a 1620 override after a table lookup has loaded the file.
 * The stateless Rust port always sees the loaded table. */
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <sys/wait.h>
#include "swephexp.h"

static const char *fixtures[] = {"upstream", "fallback", "gapped"};
static const int n_fixtures = sizeof(fixtures) / sizeof(fixtures[0]);

static const struct { const char *name; int id; } models[] = {
    {"StephensonMorrison1984", 1},
    {"Stephenson1997", 2},
    {"StephensonMorrison2004", 3},
    {"EspenakMeeus2006", 4},
    {"StephensonEtc2016", 5},
    {"StephensonEtc2020", 6},
};
static const int n_models = sizeof(models) / sizeof(models[0]);

static void emit(int *first, const char *fixture, const char *model, double tjd) {
    char serr[256];
    double dt = swe_deltat_ex(tjd, SEFLG_MOSEPH, serr);
    printf("%s    {\"fixture\": \"%s\", \"model\": \"%s\", \"tjd\": %.20e, \"expected\": %.20e}",
           *first ? "" : ",\n", fixture, model, tjd, dt);
    *first = 0;
}

static void run_fixture(const char *fixture, int first) {
    char path[512], buf[64];
    double extra[] = {1600.5, 1610.25, 1619.9, 1620.5, 1700.5, 2050.5, 2100.0,
                      2133.5, 2137.0, 2141.0, 2200.0, 2499.0, 2600.0};
    int m, y, i;
    snprintf(path, sizeof(path), "../golden-data/deltat-file/%s", fixture);
    swe_set_ephe_path(path);
    (void) swe_deltat_ex(swe_julday(2000, 1, 1, 0, SE_GREG_CAL), SEFLG_MOSEPH, NULL);
    for (m = 0; m < n_models; m++) {
        snprintf(buf, sizeof(buf), "%d,0,0,0,0,0,0,0", models[m].id);
        swe_set_astro_models(buf, 0);
        for (y = 1999; y <= 2042; y++) {
            emit(&first, fixture, models[m].name, swe_julday(y, 1, 1, 0, SE_GREG_CAL));
            emit(&first, fixture, models[m].name, swe_julday(y, 7, 2, 12, SE_GREG_CAL));
        }
        for (i = 0; i < (int) (sizeof(extra) / sizeof(extra[0])); i++) {
            int iy = (int) extra[i];
            double hour = (extra[i] - iy) * 365.25 * 24.0;
            emit(&first, fixture, models[m].name, swe_julday(iy, 1, 1, hour, SE_GREG_CAL));
        }
    }
    fflush(stdout);
}

int main(void) {
    int f;
    printf("{\n  \"deltat_file\": [\n");
    fflush(stdout);
    for (f = 0; f < n_fixtures; f++) {
        pid_t pid = fork();
        if (pid < 0) { perror("fork"); return 1; }
        if (pid == 0) { run_fixture(fixtures[f], f == 0); _exit(0); }
        int status;
        if (waitpid(pid, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
            fprintf(stderr, "fixture %s failed\n", fixtures[f]);
            return 1;
        }
    }
    printf("\n  ]\n}\n");
    return 0;
}
