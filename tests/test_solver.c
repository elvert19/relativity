/* Unit tests for solver.c and the measurement model in gps.c.
 *
 * Part 1 checks the linear algebra against the worked 2D example:
 *   three satellites 120 degrees apart, rows of G = [-ux, -uy, 1]
 *   G^T G = diag(1.5, 1.5, 3), so (G^T G)^-1 = diag(2/3, 2/3, 1/3)
 *   HDOP  = sqrt(2/3 + 2/3) = 1.155
 *
 * Part 2 checks the full 3D solver on noise-free synthetic data. */

#include "solver.h"
#include "gps.h"
#include "constants.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int failures = 0;

#define CHECK_NEAR(actual, expected, tol)                                   \
    do {                                                                    \
        double a_ = (actual), e_ = (expected);                              \
        if (!(fabs(a_ - e_) <= (tol))) {                                    \
            printf("FAIL %s:%d  %s = %.12g, expected %.12g (tol %g)\n",     \
                   __FILE__, __LINE__, #actual, a_, e_, (double)(tol));     \
            failures++;                                                     \
        }                                                                   \
    } while (0)

#define CHECK_TRUE(cond)                                                    \
    do {                                                                    \
        if (!(cond)) {                                                      \
            printf("FAIL %s:%d  %s\n", __FILE__, __LINE__, #cond);          \
            failures++;                                                     \
        }                                                                   \
    } while (0)

/* ------------------------------------------------ Part 1: hand examples -- */

static void toy_G(double G[9])
{
    const double h = sqrt(3.0) / 2.0;
    const double rows[9] = {  0.0, -1.0, 1.0,     /* u = ( 0,   1  ) */
                              h,    0.5, 1.0,     /* u = (-h,  -0.5) */
                             -h,    0.5, 1.0 };   /* u = ( h,  -0.5) */
    for (int i = 0; i < 9; ++i) {
        G[i] = rows[i];
    }
}

static void test_toy_single_error(void)
{
    /* 10 ns on satellite 1 only = 3 m. Expect dx=0, dy=-2, clock=+1. */
    double G[9], delta[3];
    toy_G(G);
    const double drho[3] = { 3.0, 0.0, 0.0 };
    CHECK_TRUE(solver_normal_solve(G, 3, 3, drho, delta) == SOLVER_OK);
    CHECK_NEAR(delta[0],  0.0, 1e-12);
    CHECK_NEAR(delta[1], -2.0, 1e-12);
    CHECK_NEAR(delta[2],  1.0, 1e-12);
}

static void test_toy_other_cases(void)
{
    double G[9], delta[3];
    toy_G(G);

    /* Exercise 1: 3 m on satellite 2 only -> (sqrt(3), 1, 1). */
    const double d2[3] = { 0.0, 3.0, 0.0 };
    CHECK_TRUE(solver_normal_solve(G, 3, 3, d2, delta) == SOLVER_OK);
    CHECK_NEAR(delta[0], sqrt(3.0), 1e-12);
    CHECK_NEAR(delta[1], 1.0, 1e-12);
    CHECK_NEAR(delta[2], 1.0, 1e-12);

    /* Exercise 2: the same 3 m on every satellite -> all of it is clock. */
    const double dall[3] = { 3.0, 3.0, 3.0 };
    CHECK_TRUE(solver_normal_solve(G, 3, 3, dall, delta) == SOLVER_OK);
    CHECK_NEAR(delta[0], 0.0, 1e-12);
    CHECK_NEAR(delta[1], 0.0, 1e-12);
    CHECK_NEAR(delta[2], 3.0, 1e-12);

    /* Exercise 3: sigma = 5 m, HDOP = sqrt(4/3) -> expected error 5.77 m. */
    CHECK_NEAR(5.0 * sqrt(4.0 / 3.0), 5.7735, 1e-4);
}



typedef struct {
    Vec3      receiver;
    Satellite sats[GPS_CONSTELLATION_SIZE];
    size_t    idx[GPS_CONSTELLATION_SIZE];
    size_t    n_vis;
    Satellite vis[GPS_CONSTELLATION_SIZE];
    double    t;
} Scene;

static int scene_init(Scene *sc)
{
    sc->receiver = gps_geodetic_to_ecef(-1.2864 * DEG2RAD, 36.8172 * DEG2RAD, 1700.0);
    gps_make_constellation(sc->sats);
    sc->t = gps_find_epoch(sc->receiver, sc->sats, GPS_CONSTELLATION_SIZE,
                           10.0 * DEG2RAD, 6, 12.0 * 3600.0, 300.0);
    if (sc->t < 0.0) {
        return 0;
    }
    sc->n_vis = gps_select_visible(sc->receiver, sc->sats, GPS_CONSTELLATION_SIZE,
                                   sc->t, 10.0 * DEG2RAD, sc->idx);
    for (size_t i = 0; i < sc->n_vis; ++i) {
        sc->vis[i] = sc->sats[sc->idx[i]];
    }
    return 1;
}

static void test_noise_free_recovery(const Scene *sc)
{
    GpsParams gp = { 1.0e-6, 0.0, 0.0 };               /* 1 us receiver bias */
    Measurement m[GPS_CONSTELLATION_SIZE];
    gps_simulate_pseudoranges(sc->receiver, sc->vis, sc->n_vis, sc->t, 0.0,
                              &gp, NULL, NULL, m);

    SolverOptions opt = solver_default_options();      /* start at Earth's centre */
    SolveResult   res;
    CHECK_TRUE(solver_solve(m, sc->n_vis, &opt, &res) == SOLVER_OK);

    CHECK_NEAR(vec3_distance(res.position, sc->receiver), 0.0, 1e-5);
    CHECK_NEAR(res.clock_bias_m, SPEED_OF_LIGHT * 1.0e-6, 1e-5);
    CHECK_TRUE(res.iterations <= 10);                  /* quadratic-ish convergence */
}

static void test_convergence_from_bad_guess(const Scene *sc)
{
    GpsParams gp = { 0.0, 0.0, 0.0 };
    Measurement m[GPS_CONSTELLATION_SIZE];
    gps_simulate_pseudoranges(sc->receiver, sc->vis, sc->n_vis, sc->t, 0.0,
                              &gp, NULL, NULL, m);

    SolverOptions opt = solver_default_options();
    opt.initial_position = vec3_add(sc->receiver, vec3_make(1.0e6, -2.0e6, 5.0e5));
    opt.initial_clock_bias_m = 1.0e5;
    SolveResult res;
    CHECK_TRUE(solver_solve(m, sc->n_vis, &opt, &res) == SOLVER_OK);
    CHECK_NEAR(vec3_distance(res.position, sc->receiver), 0.0, 1e-5);
}

static void test_fixed_clock_mode(const Scene *sc)
{
    /* With the clock known, three satellites are enough. */
    GpsParams gp = { 2.0e-6, 0.0, 0.0 };
    Measurement m[GPS_CONSTELLATION_SIZE];
    gps_simulate_pseudoranges(sc->receiver, sc->vis, sc->n_vis, sc->t, 0.0,
                              &gp, NULL, NULL, m);

    SolverOptions opt = solver_default_options();
    opt.estimate_clock     = 0;
    opt.fixed_clock_bias_m = SPEED_OF_LIGHT * 2.0e-6;
    SolveResult res;
    CHECK_TRUE(solver_solve(m, 3, &opt, &res) == SOLVER_OK);
    CHECK_NEAR(vec3_distance(res.position, sc->receiver), 0.0, 1e-4);
}

static void test_error_handling(const Scene *sc)
{
    Measurement m[GPS_CONSTELLATION_SIZE];
    GpsParams gp = { 0.0, 0.0, 0.0 };
    gps_simulate_pseudoranges(sc->receiver, sc->vis, sc->n_vis, sc->t, 0.0,
                              &gp, NULL, NULL, m);
    SolverOptions opt = solver_default_options();
    SolveResult res;

    CHECK_TRUE(solver_solve(m, 3, &opt, &res) == SOLVER_ERR_TOO_FEW_SATS);

    /* Four copies of the same satellite cannot fix a position. */
    Measurement same[4] = { m[0], m[0], m[0], m[0] };
    CHECK_TRUE(solver_solve(same, 4, &opt, &res) == SOLVER_ERR_SINGULAR);
}

static void test_dop_identities(const Scene *sc)
{
    Vec3 pos[GPS_CONSTELLATION_SIZE];
    for (size_t i = 0; i < sc->n_vis; ++i) {
        pos[i] = sat_position(&sc->vis[i], sc->t);
    }
    Dop d;
    CHECK_TRUE(solver_compute_dop(sc->receiver, pos, sc->n_vis, 1, &d) == SOLVER_OK);
    CHECK_NEAR(d.hdop * d.hdop + d.vdop * d.vdop, d.pdop * d.pdop, 1e-9);
    CHECK_NEAR(d.pdop * d.pdop + d.tdop * d.tdop, d.gdop * d.gdop, 1e-9);
    CHECK_TRUE(d.gdop >= 1.0 && d.gdop < 10.0);        /* sensible for 8+ sats */
}

static void test_noise_statistics(void)
{
    GpsRng rng;
    gps_rng_seed(&rng, 12345);
    const int N = 200000;
    double sum = 0.0, sumsq = 0.0;
    for (int i = 0; i < N; ++i) {
        const double g = gps_rng_gaussian(&rng);
        sum   += g;
        sumsq += g * g;
    }
    CHECK_NEAR(sum / N, 0.0, 0.01);
    CHECK_NEAR(sumsq / N, 1.0, 0.02);                  /* variance ~ 1 */

    /* Same seed, same numbers. */
    GpsRng a, b;
    gps_rng_seed(&a, 7);
    gps_rng_seed(&b, 7);
    CHECK_TRUE(gps_rng_gaussian(&a) == gps_rng_gaussian(&b));
}

int main(void)
{
    test_toy_single_error();
    test_toy_other_cases();
    test_noise_statistics();

    Scene sc;
    if (!scene_init(&sc)) {
        printf("FAIL: no epoch with enough visible satellites\n");
        return EXIT_FAILURE;
    }
    test_noise_free_recovery(&sc);
    test_convergence_from_bad_guess(&sc);
    test_fixed_clock_mode(&sc);
    test_error_handling(&sc);
    test_dop_identities(&sc);

    if (failures != 0) {
        printf("%d check(s) failed\n", failures);
        return EXIT_FAILURE;
    }
    printf("test_solver: all checks passed (%zu satellites visible at t=%.0f s)\n",
           sc.n_vis, sc.t);
    return EXIT_SUCCESS;
}
