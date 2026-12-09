/* Experiment driver: runs the five Day 5-6 experiments and writes
 * results/positioning_results.csv.
 *
 *   1. relativity   uncorrected satellite clocks vs time since sync
 *   2. drift        receiver clock drift: estimate the clock vs ignore it
 *   3. noise        Monte Carlo over measurement noise vs sigma * DOP
 *   4. timing       satellite timing error: simulation vs linear prediction
 *   5. geometry     best / worst / all satellite subsets
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "constants.h"
#include "gps.h"
#include "relativity.h"
#include "satellite.h"
#include "solver.h"
#include "vector.h"

#define CSV_PATH "results/positioning_results.csv"
#define MAX_SATS GPS_CONSTELLATION_SIZE

typedef struct {
    Vec3      receiver;
    Satellite all[MAX_SATS];
    double    t_geom;               /* epoch chosen so enough satellites are up */
    size_t    n_vis;
    Satellite vis[MAX_SATS];        /* visible satellites                       */
    Vec3      vis_pos[MAX_SATS];    /* their positions at t_geom                */
} Scenario;

static int scenario_init(Scenario *sc)
{
    const double mask = 10.0 * DEG2RAD;
    size_t idx[MAX_SATS];

    /* Nairobi: -1.2864 deg, 36.8172 deg, 1700 m. */
    sc->receiver = gps_geodetic_to_ecef(-1.2864 * DEG2RAD, 36.8172 * DEG2RAD, 1700.0);
    gps_make_constellation(sc->all);

    sc->t_geom = gps_find_epoch(sc->receiver, sc->all, MAX_SATS, mask, 8, 12.0 * 3600.0, 300.0);
    if (sc->t_geom < 0.0) {
        return 0;
    }
    sc->n_vis = gps_select_visible(sc->receiver, sc->all, MAX_SATS, sc->t_geom, mask, idx);
    for (size_t i = 0; i < sc->n_vis; ++i) {
        sc->vis[i]     = sc->all[idx[i]];
        sc->vis_pos[i] = sat_position(&sc->vis[i], sc->t_geom);
    }
    return 1;
}

/* -------------------------------------------------------------- metrics -- */

typedef struct {
    double pos3d, horiz, vert, clock;
} ErrorMetrics;

static ErrorMetrics nan_metrics(void)
{
    ErrorMetrics e = { NAN, NAN, NAN, NAN };
    return e;
}

static ErrorMetrics compute_errors(Vec3 truth, double true_bias_m, const SolveResult *r)
{
    const Vec3   err  = vec3_sub(r->position, truth);
    const Vec3   up   = vec3_normalize(truth);
    const double vert = vec3_dot(err, up);
    const double tot  = vec3_norm(err);

    ErrorMetrics e;
    e.pos3d = tot;
    e.vert  = vert;
    e.horiz = sqrt(fmax(tot * tot - vert * vert, 0.0));
    e.clock = r->clock_bias_m - true_bias_m;
    return e;
}

/* Linearised prediction: error state = (G^T G)^-1 G^T drho at the true position. */
static double predict_position_error(Vec3 receiver, const Vec3 *sat_pos, size_t n,
                                     const double *drho, double *clock_out)
{
    double G[MAX_SATS * 4];
    double delta[4] = {0};
    if (solver_build_geometry(receiver, sat_pos, n, 4, G) != SOLVER_OK ||
        solver_normal_solve(G, n, 4, drho, delta) != SOLVER_OK) {
        return NAN;
    }
    if (clock_out != NULL) {
        *clock_out = delta[3];
    }
    return sqrt(delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]);
}

/* ------------------------------------------------------------------ CSV -- */

static void csv_num(FILE *f, double v)
{
    if (isnan(v)) {
        fputs(",", f);                       /* empty cell */
    } else {
        fprintf(f, ",%.6f", v);
    }
}

static void csv_row(FILE *f, const char *experiment, const char *name, double x,
                    ErrorMetrics e, double predicted, const Dop *dop, size_t n)
{
    fprintf(f, "%s,%s", experiment, name);
    csv_num(f, x);
    csv_num(f, e.pos3d);
    csv_num(f, e.horiz);
    csv_num(f, e.vert);
    csv_num(f, e.clock);
    csv_num(f, predicted);
    csv_num(f, dop ? dop->hdop : NAN);
    csv_num(f, dop ? dop->pdop : NAN);
    fprintf(f, ",%zu\n", n);
}

/* ------------------------------------------------------------ one solve -- */

static SolverStatus run_case(const Scenario *sc, const Satellite *sats, size_t n,
                             double t_clock, const GpsParams *gp,
                             const double *extra, GpsRng *rng,
                             const SolverOptions *opt, SolveResult *res)
{
    Measurement m[MAX_SATS];
    gps_simulate_pseudoranges(sc->receiver, sats, n, sc->t_geom, t_clock,
                              gp, extra, rng, m);
    return solver_solve(m, n, opt, res);
}

static double true_bias_m(const GpsParams *gp, double t_clock)
{
    return SPEED_OF_LIGHT * (gp->rx_bias0_s + gp->rx_drift_s_per_s * t_clock);
}

/* ------------------------------------------------------- 1. relativity -- */

static void exp_relativity(const Scenario *sc, FILE *csv)
{
    printf("\n[1] Relativity: satellite clocks left uncorrected\n");
    printf("    all uncorrected -> common-mode, absorbed by the receiver clock\n");
    printf("    half uncorrected -> differential, leaks into position\n");
    printf("    %6s  %-16s %12s %14s %14s\n", "hours", "case", "pos err (m)",
           "clock err (m)", "predicted (m)");

    const double hours[] = { 0.0, 1.0, 6.0, 12.0, 24.0 };
    const GpsParams gp = { 0.0, 0.0, 0.0 };
    const SolverOptions opt = solver_default_options();

    for (size_t h = 0; h < sizeof hours / sizeof hours[0]; ++h) {
        const double t = hours[h] * 3600.0;

        for (int variant = 0; variant < 2; ++variant) {
            const char *name = variant == 0 ? "all_uncorrected" : "half_uncorrected";
            Satellite sats[MAX_SATS];
            double drho[MAX_SATS];

            for (size_t i = 0; i < sc->n_vis; ++i) {
                sats[i] = sc->vis[i];
                sats[i].relativity_corrected = (variant == 1) ? (int)(i % 2) : 0;
                drho[i] = sats[i].relativity_corrected
                              ? 0.0
                              : -rel_time_to_range_m(rel_clock_offset_s(sats[i].radius_m, t));
            }

            SolveResult res;
            SolverStatus st = run_case(sc, sats, sc->n_vis, t, &gp, NULL, NULL, &opt, &res);
            ErrorMetrics e = (st == SOLVER_OK) ? compute_errors(sc->receiver, 0.0, &res)
                                               : nan_metrics();
            const double pred = predict_position_error(sc->receiver, sc->vis_pos,
                                                       sc->n_vis, drho, NULL);
            printf("    %6.1f  %-16s %12.3f %14.1f %14.3f\n", hours[h], name,
                   e.pos3d, e.clock, pred);
            csv_row(csv, "relativity", name, hours[h], e, pred, &res.dop, sc->n_vis);
        }
    }
}

/* ------------------------------------------------------------ 2. drift -- */

static void exp_drift(const Scenario *sc, FILE *csv)
{
    printf("\n[2] Receiver clock drift (bias0 = 1 us, drift = 100 ns/s)\n");
    printf("    %8s  %-16s %12s %14s\n", "t (s)", "case", "pos err (m)", "clock err (m)");

    const GpsParams gp = { 1.0e-6, 1.0e-7, 0.0 };
    const double times[] = { 0.0, 10.0, 30.0, 60.0, 120.0, 300.0 };

    for (size_t k = 0; k < sizeof times / sizeof times[0]; ++k) {
        const double t = times[k];
        for (int variant = 0; variant < 2; ++variant) {
            SolverOptions opt = solver_default_options();
            const char *name = "estimate_clock";
            if (variant == 1) {                    /* assume the t=0 bias still holds */
                opt.estimate_clock     = 0;
                opt.fixed_clock_bias_m = SPEED_OF_LIGHT * gp.rx_bias0_s;
                name = "ignore_drift";
            }
            SolveResult res;
            SolverStatus st = run_case(sc, sc->vis, sc->n_vis, t, &gp, NULL, NULL, &opt, &res);
            ErrorMetrics e = (st == SOLVER_OK) ? compute_errors(sc->receiver, true_bias_m(&gp, t), &res)
                                               : nan_metrics();
            if (variant == 1) {
                e.clock = NAN;                     /* clock is not estimated here */
            }
            printf("    %8.0f  %-16s %12.3f %14.3f\n", t, name, e.pos3d, e.clock);
            csv_row(csv, "drift", name, t, e, NAN, &res.dop, sc->n_vis);
        }
    }
}

/* ------------------------------------------------------------- 3. noise -- */

static void exp_noise(const Scenario *sc, FILE *csv)
{
    printf("\n[3] Measurement noise: Monte Carlo, 2000 trials per sigma\n");

    Dop dop;
    solver_compute_dop(sc->receiver, sc->vis_pos, sc->n_vis, 1, &dop);
    printf("    HDOP=%.3f VDOP=%.3f PDOP=%.3f TDOP=%.3f  (%zu satellites)\n",
           dop.hdop, dop.vdop, dop.pdop, dop.tdop, sc->n_vis);
    printf("    %9s %12s %12s %12s %12s\n", "sigma (m)", "RMS 3D (m)",
           "sigma*PDOP", "RMS horiz", "sigma*HDOP");

    const double sigmas[] = { 0.5, 1.0, 2.0, 3.0, 5.0, 10.0 };
    const int trials = 2000;
    GpsRng rng;
    gps_rng_seed(&rng, 42);
    const SolverOptions opt = solver_default_options();

    for (size_t s = 0; s < sizeof sigmas / sizeof sigmas[0]; ++s) {
        const GpsParams gp = { 0.0, 0.0, sigmas[s] };
        double sum3 = 0.0, sumh = 0.0, sumv = 0.0, sumc = 0.0;
        int ok = 0;

        for (int t = 0; t < trials; ++t) {
            SolveResult res;
            if (run_case(sc, sc->vis, sc->n_vis, 0.0, &gp, NULL, &rng, &opt, &res) != SOLVER_OK) {
                continue;
            }
            const ErrorMetrics e = compute_errors(sc->receiver, 0.0, &res);
            sum3 += e.pos3d * e.pos3d;
            sumh += e.horiz * e.horiz;
            sumv += e.vert * e.vert;
            sumc += e.clock * e.clock;
            ++ok;
        }
        ErrorMetrics rms = nan_metrics();
        if (ok > 0) {
            rms.pos3d = sqrt(sum3 / ok);
            rms.horiz = sqrt(sumh / ok);
            rms.vert  = sqrt(sumv / ok);
            rms.clock = sqrt(sumc / ok);
        }
        printf("    %9.1f %12.3f %12.3f %12.3f %12.3f\n", sigmas[s], rms.pos3d,
               sigmas[s] * dop.pdop, rms.horiz, sigmas[s] * dop.hdop);
        csv_row(csv, "noise", "monte_carlo_rms", sigmas[s], rms,
                sigmas[s] * dop.pdop, &dop, sc->n_vis);
    }
}

/* ------------------------------------------------------------ 4. timing -- */

static void exp_timing(const Scenario *sc, FILE *csv)
{
    printf("\n[4] Satellite timing error: simulation vs linear prediction\n");
    printf("    %8s  %-12s %12s %14s %12s\n", "err (ns)", "case", "pos err (m)",
           "predicted (m)", "clock (m)");

    const double ns[] = { 0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0 };
    const GpsParams gp = { 0.0, 0.0, 0.0 };
    const SolverOptions opt = solver_default_options();

    for (size_t k = 0; k < sizeof ns / sizeof ns[0]; ++k) {
        for (int variant = 0; variant < 2; ++variant) {
            const char *name = variant == 0 ? "single_sat" : "common_mode";
            double extra[MAX_SATS], drho[MAX_SATS];
            for (size_t i = 0; i < sc->n_vis; ++i) {
                extra[i] = (variant == 1 || i == 0) ? ns[k] * 1.0e-9 : 0.0;
                drho[i]  = -rel_time_to_range_m(extra[i]);   /* rho has -c*dts */
            }
            SolveResult res;
            SolverStatus st = run_case(sc, sc->vis, sc->n_vis, 0.0, &gp, extra, NULL, &opt, &res);
            ErrorMetrics e = (st == SOLVER_OK) ? compute_errors(sc->receiver, 0.0, &res)
                                               : nan_metrics();
            double pred_clock = NAN;
            const double pred = predict_position_error(sc->receiver, sc->vis_pos,
                                                       sc->n_vis, drho, &pred_clock);
            printf("    %8.0f  %-12s %12.4f %14.4f %12.4f\n", ns[k], name,
                   e.pos3d, pred, e.clock);
            csv_row(csv, "timing", name, ns[k], e, pred, &res.dop, sc->n_vis);
        }
    }
}

/* ----------------------------------------------------------- 5. geometry -- */

typedef struct {
    size_t idx[4];
    double gdop;
} Subset;

static void exp_geometry(const Scenario *sc, FILE *csv)
{
    printf("\n[5] Satellite geometry: same 10 ns error on the first satellite\n");

    Subset best  = { {0, 0, 0, 0}, INFINITY };
    Subset worst = { {0, 0, 0, 0}, -1.0 };
    const size_t n = sc->n_vis;

    for (size_t a = 0; a + 3 < n; ++a)
    for (size_t b = a + 1; b + 2 < n; ++b)
    for (size_t c = b + 1; c + 1 < n; ++c)
    for (size_t d = c + 1; d < n; ++d) {
        const Vec3 p[4] = { sc->vis_pos[a], sc->vis_pos[b], sc->vis_pos[c], sc->vis_pos[d] };
        Dop dop;
        if (solver_compute_dop(sc->receiver, p, 4, 1, &dop) != SOLVER_OK) {
            continue;                              /* singular: skip */
        }
        if (dop.gdop < best.gdop)  { best  = (Subset){ {a, b, c, d}, dop.gdop }; }
        if (dop.gdop > worst.gdop) { worst = (Subset){ {a, b, c, d}, dop.gdop }; }
    }

    printf("    %-10s %5s %8s %8s %12s %14s\n", "config", "sats", "GDOP", "HDOP",
           "pos err (m)", "predicted (m)");

    const GpsParams gp = { 0.0, 0.0, 0.0 };

    /* Near-coplanar subsets are too ill-conditioned to solve from the Earth's
     * centre, so start from a rough "last known position" 70 km away, as a
     * real receiver would. */
    SolverOptions opt = solver_default_options();
    opt.initial_position = vec3_add(sc->receiver, vec3_make(5.0e4, 5.0e4, 0.0));

    for (int cfg = 0; cfg < 3; ++cfg) {
        const char *name = cfg == 0 ? "best_4" : cfg == 1 ? "worst_4" : "all_visible";
        Satellite sats[MAX_SATS];
        Vec3 pos[MAX_SATS];
        size_t m = 0;

        if (cfg == 2) {
            for (size_t i = 0; i < n; ++i) { sats[m] = sc->vis[i]; pos[m++] = sc->vis_pos[i]; }
        } else {
            const Subset *s = (cfg == 0) ? &best : &worst;
            for (size_t i = 0; i < 4; ++i) { sats[m] = sc->vis[s->idx[i]]; pos[m++] = sc->vis_pos[s->idx[i]]; }
        }

        double extra[MAX_SATS] = {0}, drho[MAX_SATS] = {0};
        extra[0] = 10.0e-9;
        drho[0]  = -rel_time_to_range_m(extra[0]);

        SolveResult res;
        SolverStatus st = run_case(sc, sats, m, 0.0, &gp, extra, NULL, &opt, &res);
        ErrorMetrics e = (st == SOLVER_OK) ? compute_errors(sc->receiver, 0.0, &res)
                                           : nan_metrics();
        const double pred = predict_position_error(sc->receiver, pos, m, drho, NULL);
        printf("    %-10s %5zu %8.2f %8.2f %12.3f %14.3f\n", name, m,
               res.dop.gdop, res.dop.hdop, e.pos3d, pred);
        csv_row(csv, "geometry", name, (double)m, e, pred, &res.dop, m);
    }
}

/* ----------------------------------------------------------------- main -- */

int main(void)
{
    Scenario sc;
    if (!scenario_init(&sc)) {
        fprintf(stderr, "error: no epoch with enough visible satellites\n");
        return EXIT_FAILURE;
    }

    FILE *csv = fopen(CSV_PATH, "w");
    if (csv == NULL) {
        perror("cannot open " CSV_PATH " (run from the project root)");
        return EXIT_FAILURE;
    }
    fputs("experiment,case,x,pos_err_m,horiz_err_m,vert_err_m,clock_err_m,"
          "predicted_pos_err_m,hdop,pdop,num_sats\n", csv);

    printf("GPS relativity simulator\n");
    printf("Receiver: Nairobi, epoch t = %.0f s, %zu satellites above 10 deg\n",
           sc.t_geom, sc.n_vis);
    printf("Relativity: velocity %.2f us/day, gravity %+.2f us/day, net %+.2f us/day (%.1f km/day)\n",
           rel_rate_to_us_per_day(rel_velocity_rate(sat_speed(&sc.vis[0]))),
           rel_rate_to_us_per_day(rel_gravity_rate(GPS_ORBIT_RADIUS_M)),
           rel_rate_to_us_per_day(rel_net_rate(GPS_ORBIT_RADIUS_M)),
           rel_time_to_range_m(rel_clock_offset_s(GPS_ORBIT_RADIUS_M, SECONDS_PER_DAY)) / 1000.0);

    exp_relativity(&sc, csv);
    exp_drift(&sc, csv);
    exp_noise(&sc, csv);
    exp_timing(&sc, csv);
    exp_geometry(&sc, csv);

    if (fclose(csv) != 0) {
        perror("error writing " CSV_PATH);
        return EXIT_FAILURE;
    }
    printf("\nWrote %s\n", CSV_PATH);
    return EXIT_SUCCESS;
}
