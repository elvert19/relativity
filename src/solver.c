#include "solver.h"

#include <math.h>

#define MAX_K 4

const char *solver_status_string(SolverStatus status)
{
    switch (status) {
    case SOLVER_OK:                 return "ok";
    case SOLVER_ERR_TOO_FEW_SATS:   return "too few satellites";
    case SOLVER_ERR_TOO_MANY_SATS:  return "too many satellites";
    case SOLVER_ERR_SINGULAR:       return "singular geometry";
    case SOLVER_ERR_NO_CONVERGENCE: return "no convergence";
    }
    return "unknown";
}

SolverOptions solver_default_options(void)
{
    SolverOptions opt;
    opt.max_iterations      = 20;
    opt.tolerance_m         = 1e-6;
    opt.estimate_clock      = 1;
    opt.fixed_clock_bias_m  = 0.0;
    opt.initial_position    = vec3_make(0.0, 0.0, 0.0);   /* Earth's centre */
    opt.initial_clock_bias_m = 0.0;
    return opt;
}

/* Gauss-Jordan inverse with partial pivoting for a k x k matrix (k <= 4). */
static int invert_matrix(double a[MAX_K][MAX_K], size_t k,
                         double inv[MAX_K][MAX_K])
{
    double aug[MAX_K][2 * MAX_K];
    double scale = 0.0;

    for (size_t i = 0; i < k; ++i) {
        for (size_t j = 0; j < k; ++j) {
            aug[i][j]     = a[i][j];
            aug[i][k + j] = (i == j) ? 1.0 : 0.0;
            if (fabs(a[i][j]) > scale) {
                scale = fabs(a[i][j]);
            }
        }
    }

    for (size_t col = 0; col < k; ++col) {
        size_t pivot = col;
        for (size_t r = col + 1; r < k; ++r) {
            if (fabs(aug[r][col]) > fabs(aug[pivot][col])) {
                pivot = r;
            }
        }
        if (fabs(aug[pivot][col]) <= 1e-12 * scale) {
            return 0;                                   /* singular */
        }
        if (pivot != col) {
            for (size_t j = 0; j < 2 * k; ++j) {
                const double tmp = aug[col][j];
                aug[col][j]   = aug[pivot][j];
                aug[pivot][j] = tmp;
            }
        }
        const double p = aug[col][col];
        for (size_t j = 0; j < 2 * k; ++j) {
            aug[col][j] /= p;
        }
        for (size_t r = 0; r < k; ++r) {
            if (r == col) {
                continue;
            }
            const double factor = aug[r][col];
            for (size_t j = 0; j < 2 * k; ++j) {
                aug[r][j] -= factor * aug[col][j];
            }
        }
    }

    for (size_t i = 0; i < k; ++i) {
        for (size_t j = 0; j < k; ++j) {
            inv[i][j] = aug[i][k + j];
        }
    }
    return 1;
}

/* Q = (G^T G)^-1 ; returns 0 if singular. */
static int normal_inverse(const double *G, size_t n, size_t k, double Q[MAX_K][MAX_K])
{
    double N[MAX_K][MAX_K] = {{0}};
    for (size_t i = 0; i < n; ++i) {
        for (size_t a = 0; a < k; ++a) {
            for (size_t b = 0; b < k; ++b) {
                N[a][b] += G[i * k + a] * G[i * k + b];
            }
        }
    }
    return invert_matrix(N, k, Q);
}

SolverStatus solver_build_geometry(Vec3 receiver, const Vec3 *sat_pos,
                                   size_t n, size_t k, double *G)
{
    for (size_t i = 0; i < n; ++i) {
        const Vec3 d = vec3_sub(sat_pos[i], receiver);
        if (vec3_norm(d) == 0.0) {
            return SOLVER_ERR_SINGULAR;
        }
        const Vec3 u = vec3_normalize(d);
        G[i * k + 0] = -u.x;
        G[i * k + 1] = -u.y;
        G[i * k + 2] = -u.z;
        if (k == 4) {
            G[i * k + 3] = 1.0;
        }
    }
    return SOLVER_OK;
}

SolverStatus solver_normal_solve(const double *G, size_t n, size_t k,
                                 const double *drho, double *delta)
{
    if (k == 0 || k > MAX_K) {
        return SOLVER_ERR_SINGULAR;
    }
    if (n < k) {
        return SOLVER_ERR_TOO_FEW_SATS;
    }

    double Q[MAX_K][MAX_K];
    if (!normal_inverse(G, n, k, Q)) {
        return SOLVER_ERR_SINGULAR;
    }

    double b[MAX_K] = {0};                               /* b = G^T drho */
    for (size_t i = 0; i < n; ++i) {
        for (size_t a = 0; a < k; ++a) {
            b[a] += G[i * k + a] * drho[i];
        }
    }
    for (size_t a = 0; a < k; ++a) {
        delta[a] = 0.0;
        for (size_t c = 0; c < k; ++c) {
            delta[a] += Q[a][c] * b[c];
        }
    }
    return SOLVER_OK;
}

SolverStatus solver_compute_dop(Vec3 receiver, const Vec3 *sat_pos, size_t n,
                                int with_clock, Dop *out)
{
    const size_t k = with_clock ? 4u : 3u;
    if (n < k) {
        return SOLVER_ERR_TOO_FEW_SATS;
    }
    if (n > SOLVER_MAX_SATS) {
        return SOLVER_ERR_TOO_MANY_SATS;
    }

    double G[SOLVER_MAX_SATS * MAX_K];
    SolverStatus st = solver_build_geometry(receiver, sat_pos, n, k, G);
    if (st != SOLVER_OK) {
        return st;
    }

    double Q[MAX_K][MAX_K];
    if (!normal_inverse(G, n, k, Q)) {
        return SOLVER_ERR_SINGULAR;
    }

    const double q_pos = Q[0][0] + Q[1][1] + Q[2][2];    /* trace of position block */

    /* Vertical variance is u^T Q u along local up; horizontal is the rest. */
    const Vec3 up = vec3_normalize(receiver);
    const double qu[3] = {
        Q[0][0] * up.x + Q[0][1] * up.y + Q[0][2] * up.z,
        Q[1][0] * up.x + Q[1][1] * up.y + Q[1][2] * up.z,
        Q[2][0] * up.x + Q[2][1] * up.y + Q[2][2] * up.z
    };
    const double q_vert = up.x * qu[0] + up.y * qu[1] + up.z * qu[2];
    const double q_clk  = (k == 4) ? Q[3][3] : 0.0;

    out->pdop = sqrt(q_pos);
    out->vdop = sqrt(fmax(q_vert, 0.0));
    out->hdop = sqrt(fmax(q_pos - q_vert, 0.0));
    out->tdop = sqrt(q_clk);
    out->gdop = sqrt(q_pos + q_clk);
    return SOLVER_OK;
}

SolverStatus solver_solve(const Measurement *meas, size_t n,
                          const SolverOptions *opt, SolveResult *out)
{
    /* Always leave *out in a defined state, even when we return early. */
    out->position     = opt->initial_position;
    out->clock_bias_m = opt->initial_clock_bias_m;
    out->iterations   = 0;
    out->last_step_m  = NAN;
    out->dop.gdop = out->dop.pdop = out->dop.hdop = NAN;
    out->dop.vdop = out->dop.tdop = NAN;

    const size_t k = opt->estimate_clock ? 4u : 3u;
    if (n < k) {
        return SOLVER_ERR_TOO_FEW_SATS;
    }
    if (n > SOLVER_MAX_SATS) {
        return SOLVER_ERR_TOO_MANY_SATS;
    }

    Vec3   sats[SOLVER_MAX_SATS];
    double G[SOLVER_MAX_SATS * MAX_K];
    double drho[SOLVER_MAX_SATS];
    double delta[MAX_K] = {0};

    for (size_t i = 0; i < n; ++i) {
        sats[i] = meas[i].sat_pos;
    }

    Vec3   pos  = opt->initial_position;
    double bias = opt->estimate_clock ? opt->initial_clock_bias_m
                                      : opt->fixed_clock_bias_m;
    double step = INFINITY;
    int    converged = 0;
    size_t it = 0;

    while (it < opt->max_iterations && !converged) {
        ++it;

        SolverStatus st = solver_build_geometry(pos, sats, n, k, G);
        if (st != SOLVER_OK) {
            return st;
        }
        /* Residual = measured - predicted at the current guess. */
        for (size_t i = 0; i < n; ++i) {
            drho[i] = meas[i].pseudorange_m - (vec3_distance(sats[i], pos) + bias);
        }
        st = solver_normal_solve(G, n, k, drho, delta);
        if (st != SOLVER_OK) {
            return st;
        }

        pos = vec3_add(pos, vec3_make(delta[0], delta[1], delta[2]));
        double sumsq = delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2];
        if (k == 4) {
            bias  += delta[3];
            sumsq += delta[3] * delta[3];
        }
        step = sqrt(sumsq);
        converged = (step < opt->tolerance_m);
    }

    out->position     = pos;
    out->clock_bias_m = bias;
    out->iterations   = it;
    out->last_step_m  = step;
    if (solver_compute_dop(pos, sats, n, (int)(k == 4), &out->dop) != SOLVER_OK) {
        out->dop.gdop = out->dop.pdop = out->dop.hdop = NAN;
        out->dop.vdop = out->dop.tdop = NAN;
    }
    return converged ? SOLVER_OK : SOLVER_ERR_NO_CONVERGENCE;
}
