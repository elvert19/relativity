#ifndef SOLVER_H
#define SOLVER_H

#include <stddef.h>

#include "gps.h"
#include "vector.h"

#define SOLVER_MAX_SATS 32

typedef enum {
    SOLVER_OK = 0,
    SOLVER_ERR_TOO_FEW_SATS,
    SOLVER_ERR_TOO_MANY_SATS,
    SOLVER_ERR_SINGULAR,        /* geometry cannot determine the unknowns     */
    SOLVER_ERR_NO_CONVERGENCE
} SolverStatus;

/* Dilution of precision: how much geometry magnifies range errors. */
typedef struct {
    double gdop, pdop, hdop, vdop, tdop;
} Dop;

typedef struct {
    size_t max_iterations;
    double tolerance_m;          /* stop when the update is smaller than this  */
    int    estimate_clock;       /* 1: solve for x, y, z, c*b   0: x, y, z only */
    double fixed_clock_bias_m;   /* used when estimate_clock == 0              */
    Vec3   initial_position;
    double initial_clock_bias_m;
} SolverOptions;

typedef struct {
    Vec3   position;
    double clock_bias_m;         /* c * receiver clock bias                    */
    size_t iterations;
    double last_step_m;
    Dop    dop;
} SolveResult;

const char   *solver_status_string(SolverStatus status);
SolverOptions solver_default_options(void);

/* Row-major n x k matrix G. Row i = [-ux, -uy, -uz, 1] (k=4), where u is the
 * unit vector from the receiver to satellite i; k=3 drops the last column. */
SolverStatus solver_build_geometry(Vec3 receiver, const Vec3 *sat_pos,
                                   size_t n, size_t k, double *G);

/* Least squares: delta = (G^T G)^-1 G^T drho. k must be 1..4. */
SolverStatus solver_normal_solve(const double *G, size_t n, size_t k,
                                 const double *drho, double *delta);

SolverStatus solver_compute_dop(Vec3 receiver, const Vec3 *sat_pos, size_t n,
                                int with_clock, Dop *out);

/* Gauss-Newton position solution. `out` is filled even on NO_CONVERGENCE. */
SolverStatus solver_solve(const Measurement *meas, size_t n,
                          const SolverOptions *opt, SolveResult *out);

#endif /* SOLVER_H */
