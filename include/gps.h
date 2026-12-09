#ifndef GPS_H
#define GPS_H

#include <stddef.h>
#include <stdint.h>

#include "satellite.h"
#include "vector.h"

#define GPS_CONSTELLATION_SIZE 24

/* What the receiver actually observes for one satellite. */
typedef struct {
    Vec3   sat_pos;        /* broadcast satellite position (m)                */
    double pseudorange_m;  /* c * (receive time - transmit time), in metres   */
} Measurement;

/* Error sources applied when simulating measurements. */
typedef struct {
    double rx_bias0_s;      /* receiver clock offset at t_clock = 0 (s)       */
    double rx_drift_s_per_s;/* receiver clock drift rate (s/s)                */
    double noise_sigma_m;   /* std-dev of Gaussian noise per pseudorange (m)  */
} GpsParams;

/* ---- Random numbers: SplitMix64 + Box-Muller. Seeded, so runs repeat. ---- */
typedef struct {
    uint64_t state;
    int      has_spare;
    double   spare;
} GpsRng;

void   gps_rng_seed(GpsRng *rng, uint64_t seed);
double gps_rng_uniform(GpsRng *rng);   /* uniform in (0, 1), never 0 or 1     */
double gps_rng_gaussian(GpsRng *rng);  /* mean 0, standard deviation 1        */

/* ---- Geometry ---- */
Vec3 gps_geodetic_to_ecef(double lat_rad, double lon_rad, double height_m);

/* Fill out[GPS_CONSTELLATION_SIZE]: 24 satellites, 6 planes x 4 slots, 55 deg. */
void gps_make_constellation(Satellite out[GPS_CONSTELLATION_SIZE]);

/* Indices of satellites above the elevation mask at time t. Returns the count. */
size_t gps_select_visible(Vec3 receiver, const Satellite *sats, size_t n,
                          double t_s, double mask_rad, size_t *out_idx);

/* First time in [0, t_max] (step apart) with at least min_visible satellites
 * in view. Returns a negative number if none is found. */
double gps_find_epoch(Vec3 receiver, const Satellite *sats, size_t n,
                      double mask_rad, size_t min_visible,
                      double t_max_s, double step_s);

/* ---- Measurement model --------------------------------------------------
 *   rho_i = |sat_i - receiver| + c*b(t) - c*dts_i + noise
 *   b(t)    = rx_bias0 + rx_drift * t_clock
 *   dts_i   = (relativity not corrected ? rel offset(t_clock) : 0)
 *             + extra_sat_clock_error_s[i]       (optional, may be NULL)
 * t_geom places the satellites; t_clock is time since the clocks were synced.
 * rng may be NULL only when noise_sigma_m == 0. */
void gps_simulate_pseudoranges(Vec3 receiver, const Satellite *sats, size_t n,
                               double t_geom_s, double t_clock_s,
                               const GpsParams *params,
                               const double *extra_sat_clock_error_s,
                               GpsRng *rng, Measurement *out);

#endif /* GPS_H */
