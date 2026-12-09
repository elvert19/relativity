#include "gps.h"

#include <math.h>

#include "constants.h"
#include "relativity.h"

/* ------------------------------------------------------------------ RNG -- */

static uint64_t splitmix64(GpsRng *rng)
{
    uint64_t z = (rng->state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

void gps_rng_seed(GpsRng *rng, uint64_t seed)
{
    rng->state     = seed;
    rng->has_spare = 0;
    rng->spare     = 0.0;
}

double gps_rng_uniform(GpsRng *rng)
{
    /* Top 53 bits fill a double's mantissa; +0.5 keeps the result off 0 and 1
     * so log() below is always safe. */
    return ((double)(splitmix64(rng) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

/* Box-Muller makes two independent normals from two uniforms; keep the spare. */
double gps_rng_gaussian(GpsRng *rng)
{
    if (rng->has_spare) {
        rng->has_spare = 0;
        return rng->spare;
    }
    const double u1 = gps_rng_uniform(rng);
    const double u2 = gps_rng_uniform(rng);
    const double r  = sqrt(-2.0 * log(u1));
    const double th = 2.0 * PI * u2;
    rng->spare     = r * sin(th);
    rng->has_spare = 1;
    return r * cos(th);
}

/* ------------------------------------------------------------- Geometry -- */

Vec3 gps_geodetic_to_ecef(double lat_rad, double lon_rad, double height_m)
{
    const double a  = 6378137.0;                 /* WGS84 semi-major axis    */
    const double f  = 1.0 / 298.257223563;       /* WGS84 flattening         */
    const double e2 = f * (2.0 - f);
    const double sl = sin(lat_rad);
    const double n  = a / sqrt(1.0 - e2 * sl * sl);

    return vec3_make((n + height_m) * cos(lat_rad) * cos(lon_rad),
                     (n + height_m) * cos(lat_rad) * sin(lon_rad),
                     (n * (1.0 - e2) + height_m) * sl);
}

void gps_make_constellation(Satellite out[GPS_CONSTELLATION_SIZE])
{
    const int planes = 6;
    const int slots  = 4;
    for (int p = 0; p < planes; ++p) {
        for (int s = 0; s < slots; ++s) {
            Satellite *sat = &out[p * slots + s];
            sat->radius_m             = GPS_ORBIT_RADIUS_M;
            sat->inclination_rad      = 55.0 * DEG2RAD;
            sat->raan_rad             = 60.0 * DEG2RAD * p;
            sat->phase0_rad           = (90.0 * s + 15.0 * p) * DEG2RAD;
            sat->relativity_corrected = 1;
        }
    }
}

size_t gps_select_visible(Vec3 receiver, const Satellite *sats, size_t n,
                          double t_s, double mask_rad, size_t *out_idx)
{
    const Vec3   up       = vec3_normalize(receiver);   /* local "up" direction */
    const double sin_mask = sin(mask_rad);
    size_t count = 0;

    for (size_t i = 0; i < n; ++i) {
        const Vec3 los = vec3_normalize(vec3_sub(sat_position(&sats[i], t_s), receiver));
        if (vec3_dot(up, los) >= sin_mask) {            /* sin(elevation) */
            out_idx[count++] = i;
        }
    }
    return count;
}

double gps_find_epoch(Vec3 receiver, const Satellite *sats, size_t n,
                      double mask_rad, size_t min_visible,
                      double t_max_s, double step_s)
{
    size_t idx[GPS_CONSTELLATION_SIZE];
    if (n > GPS_CONSTELLATION_SIZE) {
        return -1.0;
    }
    for (double t = 0.0; t <= t_max_s; t += step_s) {
        if (gps_select_visible(receiver, sats, n, t, mask_rad, idx) >= min_visible) {
            return t;
        }
    }
    return -1.0;
}

/* ---------------------------------------------------------- Measurements -- */

void gps_simulate_pseudoranges(Vec3 receiver, const Satellite *sats, size_t n,
                               double t_geom_s, double t_clock_s,
                               const GpsParams *params,
                               const double *extra_sat_clock_error_s,
                               GpsRng *rng, Measurement *out)
{
    const double rx_bias_s = params->rx_bias0_s + params->rx_drift_s_per_s * t_clock_s;

    for (size_t i = 0; i < n; ++i) {
        const Vec3   sat_pos = sat_position(&sats[i], t_geom_s);
        const double range   = vec3_distance(sat_pos, receiver);

        double sat_clock_error_s = 0.0;
        if (!sats[i].relativity_corrected) {
            sat_clock_error_s += rel_clock_offset_s(sats[i].radius_m, t_clock_s);
        }
        if (extra_sat_clock_error_s != NULL) {
            sat_clock_error_s += extra_sat_clock_error_s[i];
        }

        double noise = 0.0;
        if (params->noise_sigma_m > 0.0 && rng != NULL) {
            noise = params->noise_sigma_m * gps_rng_gaussian(rng);
        }

        out[i].sat_pos       = sat_pos;
        out[i].pseudorange_m = range
                             + SPEED_OF_LIGHT * rx_bias_s
                             - SPEED_OF_LIGHT * sat_clock_error_s
                             + noise;
    }
}
