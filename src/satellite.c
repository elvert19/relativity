#include "satellite.h"

#include <math.h>

#include "constants.h"

/* Kepler's third law for a circular orbit: n^2 r^3 = GM. */
double sat_angular_rate(double radius_m)
{
    return sqrt(GM_EARTH / (radius_m * radius_m * radius_m));
}

/* Circular orbit: gravity supplies the centripetal force, v^2 / r = GM / r^2. */
double sat_speed(const Satellite *sat)
{
    return sqrt(GM_EARTH / sat->radius_m);
}

double sat_period(const Satellite *sat)
{
    return 2.0 * PI / sat_angular_rate(sat->radius_m);
}

Vec3 sat_position(const Satellite *sat, double t_s)
{
    /* 1. Position inside the orbital plane. */
    const double u  = sat->phase0_rad + sat_angular_rate(sat->radius_m) * t_s;
    const double xp = sat->radius_m * cos(u);
    const double yp = sat->radius_m * sin(u);

    /* 2. Tilt the plane by the inclination (rotation about x). */
    const double ci = cos(sat->inclination_rad);
    const double si = sin(sat->inclination_rad);
    const double x1 = xp;
    const double y1 = yp * ci;
    const double z1 = yp * si;

    /* 3. Rotate the plane by RAAN (rotation about z). */
    const double co = cos(sat->raan_rad);
    const double so = sin(sat->raan_rad);
    return vec3_make(x1 * co - y1 * so,
                     x1 * so + y1 * co,
                     z1);
}
