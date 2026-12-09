#ifndef SATELLITE_H
#define SATELLITE_H

#include "vector.h"

/* A satellite on a circular orbit, in an Earth-centred inertial frame. */
typedef struct {
    double radius_m;          /* orbit radius from Earth's centre              */
    double inclination_rad;   /* tilt of orbital plane from the equator        */
    double raan_rad;          /* longitude of the ascending node               */
    double phase0_rad;        /* angle along the orbit at t = 0                */
    int    relativity_corrected; /* 1: the factory pre-offset cancels the
                                    relativistic clock rate (as real GPS does) */
} Satellite;

double sat_angular_rate(double radius_m);        /* rad/s, n = sqrt(GM/r^3)   */
double sat_speed(const Satellite *sat);          /* m/s,   v = sqrt(GM/r)     */
double sat_period(const Satellite *sat);         /* s                         */
Vec3   sat_position(const Satellite *sat, double t_s);

#endif /* SATELLITE_H */
