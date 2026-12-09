#ifndef RELATIVITY_H
#define RELATIVITY_H

/* Relativistic clock rates for a satellite clock compared with a clock on the
 * ground. All "rates" are fractional: (satellite tick rate)/(ground tick rate) - 1.
 * Positive means the satellite clock runs FAST.
 *
 * Weak-field, circular-orbit approximation; Earth's rotation, oblateness and
 * orbital eccentricity are ignored (documented in the README). */

/* Special relativity: a moving clock runs slow.  rate = -v^2 / (2 c^2). */
double rel_velocity_rate(double speed_ms);

/* General relativity: a clock higher in the gravity well runs fast.
 * rate = (GM / c^2) * (1/R_earth - 1/r). */
double rel_gravity_rate(double orbit_radius_m);

/* Sum of the two effects for a circular orbit, where v^2 = GM/r:
 * rate = (GM / c^2) * (1/R_earth - 3/(2 r)). */
double rel_net_rate(double orbit_radius_m);

/* Convert a fractional rate into microseconds gained per day. */
double rel_rate_to_us_per_day(double rate);

/* Time the satellite clock has gained after t seconds without correction. */
double rel_clock_offset_s(double orbit_radius_m, double t_s);

/* A clock error of dt seconds is a ranging error of c * dt metres. */
double rel_time_to_range_m(double dt_s);

#endif /* RELATIVITY_H */
