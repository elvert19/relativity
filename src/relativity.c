#include "relativity.h"

#include "constants.h"

double rel_velocity_rate(double speed_ms)
{
    return -(speed_ms * speed_ms) / (2.0 * SPEED_OF_LIGHT * SPEED_OF_LIGHT);
}

double rel_gravity_rate(double orbit_radius_m)
{
    const double gm_over_c2 = GM_EARTH / (SPEED_OF_LIGHT * SPEED_OF_LIGHT);
    return gm_over_c2 * (1.0 / EARTH_RADIUS_M - 1.0 / orbit_radius_m);
}

double rel_net_rate(double orbit_radius_m)
{
    const double gm_over_c2 = GM_EARTH / (SPEED_OF_LIGHT * SPEED_OF_LIGHT);
    return gm_over_c2 * (1.0 / EARTH_RADIUS_M - 1.5 / orbit_radius_m);
}

double rel_rate_to_us_per_day(double rate)
{
    return rate * SECONDS_PER_DAY * 1.0e6;
}

double rel_clock_offset_s(double orbit_radius_m, double t_s)
{
    return rel_net_rate(orbit_radius_m) * t_s;
}

double rel_time_to_range_m(double dt_s)
{
    return SPEED_OF_LIGHT * dt_s;
}
