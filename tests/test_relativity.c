/* Unit tests for relativity.c and satellite.c.
 *
 * Hand calculation for r = 26,559.71 km:
 *   v          = sqrt(GM/r)            = 3,874 m/s
 *   SR rate    = -v^2/(2c^2)           = -8.35e-11   -> -7.2  us/day
 *   GR rate    = GM/c^2 (1/R - 1/r)    = +5.28e-10   -> +45.6 us/day
 *   net        =                        +4.45e-10    -> +38.4 us/day
 *   range err  = c * 38.4 us           = 11.5 km per day            */

#include "relativity.h"
#include "satellite.h"
#include "constants.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int failures = 0;

#define CHECK_NEAR(actual, expected, tol)                                   \
    do {                                                                    \
        double a_ = (actual), e_ = (expected);                              \
        if (fabs(a_ - e_) > (tol)) {                                        \
            printf("FAIL %s:%d  %s = %.12g, expected %.12g (tol %g)\n",     \
                   __FILE__, __LINE__, #actual, a_, e_, (double)(tol));     \
            failures++;                                                     \
        }                                                                   \
    } while (0)

static Satellite gps_sat(void)
{
    Satellite s = { GPS_ORBIT_RADIUS_M, 55.0 * DEG2RAD, 0.0, 0.0, 1 };
    return s;
}

static void test_clock_rates(void)
{
    const double r = GPS_ORBIT_RADIUS_M;
    const Satellite s = gps_sat();

    const double sr  = rel_rate_to_us_per_day(rel_velocity_rate(sat_speed(&s)));
    const double gr  = rel_rate_to_us_per_day(rel_gravity_rate(r));
    const double net = rel_rate_to_us_per_day(rel_net_rate(r));

    CHECK_NEAR(sr,  -7.2, 0.1);     /* moving clock runs slow            */
    CHECK_NEAR(gr,  45.7, 0.2);     /* high clock runs fast              */
    CHECK_NEAR(net, 38.5, 0.3);     /* the famous ~38 us/day             */
    CHECK_NEAR(sr + gr, net, 1e-6); /* net really is the sum             */
}

static void test_signs_and_limits(void)
{
    /* A clock sitting on the reference surface has no gravitational shift. */
    CHECK_NEAR(rel_gravity_rate(EARTH_RADIUS_M), 0.0, 1e-25);

    /* Net rate crosses zero at r = 1.5 R_earth (set 1/R - 3/(2r) = 0).
     * Below that radius the velocity effect wins and the clock runs slow. */
    CHECK_NEAR(rel_net_rate(1.5 * EARTH_RADIUS_M), 0.0, 1e-24);
    if (!(rel_net_rate(1.2 * EARTH_RADIUS_M) < 0.0)) {
        printf("FAIL: low orbit should run slow\n");
        failures++;
    }
    if (!(rel_net_rate(GPS_ORBIT_RADIUS_M) > 0.0)) {
        printf("FAIL: GPS orbit should run fast\n");
        failures++;
    }
}

static void test_range_error_growth(void)
{
    const double r   = GPS_ORBIT_RADIUS_M;
    const double day = SECONDS_PER_DAY;

    const double err_day = rel_time_to_range_m(rel_clock_offset_s(r, day));
    CHECK_NEAR(err_day, 11500.0, 200.0);                 /* ~11.5 km/day   */

    /* Linear growth: twice the time, twice the error. */
    CHECK_NEAR(rel_clock_offset_s(r, 2.0 * day),
               2.0 * rel_clock_offset_s(r, day), 1e-15);

    /* 1 ns of clock error is 0.2998 m of range. */
    CHECK_NEAR(rel_time_to_range_m(1e-9), 0.299792458, 1e-12);
}

static void test_orbit(void)
{
    const Satellite s = gps_sat();

    CHECK_NEAR(sat_speed(&s), 3874.0, 5.0);
    CHECK_NEAR(sat_period(&s), 43080.0, 30.0);           /* half a sidereal day */

    /* The radius never changes on a circular orbit. */
    for (int i = 0; i < 10; ++i) {
        const Vec3 p = sat_position(&s, 1234.5 * i);
        CHECK_NEAR(vec3_norm(p), GPS_ORBIT_RADIUS_M, 1e-3);
    }

    
    const Vec3 p0 = sat_position(&s, 0.0);
    const Vec3 p1 = sat_position(&s, sat_period(&s));
    CHECK_NEAR(vec3_distance(p0, p1), 0.0, 0.1);

    
    const Vec3 top = sat_position(&s, sat_period(&s) / 4.0);
    CHECK_NEAR(top.z, GPS_ORBIT_RADIUS_M * sin(55.0 * DEG2RAD), 1e-2);
}

int main(void)
{
    test_clock_rates();
    test_signs_and_limits();
    test_range_error_growth();
    test_orbit();

    if (failures != 0) {
        printf("%d check(s) failed\n", failures);
        return EXIT_FAILURE;
    }
    printf("test_relativity: all checks passed\n");
    return EXIT_SUCCESS;
}
