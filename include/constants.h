#ifndef CONSTANTS_H
#define CONSTANTS_H

/* Physical constants in SI units, defined once so every module agrees.
 * `static const double` is preferred over #define: it is typed, it shows
 * up in the debugger, and it respects scope. */

static const double PI                 = 3.14159265358979323846;
static const double DEG2RAD            = 3.14159265358979323846 / 180.0;
static const double SPEED_OF_LIGHT     = 299792458.0;        /* m/s, exact        */
static const double GM_EARTH           = 3.986004418e14;     /* m^3/s^2 (WGS84)   */
static const double EARTH_RADIUS_M     = 6378137.0;          /* WGS84 equatorial  */
static const double GPS_ORBIT_RADIUS_M = 26559710.0;         /* semi-major axis   */
static const double SECONDS_PER_DAY    = 86400.0;

#endif /* CONSTANTS_H */
