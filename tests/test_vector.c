/* Unit tests for vector.c.
 * Every expected value below was worked out by hand first. */

#include "vector.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int failures = 0;

/* Compare doubles with a tolerance, never with ==. */
#define CHECK_NEAR(actual, expected, tol)                                   \
    do {                                                                    \
        double a_ = (actual), e_ = (expected);                              \
        if (fabs(a_ - e_) > (tol)) {                                        \
            printf("FAIL %s:%d  %s = %.12g, expected %.12g\n",              \
                   __FILE__, __LINE__, #actual, a_, e_);                    \
            failures++;                                                     \
        }                                                                   \
    } while (0)

static void test_add_sub_scale(void)
{
    Vec3 a = vec3_make(1, 2, 3);
    Vec3 b = vec3_make(4, 5, 6);

    Vec3 s = vec3_add(a, b);          /* (5, 7, 9)   */
    CHECK_NEAR(s.x, 5, 1e-12);
    CHECK_NEAR(s.y, 7, 1e-12);
    CHECK_NEAR(s.z, 9, 1e-12);

    Vec3 d = vec3_sub(b, a);          /* (3, 3, 3)   */
    CHECK_NEAR(d.x, 3, 1e-12);
    CHECK_NEAR(d.y, 3, 1e-12);
    CHECK_NEAR(d.z, 3, 1e-12);

    Vec3 k = vec3_scale(a, -2.0);     /* (-2, -4, -6) */
    CHECK_NEAR(k.x, -2, 1e-12);
    CHECK_NEAR(k.y, -4, 1e-12);
    CHECK_NEAR(k.z, -6, 1e-12);
}

static void test_dot_cross(void)
{
    Vec3 a = vec3_make(1, 2, 3);
    Vec3 b = vec3_make(4, 5, 6);

    CHECK_NEAR(vec3_dot(a, b), 32, 1e-12);       /* 4 + 10 + 18 */

    Vec3 c = vec3_cross(a, b);                   /* (-3, 6, -3) */
    CHECK_NEAR(c.x, -3, 1e-12);
    CHECK_NEAR(c.y,  6, 1e-12);
    CHECK_NEAR(c.z, -3, 1e-12);

    /* A cross product is perpendicular to both inputs. */
    CHECK_NEAR(vec3_dot(c, a), 0, 1e-12);
    CHECK_NEAR(vec3_dot(c, b), 0, 1e-12);
}

static void test_norm_distance(void)
{
    CHECK_NEAR(vec3_norm(vec3_make(3, 4, 12)), 13, 1e-12);   /* 9+16+144=169 */
    CHECK_NEAR(vec3_distance(vec3_make(1, 1, 1), vec3_make(4, 5, 13)),
               13, 1e-12);                                   /* (3,4,12) */
}

static void test_normalize(void)
{
    Vec3 u = vec3_normalize(vec3_make(0, 3, 4));             /* (0, .6, .8) */
    CHECK_NEAR(u.x, 0.0, 1e-12);
    CHECK_NEAR(u.y, 0.6, 1e-12);
    CHECK_NEAR(u.z, 0.8, 1e-12);
    CHECK_NEAR(vec3_norm(u), 1.0, 1e-12);

    /* Edge case: zero vector must not produce NaN. */
    Vec3 z = vec3_normalize(vec3_make(0, 0, 0));
    CHECK_NEAR(z.x, 0.0, 0.0);
    CHECK_NEAR(z.y, 0.0, 0.0);
    CHECK_NEAR(z.z, 0.0, 0.0);
}

int main(void)
{
    test_add_sub_scale();
    test_dot_cross();
    test_norm_distance();
    test_normalize();

    if (failures != 0) {
        printf("%d check(s) failed\n", failures);
        return EXIT_FAILURE;
    }
    printf("test_vector: all checks passed\n");
    return EXIT_SUCCESS;
}
