#ifndef VECTOR_H
#define VECTOR_H

/* 3D vector in metres (ECEF frame unless stated otherwise).
 * Passed and returned by value: it is only 24 bytes, so this is simple
 * and avoids aliasing and ownership questions. */
typedef struct {
    double x;
    double y;
    double z;
} Vec3;

Vec3   vec3_make(double x, double y, double z);
Vec3   vec3_add(Vec3 a, Vec3 b);
Vec3   vec3_sub(Vec3 a, Vec3 b);
Vec3   vec3_scale(Vec3 v, double s);
double vec3_dot(Vec3 a, Vec3 b);
Vec3   vec3_cross(Vec3 a, Vec3 b);
double vec3_norm(Vec3 v);

/* Unit vector in the direction of v.
 * If v has zero length, returns the zero vector instead of dividing by 0. */
Vec3   vec3_normalize(Vec3 v);

/* Euclidean distance |a - b|. This is the geometric range R in
 * rho = R + c*dt_receiver - c*dt_satellite. */
double vec3_distance(Vec3 a, Vec3 b);

#endif /* VECTOR_H */
