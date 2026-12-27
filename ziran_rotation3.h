#ifndef ZIRAN_ROTATION3_H
#define ZIRAN_ROTATION3_H
#include "ziran_vector3.h"

/* Double precision rotations. Quaternion arrays are ordered x, y, z, w.
 * Products permit either input to alias the destination. */
static inline void zx_quat_product(double *out, const double *a, const double *b) {
  double tmp[4];
  for (int i = 0; i < 3; i++) {
    int j = (i + 1) % 3, k = (i + 2) % 3;
    tmp[i] = a[3] * b[i] + a[i] * b[3] + a[j] * b[k] - a[k] * b[j];
  }
  tmp[3] = a[3] * b[3] - a[0] * b[0] - a[1] * b[1] - a[2] * b[2];
  for (int i = 0; i < 4; i++) {
    out[i] = tmp[i];
  }
}

static inline void zx_quat_axis_angle(double *out, ZxMathVec3 unit, double angle) {
  double sine = sin(angle * 0.5);
  out[0] = unit.x * sine;
  out[1] = unit.y * sine;
  out[2] = unit.z * sine;
  out[3] = cos(angle * 0.5);
}

static inline ZxMathVec3 zx_vec3_rotate(ZxMathVec3 v, const double *unit) {
  ZxMathVec3 axis = zx_vec3(unit[0], unit[1], unit[2]);
  ZxMathVec3 t = zx_vec3_scale(zx_vec3_cross(axis, v), 2);
  return zx_vec3_add(zx_vec3_add(v, zx_vec3_scale(t, unit[3])), zx_vec3_cross(axis, t));
}

/* Extract axis and angle from a column-major orthonormal 3x3 matrix.
 * Callers choose how close to symmetry to treat a rotation as singular. */
static inline void zx_rotation_axis_angle(double *out, const double *m, double symmetry,
                                          double identity) {
  double skew[3] = {m[5] - m[7], m[6] - m[2], m[1] - m[3]};
  double trace = m[0] + m[4] + m[8];
  if (fabs(skew[0]) >= symmetry || fabs(skew[1]) >= symmetry ||
      fabs(skew[2]) >= symmetry) {
    double length = zx_vec3_length(zx_vec3(skew[0], skew[1], skew[2]));
    for (int i = 0; i < 3; i++) {
      out[i] = skew[i] / length;
    }
    out[3] = acos((trace - 1) * 0.5);
    return;
  }
  if (fabs(trace - 3) < identity && fabs(m[1] + m[3]) < identity &&
      fabs(m[2] + m[6]) < identity && fabs(m[5] + m[7]) < identity) {
    out[0] = 1;
    out[1] = out[2] = out[3] = 0;
    return;
  }
  /* At a half turn (M + I) / 2 is the outer product of the axis.
   * Recover the row with the largest diagonal to avoid dividing by zero. */
  int major = m[0] > m[4] && m[0] > m[8] ? 0 : m[4] > m[8] ? 1 : 2;
  double component = sqrt((m[4 * major] + 1) * 0.5);
  for (int i = 0; i < 3; i++) {
    out[i] = i == major ? component
                        : (m[3 * major + i] + m[3 * i + major]) * 0.25 / component;
  }
  out[3] = acos(-1.0);
}

static inline ZxMathVec3 zx_vec3_project(ZxMathVec3 v, ZxMathVec3 axis) {
  double square = zx_vec3_dot(axis, axis);
  return square == 0 ? zx_vec3(0, 0, 0)
                     : zx_vec3_scale(axis, zx_vec3_dot(v, axis) / square);
}

/* Polar angle from +Y, azimuth from +Z toward +X. */
static inline ZxMathVec3 zx_vec3_cylindrical(double radius, double theta, double y) {
  return zx_vec3(radius * sin(theta), y, radius * cos(theta));
}

static inline ZxMathVec3 zx_vec3_spherical(double radius, double phi, double theta) {
  return zx_vec3_cylindrical(radius * sin(phi), theta, radius * cos(phi));
}
#endif
