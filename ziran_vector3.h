#ifndef ZIRAN_VECTOR3_H
#define ZIRAN_VECTOR3_H
#include <math.h>

/* Portable value vectors, shared by scene and compatibility adapters. */
typedef struct {
  double x, y, z;
} ZxMathVec3;

static inline ZxMathVec3 zx_vec3(double x, double y, double z) {
  return (ZxMathVec3){x, y, z};
}

static inline ZxMathVec3 zx_vec3_add(ZxMathVec3 a, ZxMathVec3 b) {
  return zx_vec3(a.x + b.x, a.y + b.y, a.z + b.z);
}

static inline ZxMathVec3 zx_vec3_sub(ZxMathVec3 a, ZxMathVec3 b) {
  return zx_vec3(a.x - b.x, a.y - b.y, a.z - b.z);
}

static inline ZxMathVec3 zx_vec3_scale(ZxMathVec3 a, double t) {
  return zx_vec3(a.x * t, a.y * t, a.z * t);
}

static inline double zx_vec3_dot(ZxMathVec3 a, ZxMathVec3 b) {
  return a.x * b.x + a.y * b.y + a.z * b.z;
}

static inline double zx_vec3_length(ZxMathVec3 a) {
  return sqrt(zx_vec3_dot(a, a));
}

static inline ZxMathVec3 zx_vec3_unit(ZxMathVec3 a) {
  double length = zx_vec3_length(a);
  return length ? zx_vec3_scale(a, 1 / length) : a;
}

static inline ZxMathVec3 zx_vec3_cross(ZxMathVec3 a, ZxMathVec3 b) {
  return zx_vec3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}
#endif
