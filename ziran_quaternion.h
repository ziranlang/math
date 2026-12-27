#ifndef ZIRAN_QUATERNION_H
#define ZIRAN_QUATERNION_H

#include "ziran_matrix3.h"

/* Hamilton quaternions with the scalar component last. */
typedef struct {
  float x, y, z, w;
} ZxQuatf;

static inline float zx_quatf_dot(ZxQuatf a, ZxQuatf b) {
  return a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w;
}

static inline ZxQuatf zx_quatf_conjugate(ZxQuatf q) {
  return (ZxQuatf){-q.x, -q.y, -q.z, q.w};
}

static inline ZxQuatf zx_quatf_product(ZxQuatf a, ZxQuatf b) {
  return (ZxQuatf){a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
                   a.w * b.y + a.y * b.w + a.z * b.x - a.x * b.z,
                   a.w * b.z + a.z * b.w + a.x * b.y - a.y * b.x,
                   a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z};
}

/* For non-unit q this includes a scale by the squared norm. */
static inline ZxQuatf zx_quatf_transform(ZxQuatf q, float x, float y, float z) {
  ZxQuatf v = {x, y, z, 0};
  return zx_quatf_product(q, zx_quatf_product(v, zx_quatf_conjugate(q)));
}

static inline ZxMat3f zx_quatf_matrix(ZxQuatf q) {
  float xx = q.x * q.x, xy = q.x * q.y, xz = q.x * q.z;
  float yy = q.y * q.y, yz = q.y * q.z, zz = q.z * q.z;
  float wx = q.w * q.x, wy = q.w * q.y, wz = q.w * q.z;
  return (ZxMat3f){{1 - 2 * (yy + zz), 2 * (xy + wz), 2 * (xz - wy),
                    2 * (xy - wz), 1 - 2 * (xx + zz), 2 * (yz + wx),
                    2 * (xz + wy), 2 * (yz - wx), 1 - 2 * (xx + yy)}};
}

#endif
