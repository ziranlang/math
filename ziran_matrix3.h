#ifndef ZIRAN_MATRIX3_H
#define ZIRAN_MATRIX3_H

/* Single-precision transforms of column vectors. Passing operands by value
 * permits in-place composition. A failed inverse leaves the output intact. */
typedef struct {
  float a, b, x, c, d, y;
} ZxAffine2f;

static inline ZxAffine2f zx_affine2f_product(ZxAffine2f l, ZxAffine2f r) {
  return (ZxAffine2f){l.a * r.a + l.b * r.c,       l.a * r.b + l.b * r.d,
                      l.a * r.x + l.b * r.y + l.x, l.c * r.a + l.d * r.c,
                      l.c * r.b + l.d * r.d,       l.c * r.x + l.d * r.y + l.y};
}

static inline float zx_affine2f_det(ZxAffine2f m) {
  return m.a * m.d - m.b * m.c;
}

static inline int zx_affine2f_inverse(ZxAffine2f m, ZxAffine2f *out) {
  float det = zx_affine2f_det(m);
  if (det == 0) {
    return 0;
  }
  float inv = 1.0f / det;
  *out = (ZxAffine2f){m.d * inv,  -m.b * inv, (m.b * m.y - m.d * m.x) * inv,
                      -m.c * inv, m.a * inv,  (m.c * m.x - m.a * m.y) * inv};
  return 1;
}

typedef struct {
  float v[9]; /* column-major */
} ZxMat3f;

static inline ZxMat3f zx_mat3f_from_affine(ZxAffine2f m) {
  return (ZxMat3f){{m.a, m.c, 0, m.b, m.d, 0, m.x, m.y, 1}};
}

static inline ZxAffine2f zx_mat3f_to_affine(ZxMat3f m) {
  return (ZxAffine2f){m.v[0], m.v[3], m.v[6], m.v[1], m.v[4], m.v[7]};
}

static inline ZxMat3f zx_mat3f_product(ZxMat3f a, ZxMat3f b) {
  ZxMat3f out;
  for (int col = 0; col < 9; col += 3) {
    for (int row = 0; row < 3; ++row) {
      out.v[col + row] = a.v[row] * b.v[col] + a.v[row + 3] * b.v[col + 1] +
                         a.v[row + 6] * b.v[col + 2];
    }
  }
  return out;
}

static inline ZxMat3f zx_mat3f_transpose(ZxMat3f m) {
  return (ZxMat3f){
      {m.v[0], m.v[3], m.v[6], m.v[1], m.v[4], m.v[7], m.v[2], m.v[5], m.v[8]}};
}

static inline float zx_mat3f_det(ZxMat3f m) {
  const float *v = m.v;
  return v[0] * v[4] * v[8] + v[3] * v[7] * v[2] + v[6] * v[1] * v[5] -
         v[0] * v[7] * v[5] - v[3] * v[1] * v[8] - v[6] * v[4] * v[2];
}

static inline int zx_mat3f_inverse(ZxMat3f m, ZxMat3f *out) {
  float det = zx_mat3f_det(m);
  if (det == 0) {
    return 0;
  }
  float inv = 1.0f / det;
  const float *v = m.v;
  for (int col = 0; col < 3; ++col) {
    int i = (col + 1) % 3, j = (col + 2) % 3;
    for (int row = 0; row < 3; ++row) {
      int a = 3 * ((row + 1) % 3), b = 3 * ((row + 2) % 3);
      out->v[3 * col + row] = inv * (v[a + i] * v[b + j] - v[a + j] * v[b + i]);
    }
  }
  return 1;
}

/* Axis normalization, if required, belongs to the caller. */
static inline ZxMat3f zx_mat3f_rotation(float x, float y, float z, float c, float s) {
  float k = 1.0f - c;
  return (ZxMat3f){{k * x * x + c, k * x * y + z * s, k * z * x - y * s,
                    k * x * y - z * s, k * y * y + c, k * y * z + x * s,
                    k * z * x + y * s, k * y * z - x * s, k * z * z + c}};
}

static inline float zx_mat3f_component(ZxMat3f m, int row, float x, float y, float z) {
  return x * m.v[row] + y * m.v[row + 3] + z * m.v[row + 6];
}

#endif
