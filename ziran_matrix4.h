#ifndef ZIRAN_MATRIX4_H
#define ZIRAN_MATRIX4_H

typedef struct {
  float v[16]; /* column-major */
} ZxMat4f;

static inline ZxMat4f zx_mat4f_product(ZxMat4f a, ZxMat4f b) {
  ZxMat4f result;
  for (int col = 0; col < 16; col += 4) {
    for (int row = 0; row < 4; ++row) {
      result.v[col + row] = a.v[row] * b.v[col] + a.v[row + 4] * b.v[col + 1] +
                            a.v[row + 8] * b.v[col + 2] + a.v[row + 12] * b.v[col + 3];
    }
  }
  return result;
}

/* Keep each permutation term separate to preserve single-precision
 * rounding. The last column varies slowest, the first varies fastest. */
static inline float zx_mat4f_det(ZxMat4f m) {
  const float *v = m.v;
  float sum = 0;
  for (int d = 0; d < 4; ++d) {
    int a = d == 0, b = 1 + (d <= 1), c = 2 + (d <= 2);
    float last = d % 2 ? -v[12 + d] : v[12 + d];
    sum += v[c] * v[4 + b] * v[8 + a] * last;
    sum -= v[b] * v[4 + c] * v[8 + a] * last;
    sum -= v[c] * v[4 + a] * v[8 + b] * last;
    sum += v[a] * v[4 + c] * v[8 + b] * last;
    sum += v[b] * v[4 + a] * v[8 + c] * last;
    sum -= v[a] * v[4 + b] * v[8 + c] * last;
  }
  return sum;
}

/* Passing the source by value permits in-place inversion. The output is
 * untouched on failure. A cofactor at (col,row) goes into (row,col). */
static inline int zx_mat4f_inverse(ZxMat4f m, ZxMat4f *out) {
  float det = zx_mat4f_det(m);
  if (det == 0) {
    return 0;
  }
  float scale = 1.0f / det;
  const float *v = m.v;
  for (int col = 0; col < 4; ++col) {
    int x = col == 0, y = 1 + (col <= 1), z = 2 + (col <= 2);
    for (int row = 0; row < 4; ++row) {
      int a = 4 * (row == 0), b = 4 * (1 + (row <= 1)), c = 4 * (2 + (row <= 2));
      float d = v[b + x] * v[c + y] * v[a + z], e = v[c + x] * v[b + y] * v[a + z],
            f = v[c + x] * v[a + y] * v[b + z], g = v[a + x] * v[c + y] * v[b + z],
            h = v[b + x] * v[a + y] * v[c + z], i = v[a + x] * v[b + y] * v[c + z];
      /* A negated sum would turn a zero into -0. */
      float minor = (row + col) % 2 ? e - d - f + g + h - i : d - e + f - g - h + i;
      out->v[4 * col + row] = minor * scale;
    }
  }
  return 1;
}
#endif
