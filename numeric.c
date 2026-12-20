#include "ziran_math.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

double zx_math_twice(double value) {
  return value * 2;
}

double zx_math_abs(double value) {
  return value < 0 ? -value : value;
}

double zx_math_sign(double value) {
  return (value > 0) - (value < 0);
}

double zx_math_min(double a, double b) {
  return a < b ? a : b;
}

double zx_math_max(double a, double b) {
  return a > b ? a : b;
}

double zx_math_clamp(double value, double low, double high) {
  return value < low ? low : value > high ? high : value;
}

double zx_math_pow(double base, double exponent) {
  if (!isfinite(exponent) || floor(exponent) != exponent) {
    return NAN;
  }
  if (exponent < 0) {
    return 0;
  }
  double result = 1;
  while (exponent > 0) {
    if (fmod(exponent, 2) == 1) {
      result *= base;
    }
    exponent = floor(exponent / 2);
    if (exponent > 0) {
      base *= base;
    }
  }
  return result;
}

double zx_math_gcd(double a, double b) {
  if (!isfinite(a) || !isfinite(b)) {
    return NAN;
  }
  a = zx_math_abs(a);
  b = zx_math_abs(b);
  while (b != 0) {
    double rest = fmod(a, b);
    a = b;
    b = rest;
  }
  return a;
}

double zx_math_lcm(double a, double b) {
  if (!isfinite(a) || !isfinite(b)) {
    return NAN;
  }
  if (a == 0 || b == 0) {
    return 0;
  }
  a = zx_math_abs(a);
  b = zx_math_abs(b);
  return (a / zx_math_gcd(a, b)) * b;
}

double zx_math_isqrt(double value) {
  if (!isfinite(value)) {
    return NAN;
  }
  if (value < 1) {
    return 0;
  }
  double root = floor(sqrt(value));
  /* Division avoids overflow and corrects a rounded-up square root. Above
   * 2^53, adjacent integers are not representable in binary64. */
  if (root <= 9007199254740992.0) {
    if (root > value / root) {
      root--;
    } else if (root + 1 <= value / (root + 1)) {
      root++;
    }
  }
  return root;
}

double zx_math_div_ceil(double a, double b) {
  return b == 0 ? 0 : ceil(a / b);
}

double zx_math_lerp(double a, double b, double t) {
  return a + ((b - a) * t) / 100;
}

double zx_math_half(double value) {
  return value < 0 ? -floor(-value / 2) : floor(value / 2);
}

void zx_math_matrix_identity(double out[16]) {
  for (size_t i = 0; i < 16; i++) {
    out[i] = i % 5 == 0 ? 1 : 0;
  }
}

void zx_math_matrix_multiply(double out[16], const double a[16], const double b[16]) {
  double result[16] = {0};
  for (size_t row = 0; row < 4; row++) {
    for (size_t column = 0; column < 4; column++) {
      for (size_t k = 0; k < 4; k++) {
        result[row * 4 + column] += a[row * 4 + k] * b[k * 4 + column];
      }
    }
  }
  memcpy(out, result, sizeof result);
}

void zx_math_matrix_transform(double out[16], double x, double y, double angle,
                              double sx, double sy, double ox, double oy, double kx,
                              double ky) {
  double c = cos(angle), s = sin(angle);
  zx_math_matrix_identity(out);
  out[0] = c * sx - ky * s * sy;
  out[4] = s * sx + ky * c * sy;
  out[1] = kx * c * sx - s * sy;
  out[5] = kx * s * sx + c * sy;
  out[3] = x - ox * out[0] - oy * out[1];
  out[7] = y - ox * out[4] - oy * out[5];
}

void zx_math_matrix_point(const double matrix[16], double x, double y, double *out_x,
                          double *out_y) {
  *out_x = matrix[0] * x + matrix[1] * y + matrix[3];
  *out_y = matrix[4] * x + matrix[5] * y + matrix[7];
}

int zx_math_matrix_inverse(double out[16], const double matrix[16]) {
  double rows[4][8];
  for (size_t i = 0; i < 4; i++) {
    for (size_t j = 0; j < 4; j++) {
      rows[i][j] = matrix[i * 4 + j];
      rows[i][j + 4] = i == j ? 1 : 0;
    }
  }
  for (size_t k = 0; k < 4; k++) {
    size_t pivot = k;
    for (size_t i = k + 1; i < 4; i++) {
      if (fabs(rows[i][k]) > fabs(rows[pivot][k])) {
        pivot = i;
      }
    }
    if (!(fabs(rows[pivot][k]) > 0)) {
      return 0;
    }
    if (pivot != k) {
      for (size_t j = 0; j < 8; j++) {
        double value = rows[pivot][j];
        rows[pivot][j] = rows[k][j];
        rows[k][j] = value;
      }
    }
    double divisor = rows[k][k];
    for (size_t j = 0; j < 8; j++) {
      rows[k][j] /= divisor;
    }
    for (size_t i = 0; i < 4; i++) {
      if (i == k) {
        continue;
      }
      double factor = rows[i][k];
      for (size_t j = 0; j < 8; j++) {
        rows[i][j] -= factor * rows[k][j];
      }
    }
  }
  for (size_t i = 0; i < 4; i++) {
    for (size_t j = 0; j < 4; j++) {
      out[i * 4 + j] = rows[i][j + 4];
    }
  }
  return 1;
}

static void point_lerp(ZxMathPoint *out, const ZxMathPoint *a, const ZxMathPoint *b,
                       double t) {
  double x = a->x + (b->x - a->x) * t;
  double y = a->y + (b->y - a->y) * t;
  out->x = x;
  out->y = y;
}

int zx_math_bezier_evaluate(const ZxMathPoint *points, size_t count, double t,
                            ZxMathPoint *out) {
  if (!count || count > SIZE_MAX / sizeof *points) {
    return 0;
  }
  /* Common linear, quadratic and cubic paths fit in four stack slots. */
  ZxMathPoint local[4];
  ZxMathPoint *work = count <= 4 ? local : malloc(count * sizeof *work);
  if (!work) {
    return 0;
  }
  memcpy(work, points, count * sizeof *work);
  for (size_t remaining = count; remaining > 1; remaining--) {
    for (size_t i = 0; i + 1 < remaining; i++) {
      point_lerp(work + i, work + i, work + i + 1, t);
    }
  }
  memcpy(out, work, sizeof *out);
  if (work != local) {
    free(work);
  }
  return 1;
}

void zx_math_bezier_derivative(const ZxMathPoint *points, size_t count,
                               ZxMathPoint *out) {
  for (size_t i = 0; i + 1 < count; i++) {
    out[i].x = (count - 1) * (points[i + 1].x - points[i].x);
    out[i].y = (count - 1) * (points[i + 1].y - points[i].y);
  }
}

static int bezier_split(const ZxMathPoint *points, size_t count, double t,
                        ZxMathPoint *left, ZxMathPoint *right) {
  if (!count || count > SIZE_MAX / sizeof *points) {
    return 0;
  }
  ZxMathPoint *work = malloc(count * sizeof *work);
  if (!work) {
    return 0;
  }
  memcpy(work, points, count * sizeof *work);
  for (size_t remaining = count; remaining; remaining--) {
    memcpy(left + count - remaining, work, sizeof *work);
    memcpy(right + remaining - 1, work + remaining - 1, sizeof *work);
    for (size_t i = 0; i + 1 < remaining; i++) {
      point_lerp(work + i, work + i, work + i + 1, t);
    }
  }
  free(work);
  return 1;
}

int zx_math_bezier_segment(const ZxMathPoint *points, size_t count, double start,
                           double end, ZxMathPoint *out) {
  if (!count || count > SIZE_MAX / (2 * sizeof *points)) {
    return 0;
  }
  ZxMathPoint *halves = malloc(count * 2 * sizeof *halves);
  if (!halves) {
    return 0;
  }
  int ok = bezier_split(points, count, end, halves, halves + count) &&
           bezier_split(halves, count, start / end, halves + count, out);
  free(halves);
  return ok;
}

static int bezier_render_into(const ZxMathPoint *points, size_t count,
                              unsigned accuracy, ZxMathPoint *out) {
  if (!accuracy) {
    memcpy(out, points, count * sizeof *points);
    return 1;
  }
  if (count > SIZE_MAX / (2 * sizeof *points)) {
    return 0;
  }
  ZxMathPoint *halves = malloc(count * 2 * sizeof *halves);
  if (!halves) {
    return 0;
  }
  size_t offset = (count - 1) << (accuracy - 1);
  int ok = bezier_split(points, count, 0.5, halves, halves + count) &&
           bezier_render_into(halves, count, accuracy - 1, out) &&
           bezier_render_into(halves + count, count, accuracy - 1, out + offset);
  free(halves);
  return ok;
}

ZxMathPoint *zx_math_bezier_render(const ZxMathPoint *points, size_t count,
                                   unsigned accuracy, size_t *out_count) {
  *out_count = 0;
  if (count < 2 || accuracy >= sizeof(size_t) * 8 ||
      count - 1 > ((SIZE_MAX / sizeof *points) - 1) >> accuracy) {
    return NULL;
  }
  size_t vertices = ((count - 1) << accuracy) + 1;
  ZxMathPoint *out = malloc(vertices * sizeof *out);
  if (!out) {
    return NULL;
  }
  if (!bezier_render_into(points, count, accuracy, out)) {
    free(out);
    return NULL;
  }
  *out_count = vertices;
  return out;
}
