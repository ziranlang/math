#ifndef ZIRAN_MATH_H
#define ZIRAN_MATH_H

#include <stddef.h>
#include <stdint.h>

double zx_math_twice(double value);
double zx_math_abs(double value);
double zx_math_sign(double value);
double zx_math_min(double a, double b);
double zx_math_max(double a, double b);
double zx_math_clamp(double value, double low, double high);
double zx_math_pow(double base, double exponent);
double zx_math_gcd(double a, double b);
double zx_math_lcm(double a, double b);
double zx_math_isqrt(double value);
double zx_math_div_ceil(double a, double b);
double zx_math_lerp(double a, double b, double t);
double zx_math_half(double value);

typedef struct {
  uint64_t words[4];
} ZxMathRandom;

void zx_math_random_seed(ZxMathRandom *random, uint64_t seed);
double zx_math_random_unit(ZxMathRandom *random);
double zx_math_random_normal(ZxMathRandom *random, double deviation, double mean);
double zx_math_perlin(double x, double y, double z);
double zx_math_color_from_byte(double channel);
double zx_math_color_to_byte(double channel);

/* Row-major matrices multiply column vectors. Operations allow aliased output. */
void zx_math_matrix_identity(double out[16]);
void zx_math_matrix_multiply(double out[16], const double a[16], const double b[16]);
void zx_math_matrix_transform(double out[16], double x, double y, double angle,
                              double sx, double sy, double ox, double oy, double kx,
                              double ky);
void zx_math_matrix_point(const double matrix[16], double x, double y, double *out_x,
                          double *out_y);
int zx_math_matrix_inverse(double out[16], const double matrix[16]);

typedef struct {
  double x, y;
} ZxMathPoint;

/* Curves use de Casteljau subdivision; allocated render results belong to caller. */
int zx_math_bezier_evaluate(const ZxMathPoint *points, size_t count, double t,
                            ZxMathPoint *out);
void zx_math_bezier_derivative(const ZxMathPoint *points, size_t count,
                               ZxMathPoint *out);
int zx_math_bezier_segment(const ZxMathPoint *points, size_t count, double start,
                           double end, ZxMathPoint *out);
ZxMathPoint *zx_math_bezier_render(const ZxMathPoint *points, size_t count,
                                   unsigned accuracy, size_t *out_count);

#endif
