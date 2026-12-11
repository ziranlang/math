#ifndef ZIRAN_MATH_H
#define ZIRAN_MATH_H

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

#endif
