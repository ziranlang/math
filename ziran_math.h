#ifndef ZIRAN_MATH_H
#define ZIRAN_MATH_H

#include <stdint.h>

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
