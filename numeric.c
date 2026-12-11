#include "ziran_math.h"

#include <math.h>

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
  if (a == 0 || b == 0) {
    return 0;
  }
  a = zx_math_abs(a);
  b = zx_math_abs(b);
  return (a / zx_math_gcd(a, b)) * b;
}

double zx_math_isqrt(double value) {
  if (value < 1) {
    return 0;
  }
  double remaining = value, bit = 1073741824, root = 0;
  while (bit > remaining) {
    bit = floor(bit / 4);
  }
  while (bit) {
    if (remaining >= root + bit) {
      remaining = remaining - root - bit;
      root = floor(root / 2) + bit;
    } else {
      root = floor(root / 2);
    }
    bit = floor(bit / 4);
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
