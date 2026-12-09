#include "zx/runtime.h"

#include <math.h>

static double magnitude(double value) {
  return value < 0 ? -value : value;
}

static double divisor(double a, double b) {
  while (b != 0) {
    double rest = fmod(a, b);
    a = b;
    b = rest;
  }
  return a;
}

#define ARG(index, name) zx_check_number(args, count, index, "math." #name)
#define NUMERIC(name)                                                                  \
  static ZxValue name(ZxRuntime *r __attribute__((unused)),                            \
                      ZxValue self __attribute__((unused)), const ZxValue *args,       \
                      size_t count)

NUMERIC(twice) {
  return zx_number(ARG(0, twice) * 2);
}

NUMERIC(absolute) {
  return zx_number(magnitude(ARG(0, abs)));
}

NUMERIC(sign) {
  double value = ARG(0, sign);
  return zx_number((value > 0) - (value < 0));
}

NUMERIC(minimum) {
  double a = ARG(0, min), b = ARG(1, min);
  return zx_number(a < b ? a : b);
}

NUMERIC(maximum) {
  double a = ARG(0, max), b = ARG(1, max);
  return zx_number(a > b ? a : b);
}

NUMERIC(clamp) {
  double value = ARG(0, clamp), low = ARG(1, clamp), high = ARG(2, clamp);
  if (value < low) {
    return zx_number(low);
  }
  return zx_number(value > high ? high : value);
}

NUMERIC(power) {
  double base = ARG(0, pow), exponent = ARG(1, pow);
  if (exponent < 0) {
    return zx_number(0);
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
  return zx_number(result);
}

NUMERIC(gcd) {
  double a = ARG(0, gcd), b = ARG(1, gcd);
  return zx_number(divisor(magnitude(a), magnitude(b)));
}

NUMERIC(lcm) {
  double a = ARG(0, lcm), b = ARG(1, lcm);
  if (a == 0 || b == 0) {
    return zx_number(0);
  }
  a = magnitude(a);
  b = magnitude(b);
  return zx_number((a / divisor(a, b)) * b);
}

NUMERIC(isqrt) {
  double remaining = ARG(0, isqrt);
  if (remaining < 1) {
    return zx_number(0);
  }
  double bit = 1073741824, root = 0;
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
  return zx_number(root);
}

NUMERIC(div_ceil) {
  double a = ARG(0, div_ceil), b = ARG(1, div_ceil);
  return zx_number(b == 0 ? 0 : ceil(a / b));
}

NUMERIC(lerp) {
  double a = ARG(0, lerp), b = ARG(1, lerp), t = ARG(2, lerp);
  return zx_number(a + ((b - a) * t) / 100);
}

NUMERIC(half) {
  double value = ARG(0, half);
  return zx_number(value < 0 ? -floor(-value / 2) : floor(value / 2));
}

void zx_math_register(ZxRuntime *r, void *platform) {
  (void)platform;
  zx_register_native(r, "math.twice", twice);
  zx_register_native(r, "math.abs", absolute);
  zx_register_native(r, "math.sign", sign);
  zx_register_native(r, "math.min", minimum);
  zx_register_native(r, "math.max", maximum);
  zx_register_native(r, "math.clamp", clamp);
  zx_register_native(r, "math.pow", power);
  zx_register_native(r, "math.gcd", gcd);
  zx_register_native(r, "math.lcm", lcm);
  zx_register_native(r, "math.isqrt", isqrt);
  zx_register_native(r, "math.div_ceil", div_ceil);
  zx_register_native(r, "math.lerp", lerp);
  zx_register_native(r, "math.half", half);
}
