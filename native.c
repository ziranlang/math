#include "zx/runtime.h"

#include "ziran_math.h"

#define ARG(index, name) zx_check_number(args, count, index, "math." #name)
#define NUMERIC(name)                                                                  \
  static ZxValue name(ZxRuntime *r __attribute__((unused)),                            \
                      ZxValue self __attribute__((unused)), const ZxValue *args,       \
                      size_t count)

NUMERIC(twice) {
  double value = ARG(0, twice);
  return zx_number(zx_math_twice(value));
}

NUMERIC(absolute) {
  double value = ARG(0, abs);
  return zx_number(zx_math_abs(value));
}

NUMERIC(sign) {
  double value = ARG(0, sign);
  return zx_number(zx_math_sign(value));
}

NUMERIC(minimum) {
  double a = ARG(0, min);
  double b = ARG(1, min);
  return zx_number(zx_math_min(a, b));
}

NUMERIC(maximum) {
  double a = ARG(0, max);
  double b = ARG(1, max);
  return zx_number(zx_math_max(a, b));
}

NUMERIC(clamp) {
  double value = ARG(0, clamp);
  double low = ARG(1, clamp);
  double high = ARG(2, clamp);
  return zx_number(zx_math_clamp(value, low, high));
}

NUMERIC(power) {
  double base = ARG(0, pow);
  double exponent = ARG(1, pow);
  return zx_number(zx_math_pow(base, exponent));
}

NUMERIC(gcd) {
  double a = ARG(0, gcd);
  double b = ARG(1, gcd);
  return zx_number(zx_math_gcd(a, b));
}

NUMERIC(lcm) {
  double a = ARG(0, lcm);
  double b = ARG(1, lcm);
  return zx_number(zx_math_lcm(a, b));
}

NUMERIC(isqrt) {
  double value = ARG(0, isqrt);
  return zx_number(zx_math_isqrt(value));
}

NUMERIC(div_ceil) {
  double a = ARG(0, div_ceil);
  double b = ARG(1, div_ceil);
  return zx_number(zx_math_div_ceil(a, b));
}

NUMERIC(lerp) {
  double a = ARG(0, lerp);
  double b = ARG(1, lerp);
  double t = ARG(2, lerp);
  return zx_number(zx_math_lerp(a, b, t));
}

NUMERIC(half) {
  double value = ARG(0, half);
  return zx_number(zx_math_half(value));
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
