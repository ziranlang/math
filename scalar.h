#ifndef ZIRAN_MATH_SCALAR_H
#define ZIRAN_MATH_SCALAR_H

#include <math.h>
#include <stdint.h>
#include "../bytes/ieee754.h"
#include "libm.h"

/* Value-free binary64 operations. Callers own conversion and API policy.
 * Elementary functions come from libm.h, so every host returns the same bits. */
static inline double ziran_round_half_up(double value) {
  if (!isfinite(value)) {
    return value;
  }
  double result = floor(value);
  if (value - result >= 0.5) {
    result += 1;
  }
  return result == 0 && signbit(value) ? -0.0 : result;
}

static inline double ziran_sign(double value) {
  return isnan(value) || value == 0 ? value : value > 0 ? 1 : -1;
}

static inline uint32_t ziran_modulo_u32(double value) {
  if (!isfinite(value) || value == 0) {
    return 0;
  }
  double result = fmod(trunc(value), 4294967296.0);
  return (uint32_t)(result < 0 ? result + 4294967296.0 : result);
}

static inline unsigned ziran_clz32(uint32_t value) {
  unsigned result = 32;
  while (value) {
    result--;
    value >>= 1;
  }
  return result;
}

static inline double ziran_signed32(uint32_t value) {
  return value <= UINT32_C(2147483647) ? (double)value : (double)value - 4294967296.0;
}

static inline double ziran_round_binary(double value, int width) {
  uint8_t bytes[8];
  ziran_pack_float(bytes, value, width);
  return ziran_unpack_float(bytes, width);
}

/* Numeric operation selectors are local to this header, never wire IDs. */
enum {
  ZIRAN_ABS,
  ZIRAN_ACOS,
  ZIRAN_ACOSH,
  ZIRAN_ASIN,
  ZIRAN_ASINH,
  ZIRAN_ATAN,
  ZIRAN_ATANH,
  ZIRAN_CBRT,
  ZIRAN_CEIL,
  ZIRAN_CLZ32,
  ZIRAN_COS,
  ZIRAN_COSH,
  ZIRAN_EXP,
  ZIRAN_EXPM1,
  ZIRAN_FLOOR,
  ZIRAN_FROUND,
  ZIRAN_F16ROUND,
  ZIRAN_LOG,
  ZIRAN_LOG10,
  ZIRAN_LOG1P,
  ZIRAN_LOG2,
  ZIRAN_ROUND_HALF_UP,
  ZIRAN_SIGN,
  ZIRAN_SIN,
  ZIRAN_SINH,
  ZIRAN_SQRT,
  ZIRAN_TAN,
  ZIRAN_TANH,
  ZIRAN_TRUNC,
  ZIRAN_ATAN2,
  ZIRAN_IMUL,
  ZIRAN_POW,
  ZIRAN_MINIMUM,
  ZIRAN_MAXIMUM,
  ZIRAN_HYPOT
};

/* Scalar signatures describe the numeric core, independently of wire IDs or
 * a language namespace. Reductions fold the corresponding binary operation. */
static inline unsigned ziran_scalar_arity(unsigned operation) {
  if (operation > ZIRAN_HYPOT) {
    return 0;
  }
  return operation >= ZIRAN_ATAN2 ? 2 : 1;
}

static inline double ziran_scalar_result(unsigned operation, double x, double y) {
  switch (operation) {
  case ZIRAN_ABS:
    return fabs(x);
  case ZIRAN_ACOS:
    return ziran_acos(x);
  case ZIRAN_ACOSH:
    return ziran_acosh(x);
  case ZIRAN_ASIN:
    return ziran_asin(x);
  case ZIRAN_ASINH:
    return ziran_asinh(x);
  case ZIRAN_ATAN:
    return ziran_atan(x);
  case ZIRAN_ATANH:
    return ziran_atanh(x);
  case ZIRAN_CBRT: {
    double root = ziran_cbrt(x), whole = round(root);
    return isfinite(x) && whole * whole * whole == x ? whole : root;
  }
  case ZIRAN_CEIL:
    return ceil(x);
  case ZIRAN_CLZ32:
    return ziran_clz32(ziran_modulo_u32(x));
  case ZIRAN_COS:
    return ziran_cos(x);
  case ZIRAN_COSH:
    return ziran_cosh(x);
  case ZIRAN_EXP:
    return ziran_exp(x);
  case ZIRAN_EXPM1:
    return ziran_expm1(x);
  case ZIRAN_FLOOR:
    return floor(x);
  case ZIRAN_FROUND:
    return ziran_round_binary(x, 4);
  case ZIRAN_F16ROUND:
    return ziran_round_binary(x, 2);
  case ZIRAN_LOG:
    return ziran_log(x);
  case ZIRAN_LOG10:
    return ziran_log10(x);
  case ZIRAN_LOG1P:
    return ziran_log1p(x);
  case ZIRAN_LOG2:
    return ziran_log2(x);
  case ZIRAN_ROUND_HALF_UP:
    return ziran_round_half_up(x);
  case ZIRAN_SIGN:
    return ziran_sign(x);
  case ZIRAN_SIN:
    return ziran_sin(x);
  case ZIRAN_SINH:
    return ziran_sinh(x);
  case ZIRAN_SQRT:
    return sqrt(x);
  case ZIRAN_TAN:
    return ziran_tan(x);
  case ZIRAN_TANH:
    return ziran_tanh(x);
  case ZIRAN_TRUNC:
    return trunc(x);
  case ZIRAN_ATAN2:
    return ziran_atan2(x, y);
  case ZIRAN_IMUL:
    return ziran_signed32(ziran_modulo_u32(x) * ziran_modulo_u32(y));
  case ZIRAN_POW:
    return ziran_pow(x, y);
  case ZIRAN_MINIMUM:
    return isnan(x) || isnan(y)                        ? NAN
           : x < y || (x == 0 && y == 0 && signbit(x)) ? x
                                                       : y;
  case ZIRAN_MAXIMUM:
    return isnan(x) || isnan(y)                         ? NAN
           : x > y || (x == 0 && y == 0 && !signbit(x)) ? x
                                                        : y;
  case ZIRAN_HYPOT:
    return ziran_hypot(x, y);
  default:
    return NAN;
  }
}

/* Every NaN result is the canonical quiet NaN on every host. */
static inline double ziran_scalar(unsigned operation, double x, double y) {
  return ziran_canonical_nan(ziran_scalar_result(operation, x, y));
}

#endif
